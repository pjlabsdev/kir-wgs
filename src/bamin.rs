//! Direct BAM/CRAM input: read the KIR window of chromosome 19 (with the flanks used for copy
//! number), the chromosome 19 ALT contigs and all unplaced unmapped reads through the index, drop
//! secondary/supplementary records, pair mates by name and hand complete pairs (sequencing
//! orientation) to the collector. Same read set as
//! `samtools view -M -L regions` + `samtools view '*'` | `view -F 0x900` | collate | fastq.
use crate::reads::Collector;
use ahash::AHashMap;
use noodles::sam::alignment::record::Flags;

const GRCH38_CHR19: usize = 58_617_616;
const GRCH37_CHR19: usize = 59_128_983;

/// regions to query, as "name:start-end" strings (1-based, inclusive). The window is the one the
/// development data were cut with (GRCh38 chr19:54.4-55.1 Mb, KIR at 54.72-54.87 Mb, flanks
/// inside); GRCh37 is the same stretch shifted by its offset
pub fn regions(refs: &[(String, usize)]) -> Vec<String> {
    let mut out = vec![];
    for (name, len) in refs {
        let n = name.as_str();
        if n == "chr19" || n == "19" {
            let (s, e) = match *len {
                GRCH38_CHR19 => (54_400_000, 55_100_000),
                GRCH37_CHR19 => (54_911_500, 55_611_500),
                _ => {
                    crate::runlog::warn("input", &format!("unknown chr19 length {len}; using GRCh38 KIR coordinates"));
                    eprintln!("warning: unknown chr19 length {len}; using GRCh38 KIR coordinates");
                    (54_400_000, 55_100_000)
                }
            };
            out.push(format!("{n}:{s}-{e}"));
        } else if (n.starts_with("chr19_") || n.starts_with("19_")) && n.ends_with("_alt") {
            out.push(format!("{n}:1-{len}"));
        }
    }
    out.dedup();
    out
}

/// assembly of an alignment file from the length of chr19 (None: no chr19 or another length)
pub fn assembly(refs: &[(String, usize)]) -> Option<&'static str> {
    refs.iter().find(|(n, _)| n == "chr19" || n == "19").and_then(|(_, len)| match *len {
        GRCH38_CHR19 => Some("GRCh38"),
        GRCH37_CHR19 => Some("GRCh37"),
        _ => None,
    })
}

/// the assembly goes into the run log, for the input line of the result page (once per run)
fn log_assembly(refs: &[(String, usize)], skip: u64) {
    if skip > 0 {
        return;
    }
    if let Some(a) = assembly(refs) {
        let len = refs.iter().find(|(n, _)| n == "chr19" || n == "19").map(|x| x.1);
        crate::runlog::decision("read_input", "assembly", a, "length of chr19 in the header of the input; KIR window read in its own coordinates", serde_json::json!({"chr19_length": len}));
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            x => x,
        })
        .collect()
}

/// how often an I/O error on the input is retried (env KIR_IO_RETRIES, default 6)
pub fn io_retries() -> u32 {
    std::env::var("KIR_IO_RETRIES").ok().and_then(|v| v.parse().ok()).unwrap_or(6)
}

/// Test hook: env KIR_TEST_IO_FAULT=N makes the first read pass fail once after N records, so
/// that the retry path can be checked without pulling a disk.
fn test_fault(n: u64) -> bool {
    use std::sync::atomic::{AtomicBool, Ordering};
    static FIRED: AtomicBool = AtomicBool::new(false);
    match std::env::var("KIR_TEST_IO_FAULT").ok().and_then(|v| v.parse::<u64>().ok()) {
        Some(at) if n >= at && !FIRED.swap(true, Ordering::SeqCst) => true,
        _ => false,
    }
}

/// pause before retry k (1-based): 5, 10, 20, 40, 80, 160 s, at most 300 s
fn backoff(k: u32) -> u64 {
    if std::env::var("KIR_TEST_IO_FAULT").is_ok() {
        return 1;
    }
    (5u64 << (k.saturating_sub(1)).min(6)).min(300)
}

fn permanent(e: &std::io::Error) -> bool {
    matches!(e.kind(), std::io::ErrorKind::InvalidData | std::io::ErrorKind::InvalidInput)
}

struct Pairer<'a> {
    open: AHashMap<Vec<u8>, [Option<(Vec<u8>, Vec<u8>)>; 2]>,
    col: &'a mut Collector,
    pub records: u64,
    pub pairs: u64,
    /// mates waiting for their partner: current bytes, and the largest count and bytes seen
    open_bytes: usize,
    pub peak_open: usize,
    pub peak_bytes: usize,
}

impl Pairer<'_> {
    fn add(&mut self, name: &[u8], flags: Flags, seq: Vec<u8>, qual: &[u8]) {
        self.records += 1;
        if flags.intersects(Flags::SECONDARY.union(Flags::SUPPLEMENTARY)) || !flags.is_segmented() {
            return;
        }
        let mate = if flags.is_first_segment() { 0 } else if flags.is_last_segment() { 1 } else { return };
        // 0xFF marks a record without qualities
        let mut qual: Vec<u8> = if qual.len() == seq.len() && qual.first() != Some(&0xFF) { qual.to_vec() } else { vec![] };
        let seq = if flags.is_reverse_complemented() {
            qual.reverse();
            revcomp(&seq)
        } else {
            seq
        };
        let sz = name.len() + seq.len() + qual.len();
        let e = self.open.entry(name.to_vec()).or_insert([None, None]);
        e[mate] = Some((seq, qual));
        self.open_bytes += sz;
        if e[0].is_some() && e[1].is_some() {
            let [a, b] = self.open.remove(name).unwrap();
            let done = |x: &Option<(Vec<u8>, Vec<u8>)>| x.as_ref().map_or(0, |(s, q)| name.len() + s.len() + q.len());
            self.open_bytes -= done(&a) + done(&b);
            let nm = String::from_utf8_lossy(name).into_owned();
            let ((s1, q1), (s2, q2)) = (a.unwrap(), b.unwrap());
            self.col.add(&nm, &s1, &q1, &s2, &q2);
            self.pairs += 1;
        } else if self.open.len() > self.peak_open {
            self.peak_open = self.open.len();
        }
        self.peak_bytes = self.peak_bytes.max(self.open_bytes);
    }
}

/// stream all pairs of an indexed BAM or CRAM into the collector; returns (records seen, pairs, singletons).
/// An I/O error (USB disk dropping out, volume briefly unmounted) does not abort the run: the
/// file is reopened after a pause and reading resumes after the last record already consumed.
/// Records arrive in the same order as in an uninterrupted pass, so results are unchanged.
pub fn stream(path: &str, reference: Option<&str>, threads: usize, col: &mut Collector) -> (u64, u64, usize) {
    let mut p = Pairer { open: AHashMap::new(), col, records: 0, pairs: 0, open_bytes: 0, peak_open: 0, peak_bytes: 0 };
    let tries = io_retries();
    let mut attempt = 0;
    let mut last_eof: Option<u64> = None;
    loop {
        let skip = p.records;
        match pass(path, reference, threads, skip, &mut p) {
            Ok(()) => break,
            Err(e) => {
                // nothing read yet and the content is at fault (no index, not a BAM, cut short):
                // a pause does not help
                let eof = e.kind() == std::io::ErrorKind::UnexpectedEof;
                if permanent(&e) || (eof && p.records == 0) {
                    crate::errors::fail("KW-E014", &format!("{path}: not a valid or complete BAM/CRAM with index ({e})"));
                }
                // the same early end at the same record after a reopen: the file itself is cut short
                if eof && last_eof == Some(p.records) {
                    crate::errors::fail("KW-E014", &format!("{path}: file ends early after {} records ({e}); it is truncated or damaged", p.records));
                }
                last_eof = if eof { Some(p.records) } else { None };
                attempt += 1;
                if attempt > tries {
                    crate::errors::fail("KW-E015", &format!("{path}: {e} (gave up after {tries} retries)"));
                }
                let wait = backoff(attempt);
                eprintln!("[input] {path}: I/O error after {} records: {e}; retry {attempt}/{tries} in {wait}s", p.records);
                std::thread::sleep(std::time::Duration::from_secs(wait));
            }
        }
    }
    eprintln!("[input] mates waiting for their partner: at most {} reads, {:.1} MB of names, bases and qualities", p.peak_open, p.peak_bytes as f64 / 1e6);
    (p.records, p.pairs, p.open.len())
}

fn err<E: std::fmt::Display>(e: E) -> std::io::Error {
    std::io::Error::other(e.to_string())
}

/// one pass over regions and unmapped tail; records 1..=skip are read but not handed on
fn pass(path: &str, reference: Option<&str>, threads: usize, skip: u64, p: &mut Pairer) -> std::io::Result<()> {
    let mut seen: u64 = 0;
    let lower = path.to_ascii_lowercase();
    if lower.ends_with(".cram") {
        use noodles::{cram, fasta};
        // without a reference FASTA the reference windows built into the program decode the
        // CRAM (refpack.rs); KIR_BUILTIN_REF=0 restores the old behaviour (FASTA required)
        let builtin = reference.is_none() && std::env::var("KIR_BUILTIN_REF").map_or(true, |v| v != "0");
        let repo = match reference {
            Some(src) => fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(
                fasta::io::indexed_reader::Builder::default().build_from_path(src).unwrap_or_else(|e| crate::errors::fail("KW-E017", &format!("{src}: reference FASTA with .fai index needed ({e})"))),
            )),
            None if builtin => {
                let h = cram::io::reader::Builder::default().build_from_path(path)?.read_header()?;
                crate::refpack::repository(&h).unwrap_or_else(|m| {
                    crate::errors::fail("KW-E017", &format!("{path}: {m}; give the reference FASTA the CRAM was made with"))
                })
            }
            None => Default::default(),
        };
        let mut rd = cram::io::reader::Builder::default().set_reference_sequence_repository(repo).build_from_path(path)?;
        let header = rd.read_header()?;
        let index = cram::fs::read_associated_index(path)?;
        let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
        log_assembly(&refs, skip);
        for reg in regions(&refs) {
            let region = reg.parse().unwrap();
            for r in rd.query(&header, &index, &region)?.records() {
                let r = r.map_err(|e| std::io::Error::new(e.kind(), format!("{reg}: {e}")))?;
                seen += 1;
                if seen <= skip {
                    continue;
                }
                let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
                if builtin && r.sequence().as_ref().contains(&0) {
                    // the record copies reference bases from outside the built-in windows
                    crate::errors::fail("KW-E017", &format!(
                        "{path}: read {} at {reg} needs reference bases that are not built into kir-wgs; give the reference FASTA the CRAM was made with",
                        String::from_utf8_lossy(&nm)
                    ));
                }
                p.add(&nm, r.flags(), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref());
            }
        }
        // a CRAM without unplaced unmapped reads (e.g. a region extract) has no such index entry;
        // noodles would then read past the end of the file
        let has_unmapped = index.iter().any(|e| e.reference_sequence_id().is_none());
        let unmapped: Box<dyn Iterator<Item = std::io::Result<noodles::sam::alignment::RecordBuf>>> =
            if has_unmapped { Box::new(rd.query_unmapped(&header, &index)?) } else { Box::new(std::iter::empty()) };
        for r in unmapped {
            let r = r?;
            seen += 1;
            if seen <= skip {
                continue;
            }
            let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
            p.add(&nm, r.flags(), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref());
        }
    } else {
        use noodles::{bam, bgzf};
        // multithreaded BGZF decompression over a large read buffer: the unmapped tail of a WGS
        // BAM is several GB, and USB disks like large sequential reads
        let workers = std::num::NonZero::new(threads.clamp(1, 8)).unwrap();
        let f = std::fs::File::open(path)?;
        let mut rd = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
            workers,
            std::io::BufReader::with_capacity(8 << 20, f),
        ));
        let header = rd.read_header()?;
        let index = bam::fs::read_associated_index(path)
            .or_else(|_| {
                let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
                noodles::bam::bai::fs::read(&alt).map(noodles::bam::Index::Bai)
            })
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, format!("index .bam.bai/.bai/.csi needed: {e}")))?;
        let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
        log_assembly(&refs, skip);
        for reg in regions(&refs) {
            let region = reg.parse().unwrap();
            for r in rd.query(&header, &index, &region)?.records() {
                let r = r?;
                seen += 1;
                if seen <= skip {
                    continue;
                }
                let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
                let seq: Vec<u8> = r.sequence().iter().collect();
                p.add(&nm, r.flags(), seq, r.quality_scores().as_ref());
            }
        }
        for r in rd.query_unmapped(&index)? {
            let r = r?;
            seen += 1;
            if seen <= skip {
                continue;
            }
            if test_fault(seen) {
                return Err(err("injected test fault (KIR_TEST_IO_FAULT)"));
            }
            let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
            let seq: Vec<u8> = r.sequence().iter().collect();
            p.add(&nm, r.flags(), seq, r.quality_scores().as_ref());
        }
    }
    Ok(())
}
