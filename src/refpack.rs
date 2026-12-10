//! Built-in reference: the GRCh38 and GRCh37 bases that CRAM decoding needs for the regions
//! kir-wgs reads (KIR window of chromosome 19 with margin, chromosome 19 ALT contigs), so a CRAM file can be
//! typed without a reference FASTA.
//!
//! A CRAM record stores its bases as differences to the reference, so decoding needs the
//! reference at the record's place. kir-wgs only reads the regions of `bamin::regions` and the
//! unmapped reads (stored in full, no reference needed). The pack holds exactly these regions,
//! plus MARGIN on each side, and the MD5 of every whole contig, so the contigs of a CRAM header
//! are recognised by their M5 tag (or by name and length when the tag is missing).
//!
//! Decoding uses a repository whose contigs have full length: known bases from the pack, byte 0
//! elsewhere. The patched noodles-cram (vendor/noodles-cram/PATCH.md) checks the MD5 of every
//! slice inside the known part and skips it for slices reaching into the unknown part. A record
//! whose bases contain byte 0 used unknown reference bases; `bamin` refuses it (KW-E017) instead
//! of typing wrong bases. So a run without FASTA either gives the same reads as with the FASTA,
//! or stops.
//!
//! Format (gzip): magic, contig count, per contig: names, length, MD5, windows (start, bases).
//! Built by `kir-wgs build-refpack OUT.bin.gz GENOME.fa...` from the assemblies' FASTA files.
use md5::{Digest, Md5};
use std::collections::HashMap;
use std::io::{self, Read, Write};
use std::sync::Arc;

const MAGIC: &[u8; 8] = b"PJREFPK1";
/// bases kept beyond each region end: reads reaching out of the KIR window (150 bp short reads,
/// up to a few kb for clipped long reads) must still decode from known bases
pub const MARGIN: usize = 100_000;
static PACK: &[u8] = include_bytes!("../data/refpack.bin.gz");

pub struct Contig {
    pub names: Vec<String>,
    pub len: usize,
    pub md5: [u8; 16],
    /// (0-based start, bases)
    pub windows: Vec<(usize, Vec<u8>)>,
}

fn rd_u64(r: &mut impl Read) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn rd_bytes(r: &mut impl Read) -> io::Result<Vec<u8>> {
    let n = rd_u64(r)? as usize;
    let mut v = vec![0u8; n];
    r.read_exact(&mut v)?;
    Ok(v)
}

pub fn parse(gz: &[u8]) -> io::Result<Vec<Contig>> {
    let mut r = flate2::read::GzDecoder::new(gz);
    let mut m = [0u8; 8];
    r.read_exact(&mut m)?;
    if &m != MAGIC {
        return Err(io::Error::other("not a reference pack"));
    }
    let n = rd_u64(&mut r)?;
    let mut out = vec![];
    for _ in 0..n {
        let nn = rd_u64(&mut r)?;
        let mut names = vec![];
        for _ in 0..nn {
            names.push(String::from_utf8(rd_bytes(&mut r)?).map_err(io::Error::other)?);
        }
        let len = rd_u64(&mut r)? as usize;
        let mut md5 = [0u8; 16];
        r.read_exact(&mut md5)?;
        let nw = rd_u64(&mut r)?;
        let mut windows = vec![];
        for _ in 0..nw {
            let s = rd_u64(&mut r)? as usize;
            windows.push((s, rd_bytes(&mut r)?));
        }
        out.push(Contig { names, len, md5, windows });
    }
    Ok(out)
}

/// the pack built into the program
pub fn builtin() -> Arc<Vec<Contig>> {
    static P: std::sync::OnceLock<Arc<Vec<Contig>>> = std::sync::OnceLock::new();
    P.get_or_init(|| Arc::new(parse(PACK).expect("built-in reference pack damaged"))).clone()
}

fn hex(m: &[u8]) -> String {
    m.iter().map(|b| format!("{b:02x}")).collect()
}

/// SAM M5: MD5 of the upper-case bases
fn md5_upper(s: &[u8]) -> [u8; 16] {
    let mut h = Md5::new();
    for c in s.chunks(1 << 20) {
        h.update(c.to_ascii_uppercase());
    }
    h.finalize().into()
}

fn strip_chr(n: &str) -> &str {
    n.strip_prefix("chr").unwrap_or(n)
}

/// windows (0-based, end exclusive) a contig needs, from the regions kir-wgs queries
fn wanted(name: &str, len: usize) -> Vec<(usize, usize)> {
    let mut out = vec![];
    for reg in crate::bamin::regions(&[(name.to_string(), len)]) {
        let (_, range) = reg.rsplit_once(':').unwrap();
        let (s, e) = range.split_once('-').unwrap();
        let (s, e): (usize, usize) = (s.parse().unwrap(), e.parse().unwrap());
        out.push((s.saturating_sub(1 + MARGIN), (e + MARGIN).min(len)));
    }
    out
}

/// read the FASTA files (each with .fai) and write the pack
pub fn build(out: &str, fastas: &[String]) -> io::Result<()> {
    use noodles::fasta;
    let mut contigs: Vec<Contig> = vec![];
    for fa in fastas {
        let fai = fasta::fai::fs::read(format!("{fa}.fai"))?;
        let mut rd = fasta::io::indexed_reader::Builder::default().build_from_path(fa)?;
        for rec in fai.as_ref() {
            let name = String::from_utf8_lossy(rec.name()).to_string();
            let len = rec.length() as usize;
            let want = wanted(&name, len);
            if want.is_empty() {
                continue;
            }
            let region = noodles::core::Region::new(name.as_str(), ..);
            let seq = rd.query(&region)?;
            let bases = seq.sequence().as_ref();
            if bases.len() != len {
                return Err(io::Error::other(format!("{fa}: {name} has {} bases, index says {len}", bases.len())));
            }
            let md5 = md5_upper(bases);
            if let Some(c) = contigs.iter_mut().find(|c| c.md5 == md5 && c.len == len) {
                if !c.names.contains(&name) {
                    c.names.push(name.clone());
                }
                eprintln!("{fa}: {name} = {} (same sequence)", c.names[0]);
                continue;
            }
            let windows: Vec<(usize, Vec<u8>)> = want.iter().map(|&(s, e)| (s, bases[s..e].to_vec())).collect();
            let kb: usize = windows.iter().map(|w| w.1.len()).sum::<usize>() / 1000;
            eprintln!("{fa}: {name} len {len} md5 {} {kb} kb", hex(&md5));
            contigs.push(Contig { names: vec![name], len, md5, windows });
        }
    }
    let f = std::fs::File::create(format!("{out}.tmp"))?;
    let mut w = flate2::write::GzEncoder::new(io::BufWriter::new(f), flate2::Compression::best());
    let wu = |w: &mut dyn Write, v: u64| w.write_all(&v.to_le_bytes());
    w.write_all(MAGIC)?;
    wu(&mut w, contigs.len() as u64)?;
    for c in &contigs {
        wu(&mut w, c.names.len() as u64)?;
        for n in &c.names {
            wu(&mut w, n.len() as u64)?;
            w.write_all(n.as_bytes())?;
        }
        wu(&mut w, c.len as u64)?;
        w.write_all(&c.md5)?;
        wu(&mut w, c.windows.len() as u64)?;
        for (s, b) in &c.windows {
            wu(&mut w, *s as u64)?;
            wu(&mut w, b.len() as u64)?;
            w.write_all(b)?;
        }
    }
    w.finish()?.flush()?;
    std::fs::rename(format!("{out}.tmp"), out)?;
    eprintln!("{out}: {} contigs", contigs.len());
    Ok(())
}

/// pack contig for a CRAM header contig: by M5 when the header has it, else by name and length
fn find<'a>(pack: &'a [Contig], name: &str, len: usize, m5: Option<&str>) -> Option<&'a Contig> {
    match m5 {
        Some(m) => pack.iter().find(|c| c.len == len && hex(&c.md5).eq_ignore_ascii_case(m)),
        None => pack.iter().find(|c| c.len == len && c.names.iter().any(|n| strip_chr(n) == strip_chr(name))),
    }
}

/// repository adapter: header contigs in full length, pack bases where known, 0 elsewhere
struct Adapter {
    pack: Arc<Vec<Contig>>,
    /// header name -> (length, pack index)
    map: HashMap<Vec<u8>, (usize, Option<usize>)>,
}

impl noodles::fasta::repository::Adapter for Adapter {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<noodles::fasta::Record>> {
        use noodles::fasta::record::{Definition, Sequence};
        let &(len, idx) = self.map.get(name)?;
        let mut s = vec![0u8; len];
        if let Some(i) = idx {
            for (st, b) in &self.pack[i].windows {
                s[*st..st + b.len()].copy_from_slice(b);
            }
        }
        Some(Ok(noodles::fasta::Record::new(Definition::new(name.to_vec(), None), Sequence::from(s))))
    }
}

/// repository for a CRAM without reference FASTA. Fails with a message when a contig the tool
/// reads is not in the pack (other assembly or other sequence under the same name).
pub fn repository(header: &noodles::sam::Header) -> Result<noodles::fasta::Repository, String> {
    let pack = builtin();
    let mut map = HashMap::new();
    let mut missing = vec![];
    let tag = noodles::sam::header::record::value::map::reference_sequence::tag::MD5_CHECKSUM;
    for (n, m) in header.reference_sequences() {
        let name = n.to_string();
        let len = m.length().get();
        let m5 = m.other_fields().get(&tag).map(|v| v.to_string());
        let idx = find(&pack, &name, len, m5.as_deref()).map(|c| pack.iter().position(|x| std::ptr::eq(x, c)).unwrap());
        if idx.is_none() && !crate::bamin::regions(&[(name.clone(), len)]).is_empty() {
            missing.push(format!("{name} ({len} bp{})", m5.map(|m| format!(", M5 {m}")).unwrap_or_default()));
        }
        map.insert(name.into_bytes(), (len, idx));
    }
    if !missing.is_empty() {
        return Err(format!("the built-in GRCh38/GRCh37 reference does not hold {}", missing.join(", ")));
    }
    Ok(noodles::fasta::Repository::new(Adapter { pack, map }))
}
