//! Paired reads from two FASTQ files (plain or gzip). Pairs are kept in memory only when one mate
//! shares a 31-mer with a KIR allele or the flanks; the copy-number 31-mers are counted on all reads.
use crate::db::{kmers, Db};
use rayon::prelude::*;
use std::io::{BufRead, BufReader, Read};

pub struct Pair {
    pub name: String,
    pub seq: [Vec<u8>; 2],
    pub qual: [Vec<u8>; 2],
}

pub struct Input {
    pub pairs: Vec<Pair>,
    pub total: usize,
    /// occurrences in all reads of each copy-number 31-mer, per gene, and of the flank 31-mers
    pub gene_counts: Vec<Vec<u32>>,
    pub flank_counts: Vec<u32>,
    /// the same for db.cn_shared
    pub shared_counts: Vec<u32>,
}

type Fail = (&'static str, String);

fn open(path: &str) -> Result<Box<dyn BufRead + Send>, Fail> {
    let io = |e: std::io::Error| (if e.kind() == std::io::ErrorKind::NotFound { "KW-E010" } else { "KW-E015" }, format!("{path}: {e}"));
    let mut f = std::fs::File::open(path).map_err(io)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(io)?;
    drop(f);
    let f = std::fs::File::open(path).map_err(io)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

/// next record; a failed read is KW-E015 (or KW-E016 when the bytes are not text), a malformed
/// record KW-E016
fn next_rec(r: &mut dyn BufRead, buf: &mut [String; 4]) -> Result<bool, Fail> {
    for (i, b) in buf.iter_mut().enumerate() {
        b.clear();
        let n = r.read_line(b).map_err(|e| (if e.kind() == std::io::ErrorKind::InvalidData { "KW-E016" } else { "KW-E015" }, e.to_string()))?;
        if n == 0 {
            if i == 0 {
                return Ok(false);
            }
            return Err(("KW-E016", "FASTQ ends inside a record".into()));
        }
        while b.ends_with('\n') || b.ends_with('\r') {
            b.pop();
        }
    }
    if !buf[0].starts_with('@') {
        return Err(("KW-E016", format!("not a FASTQ record: {}", buf[0].chars().take(80).collect::<String>())));
    }
    Ok(true)
}

fn qname(h: &str) -> String {
    let n = h[1..].split_whitespace().next().unwrap_or("");
    n.strip_suffix("/1").or_else(|| n.strip_suffix("/2")).unwrap_or(n).to_string()
}

/// a pair is kept when one mate shares at least this many 31-mers with a KIR allele
/// (KIR_RECRUIT_MIN, default 20): a single shared 31-mer also keeps reads from repeats (Alu, L1)
/// elsewhere in the genome that the KIR introns contain
pub fn recruit_min() -> usize {
    std::env::var("KIR_RECRUIT_MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(20)
}

/// counts the copy-number 31-mers on every pair and keeps the pairs that belong to KIR; fed by the
/// FASTQ reader and by the BAM/CRAM reader alike, so both inputs go through the same code
pub struct Collector {
    cn_at: ahash::AHashMap<u64, (u16, u32)>,
    recruit: ahash::AHashSet<u64>,
    min_hits: usize,
    gene_counts: Vec<Vec<u32>>,
    flank_counts: Vec<u32>,
    shared_at: ahash::AHashMap<u64, u32>,
    shared_counts: Vec<u32>,
    pairs: Vec<Pair>,
    total: usize,
    /// `kir-wgs extract`: every pair goes here as interleaved FASTQ instead of being kept
    dump: Option<Box<dyn std::io::Write + Sync>>,
}

const FLANK: u16 = u16::MAX;

/// what Collector::look found
#[derive(Default)]
struct Look {
    keep: bool,
    cn: Vec<(u16, u32)>,
    shared: Vec<u32>,
}

impl Collector {
    pub fn new(db: &Db) -> Collector {
        // 31-mer -> (gene, index) for copy number, gene FLANK for the flanks
        let mut cn_at: ahash::AHashMap<u64, (u16, u32)> = ahash::AHashMap::new();
        for (g, v) in db.cn_kmers.iter().enumerate() {
            for (i, &k) in v.iter().enumerate() {
                cn_at.insert(k, (g as u16, i as u32));
            }
        }
        for (i, &k) in db.flank_kmers.iter().enumerate() {
            cn_at.insert(k, (FLANK, i as u32));
        }
        // most 31-mers are in many alleles, so the sets of a few parts are small and joined quickly
        let part = |v: &[crate::db::Allele]| {
            let mut m: ahash::AHashSet<u64> = ahash::AHashSet::new();
            for a in v {
                kmers(a.seq.as_bytes(), |_, k| {
                    m.insert(k);
                });
            }
            m
        };
        let recruit = db.alleles.par_chunks(db.alleles.len() / rayon::current_num_threads() + 1).map(part).reduce_with(|a, b| {
            let (mut a, b) = if a.len() < b.len() { (b, a) } else { (a, b) };
            a.extend(b);
            a
        }).unwrap_or_default();
        Collector {
            cn_at,
            recruit,
            min_hits: recruit_min(),
            gene_counts: db.cn_kmers.iter().map(|v| vec![0; v.len()]).collect(),
            flank_counts: vec![0u32; db.flank_kmers.len()],
            shared_at: db.cn_shared.iter().enumerate().map(|(i, x)| (x.0, i as u32)).collect(),
            shared_counts: vec![0u32; db.cn_shared.len()],
            pairs: vec![],
            total: 0,
            dump: None,
        }
    }

    /// a collector that writes every pair as interleaved FASTQ (Phred+33) and keeps nothing
    pub fn dump(w: Box<dyn std::io::Write + Sync>) -> Collector {
        Collector { cn_at: Default::default(), recruit: Default::default(), min_hits: 0, gene_counts: vec![], flank_counts: vec![], shared_at: Default::default(), shared_counts: vec![], pairs: vec![], total: 0, dump: Some(w) }
    }

    /// one read pair in sequencing orientation (bases in any case)
    pub fn add(&mut self, name: &str, s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8]) {
        self.total += 1;
        if let Some(w) = self.dump.as_mut() {
            for (s, q) in [(s1, q1), (s2, q2)] {
                let q: Vec<u8> = q.iter().map(|q| q + 33).collect();
                writeln!(w, "@{name}\n{}\n+\n{}", String::from_utf8_lossy(s), String::from_utf8_lossy(&q)).expect("write FASTQ");
            }
            return;
        }
        let l = self.look(s1, s2);
        self.take(l, name, s1, q1, s2, q2);
    }

    /// what the 31-mers of a pair say: is it kept, and which copy-number 31-mers it has
    fn look(&self, s1: &[u8], s2: &[u8]) -> Look {
        let mut l = Look::default();
        for s in [s1, s2] {
            let mut hits = 0;
            kmers(s, |_, k| {
                if let Some(&x) = self.cn_at.get(&k) {
                    l.cn.push(x);
                }
                if let Some(&i) = self.shared_at.get(&k) {
                    l.shared.push(i);
                }
                if !l.keep && self.recruit.contains(&k) {
                    hits += 1;
                    l.keep = hits >= self.min_hits;
                }
            });
        }
        l
    }

    fn take(&mut self, l: Look, name: &str, s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8]) {
        for (g, i) in l.cn {
            if g == FLANK {
                self.flank_counts[i as usize] += 1;
            } else {
                self.gene_counts[g as usize][i as usize] += 1;
            }
        }
        for i in l.shared {
            self.shared_counts[i as usize] += 1;
        }
        if l.keep {
            self.pairs.push(Pair { name: name.to_string(), seq: [s1.to_ascii_uppercase(), s2.to_ascii_uppercase()], qual: [q1.to_vec(), q2.to_vec()] });
        }
    }

    pub fn finish(self) -> Input {
        Input { pairs: self.pairs, total: self.total, gene_counts: self.gene_counts, flank_counts: self.flank_counts, shared_counts: self.shared_counts }
    }
}

/// records of one file in blocks, read ahead by a thread of its own; the last block ends with what
/// stopped the reading
type Block = (Vec<[String; 4]>, Option<Result<(), Fail>>);
const BLOCK: usize = 2048;

fn ahead(path: &str) -> Result<std::sync::mpsc::Receiver<Block>, Fail> {
    let mut f = open(path)?;
    let (tx, rx) = std::sync::mpsc::sync_channel(8);
    std::thread::spawn(move || loop {
        let mut v = Vec::with_capacity(BLOCK);
        let mut end = None;
        while v.len() < BLOCK && end.is_none() {
            let mut b: [String; 4] = Default::default();
            match next_rec(&mut *f, &mut b) {
                Ok(true) => v.push(b),
                Ok(false) => end = Some(Ok(())),
                Err(e) => end = Some(Err(e)),
            }
        }
        let last = end.is_some();
        if tx.send((v, end)).is_err() || last {
            return;
        }
    });
    Ok(rx)
}

/// all pairs of two FASTQ files; an error carries its code
pub fn read_fastq(db: &Db, r1: &str, r2: &str) -> Result<Input, Fail> {
    let a = ahead(r1)?;
    let b = ahead(r2)?;
    let mut col = Collector::new(db);
    loop {
        let ((x, ea), (y, eb)) = (a.recv().unwrap(), b.recv().unwrap());
        let looks: Vec<Look> = x.par_iter().zip(&y).with_min_len(64).map(|(x, y)| col.look(x[1].as_bytes(), y[1].as_bytes())).collect();
        for ((x, y), l) in x.iter().zip(&y).zip(looks) {
            let (n1, n2) = (qname(&x[0]), qname(&y[0]));
            if n1 != n2 {
                return Err(("KW-E016", format!("{r1} and {r2} are not in the same order: read {} is {n1} in R1 and {n2} in R2", col.total + 1)));
            }
            col.total += 1;
            col.take(l, &n1, x[1].as_bytes(), x[3].as_bytes(), y[1].as_bytes(), y[3].as_bytes());
        }
        // blocks are full up to the last one, so the first file that stops has the shorter block; the
        // record that stopped it is looked at before that of the other file
        let stop = |e: Option<Result<(), Fail>>, p: &str| e.map(|r| r.map_err(|(c, e)| (c, format!("{p}: {e}"))));
        let (sa, sb) = if x.len() <= y.len() { (stop(ea, r1), if x.len() == y.len() { stop(eb, r2) } else { None }) } else { (None, stop(eb, r2)) };
        match (sa, sb) {
            (Some(Err(e)), _) | (_, Some(Err(e))) => return Err(e),
            (Some(_), Some(_)) => return Ok(col.finish()),
            (Some(_), None) | (None, Some(_)) => return Err(("KW-E016", format!("{r1} and {r2} have a different number of reads"))),
            (None, None) => {}
        }
    }
}
