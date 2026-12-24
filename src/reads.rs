//! Paired reads from two FASTQ files (plain or gzip). Pairs are kept in memory only when one mate
//! shares a 31-mer with a KIR allele or the flanks; the copy-number 31-mers are counted on all reads.
use crate::db::{kmers, Db};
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

fn open(path: &str) -> Result<Box<dyn BufRead>, Fail> {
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
    dump: Option<Box<dyn std::io::Write>>,
}

const FLANK: u16 = u16::MAX;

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
        let mut recruit: ahash::AHashSet<u64> = ahash::AHashSet::new();
        for a in &db.alleles {
            kmers(a.seq.as_bytes(), |_, k| {
                recruit.insert(k);
            });
        }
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
    pub fn dump(w: Box<dyn std::io::Write>) -> Collector {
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
        let mut keep = false;
        for s in [s1, s2] {
            let mut hits = 0;
            kmers(s, |_, k| {
                if let Some(&(g, i)) = self.cn_at.get(&k) {
                    if g == FLANK {
                        self.flank_counts[i as usize] += 1;
                    } else {
                        self.gene_counts[g as usize][i as usize] += 1;
                    }
                }
                if let Some(&i) = self.shared_at.get(&k) {
                    self.shared_counts[i as usize] += 1;
                }
                if !keep && self.recruit.contains(&k) {
                    hits += 1;
                    keep = hits >= self.min_hits;
                }
            });
        }
        if keep {
            self.pairs.push(Pair { name: name.to_string(), seq: [s1.to_ascii_uppercase(), s2.to_ascii_uppercase()], qual: [q1.to_vec(), q2.to_vec()] });
        }
    }

    pub fn finish(self) -> Input {
        Input { pairs: self.pairs, total: self.total, gene_counts: self.gene_counts, flank_counts: self.flank_counts, shared_counts: self.shared_counts }
    }
}

/// all pairs of two FASTQ files; an error carries its code
pub fn read_fastq(db: &Db, r1: &str, r2: &str) -> Result<Input, Fail> {
    let mut col = Collector::new(db);
    let mut a = open(r1)?;
    let mut b = open(r2)?;
    let (mut x, mut y): ([String; 4], [String; 4]) = Default::default();
    loop {
        let ha = next_rec(&mut *a, &mut x).map_err(|(c, e)| (c, format!("{r1}: {e}")))?;
        let hb = next_rec(&mut *b, &mut y).map_err(|(c, e)| (c, format!("{r2}: {e}")))?;
        if !ha || !hb {
            if ha != hb {
                return Err(("KW-E016", format!("{r1} and {r2} have a different number of reads")));
            }
            break;
        }
        let (n1, n2) = (qname(&x[0]), qname(&y[0]));
        if n1 != n2 {
            return Err(("KW-E016", format!("{r1} and {r2} are not in the same order: read {} is {n1} in R1 and {n2} in R2", col.total + 1)));
        }
        col.add(&n1, x[1].as_bytes(), x[3].as_bytes(), y[1].as_bytes(), y[3].as_bytes());
    }
    Ok(col.finish())
}
