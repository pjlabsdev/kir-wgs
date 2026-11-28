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
}

fn open(path: &str) -> Result<Box<dyn BufRead>, String> {
    let mut f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(|e| format!("{path}: {e}"))?;
    drop(f);
    let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

fn next_rec(r: &mut dyn BufRead, buf: &mut [String; 4]) -> Result<bool, String> {
    for (i, b) in buf.iter_mut().enumerate() {
        b.clear();
        let n = r.read_line(b).map_err(|e| e.to_string())?;
        if n == 0 {
            if i == 0 {
                return Ok(false);
            }
            return Err("FASTQ ends inside a record".into());
        }
        while b.ends_with('\n') || b.ends_with('\r') {
            b.pop();
        }
    }
    if !buf[0].starts_with('@') {
        return Err(format!("not a FASTQ record: {}", buf[0]));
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

pub fn read_fastq(db: &Db, r1: &str, r2: &str) -> Result<Input, String> {
    // 31-mer -> (gene + 1) for copy number, or usize::MAX-ish code for flank; plus recruitment set
    let mut cn_at: ahash::AHashMap<u64, (u16, u32)> = ahash::AHashMap::new();
    for (g, v) in db.cn_kmers.iter().enumerate() {
        for (i, &k) in v.iter().enumerate() {
            cn_at.insert(k, (g as u16, i as u32));
        }
    }
    let fl = u16::MAX;
    for (i, &k) in db.flank_kmers.iter().enumerate() {
        cn_at.insert(k, (fl, i as u32));
    }
    let mut recruit: ahash::AHashSet<u64> = ahash::AHashSet::new();
    for a in &db.alleles {
        kmers(a.seq.as_bytes(), |_, k| {
            recruit.insert(k);
        });
    }
    let min_hits = recruit_min();
    let mut gene_counts: Vec<Vec<u32>> = db.cn_kmers.iter().map(|v| vec![0; v.len()]).collect();
    let mut flank_counts = vec![0u32; db.flank_kmers.len()];
    let mut a = open(r1)?;
    let mut b = open(r2)?;
    let (mut x, mut y): ([String; 4], [String; 4]) = Default::default();
    let mut pairs = vec![];
    let mut total = 0;
    loop {
        let ha = next_rec(&mut *a, &mut x).map_err(|e| format!("{r1}: {e}"))?;
        let hb = next_rec(&mut *b, &mut y).map_err(|e| format!("{r2}: {e}"))?;
        if !ha || !hb {
            if ha != hb {
                return Err(format!("{r1} and {r2} have a different number of reads"));
            }
            break;
        }
        total += 1;
        let mut keep = false;
        for s in [&x[1], &y[1]] {
            let mut hits = 0;
            kmers(s.as_bytes(), |_, k| {
                if let Some(&(g, i)) = cn_at.get(&k) {
                    if g == fl {
                        flank_counts[i as usize] += 1;
                    } else {
                        gene_counts[g as usize][i as usize] += 1;
                    }
                }
                if !keep && recruit.contains(&k) {
                    hits += 1;
                    keep = hits >= min_hits;
                }
            });
        }
        if keep {
            pairs.push(Pair {
                name: qname(&x[0]),
                seq: [x[1].as_bytes().to_ascii_uppercase(), y[1].as_bytes().to_ascii_uppercase()],
                qual: [x[3].as_bytes().to_vec(), y[3].as_bytes().to_vec()],
            });
        }
    }
    Ok(Input { pairs, total, gene_counts, flank_counts })
}
