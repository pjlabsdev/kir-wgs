//! Copy number per gene: median depth of the gene's own 31-mers against the median depth of the
//! flank 31-mers (two copies).
use crate::db::Db;
use crate::reads::Input;
use serde::Serialize;

#[derive(Serialize, Clone)]
pub struct GeneCn {
    pub gene: String,
    /// 2 * gene median / flank median
    pub ratio: f64,
    pub copies: u32,
    /// distance of ratio to the nearest whole number is below 0.3
    pub certain: bool,
    pub kmers: usize,
    pub median: f64,
}

pub fn median(v: &mut [u32]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 { v[n / 2] as f64 } else { (v[n / 2 - 1] as f64 + v[n / 2] as f64) / 2.0 }
}

pub fn estimate(db: &Db, inp: &Input) -> (f64, Vec<GeneCn>) {
    let mut f = inp.flank_counts.clone();
    let fm = median(&mut f);
    let out = db
        .cn_groups
        .iter()
        .enumerate()
        .map(|(g, name)| {
            let mut v = inp.gene_counts[g].clone();
            let m = median(&mut v);
            let ratio = if fm > 0.0 { 2.0 * m / fm } else { 0.0 };
            let copies = ratio.round().max(0.0) as u32;
            GeneCn { gene: name.clone(), ratio, copies, certain: (ratio - ratio.round()).abs() < 0.3, kmers: v.len(), median: m }
        })
        .collect();
    let out = if db.cn_shared.is_empty() || fm <= 0.0 || std::env::var("KIR_CN_JOINT").map_or(false, |v| v == "0") { out } else { joint(db, inp, fm, out) };
    (fm, out)
}

/// weighted median
fn wmedian(v: &mut Vec<(f64, f64)>) -> f64 {
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let half = v.iter().map(|x| x.1).sum::<f64>() / 2.0;
    let mut s = 0.0;
    for x in v.iter() {
        s += x.1;
        if s >= half {
            return x.0;
        }
    }
    0.0
}

/// all genes together: the count of a 31-mer that several genes share is the sum of their copies. In
/// turn, each gene's copies are the median, over the 31-mers it has, of what the copies of the other
/// genes leave (weight 1 / expected copies, the variance of a count), until nothing changes. The few
/// 31-mers only one gene has stand at a few places (KIR2DL1: 7 windows of a read length), and the
/// depth at a few places varies too much.
fn joint(db: &Db, inp: &Input, fm: f64, first: Vec<GeneCn>) -> Vec<GeneCn> {
    let ng = first.len();
    let mut n: Vec<f64> = first.iter().map(|c| c.copies as f64).collect();
    let mut ratio: Vec<f64> = first.iter().map(|c| c.ratio).collect();
    let mut of: Vec<Vec<usize>> = vec![vec![]; ng];
    for (i, x) in db.cn_shared.iter().enumerate() {
        for (g, v) in of.iter_mut().enumerate() {
            if x.1 >> g & 1 == 1 {
                v.push(i);
            }
        }
    }
    for _ in 0..20 {
        let mut changed = false;
        for g in 0..ng {
            if of[g].len() < 200 {
                continue;
            }
            let mut v: Vec<(f64, f64)> = of[g]
                .iter()
                .map(|&i| {
                    let m = db.cn_shared[i].1;
                    let rest: f64 = (0..ng).filter(|&h| h != g && m >> h & 1 == 1).map(|h| n[h]).sum();
                    (2.0 * inp.shared_counts[i] as f64 / fm - rest, 1.0 / (rest + n[g].max(0.5)))
                })
                .collect();
            ratio[g] = wmedian(&mut v).max(0.0);
            let c = ratio[g].round();
            if c != n[g] {
                n[g] = c;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    first
        .into_iter()
        .enumerate()
        .map(|(g, c)| GeneCn { copies: n[g] as u32, ratio: ratio[g], certain: (ratio[g] - n[g]).abs() < 0.3, kmers: of[g].len(), ..c })
        .collect()
}
