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
    (fm, out)
}
