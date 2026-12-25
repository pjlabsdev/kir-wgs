//! Reference package of kir-wgs, built on the user's machine from the IPD-KIR `kir.dat`
//! (`kir-wgs build-db kir.dat OUTDIR`; the IPD-KIR data are CC BY-ND and are not shipped).
//!
//! - every allele as a full gene sequence: its own genomic sequence, or, for alleles known only
//!   as coding sequence, its exons placed into the nearest genomic allele of the same gene
//!   ("backbone"); the exon intervals on that sequence are kept
//! - per gene the 31-mers that every genomic allele of the gene has and no allele of another gene
//!   has (copy number)
//! - the 31-mers of the two flanks of the KIR region (GRCh38, one copy per haplotype in every
//!   assembly checked): the depth of two copies
use crate::kirdb;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::io::{Read, Write};

pub const K: usize = 31;
/// share of a gene's genomic alleles that must contain a 31-mer for it to count for copy number
pub const CN_SHARE: f64 = 0.9;

#[derive(Serialize, Deserialize, Clone)]
pub struct Allele {
    pub name: String,
    pub gene: String,
    pub seq: String,
    /// own genomic sequence (false: exons in a backbone)
    pub genomic: bool,
    pub backbone: Option<String>,
    /// (exon number, start, end) on seq, 0-based half open; only the exons the entry has
    pub exons: Vec<(u32, usize, usize)>,
    /// exons the entry does not have, filled in from the backbone (same layout)
    #[serde(default)]
    pub filled: Vec<(u32, usize, usize)>,
    /// the entry lacks a coding exon, so its protein is not fully known. A filled exon alone does not
    /// say so: a coding sequence has no pseudo-exon 3 (KIR2DL2*00602 is complete)
    #[serde(default)]
    pub partial: bool,
    pub cds: String,
    /// the same allele with the introns its entry (or its backbone's) lacks taken from the nearest
    /// complete genomic allele; typing uses it in place of seq
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alt: Option<Alt>,
    /// a gene copy of the haplotype panel (crate::panel)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub panel: Option<crate::panel::Entry>,
}

#[derive(Serialize, Deserialize, Clone)]
pub struct Alt {
    pub seq: String,
    pub exons: Vec<(u32, usize, usize)>,
    pub filled: Vec<(u32, usize, usize)>,
}

/// KIR_FILL_INTRONS=0: no completed sequences (the earlier database, byte for byte)
fn fill_introns() -> bool {
    std::env::var("KIR_FILL_INTRONS").map_or(true, |v| v != "0")
}

/// an intron counts as incomplete when it is this much shorter than the complete allele's
const SHORT: usize = 100;

/// a gene sequence with its exons (number, start, end), sorted by start
#[derive(Clone)]
struct Gseq {
    seq: Vec<u8>,
    exons: Vec<(u32, usize, usize)>,
}

fn gseq(a: &kirdb::Allele) -> Gseq {
    let mut exons: Vec<(u32, usize, usize)> = a.exons.iter().filter(|e| e.en <= a.seq.len()).map(|e| (e.num, e.st, e.en)).collect();
    exons.sort_by_key(|e| e.1);
    Gseq { seq: a.seq.clone(), exons }
}

/// lengths of the introns between exons that follow each other in a and in b: (index in a, a's, b's
/// interval)
fn introns<'a>(a: &'a Gseq, b: &'a Gseq) -> impl Iterator<Item = (usize, usize, (usize, usize))> + 'a {
    (0..a.exons.len().saturating_sub(1)).filter_map(move |i| {
        let (x, y) = (a.exons[i], a.exons[i + 1]);
        let j = b.exons.iter().position(|e| e.0 == x.0)?;
        let z = b.exons.get(j + 1)?;
        (z.0 == y.0).then(|| (i, y.1 - x.2, (b.exons[j].2, z.1)))
    })
}

/// a flank shorter than this (the pad the typing keeps around the exons) counts as missing
const FLANK: usize = 60;

/// a with every intron that is at least SHORT shorter than b's replaced by b's, and a flank shorter
/// than FLANK by b's (an allele without the bases before its first exon cannot hold the reads that
/// start there, which then cost it less than a mismatch costs a complete allele: with completed
/// introns alone KIR3DL3*005 was called in place of 00901, 01101 and 035 in 4 of 54 development
/// samples); None when a lacks nothing
fn completed(a: &Gseq, b: &Gseq) -> Option<Gseq> {
    let take: Vec<(usize, (usize, usize))> = introns(a, b).filter(|&(_, la, (s, e))| la + SHORT <= e - s).map(|(i, _, r)| (i, r)).collect();
    let (a0, a1) = (a.exons.first()?, a.exons.last()?);
    let (b0, b1) = (b.exons.first()?, b.exons.last()?);
    let head = a0.1 < FLANK && b0.1 >= FLANK && a0.0 == b0.0;
    let tail = a.seq.len() - a1.2 < FLANK && b.seq.len() - b1.2 >= FLANK && a1.0 == b1.0;
    if take.is_empty() && !head && !tail {
        return None;
    }
    let mut seq = vec![];
    let mut exons = vec![];
    let mut pos = 0;
    if head {
        seq.extend_from_slice(&b.seq[..b0.1]);
        pos = a0.1;
    }
    for (i, &(num, st, en)) in a.exons.iter().enumerate() {
        seq.extend_from_slice(&a.seq[pos..st]);
        let s = seq.len();
        seq.extend_from_slice(&a.seq[st..en]);
        exons.push((num, s, seq.len()));
        pos = en;
        if let Some(&(_, (bs, be))) = take.iter().find(|t| t.0 == i) {
            seq.extend_from_slice(&b.seq[bs..be]);
            pos = a.exons[i + 1].1;
        }
    }
    if tail {
        seq.extend_from_slice(&b.seq[b1.2..]);
    } else {
        seq.extend_from_slice(&a.seq[pos..]);
    }
    Some(Gseq { seq, exons })
}

/// the exons an entry has placed into the backbone's exons of the same number: (sequence, exons,
/// exons filled in from the backbone)
fn place(a: &kirdb::Allele, bb: &Gseq) -> (Vec<u8>, Vec<(u32, usize, usize)>, Vec<(u32, usize, usize)>) {
    let mut seq: Vec<u8> = vec![];
    let mut exons = vec![];
    let mut filled = vec![];
    let mut pos = 0;
    for &(num, bst, ben) in &bb.exons {
        seq.extend_from_slice(&bb.seq[pos..bst]);
        let st = seq.len();
        match a.exons.iter().find(|x| x.num == num && x.en <= a.seq.len()) {
            Some(x) => {
                seq.extend_from_slice(&a.seq[x.st..x.en]);
                exons.push((num, st, seq.len()));
            }
            None => {
                seq.extend_from_slice(&bb.seq[bst..ben]);
                filled.push((num, st, seq.len()));
            }
        }
        pos = ben;
    }
    seq.extend_from_slice(&bb.seq[pos..]);
    (seq, exons, filled)
}

#[derive(Serialize, Deserialize)]
pub struct Db {
    pub schema: String,
    pub release: String,
    pub genes: Vec<String>,
    pub alleles: Vec<Allele>,
    /// copy-number groups: one gene, or genes too alike to count apart (KIR2DL5A and B)
    pub cn_groups: Vec<String>,
    /// per copy-number group: canonical 31-mers for copy number
    pub cn_kmers: Vec<Vec<u64>>,
    /// canonical 31-mers of the flanks (two copies)
    pub flank_kmers: Vec<u64>,
    /// 31-mers of the panel with the copy-number groups that have them, as a bit set: every copy of
    /// these groups has the 31-mer once and no copy of another group has it (99 % of the haplotypes)
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cn_shared: Vec<(u64, u32)>,
    /// 1: built with the haplotype panel. 0: a database of version 1.0, or KIR_PANEL=0; it is typed as
    /// in 1.0 (intron weight, copy number gene by gene, incomplete entries)
    #[serde(default)]
    pub rev: u32,
}

pub const SCHEMA: &str = "kir-wgs.db.v1";

/// copy-number group of a gene: KIR2DL5A and KIR2DL5B differ by few sites and have almost no
/// 31-mer of their own (15 for 2DL5B in IPD-KIR 2.15.0, all upstream of the gene body), so their
/// copies are counted together and the alleles tell A from B
pub fn cn_group(gene: &str) -> &str {
    match gene {
        "KIR2DL5A" | "KIR2DL5B" => "KIR2DL5",
        g => g,
    }
}

pub fn enc(c: u8) -> Option<u64> {
    match c {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// canonical 31-mers of a sequence, in order (None where an N is in the window)
pub fn kmers(s: &[u8], mut f: impl FnMut(usize, u64)) {
    let mask = (1u64 << (2 * K)) - 1;
    let (mut fw, mut rc, mut n) = (0u64, 0u64, 0usize);
    for (i, &c) in s.iter().enumerate() {
        match enc(c) {
            Some(v) => {
                fw = (fw << 2 | v) & mask;
                rc = rc >> 2 | (3 - v) << (2 * (K - 1));
                n += 1;
                if n >= K {
                    f(i + 1 - K, fw.min(rc));
                }
            }
            None => n = 0,
        }
    }
}

pub fn flank_seqs() -> Vec<(String, Vec<u8>)> {
    let text = include_str!("../data/flank_grch38.fa");
    let mut v: Vec<(String, Vec<u8>)> = vec![];
    for l in text.lines() {
        if let Some(h) = l.strip_prefix('>') {
            v.push((h.split_whitespace().next().unwrap().to_string(), vec![]));
        } else if let Some(x) = v.last_mut() {
            x.1.extend_from_slice(l.trim().as_bytes());
        }
    }
    v
}

/// edit distance within a band of w; None when the lengths differ by more than w
pub fn band_ed(a: &[u8], b: &[u8], w: usize) -> Option<u32> {
    let (n, m) = (a.len(), b.len());
    if n.abs_diff(m) > w {
        return None;
    }
    const INF: u32 = u32::MAX / 2;
    let width = 2 * w + 1;
    let mut prev = vec![INF; width];
    let mut cur = vec![INF; width];
    for j in 0..=w.min(m) {
        prev[j + w] = j as u32;
    }
    for i in 1..=n {
        cur.iter_mut().for_each(|x| *x = INF);
        let lo = i.saturating_sub(w);
        let hi = (i + w).min(m);
        for j in lo..=hi {
            let k = j + w - i;
            let mut best = INF;
            if j == 0 {
                best = i as u32;
            } else {
                best = best.min(prev[k] + (a[i - 1] != b[j - 1]) as u32);
                if k > 0 {
                    best = best.min(cur[k - 1] + 1);
                }
            }
            if k + 1 < width {
                best = best.min(prev[k + 1] + 1);
            }
            cur[k] = best;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let v = prev[m + w - n];
    (v < INF).then_some(v)
}

/// Copy-number 31-mers against the panel: the 31-mers of a gene are those of 90 % of the IPD-KIR
/// alleles, and an allele that recombined with another gene lacks part of them (KIR2DL2*004 has 42 %
/// of the KIR2DL2 31-mers, so its copy was counted as none; KIR2DS1*004 carries 43 % of the KIR2DL1
/// ones). Kept are the 31-mers with the fewest panel haplotypes that contradict them: a copy of the
/// gene without the 31-mer, or a copy of another gene with it. They must still come from enough
/// places of the gene, because the depth at one place says little.
fn refine_cn_kmers(db: &mut Db) {
    const PLACES: usize = 12; // windows of 150 bases, about one read length
    let want: usize = std::env::var("KIR_CN_PLACES").ok().and_then(|v| v.parse().ok()).unwrap_or(PLACES);
    let ng = db.cn_groups.len();
    // candidates: the 31-mers of the panel copies that most copies of one gene have (the IPD-KIR
    // entries leave only 107 for KIR2DL1, at 5 places)
    let mut n: Vec<usize> = vec![0; ng];
    let mut twice: ahash::AHashSet<u64> = ahash::AHashSet::new();
    let mut cnt: ahash::AHashMap<u64, Vec<(u8, u32)>> = ahash::AHashMap::new();
    for a in &db.alleles {
        let Some(p) = &a.panel else { continue };
        let g = db.cn_groups.iter().position(|x| x == cn_group(&a.gene)).unwrap();
        n[g] += p.src.len();
        let (st, en) = (a.exons.iter().map(|e| e.1).min().unwrap_or(0), a.exons.iter().map(|e| e.2).max().unwrap_or(a.seq.len()));
        let mut seen = ahash::AHashSet::new();
        kmers(&a.seq.as_bytes()[st..en], |_, k| {
            if !seen.insert(k) {
                twice.insert(k);
            } else {
                let v = cnt.entry(k).or_default();
                match v.iter_mut().find(|x| x.0 == g as u8) {
                    Some(x) => x.1 += p.src.len() as u32,
                    None => v.push((g as u8, p.src.len() as u32)),
                }
            }
        });
    }
    let fset: ahash::AHashSet<u64> = { let mut f = ahash::AHashSet::new(); for (_, s) in flank_seqs() { kmers(&s, |_, k| { f.insert(k); }); } f };
    // 31-mers fixed in every group, shared ones included
    let mut shared: Vec<(u64, u32)> = cnt
        .iter()
        .filter(|(k, _)| *k % 3 == 0 && !twice.contains(*k) && !fset.contains(*k))
        .filter_map(|(&k, v)| {
            let mut m = 0u32;
            for &(g, c) in v {
                let (c, n) = (c as usize, n[g as usize]);
                if c * 100 >= n * 99 { m |= 1 << g } else if c * 100 > n { return None }
            }
            (m != 0).then_some((k, m))
        })
        .collect();
    shared.sort_unstable();
    eprintln!("copy number: {} 31-mers with a fixed set of genes", shared.len());
    db.cn_shared = shared;
    let mut cand: Vec<Vec<u64>> = vec![vec![]; ng];
    for (k, v) in cnt {
        let Some(&(g, c)) = v.iter().max_by_key(|x| x.1) else { continue };
        let other: u32 = v.iter().filter(|x| x.0 != g).map(|x| x.1).sum();
        if c as usize * 10 >= n[g as usize] * 9 && other as usize * 100 <= n[g as usize] * 2 && !fset.contains(&k) {
            cand[g as usize].push(k);
        }
    }
    for g in 0..ng {
        if n[g] >= 30 {
            cand[g].sort_unstable();
            db.cn_kmers[g] = std::mem::take(&mut cand[g]);
        }
    }
    let mut at: ahash::AHashMap<u64, (usize, usize)> = ahash::AHashMap::new();
    for (g, v) in db.cn_kmers.iter().enumerate() {
        for (i, &k) in v.iter().enumerate() {
            at.insert(k, (g, i));
        }
    }
    let mut miss: Vec<Vec<usize>> = db.cn_kmers.iter().map(|v| vec![0; v.len()]).collect();
    let mut place: Vec<Vec<Option<usize>>> = db.cn_kmers.iter().map(|v| vec![None; v.len()]).collect();
    for a in &db.alleles {
        let Some(p) = &a.panel else { continue };
        let g = db.cn_groups.iter().position(|x| x == cn_group(&a.gene)).unwrap();
        let mut has: Vec<u8> = vec![0; db.cn_kmers[g].len()];
        let st = a.exons.iter().map(|e| e.1).min().unwrap_or(0);
        kmers(a.seq.as_bytes(), |pos, k| {
            if let Some(&(h, i)) = at.get(&k) {
                if h == g {
                    has[i] = has[i].saturating_add(1);
                    place[g][i].get_or_insert(pos.saturating_sub(st) / 150);
                } else {
                    miss[h][i] += p.src.len();
                }
            }
        });
        for (i, &n) in has.iter().enumerate() {
            if n != 1 {
                miss[g][i] += p.src.len();
            }
        }
    }
    for g in 0..ng {
        let places = |t: usize| -> usize { (0..miss[g].len()).filter(|&i| miss[g][i] <= t).filter_map(|i| place[g][i]).collect::<std::collections::BTreeSet<_>>().len() };
        let all = places(usize::MAX);
        let mut levels: Vec<usize> = miss[g].clone();
        levels.sort_unstable();
        levels.dedup();
        let Some(&t) = levels.iter().find(|&&t| places(t) >= want.min(all * 6 / 10)) else { continue };
        let keep: Vec<u64> = db.cn_kmers[g].iter().zip(&miss[g]).filter(|x| *x.1 <= t).map(|x| *x.0).collect();
        eprintln!("copy-number 31-mers of {}: {} of {} kept, {} of {all} places, contradicted by at most {t} haplotypes", db.cn_groups[g], keep.len(), db.cn_kmers[g].len(), places(t));
        db.cn_kmers[g] = keep;
    }
}

/// build the database; an error carries its code (KW-E030: not a kir.dat, KW-E031: cannot write)
pub fn build(dat: &str, outdir: &str) -> Result<(), (&'static str, String)> {
    let mut kd = kirdb::read(dat).map_err(|e| ("KW-E030", e))?;
    // not in a database of the 1.0 method, which must stay as it was
    let starts = std::env::var("KIR_PANEL").map_or(true, |v| v != "0") && std::env::var("KIR_STARTS").map_or(true, |v| v != "0");
    if starts {
        kirdb::complete_starts(&mut kd.alleles);
    }
    if std::env::var("KIR_PANEL").map_or(true, |v| v != "0") && std::env::var("KIR_ENDS").map_or(true, |v| v != "0") {
        kirdb::complete_ends(&mut kd.alleles);
    }
    let src: Vec<&kirdb::Allele> = kd.alleles.iter().filter(|a| !a.cds.is_empty() && !a.gene.is_empty()).collect();
    let mut genes: Vec<String> = src.iter().map(|a| a.gene.clone()).collect();
    genes.sort();
    genes.dedup();
    // backbones: for an allele without introns the genomic allele of its gene with the nearest CDS
    let gen_by_gene: Vec<Vec<&kirdb::Allele>> = genes.iter().map(|g| src.iter().copied().filter(|a| &a.gene == g && a.genomic).collect()).collect();
    // completed sequences: IPD-KIR has genomic entries without some introns or with only a part of
    // one (KIR3DL3*005: no intron 1, 230 of 770 bases of intron 2; KIR2DL5B*003, *010, *011). The
    // pairs of such an intron cannot be placed on the entry, and every one of them counts against
    // it (HG02615, HG02965: truth 005 + 005, called 005 + 00205 as certain, 30 pairs). Such an
    // entry gets a second sequence with the intron of the nearest genomic allele that has it.
    let nearest = |cds: &[u8], pool: &[&kirdb::Allele], ok: &dyn Fn(&kirdb::Allele) -> bool| -> Option<usize> {
        let mut best: Option<(u32, usize)> = None;
        for (i, b) in pool.iter().enumerate() {
            if !ok(b) {
                continue;
            }
            let d = band_ed(cds, &b.cds_seq(), 60).unwrap_or(u32::MAX - 1);
            if best.map_or(true, |x| d < x.0) {
                best = Some((d, i));
            }
        }
        best.map(|x| x.1)
    };
    let alt_gen: Vec<Vec<Option<Gseq>>> = gen_by_gene
        .par_iter()
        .map(|pool| {
            if !fill_introns() {
                return vec![None; pool.len()];
            }
            let gs: Vec<Gseq> = pool.iter().map(|a| gseq(a)).collect();
            // complete: no intron SHORT shorter than the gene's median for that pair of exons
            let mut med: std::collections::BTreeMap<(u32, u32), Vec<usize>> = Default::default();
            for g in &gs {
                for w in g.exons.windows(2) {
                    med.entry((w[0].0, w[1].0)).or_default().push(w[1].1 - w[0].2);
                }
            }
            for v in med.values_mut() {
                v.sort();
            }
            let whole: Vec<bool> = gs
                .iter()
                .map(|g| {
                    g.exons.windows(2).all(|w| { let v = &med[&(w[0].0, w[1].0)]; w[1].1 - w[0].2 + SHORT > v[v.len() / 2] })
                        && g.exons.first().map_or(false, |e| e.1 >= FLANK)
                        && g.exons.last().map_or(false, |e| g.seq.len() - e.2 >= FLANK)
                })
                .collect();
            (0..pool.len())
                .map(|i| {
                    if whole[i] {
                        return None;
                    }
                    let cds = pool[i].cds_seq();
                    let mut best: Option<(u32, usize)> = None;
                    for j in (0..pool.len()).filter(|&j| whole[j]) {
                        let d = band_ed(&cds, &pool[j].cds_seq(), 60).unwrap_or(u32::MAX - 1);
                        if best.map_or(true, |x| d < x.0) {
                            best = Some((d, j));
                        }
                    }
                    completed(&gs[i], &gs[best?.1])
                })
                .collect()
        })
        .collect();
    let alleles: Vec<Allele> = src
        .par_iter()
        .map(|a| {
            let cds = a.cds_seq();
            let ex: Vec<(u32, usize, usize)> = a.exons.iter().map(|e| (e.num, e.st, e.en)).collect();
            let gi = genes.iter().position(|g| g == &a.gene).unwrap();
            if a.genomic {
                let me = gen_by_gene[gi].iter().position(|b| std::ptr::eq(*b, *a)).unwrap();
                let alt = alt_gen[gi][me].as_ref().map(|g| Alt { seq: String::from_utf8(g.seq.clone()).unwrap(), exons: g.exons.clone(), filled: vec![] });
                return Allele { name: a.name.clone(), gene: a.gene.clone(), seq: String::from_utf8(a.seq.clone()).unwrap(), genomic: true, backbone: None, exons: ex, filled: vec![], partial: false, cds: String::from_utf8(cds).unwrap(), alt, panel: None };
            }
            // nearest genomic allele by CDS (ties: first in file order)
            let Some(bi) = nearest(&cds, &gen_by_gene[gi], &|b| !starts || b.cds_seq().starts_with(b"ATG")) else {
                // a gene without any genomic allele: keep the coding sequence itself
                return Allele { name: a.name.clone(), gene: a.gene.clone(), seq: String::from_utf8(a.seq.clone()).unwrap(), genomic: false, backbone: None, exons: ex, filled: vec![], partial: false, cds: String::from_utf8(cds).unwrap(), alt: None, panel: None };
            };
            let bb = gen_by_gene[gi][bi];
            // place every exon the entry has into the backbone's exon of the same number
            let mut b0 = gseq(bb);
            b0.exons = { let mut e: Vec<(u32, usize, usize)> = bb.exons.iter().map(|e| (e.num, e.st, e.en)).collect(); e.sort_by_key(|e| e.1); e };
            let (seq, exons, filled) = place(a, &b0);
            let alt = alt_gen[gi][bi].as_ref().map(|g| {
                let (seq, exons, filled) = place(a, g);
                Alt { seq: String::from_utf8(seq).unwrap(), exons, filled }
            });
            let coding = |n: u32| bb.exons.iter().any(|e| e.num == n && bb.cds.iter().any(|c| c.0 < e.en && e.st < c.1));
            // exon 1 (34 bases, the same in nearly all alleles of a gene) is no doubt about the name:
            // the reads are compared with the added one, and a difference is found as a new site
            let partial = filled.iter().any(|f| coding(f.0) && !(starts && f.0 == 1));
            Allele { name: a.name.clone(), gene: a.gene.clone(), seq: String::from_utf8(seq).unwrap(), genomic: false, backbone: Some(bb.name.clone()), exons, filled, partial, cds: String::from_utf8(cds).unwrap(), alt, panel: None }
        })
        .collect();
    // copy-number 31-mers
    let mut cn_groups: Vec<String> = genes.iter().map(|g| cn_group(g).to_string()).collect();
    cn_groups.dedup();
    let mut owner: ahash::AHashMap<u64, u32> = ahash::AHashMap::new(); // k-mer -> bit set of groups (u32: <= 32)
    for a in &alleles {
        let gi = cn_groups.iter().position(|g| g == cn_group(&a.gene)).unwrap();
        kmers(a.seq.as_bytes(), |_, k| {
            *owner.entry(k).or_insert(0) |= 1 << gi;
        });
    }
    let flank = flank_seqs();
    let mut flank_k: Vec<u64> = vec![];
    for (_, s) in &flank {
        kmers(s, |_, k| flank_k.push(k));
    }
    let fset: ahash::AHashSet<u64> = flank_k.iter().copied().collect();
    let mut cn_kmers = vec![];
    for (gi, grp) in cn_groups.iter().enumerate() {
        let gal: Vec<&Allele> = alleles.iter().filter(|a| a.genomic && cn_group(&a.gene) == grp).collect();
        let mut cnt: ahash::AHashMap<u64, u32> = ahash::AHashMap::new();
        for a in &gal {
            let mut seen = ahash::AHashSet::new();
            // only the gene body (first exon to last exon): the flanking parts of the genomic
            // entries differ in length and can reach into the promoter of the next gene
            // (HG00438: 15 KIR2DL5B 31-mers lie just upstream of KIR3DP1)
            let st = a.exons.iter().map(|e| e.1).min().unwrap_or(0);
            let en = a.exons.iter().map(|e| e.2).max().unwrap_or(a.seq.len());
            kmers(&a.seq.as_bytes()[st..en], |_, k| {
                if seen.insert(k) {
                    *cnt.entry(k).or_insert(0) += 1;
                }
            });
        }
        let need = (gal.len() as f64 * CN_SHARE).ceil() as u32;
        let mut v: Vec<u64> = cnt.into_iter().filter(|&(k, c)| c >= need.max(1) && owner[&k] == 1 << gi && !fset.contains(&k)).map(|(k, _)| k).collect();
        v.sort();
        cn_kmers.push(v);
    }
    // flank k-mers that occur once in the flanks and nowhere in the KIR alleles
    let mut fc: ahash::AHashMap<u64, u32> = ahash::AHashMap::new();
    for &k in &flank_k {
        *fc.entry(k).or_insert(0) += 1;
    }
    let mut flank_kmers: Vec<u64> = fc.into_iter().filter(|&(k, c)| c == 1 && !owner.contains_key(&k)).map(|(k, _)| k).collect();
    flank_kmers.sort();
    let mut db = Db { schema: SCHEMA.into(), release: kd.release.clone(), genes, alleles, cn_groups, cn_kmers, flank_kmers, cn_shared: vec![], rev: 0 };
    let n = crate::panel::add_default(&mut db).map_err(|e| ("KW-E030", e))?;
    db.rev = (n > 0) as u32;
    if n > 0 && std::env::var("KIR_CN_PANEL").map_or(true, |v| v != "0") {
        refine_cn_kmers(&mut db);
    }
    std::fs::create_dir_all(outdir).map_err(|e| ("KW-E031", format!("{outdir}: {e}")))?;
    let path = format!("{outdir}/kirdb.json.gz");
    let tmp = format!("{path}.tmp");
    let f = std::fs::File::create(&tmp).map_err(|e| ("KW-E031", format!("{tmp}: {e}")))?;
    let mut z = flate2::write::GzEncoder::new(std::io::BufWriter::new(f), flate2::Compression::new(6));
    serde_json::to_writer(&mut z, &db).map_err(|e| ("KW-E031", format!("{path}: {e}")))?;
    z.finish().map_err(|e| ("KW-E031", format!("{path}: {e}")))?.flush().map_err(|e| ("KW-E031", format!("{path}: {e}")))?;
    std::fs::rename(&tmp, &path).map_err(|e| ("KW-E031", format!("{path}: {e}")))?;
    Ok(())
}

pub fn load(dir: &str) -> Result<Db, String> {
    let path = if dir.ends_with(".json.gz") { dir.to_string() } else { format!("{dir}/kirdb.json.gz") };
    let f = std::fs::File::open(&path).map_err(|e| format!("{path}: {e}"))?;
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::io::BufReader::new(f)).read_to_string(&mut s).map_err(|e| format!("{path}: {e}"))?;
    let mut db: Db = serde_json::from_str(&s).map_err(|e| format!("{path}: {e}"))?;
    if db.schema != SCHEMA {
        return Err(format!("{path}: database schema {} (this program reads {SCHEMA}); build it again with kir-wgs build-db", db.schema));
    }
    if db.rev == 0 {
        for a in db.alleles.iter_mut() {
            a.partial = !a.filled.is_empty();
        }
    }
    // validation on a sample of the panel: its own haplotypes are left out (SAMPLE,SAMPLE,...)
    if let Ok(skip) = std::env::var("KIR_PANEL_SKIP") {
        let skip: Vec<&str> = skip.split(',').collect();
        db.alleles.retain_mut(|a| match &mut a.panel {
            Some(p) => {
                p.src.retain(|x| !skip.contains(&x.split('.').next().unwrap_or("")));
                !p.src.is_empty()
            }
            None => true,
        });
    }
    Ok(db)
}
