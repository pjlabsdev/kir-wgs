//! Alleles of every gene copy. Every kept read pair is aligned to every allele (summed mate edit
//! distance, src/kern.rs); a pair belongs to the genes whose best allele explains it best. The
//! genotype is the set of alleles, as many per copy-number group as it has copies, that explains
//! all pairs best under one mixture over all copies of all genes (coordinate ascent).
use crate::cn::GeneCn;
use crate::db::{cn_group, Db};
use crate::reads::Pair;
use rayon::prelude::*;
use serde::Serialize;

/// log-likelihood cost of one edit (sequencing error rate about 1 %)
pub const LAMBDA: f64 = 4.6;
/// a number from the environment, else the default: `old` for a database without the haplotype panel
/// (made by version 1.0, or with KIR_PANEL=0), which is typed as version 1.0 did, `new` with it
fn choice(name: &str, db: &Db, old: f64, new: f64) -> f64 {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(if db.rev == 0 { old } else { new })
}

/// pairs with their middle this near to an end of the gene say nothing about introns
const EDGE: f64 = 200.0;
/// a pair counts for a gene when its best allele there is at most this many edits worse than its best allele anywhere
pub const GENE_SLACK: u16 = 0;
/// a pair is aligned to all alleles of a group when the group's best representative is at most this
/// many edits worse than the best representative overall
pub const REP_SLACK: u16 = 3;
/// pairs with more edits than this to every allele are not used
pub const MAX_PAIR_ED: u16 = 16;
/// flank kept around the gene body of every allele: alleles differ in how much flanking sequence
/// IPD-KIR has, and a read beyond the end of the shorter ones must not count against them
pub const BODY_PAD: usize = 60;
/// background probability of a pair under no copy (reads from elsewhere), as edits (KIR_FLOOR, default 1):
/// it caps what one pair can add for an allele. At 14 a few pairs from elsewhere with 11 edits to
/// KIR3DP1*001 (exon 2, which KIR3DP1*003 lacks) outweighed 77 pairs for *003 (HG00438); at 6 three
/// such pairs still made HG03453 KIR3DP1*003 a *009. 78 development / 30 check samples, distinct
/// 3-digit alleles found (extra): floor 6 1187 (115) / 445 (34), 4 1197 (98) / 447 (30), 3 1198 (94)
/// / 451 (26), 2 1197 (91) / 451 (27), 1 1203 (82) / 455 (25), 0.5 1194 (80) / 452 (26)
pub fn floor_ed() -> f64 {
    std::env::var("KIR_FLOOR").ok().and_then(|v| v.parse().ok()).unwrap_or(1.0)
}

#[derive(Serialize, Clone)]
pub struct Copy {
    pub group: String,
    pub allele: String,
    /// alleles that explain the reads equally well in place of this one
    pub equal: Vec<String>,
    /// alleles whose fit in place of this one is less than the margin worse (includes equal)
    pub close: Vec<String>,
    /// new coding sites of this copy (crate::novel), and the resolution they cap the name at
    pub novel: Vec<String>,
    #[serde(skip)]
    pub cap: Option<&'static str>,
}

pub struct Typing {
    pub copies: Vec<Copy>,
    pub pairs_used: usize,
    /// per copy: pairs of its gene and their factor from the introns (crate::mosaic)
    pub paths: Vec<Vec<(usize, f64)>>,
}

const UNAL: u16 = 999;

/// candidates per copy in the joint search over two copies of one group
pub const PAIR_TOP: usize = 40;

/// probability of a pair under an allele divided by the allele's length (KIR_LEN=0 switches it off)
fn length_norm() -> bool {
    std::env::var("KIR_LEN").map_or(true, |v| v != "0")
}

/// joint search over two copies of one group (KIR_PAIR=0 switches it off)
fn pair_search() -> bool {
    std::env::var("KIR_PAIR").map_or(true, |v| v != "0")
}

/// candidates of the pair search for what is not ruled out: one allele per set of equal exons
/// (KIR_PAIR_CLASS=0: the 40 best alleles, as before)
fn pair_class() -> bool {
    std::env::var("KIR_PAIR_CLASS").map_or(true, |v| v != "0")
}

/// log-likelihood margin below which another allele in place of a call is not ruled out
/// (KIR_MARGIN, default 7, about a factor of 1000)
pub fn margin() -> f64 {
    std::env::var("KIR_MARGIN").ok().and_then(|v| v.parse().ok()).unwrap_or(7.0)
}

fn body_length() -> bool {
    std::env::var("KIR_BODY_LENGTH").map_or(true, |v| v != "0")
}

/// what is ruled out is measured on exon edits alone (KIR_CERT_EXON=0: on all edits, as the fit)
pub fn cert_exon() -> bool {
    std::env::var("KIR_CERT_EXON").map_or(true, |v| v != "0")
}

/// a second intron weight whose fit the calls must agree with to be certain (KIR_INTRON_CHECK,
/// default 0.125, the former intron weight; "off" switches it off). 78 development samples, intron
/// weight 0.03: certain at 3 digits 1137 with 50 wrong alone, 1072 with 30 wrong with the check
/// (not with the mosaic model, which has a better answer)
fn intron_check(db: &Db) -> Option<f32> {
    match std::env::var("KIR_INTRON_CHECK") {
        Ok(v) if v == "off" => None,
        Ok(v) => v.parse().ok(),
        Err(_) if db.rev > 0 => None,
        Err(_) => Some(0.125),
    }
}

/// weight of edits outside the exons (KIR_INTRON_W, default 0.03; 0.125 before). 78 development
/// samples: alleles right at 3 digits 1298 -> 1319 of 1409, distinct 3-digit alleles found 1160 ->
/// 1187 of 1278 with 133 -> 115 extra (a known CDS on a new intron background, KIR3DL2*00103 called
/// as 023 or 131N from intron reads)
///
/// With the haplotype panel 0.1, and 10 for a whole edit (KIR_LAMBDA): the true introns are mostly
/// among the known ones, so they may count, and what matters is the product, an intron edit about
/// ln 1/e (223 samples, 5 digits right: 0.05 to 0.2 at 10 the same, 0.25 at 4.6 less)
fn intron_weight(db: &Db) -> f32 {
    choice("KIR_INTRON_W", db, 0.03, 0.1) as f32
}

/// cost of an exon edit and weight of an intron edit
pub fn weights(db: &Db) -> (f64, f64) {
    (choice("KIR_LAMBDA", db, LAMBDA, 10.0), intron_weight(db) as f64)
}

/// costs of a pair on every allele, from the raw rows (v / 999 mates without alignment): whole
/// sequence and exons only. A mate without alignment costs 4 in the whole sequence (a mate beyond the
/// gene body of every allele costs the same everywhere); u16::MAX where neither mate aligns. In the
/// exon-only view it lies outside the exons and costs nothing, unless (`lost`) it does align to exons
/// of other alleles and does not align to the whole sequence of this one: then it is this allele's
/// exons that do not fit (the 22-base deletion of KIR2DS4*003, exons missing from a KIR3DP1 allele)
pub fn costs(f: &[u16], x: &[u16], lost: bool) -> (Vec<u16>, Vec<u16>) {
    let full = f.iter().map(|&v| if v / UNAL >= 2 { u16::MAX } else { v % UNAL + 4 * (v / UNAL) }).collect();
    let out = x.iter().map(|&v| v / UNAL).min().unwrap_or(0);
    let exon = x.iter().zip(f).map(|(&v, &w)| (if v / UNAL >= 2 { 0 } else { v % UNAL }) + if lost { 4 * (v / UNAL - out).min(w / UNAL) } else { 0 }).collect();
    (full, exon)
}

/// pairs x sequences: summed mate edits, plus 999 for a mate without alignment; empty row when no mate
/// aligns anywhere. Identical sequences are aligned once.
pub fn rows_of(mates: &[[&[u8]; 2]], seqs: &[Vec<u8>], exon_view: bool, pieces: bool) -> Vec<Vec<u16>> {
    let mut uniq: Vec<&[u8]> = vec![];
    let mut at: ahash::AHashMap<&[u8], usize> = ahash::AHashMap::new();
    let map: Vec<usize> = seqs
        .iter()
        .map(|s| {
            *at.entry(s.as_slice()).or_insert_with(|| {
                uniq.push(s.as_slice());
                uniq.len() - 1
            })
        })
        .collect();
    let raw = if pieces { crate::kern::pieces(mates, &uniq) } else { crate::kern::raw(mates, &uniq) };
    let nu = uniq.len();
    (0..mates.len())
        .into_par_iter()
        .map(|r| {
            let row = &raw[r * nu..(r + 1) * nu];
            if !exon_view && row.iter().all(|&v| v / UNAL >= 2) {
                return vec![];
            }
            map.iter().map(|&u| row[u]).collect()
        })
        .collect()
}

/// sum of ln(f(k)): the factors are multiplied in blocks and the logarithm is taken once per block (a
/// factor lies between the floor share, about 0.002, and 1000, so 64 of them stay within f64)
#[inline]
pub fn sum_ln(n: usize, f: impl Fn(usize) -> f64) -> f64 {
    let mut s = 0.0;
    let mut k = 0;
    while k + 64 <= n {
        let mut p = [1.0f64; 8];
        for b in 0..8 {
            for (i, x) in p.iter_mut().enumerate() {
                *x *= f(k + 8 * b + i);
            }
        }
        s += ((p[0] * p[1]) * (p[2] * p[3])).ln() + ((p[4] * p[5]) * (p[6] * p[7])).ln();
        k += 64;
    }
    let mut p = 1.0f64;
    for i in k..n {
        p *= f(i);
        if i % 16 == 0 {
            s += p.ln();
            p = 1.0;
        }
    }
    s + p.ln()
}

pub fn run(db: &Db, pairs: &[Pair], cn: &[GeneCn], depth: f64, log: &dyn Fn(String)) -> Typing {
    // allele sequences trimmed to the gene body, and the same with every base outside the exons
    // the entry has set to N (matches anything): the exon-only view decides between alleles known
    // only by their coding sequence (whose introns are the backbone's) and genomic ones
    // a pseudo-exon (exon 3 of the two-domain genes) is not in the coding sequence: its bases count as
    // intron. In the exon view it decided between names that do not depend on it (KIR2DS4*00301 with
    // the exon 3 of *00101 in HG00235)
    let mut pseudo: ahash::AHashSet<(&str, u32)> = Default::default();
    if std::env::var("KIR_PSEUDO").map_or(db.rev > 0, |v| v != "0") {
        for a in db.alleles.iter().filter(|a| a.genomic) {
            let n: usize = a.exons.iter().map(|e| e.2 - e.1).sum();
            for e in &a.exons {
                if n - (e.2 - e.1) == a.cds.len() && a.exons.iter().filter(|x| x.0 != e.0).flat_map(|x| a.seq.as_bytes()[x.1..x.2].iter()).eq(a.cds.as_bytes().iter()) {
                    pseudo.insert((a.gene.as_str(), e.0));
                }
            }
        }
        log(format!("pseudo-exons: {}", { let mut v: Vec<String> = pseudo.iter().map(|x| format!("{} {}", x.0, x.1)).collect(); v.sort(); v.join(", ") }));
    }
    let body = |gene: &str, seq: &str, exons: &[(u32, usize, usize)], filled: &[(u32, usize, usize)]| -> (Vec<u8>, Vec<u8>) {
        let b = seq.as_bytes();
        let st = exons.iter().chain(filled.iter()).map(|e| e.1).min().unwrap_or(0).saturating_sub(BODY_PAD);
        let en = (exons.iter().chain(filled.iter()).map(|e| e.2).max().unwrap_or(b.len()) + BODY_PAD).min(b.len());
        let mut m = vec![b'N'; en - st];
        // exons filled in from the backbone are part of the assumed sequence: shown, not free
        for e in exons.iter().chain(filled.iter()).filter(|e| !pseudo.contains(&(gene, e.0))) {
            for p in e.1.max(st)..e.2.min(en) {
                m[p - st] = b[p];
            }
        }
        (b[st..en].to_vec(), m)
    };
    let mut seqs: Vec<Vec<u8>> = vec![];
    let mut masked: Vec<Vec<u8>> = vec![];
    // an entry that lacks introns is typed on its completed sequence (db::Alt). Taking the better
    // of the entry and the completed sequence per pair made such alleles fit everything (22
    // development samples: 37 calls changed, KIR2DL5B*003 and KIR2DS4*0010109 called everywhere)
    for a in &db.alleles {
        let (f, m) = match &a.alt {
            Some(x) => body(&a.gene, &x.seq, &x.exons, &x.filled),
            None => body(&a.gene, &a.seq, &a.exons, &a.filled),
        };
        seqs.push(f);
        masked.push(m);
    }
    let mates: Vec<[&[u8]; 2]> = pairs.iter().map(|p| [p.seq[0].as_slice(), p.seq[1].as_slice()]).collect();
    let t = std::time::Instant::now();
    let iw0 = intron_weight(db);
    let groups: Vec<String> = db.cn_groups.clone();
    let gof: Vec<usize> = db.alleles.iter().map(|a| groups.iter().position(|g| g == cn_group(&a.gene)).unwrap()).collect();
    let ng = groups.len();
    let na = seqs.len();
    let cand: Vec<Vec<usize>> = (0..ng).map(|g| (0..na).filter(|&a| gof[a] == g).collect()).collect();
    // step 1: every pair against one allele per protein (3-digit) group, genomic ones first; a pair
    // goes on to the groups whose best representative is within REP_SLACK edits of its best overall
    let mut reps: Vec<usize> = vec![];
    {
        let mut seen: ahash::AHashSet<String> = ahash::AHashSet::new();
        let mut order: Vec<usize> = (0..na).collect();
        order.sort_by_key(|&a| (!db.alleles[a].genomic, std::cmp::Reverse(seqs[a].len()), a));
        for a in order {
            if seen.insert(crate::kirdb::field(&db.alleles[a].name, 1)) {
                reps.push(a);
            }
        }
        reps.sort();
    }
    let rep_seqs: Vec<Vec<u8>> = reps.iter().map(|&a| seqs[a].clone()).collect();
    let pieces = std::env::var("KIR_PIECES").map_or(db.rev > 0, |v| v != "0");
    let rr = rows_of(&mates, &rep_seqs, false, pieces);
    let mut pre: Vec<Vec<usize>> = vec![vec![]; ng];
    for (r, row) in rr.iter().enumerate() {
        if row.is_empty() {
            continue;
        }
        let mut best = vec![u16::MAX; ng];
        for (k, &v) in row.iter().enumerate() {
            let g = gof[reps[k]];
            best[g] = best[g].min(if v / UNAL >= 2 { u16::MAX } else { v % UNAL + 4 * (v / UNAL) });
        }
        let m = *best.iter().min().unwrap();
        if m == u16::MAX || m > MAX_PAIR_ED + REP_SLACK {
            continue;
        }
        for g in 0..ng {
            if best[g] <= m.saturating_add(REP_SLACK) {
                pre[g].push(r);
            }
        }
    }
    log(format!("representatives: {} pairs x {} alleles in {:.1} s", pairs.len(), reps.len(), t.elapsed().as_secs_f64()));
    // step 2: per group, its candidate pairs against all its alleles (whole sequence and exons only)
    let per: Vec<(Vec<Vec<u16>>, Vec<Vec<u16>>)> = (0..ng)
        .into_par_iter()
        .map(|g| {
            if pre[g].is_empty() {
                return (vec![], vec![]);
            }
            let m: Vec<[&[u8]; 2]> = pre[g].iter().map(|&r| mates[r]).collect();
            let fs: Vec<Vec<u8>> = cand[g].iter().map(|&a| seqs[a].clone()).collect();
            let ms: Vec<Vec<u8>> = cand[g].iter().map(|&a| masked[a].clone()).collect();
            (rows_of(&m, &fs, false, pieces), rows_of(&m, &ms, true, pieces))
        })
        .collect();
    let lost = std::env::var("KIR_LOST").map_or(db.rev > 0, |v| v != "0");
    let per: Vec<(Vec<Vec<u16>>, Vec<Vec<u16>>)> = per.into_par_iter().map(|(f, x)| f.iter().zip(&x).map(|(f, x)| if f.is_empty() { (vec![], vec![]) } else { costs(f, x, lost) }).unzip()).collect();
    log(format!("edit matrices per group in {:.1} s", t.elapsed().as_secs_f64()));
    // the fit from here on depends on the intron weight; with KIR_INTRON_CHECK it runs a second
    // time and a copy is certain only as far as both fits agree
    let mosaic = choice("KIR_MOSAIC", db, 0.0, 12.0);
    let mmargin = choice("KIR_MOSAIC_MARGIN", db, 0.0, 14.0);
    let fit = |iw: f32| -> Typing {
    // best whole-sequence cost of every pair in every group it reached
    let mut best: Vec<Vec<(usize, usize, u16)>> = vec![vec![]; pairs.len()]; // (group, row in pre[g], best)
    for g in 0..ng {
        for (k, &r) in pre[g].iter().enumerate() {
            let row = &per[g].0[k];
            if row.is_empty() {
                continue;
            }
            best[r].push((g, k, *row.iter().min().unwrap()));
        }
    }
    // pair -> groups it belongs to; its costs there: exon edits plus a share of the edits elsewhere
    let mut members: Vec<Vec<usize>> = vec![vec![]; ng];
    let mut mrow: Vec<Vec<Vec<f32>>> = vec![vec![]; ng];
    // the same with the exon edits alone, for what counts as ruled out (see cert_exon)
    let mut xrow: Vec<Vec<Vec<f32>>> = vec![vec![]; ng];
    let mut used = 0;
    for (r, b) in best.iter().enumerate() {
        let Some(m) = b.iter().map(|x| x.2).min() else { continue };
        if m > MAX_PAIR_ED {
            continue;
        }
        used += 1;
        for &(g, k, v) in b {
            if v <= m + GENE_SLACK {
                let (f, x) = (&per[g].0[k], &per[g].1[k]);
                if let (Ok(dn), Ok(da)) = (std::env::var("KIR_DUMP"), std::env::var("KIR_DUMP_AL")) {
                    if dn == pairs[r].name {
                        for (j, &a) in cand[g].iter().enumerate() {
                            if da.split(',').any(|n| n == db.alleles[a].name) {
                                eprintln!("dump\t{}\tfull {}\texon {}", db.alleles[a].name, f[j], if x.is_empty() { u16::MAX } else { x[j] });
                            }
                        }
                    }
                }
                members[g].push(r);
                xrow[g].push((0..f.len()).map(|j| if f[j] == u16::MAX { f32::INFINITY } else { x[j].min(f[j]) as f32 }).collect());
                mrow[g].push(
                    (0..f.len())
                        .map(|j| {
                            if f[j] == u16::MAX {
                                return f32::INFINITY;
                            }
                            let e = x[j].min(f[j]);
                            e as f32 + iw * (f[j] - e) as f32
                        })
                        .collect(),
                );
            }
        }
    }
    // KIR_DEBUG="A1,A2" (same group): costs of the pairs where the two alleles differ
    if let Ok(v) = std::env::var("KIR_DEBUG") {
        let ix: Vec<usize> = v.split(',').filter_map(|n| db.alleles.iter().position(|a| a.name == n)).collect();
        if ix.len() == 2 && gof[ix[0]] == gof[ix[1]] {
            let g = gof[ix[0]];
            let j0 = cand[g].iter().position(|&a| a == ix[0]).unwrap();
            let j1 = cand[g].iter().position(|&a| a == ix[1]).unwrap();
            for (k, &r) in members[g].iter().enumerate() {
                let (x, y) = (mrow[g][k][j0], mrow[g][k][j1]);
                if x != y {
                    let gs = (0..ng).filter(|&h| members[h].contains(&r)).map(|h| groups[h].as_str()).collect::<Vec<_>>().join(",");
                    eprintln!("dbg\t{}\t{x}\t{y}\t{gs}", pairs[r].name);
                }
            }
        }
    }
    // log prior of a coding sequence from its share of the panel haplotypes
    let pw = choice("KIR_PRIOR", db, 0.0, 1.0);
    let share: Vec<Vec<f64>> = (0..ng)
        .map(|g| {
            let mut m: ahash::AHashMap<&str, usize> = Default::default();
            for &a in &cand[g] {
                if let Some(p) = &db.alleles[a].panel {
                    *m.entry(db.alleles[a].cds.as_str()).or_default() += p.src.len();
                }
            }
            let n: usize = m.values().sum();
            cand[g].iter().map(|&a| if n == 0 { 0.0 } else { ((m.get(db.alleles[a].cds.as_str()).copied().unwrap_or(0) as f64 + 0.5) / n as f64).ln() }).collect()
        })
        .collect();
    let pr: Vec<Vec<f64>> = share.iter().map(|v| v.iter().map(|x| x * pw).collect()).collect();
    // the pair search takes this many coding sequences besides the best alleles
    let pair_cds = choice("KIR_PAIR_CDS", db, 0.0, 40.0) as usize;
    // place of a pair in its gene, in the coordinates of the group's first genomic entry
    let place_at: Vec<crate::mosaic::Places> = if mosaic > 0.0 { (0..ng).into_par_iter().map(|g| crate::mosaic::Places::new(db, &cand[g], &seqs)).collect() } else { vec![] };
    let place = |g: usize, k: usize, p: &Pair| -> f64 {
        let row = &mrow[g][k];
        let j = (0..row.len()).fold(0, |b, j| if row[j] < row[b] { j } else { b });
        place_at[g].of(&seqs[cand[g][j]], j, p)
    };
    // slots: one per copy
    let mut slots: Vec<(usize, usize)> = vec![]; // (group, index in cand[g])
    // e[r] = sum over slots of exp(-lambda * cost)
    let floor = (-LAMBDA * floor_ed()).exp();
    let mut e = vec![0f64; pairs.len()];
    // a pair comes from one position of one copy: its probability under an allele carries 1/length,
    // so a longer allele (KIR3DP1*001 with exon 2, against *003 without) must earn the reads it
    // spreads over; scaled by the group's median length to keep the background floor comparable
    let lw: Vec<Vec<f64>> = (0..ng)
        .map(|g| {
            let mut l: Vec<usize> = cand[g].iter().map(|&a| seqs[a].len()).collect();
            l.sort();
            let med = l.get(l.len() / 2).copied().unwrap_or(1) as f64;
            cand[g].iter().map(|&a| if length_norm() { med / seqs[a].len().max(1) as f64 } else { 1.0 }).collect()
        })
        .collect();
    // weight of every pair under every allele, per allele (group, allele, pair)
    let lam = choice("KIR_LAMBDA", db, LAMBDA, 10.0);
    let table = |rows: &Vec<Vec<Vec<f32>>>| -> Vec<Vec<Vec<f64>>> { (0..ng).map(|g| (0..cand[g].len()).into_par_iter().map(|j| rows[g].iter().map(|r| (-lam * r[j] as f64).exp() * lw[g][j]).collect()).collect()).collect() };
    let wt = table(&mrow);
    log(format!("tables in {:.1} s", t.elapsed().as_secs_f64()));
    let w = |g: usize, k: usize, j: usize| -> f64 { wt[g][j][k] };
    // gain of allele `new` in place of `old`, for all alleles of a group on the same e
    let gains = |wt: &Vec<Vec<Vec<f64>>>, pr: &Vec<Vec<f64>>, e: &Vec<f64>, g: usize, old: Option<usize>| -> Vec<f64> {
        let (mut rest, mut inv) = (vec![], vec![]);
        for (k, &r) in members[g].iter().enumerate() {
            let cur = e[r] + floor;
            rest.push((cur - old.map_or(0.0, |o| wt[g][o][k])).max(floor));
            inv.push(1.0 / cur);
        }
        let p0 = old.map_or(0.0, |o| pr[g][o]);
        (0..cand[g].len())
            .into_par_iter()
            .map(|j| {
                let (c, rest, inv) = (&wt[g][j][..rest.len()], &rest[..], &inv[..rest.len()]);
                pr[g][j] - p0 + sum_ln(rest.len(), |k| (rest[k] + c[k]) * inv[k])
            })
            .collect()
    };
    let pick = |e: &Vec<f64>, g: usize, old: Option<usize>| -> (f64, usize) {
        gains(&wt, &pr, e, g, old).into_iter().enumerate().map(|(j, v)| (v, j)).fold((f64::MIN, usize::MAX), |x, y| if y.0 > x.0 { y } else { x })
    };
    // greedy start: each copy the allele with the largest gain
    for c in cn.iter() {
        let g = groups.iter().position(|x| x == &c.gene).unwrap();
        for _ in 0..c.copies {
            if cand[g].is_empty() {
                break;
            }
            let (_, j) = pick(&e, g, None);
            for (k, &r) in members[g].iter().enumerate() {
                e[r] += w(g, k, j);
            }
            slots.push((g, j));
        }
    }
    // coordinate ascent: replace one copy at a time while the fit improves
    for _sweep in 0..4 {
        let mut changed = false;
        for s in 0..slots.len() {
            let (g, old) = slots[s];
            let (v, j) = pick(&e, g, Some(old));
            if j != old && v > 1e-9 {
                for (k, &r) in members[g].iter().enumerate() {
                    e[r] += w(g, k, j) - w(g, k, old);
                }
                slots[s].1 = j;
                changed = true;
            }
        }
        // two copies of one group at once: one-at-a-time steps can stop at a pair where each copy
        // carries part of both haplotypes; all pairs of the PAIR_TOP best single replacements
        if pair_search() {
            for s1 in 0..slots.len() {
                for s2 in s1 + 1..slots.len() {
                    if slots[s1].0 != slots[s2].0 {
                        continue;
                    }
                    let g = slots[s1].0;
                    let (o1, o2) = (slots[s1].1, slots[s2].1);
                    // e without both copies
                    let mut e0 = e.clone();
                    for (k, &r) in members[g].iter().enumerate() {
                        // never below 0: rounding can leave -1e-17 where both copies held all
                        // weight, and with a small floor ln(negative) is NaN (seen with KIR_FLOOR=9)
                        e0[r] = (e0[r] - (w(g, k, o1) + w(g, k, o2))).max(0.0);
                    }
                    let mut single: Vec<(f64, usize)> = gains(&wt, &pr, &e0, g, None).into_iter().enumerate().map(|(j, v)| (v, j)).collect();
                    single.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
                    let mut top: Vec<usize> = single.iter().take(PAIR_TOP).map(|x| x.1).collect();
                    // and the best entry of each of the best coding sequences, or the many entries of
                    // one of them take all places
                    let mut seen: ahash::AHashSet<&str> = Default::default();
                    for x in single.iter().filter(|x| seen.insert(db.alleles[cand[g][x.1]].cds.as_str())).take(pair_cds) {
                        if !top.contains(&x.1) {
                            top.push(x.1);
                        }
                    }
                    let mut combos: Vec<(usize, usize)> = vec![];
                    for x in 0..top.len() {
                        for y in x..top.len() {
                            combos.push((top[x].min(top[y]), top[x].max(top[y])));
                        }
                    }
                    let base: Vec<f64> = members[g].iter().map(|&r| e0[r] + floor).collect();
                    let inv: Vec<f64> = base.iter().map(|b| 1.0 / b).collect();
                    let score = |a: usize, b: usize| -> f64 {
                        let (x, y) = (&wt[g][a][..base.len()], &wt[g][b][..base.len()]);
                        pr[g][a] + pr[g][b] + sum_ln(base.len(), |k| (base[k] + x[k] + y[k]) * inv[k])
                    };
                    let cur = score(o1.min(o2), o1.max(o2));
                    let best = combos.par_iter().map(|&(a, b)| (score(a, b), a, b)).reduce(|| (f64::MIN, usize::MAX, usize::MAX), |x, y| if y.0 > x.0 || (y.0 == x.0 && (y.1, y.2) < (x.1, x.2)) { y } else { x });
                    if best.0 > cur + 1e-9 {
                        for (k, &r) in members[g].iter().enumerate() {
                            e[r] = e0[r] + w(g, k, best.1) + w(g, k, best.2);
                        }
                        slots[s1].1 = best.1;
                        slots[s2].1 = best.2;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut open: Vec<Vec<String>> = vec![vec![]; slots.len()];
    let mut paths: Vec<Vec<(usize, f64)>> = vec![vec![]; slots.len()];
    if mosaic > 0.0 {
        let names = &groups;
        let absent = crate::spectrum::absent(db, pairs, depth);
        let groups = (0..ng)
            .into_par_iter()
            .map(|g| {
                if members[g].is_empty() || !slots.iter().any(|s| s.0 == g) {
                    return None;
                }
                let at: Vec<f64> = members[g].iter().enumerate().map(|(k, &r)| place(g, k, &pairs[r])).collect();
                // at the ends of the gene the entries differ in how much flank they have (a mate without
                // alignment costs 4), not in introns; a pair without a place is no such pair
                // the length of a copy from its first to its last exon, one for all entries with the same
                // exons (KIR3DP1 with exon 2 is 1.5 kb longer): how much flank an entry has, or which
                // insertion its introns, says nothing about a coding sequence. By the whole length the
                // longest entry of KIR2DS4*00101 (16.1 kb, others 14.4) lost to a rare sequence of one
                // haplotype with a base that no read has
                let lw = if body_length() {
                    let body: Vec<(Vec<u32>, usize)> = cand[g]
                        .iter()
                        .map(|&a| {
                            let a = &db.alleles[a];
                            let (x, f) = a.alt.as_ref().map_or((&a.exons, &a.filled), |x| (&x.exons, &x.filled));
                            let mut x: Vec<(u32, usize, usize)> = x.iter().chain(f.iter()).copied().collect();
                            x.sort_unstable();
                            (x.iter().map(|e| e.0).collect(), x.last().map_or(1, |e| e.2) - x.first().map_or(0, |e| e.1))
                        })
                        .collect();
                    let median = |of: Option<&Vec<u32>>| -> f64 {
                        let mut v: Vec<usize> = body.iter().filter(|b| of.map_or(true, |o| b.0 == *o)).map(|b| b.1).collect();
                        v.sort_unstable();
                        v.get(v.len() / 2).copied().unwrap_or(1).max(1) as f64
                    };
                    let all = median(None);
                    let mut by: ahash::AHashMap<&Vec<u32>, f64> = Default::default();
                    body.iter().map(|b| all / *by.entry(&b.0).or_insert_with(|| median(Some(&b.0)))).collect()
                } else {
                    lw[g].clone()
                };
                let free: Vec<f32> = at.iter().map(|&x| if x < 0.0 || (x > EDGE && x < place_at[g].end() - EDGE) { 0.0 } else { 5.0 * iw }).collect();
                Some(crate::mosaic::Ready::new(crate::mosaic::Group {
                    db,
                    cand: &cand[g],
                    pairs: &members[g],
                    len: cand[g].iter().map(|&a| seqs[a].len()).collect(),
                    // a pair without a place fits only by chance, on a few entries: no evidence
                    exon: (0..cand[g].len()).map(|j| xrow[g].iter().zip(&at).map(|(r, &x)| if x < 0.0 { 0.0 } else { (-lam * r[j] as f64).exp() * lw[j] }).collect()).collect(),
                    intron: (0..cand[g].len())
                        .map(|j| (0..xrow[g].len()).map(|k| if !xrow[g][k][j].is_finite() { 0.0 } else { (-lam * (mrow[g][k][j] - xrow[g][k][j] - free[k]).max(0.0) as f64).exp() }).collect())
                        .collect(),
                    place: at,
                    prior: pr[g].clone(),
                    switch: mosaic,
                }))
            })
            .collect();
        let mut m = crate::mosaic::Model { groups, floor, margin: mmargin, cross: std::env::var("KIR_CROSS").map_or(true, |v| v != "0"), fresh: std::env::var("KIR_CROSSED").map_or(true, |v| v != "0"), fresh_two: std::env::var("KIR_CROSS_FRESH").map_or(true, |v| v != "0"), moved: std::env::var("KIR_MOVED").ok().and_then(|v| v.parse().ok()).unwrap_or(2.0), phase: std::env::var("KIR_PHASE").ok().and_then(|v| v.parse().ok()).unwrap_or(12.0), absent: cand.iter().map(|v| v.iter().map(|&a| absent[a]).collect()).collect(), debug: std::env::var("KIR_MOSAIC_DEBUG").is_ok(), known: None, linked: (0..ng).map(|_| None).collect(), paths: vec![] };
        if std::env::var("KIR_LINK").map_or(true, |v| v != "0") {
            m.know(db, names);
        }
        let start: Vec<Vec<usize>> = (0..ng).map(|g| if m.groups[g].is_none() { vec![] } else { slots.iter().filter(|s| s.0 == g).map(|s| s.1).collect() }).collect();
        let (now, not_out) = m.fit(pairs.len(), &start);
        let mut nth = vec![0; ng];
        for s in 0..slots.len() {
            let (g, old) = slots[s];
            if start[g].is_empty() {
                continue;
            }
            let (j, i) = (now[g][nth[g]], nth[g]);
            nth[g] += 1;
            paths[s] = members[g].iter().copied().zip(m.paths[g][i].iter().copied()).collect();
            open[s] = not_out[g][i].iter().map(|&j| db.alleles[cand[g][j]].name.clone()).collect();
            for (k, &r) in members[g].iter().enumerate() {
                e[r] += w(g, k, j) - w(g, k, old);
            }
            slots[s].1 = j;
        }
        log(format!("intron mosaics in {:.1} s", t.elapsed().as_secs_f64()));
    }
    // KIR_FORCE="A1,A2;B1": best fit with these alleles (5 digits, any background) in place of the
    // calls of their group, one line per group, and the pairs that decide between them
    if let Ok(v) = std::env::var("KIR_FORCE") {
        for grp in v.split(';') {
            let want: Vec<&str> = grp.split(',').collect();
            let Some(g) = groups.iter().position(|x| x == cn_group(want[0].split('*').next().unwrap_or(""))) else { continue };
            let mine: Vec<usize> = (0..slots.len()).filter(|&s| slots[s].0 == g).collect();
            if mine.len() != want.len() {
                continue;
            }
            let sets: Vec<Vec<usize>> = want.iter().map(|w| (0..cand[g].len()).filter(|&j| { let a = &db.alleles[cand[g][j]]; crate::kirdb::field(&a.name, 2) == *w && a.panel.as_ref().map_or(true, |p| p.dist == 0) }).collect()).collect();
            if sets.iter().any(|s| s.is_empty()) {
                eprintln!("force\t{grp}\tnot in the database");
                continue;
            }
            let mut e0 = e.clone();
            for (k, &r) in members[g].iter().enumerate() {
                e0[r] = (e0[r] - mine.iter().map(|&s| wt[g][slots[s].1][k]).sum::<f64>()).max(0.0);
            }
            let mut cur: Vec<usize> = sets.iter().map(|s| s[0]).collect();
            let total = |js: &[usize]| -> f64 { members[g].iter().enumerate().map(|(k, &r)| { let b = e0[r] + floor; (js.iter().map(|&j| wt[g][j][k]).sum::<f64>() + b).ln() - b.ln() }).sum() };
            for _ in 0..3 {
                for c in 0..cur.len() {
                    let best = sets[c].par_iter().map(|&j| { let mut t = cur.clone(); t[c] = j; (total(&t), j) }).reduce(|| (f64::MIN, usize::MAX), |x, y| if y.0 > x.0 || (y.0 == x.0 && y.1 < x.1) { y } else { x });
                    cur[c] = best.1;
                }
            }
            let called: Vec<usize> = mine.iter().map(|&s| slots[s].1).collect();
            let nm = |js: &[usize]| js.iter().map(|&j| db.alleles[cand[g][j]].name.clone()).collect::<Vec<_>>().join("+");
            eprintln!("force\tiw {iw}\t{}\tinstead of {}\tdelta {:.1}\tprior {:.1}", nm(&cur), nm(&called), total(&cur) - total(&called), cur.iter().map(|&j| share[g][j]).sum::<f64>() - called.iter().map(|&j| share[g][j]).sum::<f64>());
            if std::env::var("KIR_FORCE_PAIRS").is_ok() {
                let mut rows: Vec<(f64, usize)> = members[g].iter().enumerate().map(|(k, &r)| { let b = e0[r] + floor; let t = |js: &[usize]| (js.iter().map(|&j| wt[g][j][k]).sum::<f64>() + b).ln(); (t(&cur) - t(&called), k) }).collect();
                rows.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                let n = rows.len();
                for &(d, k) in rows.iter().take(12).chain(rows.iter().skip(n.saturating_sub(12))) {
                    let r = members[g][k];
                    let c = |js: &[usize]| js.iter().map(|&j| format!("{}/{}", xrow[g][k][j], mrow[g][k][j])).collect::<Vec<_>>().join(",");
                    let gs = (0..ng).filter(|&h| members[h].contains(&r)).map(|h| groups[h].as_str()).collect::<Vec<_>>().join(",");
                    eprintln!("forcepair\t{d:.2}\t{}\tcalled {}\tforced {}\t{gs}", pairs[r].name, c(&called), c(&cur));
                }
            }
        }
    }
    log(format!("alleles chosen in {:.1} s", t.elapsed().as_secs_f64()));
    // equally good alternatives of every copy, and those within the margin. With cert_exon the
    // margin is measured on exon edits alone: the introns of an allele known only by its CDS are its
    // backbone's, and a known CDS often sits on a new intron background, so intron reads can rule
    // out the true allele (HG02145 KIR3DL3: the truth 04901 + 0090101 fit 22 worse than 00801 +
    // 0410102, all of it in introns). 78 development samples: certain at 3 digits but wrong 95 -> 29
    // (certain 1357 -> 1020). Counting introns where all compared alleles are genomic gave 1092
    // certain with 37 wrong: more right statements for more wrong ones, so not taken.
    let mg = margin();
    let ce = cert_exon();
    let xt = if ce { table(&xrow) } else { vec![] };
    let mut ex = vec![0f64; pairs.len()];
    if ce {
        for &(g, j) in &slots {
            for (k, &r) in members[g].iter().enumerate() {
                ex[r] += xt[g][j][k];
            }
        }
    }
    // the views a call must hold in (requiring both the exon and the full view: 47 instead of 50
    // certain but wrong at intron weight 0.03, not worth a second search)
    let views: Vec<(&Vec<Vec<Vec<f64>>>, &Vec<f64>)> = if ce { vec![(&xt, &ex)] } else { vec![(&wt, &e)] };
    // no prior here: what the reads alone do not rule out
    let none: Vec<Vec<f64>> = share.iter().map(|v| vec![0.0; v.len()]).collect();
    let mut copies: Vec<Copy> = slots
        .iter()
        .map(|&(g, j)| {
            let (vw, ve) = views[0];
            let gs: Vec<(usize, f64)> = gains(vw, &none, ve, g, Some(j)).into_iter().enumerate().filter(|x| x.0 != j).collect();
            let mut eq: Vec<String> = gs.iter().filter(|x| x.1 > -1e-6).map(|x| db.alleles[cand[g][x.0]].name.clone()).collect();
            let close: Vec<String> = gs.iter().filter(|x| x.1 > -mg).map(|x| db.alleles[cand[g][x.0]].name.clone()).collect();
            eq.sort();
            Copy { group: groups[g].clone(), allele: db.alleles[cand[g][j]].name.clone(), equal: eq, close, novel: vec![], cap: None }
        })
        .collect();
    // two copies of one group: other pairs within the margin are not ruled out either (the reads
    // often cannot tell {A, B} from {C, D} when A+B and C+D carry the same bases at every site and
    // the sites are farther apart than a read pair); each allele of such a pair goes to the copy
    // whose call it shares the longer name prefix with (KIR_PAIR_CERT=0: off; on the 25 development
    // samples it lowered "3 digits certain but wrong" without changing a call)
    let pc = std::env::var("KIR_PAIR_CERT").map_or(true, |v| v != "0");
    for s1 in 0..if pc { slots.len() } else { 0 } {
        for s2 in s1 + 1..slots.len() {
            if slots[s1].0 != slots[s2].0 {
                continue;
            }
            let g = slots[s1].0;
            let (o1, o2) = (slots[s1].1, slots[s2].1);
            for &(wf, ev) in &views {
                let mut e0 = ev.clone();
                for (k, &r) in members[g].iter().enumerate() {
                    e0[r] = (e0[r] - (wf[g][o1][k] + wf[g][o2][k])).max(0.0);
                }
                let base: Vec<f64> = members[g].iter().map(|&r| e0[r] + floor).collect();
                let inv: Vec<f64> = base.iter().map(|b| 1.0 / b).collect();
                let raw = |a: usize, b: usize| -> f64 {
                    let (x, y) = (&wf[g][a][..base.len()], &wf[g][b][..base.len()]);
                    sum_ln(base.len(), |k| (base[k] + x[k] + y[k]) * inv[k])
                };
                let called = raw(o1, o2);
                let score = |a: usize, b: usize| -> f64 { raw(a, b) - called };
                let mut single: Vec<(f64, usize)> = gains(wf, &none, &e0, g, None).into_iter().enumerate().map(|(j, v)| (v, j)).collect();
                single.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
                // alleles with the same exons fit the same in the exon view: one of each takes a
                // place among the candidates, or the 7-digit variants of two coding sequences fill
                // all of them (KIR2DL4 in HG02074: truth 00102 + 00602, called 00103 + 00603 as
                // certain; the two pairs differ in which copy carries c.1023, too far from the
                // other sites for a read pair, and 00102 was not among the 40)
                let mut seen: ahash::AHashSet<&[u8]> = ahash::AHashSet::new();
                let top: Vec<usize> = single.iter().map(|x| x.1).filter(|&j| !(ce && pair_class()) || seen.insert(masked[cand[g][j]].as_slice())).take(PAIR_TOP).collect();
                let mut combos = vec![];
                for x in 0..top.len() {
                    for y in x..top.len() {
                        combos.push((top[x], top[y]));
                    }
                }
                let near: Vec<(usize, usize)> = combos.par_iter().filter(|&&(a, b)| score(a, b) > -mg).copied().collect();
                let common = |x: &str, y: &str| x.bytes().zip(y.bytes()).take_while(|(p, q)| p == q).count();
                for (a, b) in near {
                    let (na, nb) = (&db.alleles[cand[g][a]].name, &db.alleles[cand[g][b]].name);
                    let (c1, c2) = (&db.alleles[cand[g][o1]].name, &db.alleles[cand[g][o2]].name);
                    let straight = common(na, c1) + common(nb, c2);
                    let crossed = common(na, c2) + common(nb, c1);
                    let (to1, to2) = if straight >= crossed { (na, nb) } else { (nb, na) };
                    for (s, n) in [(s1, to1), (s2, to2)] {
                        if *n != copies[s].allele && !copies[s].close.contains(n) {
                            copies[s].close.push(n.clone());
                        }
                    }
                }
            }
        }
    }
    if mosaic > 0.0 && mmargin > 0.0 {
        // coding sequences: the margin of the mosaic fit; names within one coding sequence as before
        for (c, o) in copies.iter_mut().zip(&open) {
            let cds = |n: &str| db.alleles.iter().find(|a| a.name == n).map(|a| a.cds.as_str());
            let mine = cds(&c.allele);
            c.close.retain(|n| cds(n) == mine);
            for n in o {
                if !c.close.contains(n) {
                    c.close.push(n.clone());
                }
            }
        }
    }
    for c in &mut copies {
        c.close.sort();
    }
    Typing { copies, pairs_used: used, paths }
    };
    let mut ty = fit(iw0);
    log(format!("first fit in {:.1} s", t.elapsed().as_secs_f64()));
    if let Some(iw2) = intron_check(db) {
        let t2 = fit(iw2);
        let common = |x: &str, y: &str| x.bytes().zip(y.bytes()).take_while(|(p, q)| p == q).count();
        for g in &groups {
            let mine: Vec<usize> = (0..ty.copies.len()).filter(|&i| &ty.copies[i].group == g).collect();
            let mut other: Vec<String> = t2.copies.iter().filter(|c| &c.group == g).map(|c| c.allele.clone()).collect();
            // each copy takes the other fit's allele it shares the longest name prefix with
            for &i in &mine {
                let Some((k, _)) = other.iter().enumerate().max_by_key(|(k, o)| (common(o, &ty.copies[i].allele), std::cmp::Reverse(*k))) else { break };
                let o = other.remove(k);
                let c = &mut ty.copies[i];
                if o != c.allele && !c.close.contains(&o) {
                    c.close.push(o);
                    c.close.sort();
                }
            }
        }
    }
    log(format!("second fit in {:.1} s", t.elapsed().as_secs_f64()));
    ty
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a mate that aligns to exons of other alleles and not to this one at all (a deletion longer
    /// than the edit limit) counts against it in the exon view; a mate outside the exons does not
    #[test]
    fn lost_mates_cost() {
        // both mates align to allele 0; the second mate not to allele 1; allele 2 only lacks flank
        let full = [2, UNAL + 1, 2];
        let exon = [1, UNAL, 1];
        assert_eq!(costs(&full, &exon, true).1, vec![1, 4, 1]);
        assert_eq!(costs(&full, &exon, false).1, vec![1, 0, 1]);
        assert_eq!(costs(&full, &exon, true).0, vec![2, 5, 2]);
        // no allele has exons there: nothing is lost
        assert_eq!(costs(&[UNAL, 3], &[UNAL, UNAL], true).1, vec![0, 0]);
    }
}
