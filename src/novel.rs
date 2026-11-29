//! New coding sites: positions in the exons of a called allele where the reads that fit that allele
//! best consistently carry another base. Such a copy is a new allele near the call: its coding
//! sequence (5 digits) is not the call's, and unless the change keeps the amino acid, neither is its
//! protein (3 digits). The certain part of the name is cut accordingly.
//!
//! Why: with the evaluator counting certain statements against copies whose protein is not in
//! IPD-KIR, 29 of 50 certain-but-wrong 3-digit statements on 115 HPRC samples were such copies.
//! KIR_NOVEL=0 switches the check off (the result is then byte-identical to before).
use crate::db::Db;
use crate::reads::Pair;
use crate::typing::Copy;
use ahash::AHashMap;
use rayon::prelude::*;

/// the cap of a copy whose name cannot be certain beyond the gene
pub const CAP_GENE: Option<&'static str> = Some("gene");

pub fn enabled() -> bool {
    std::env::var("KIR_NOVEL").map_or(true, |v| v != "0")
}

/// a site needs this many reads with the other base, this depth and this share of the depth
const MIN_ALT: usize = 4;
/// reads that must cover a site (KIR_NOVEL_DEPTH)
fn min_depth() -> usize {
    std::env::var("KIR_NOVEL_DEPTH").ok().and_then(|v| v.parse().ok()).unwrap_or(8)
}
fn min_share() -> f64 {
    std::env::var("KIR_NOVEL_SHARE").ok().and_then(|v| v.parse().ok()).unwrap_or(0.25)
}

/// KIR_NOVEL_CALLED=0: a site counts also when another called allele of the gene has that base
fn explained() -> bool {
    std::env::var("KIR_NOVEL_CALLED").map_or(true, |v| v != "0")
}

/// KIR_NOVEL_EDGE=0: a read that runs over the end of the sequence does not count for a site
fn edge() -> bool {
    std::env::var("KIR_NOVEL_EDGE").map_or(true, |v| v != "0")
}

/// KIR_NOVEL_SPREAD=0: a site caps only the copy whose allele it was seen on
fn spread() -> bool {
    std::env::var("KIR_NOVEL_SPREAD").map_or(true, |v| v != "0")
}

/// alignment score a pair must be better on its gene than on any other called gene to count
/// (KIR_NOVEL_GAP, default 20: two mismatches)
fn other_gap() -> i32 {
    std::env::var("KIR_NOVEL_GAP").ok().and_then(|v| v.parse().ok()).unwrap_or(20)
}

/// differences a read may have to count for a site (KIR_NOVEL_NM, default 3). 22 development
/// samples, flagged copies with a new coding sequence in the truth / without: 1 difference 7 / 7,
/// 3 differences 12 / 8
fn max_nm() -> usize {
    std::env::var("KIR_NOVEL_NM").ok().and_then(|v| v.parse().ok()).unwrap_or(3)
}

fn aa(c: &[u8]) -> u8 {
    let i = |b: u8| match b {
        b'T' => 0,
        b'C' => 1,
        b'A' => 2,
        b'G' => 3,
        _ => 9,
    };
    let (x, y, z) = (i(c[0]), i(c[1]), i(c[2]));
    if x > 3 || y > 3 || z > 3 {
        return b'X';
    }
    // TCAG order
    const T: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    T[(x * 16 + y * 4 + z) as usize]
}

/// exons of an allele with their offset in its coding sequence: (start, end, cds offset)
fn exon_map(seq: &[u8], exons: &[(u32, usize, usize)], cds: &[u8]) -> Vec<(usize, usize, usize)> {
    let mut v = vec![];
    for &(_, st, en) in exons {
        let e = &seq[st..en];
        if e.len() < 20 {
            continue;
        }
        if let Some(o) = cds.windows(e.len()).position(|w| w == e) {
            v.push((st, en, o));
        }
    }
    v
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N' }).collect()
}

#[derive(Default)]
struct Tally {
    depth: AHashMap<(usize, usize), usize>,
    /// (allele, cds position, variant) -> (reads, reads that fit only this allele)
    alt: AHashMap<(usize, usize, Vec<u8>), (usize, usize)>,
}

/// for every copy: (cap of the resolution, descriptions of the new sites); cap "3" when every new
/// site keeps the amino acid, "gene" otherwise
pub fn check(db: &Db, pairs: &[Pair], copies: &[Copy], log: &dyn Fn(String)) -> Vec<(Option<&'static str>, Vec<String>)> {
    let mut out: Vec<(Option<&'static str>, Vec<String>)> = vec![(None, vec![]); copies.len()];
    if !enabled() || copies.is_empty() {
        return out;
    }
    let mut called: Vec<usize> = vec![];
    for c in copies {
        if let Some(i) = db.alleles.iter().position(|a| a.name == c.allele) {
            if !called.contains(&i) {
                called.push(i);
            }
        }
    }
    // the same sequences as the typing: the completed one where the entry lacks introns, cut to the
    // exons and BODY_PAD around them, so that every allele ends at the same place (an allele whose
    // entry has no flank would lose its reads to another gene's allele that has one)
    let mut seqs: Vec<Vec<u8>> = vec![];
    let mut emap: Vec<Vec<(usize, usize, usize)>> = vec![];
    for &i in &called {
        let a = &db.alleles[i];
        let (seq, exons, filled) = match &a.alt {
            Some(x) => (x.seq.as_bytes(), &x.exons, &x.filled),
            None => (a.seq.as_bytes(), &a.exons, &a.filled),
        };
        let st = exons.iter().chain(filled.iter()).map(|e| e.1).min().unwrap_or(0).saturating_sub(crate::typing::BODY_PAD);
        let en = (exons.iter().chain(filled.iter()).map(|e| e.2).max().unwrap_or(seq.len()) + crate::typing::BODY_PAD).min(seq.len());
        let ex: Vec<(u32, usize, usize)> = exons.iter().map(|e| (e.0, e.1 - st, e.2 - st)).collect();
        emap.push(exon_map(&seq[st..en], &ex, a.cds.as_bytes()));
        seqs.push(seq[st..en].to_vec());
    }
    let names: Vec<String> = called.iter().map(|&i| db.alleles[i].name.clone()).collect();
    let group: Vec<&str> = called.iter().map(|&i| crate::db::cn_group(&db.alleles[i].gene)).collect();
    let mut opts = gc_panel::Opts::sr();
    opts.max_align = 200;
    let idx = gc_panel::Index::new(names.clone(), seqs.clone(), opts);
    let n = called.len();
    let t = pairs
        .par_chunks(2048)
        .map(|ch| {
            let mut t = Tally::default();
            for p in ch {
                let hits: [Vec<gc_panel::Hit>; 2] = [idx.map(&p.seq[0]), idx.map(&p.seq[1])];
                // best hit per allele and mate
                let mut best: Vec<[Option<usize>; 2]> = vec![[None, None]; n];
                for m in 0..2 {
                    for (h, x) in hits[m].iter().enumerate() {
                        let b = &mut best[x.seq][m];
                        if b.map_or(true, |o| hits[m][o].score < x.score) {
                            *b = Some(h);
                        }
                    }
                }
                let sc = |a: usize| -> i32 { (0..2).map(|m| best[a][m].map_or(0, |h| hits[m][h].score)).sum() };
                let top = (0..n).map(sc).max().unwrap_or(0);
                if top <= 0 {
                    continue;
                }
                let tied: Vec<usize> = (0..n).filter(|&a| sc(a) == top).collect();
                if tied.iter().any(|&a| group[a] != group[tied[0]]) {
                    continue;
                }
                // a pair that fits an allele of another gene almost as well may come from that gene,
                // whose copy differs from its call somewhere else (HG00741: reads of KIR2DS1 exon 1
                // on KIR2DL1 with one difference, because the introns of the KIR2DS1 call, known
                // only by its CDS, are its backbone's)
                let other = (0..n).filter(|&a| group[a] != group[tied[0]]).map(sc).max().unwrap_or(0);
                if top - other < other_gap() {
                    continue;
                }
                let unique = tied.len() == 1;
                for &a in &tied {
                    for m in 0..2 {
                        let Some(h) = best[a][m] else { continue };
                        let x = &hits[m][h];
                        // a read counts for a site only when it has few differences (max_nm): reads
                        // of another gene carry several (22 development samples without this rule:
                        // 124 copies flagged, clusters of 5 to 10 sites in one exon of KIR2DL4 and
                        // KIR3DL2 in most samples)
                        // the part of a read beyond the end of the sequence cannot align and is not a
                        // sign of another gene (KIR2DS2 c.5C>T in HG03369, HG03579, NA18508, NA18879:
                        // 60 bases before exon 1 the sequence ends, 4 of 7 reads counted before)
                        let (lc, rc) = if x.fwd { (x.q_st, p.seq[m].len() - x.q_en) } else { (p.seq[m].len() - x.q_en, x.q_st) };
                        let (lc, rc) = if edge() { (if x.r_st <= 2 { 0 } else { lc }, if x.r_en + 2 >= seqs[a].len() { 0 } else { rc }) } else { (lc, rc) };
                        let clean = x.nm <= max_nm() && lc + rc <= 5;
                        let qo: Vec<u8> = if x.fwd { p.seq[m].clone() } else { revcomp(&p.seq[m]) };
                        let cpos = |r: usize| emap[a].iter().find(|e| r >= e.0 && r < e.1).map(|e| e.2 + r - e.0);
                        for r in x.r_st..x.r_en {
                            if let Some(c) = cpos(r) {
                                *t.depth.entry((a, c)).or_default() += 1;
                            }
                        }
                        let (mut i, mut j) = (if x.fwd { x.q_st } else { p.seq[m].len() - x.q_en }, x.r_st);
                        for &(op, l) in &x.ops {
                            let l = l as usize;
                            match op {
                                b'=' => {
                                    i += l;
                                    j += l;
                                }
                                b'X' => {
                                    for _ in 0..l {
                                        if let Some(c) = cpos(j) {
                                            // KIR_NOVEL_DEBUG="ALLELE:POS" (POS as in c.POS): the pairs that carry the site
                                            if let Ok(d) = std::env::var("KIR_NOVEL_DEBUG") {
                                                if d == format!("{}:{}", names[a], c + 1) {
                                                    let all: Vec<String> = (0..n).filter(|&b| sc(b) > 0).map(|b| format!("{}={}", names[b], sc(b))).collect();
                                                    eprintln!("novdbg\t{}\tmate {m}\tnm {}\tq {}-{} of {}\tclean {clean}\t{}", p.name, x.nm, x.q_st, x.q_en, p.seq[m].len(), all.join(" "));
                                                }
                                            }
                                            let e = t.alt.entry((a, c, vec![qo[i]])).or_default();
                                            e.0 += clean as usize;
                                            e.1 += (unique && clean) as usize;
                                        }
                                        i += 1;
                                        j += 1;
                                    }
                                }
                                b'I' => {
                                    if let Some(c) = cpos(j) {
                                        let e = t.alt.entry((a, c, b"ins".to_vec())).or_default();
                                        e.0 += clean as usize;
                                        e.1 += (unique && clean) as usize;
                                    }
                                    i += l;
                                }
                                _ => {
                                    if let Some(c) = cpos(j) {
                                        let e = t.alt.entry((a, c, b"del".to_vec())).or_default();
                                        e.0 += clean as usize;
                                        e.1 += (unique && clean) as usize;
                                    }
                                    j += l;
                                }
                            }
                        }
                    }
                }
            }
            t
        })
        .reduce(Tally::default, |mut a, b| {
            for (k, v) in b.depth {
                *a.depth.entry(k).or_default() += v;
            }
            for (k, v) in b.alt {
                let e = a.alt.entry(k).or_default();
                e.0 += v.0;
                e.1 += v.1;
            }
            a
        });
    let share = min_share();
    let mut sites: Vec<(usize, usize, Vec<u8>, usize, usize, usize)> = t
        .alt
        .iter()
        .filter_map(|((a, c, v), &(k, u))| {
            let d = *t.depth.get(&(*a, *c)).unwrap_or(&0);
            (k >= MIN_ALT && d >= min_depth() && k as f64 >= share * d as f64).then(|| (*a, *c, v.clone(), k, u, d))
        })
        .collect();
    sites.sort();
    // a site seen on two alleles of one group through reads that fit both: it belongs to the one
    // with reads that fit only it, if the other has none
    let keep: Vec<bool> = sites
        .iter()
        .map(|s| {
            !sites.iter().any(|o| o.0 != s.0 && group[o.0] == group[s.0] && o.1 == s.1 && o.2 == s.2 && s.4 == 0 && o.4 >= 2)
        })
        .collect();
    for (s, k) in sites.iter().zip(keep) {
        if !k {
            continue;
        }
        let (a, c, v, k, u, d) = s;
        // the base is the one another called allele of the gene has there: the reads are that
        // copy's, placed here because its introns fit them worse (an allele known only by its CDS
        // has its backbone's introns; KIR2DL1*00601 next to *003 or *126 in 5 of 78 development
        // samples, c.796)
        let ca = db.alleles[called[*a]].cds.as_bytes();
        if explained() && v.len() == 1 && (0..n).any(|b| b != *a && group[b] == group[*a] && { let cb = db.alleles[called[b]].cds.as_bytes(); cb.len() == ca.len() && cb.get(*c) == Some(&v[0]) }) {
            continue;
        }
        let cds = db.alleles[called[*a]].cds.as_bytes();
        let kind: &'static str = if v.len() == 1 && c / 3 * 3 + 3 <= cds.len() {
            let co = &cds[c / 3 * 3..c / 3 * 3 + 3];
            let mut alt = co.to_vec();
            alt[c % 3] = v[0];
            if aa(co) == aa(&alt) { "3" } else { "gene" }
        } else {
            "gene"
        };
        let desc = format!("c.{}{}{} ({} of {} reads{})", c + 1, if v.len() == 1 { format!("{}>", cds.get(*c).map_or('N', |&b| b as char)) } else { String::new() }, String::from_utf8_lossy(v), k, d, if kind == "3" { ", same amino acid" } else { "" });
        log(format!("new site {} {desc}, {u} reads fit only this allele", names[*a]));
        // a site carried by only part of the reads of its allele may belong to another copy of the
        // group whose call is farther from the truth (NA19159 KIR2DS4: the new copy was called
        // *009, its reads with c.5C>T fit *0010109 better): then no copy of the group is exact
        let part = (*k as f64) < 0.75 * *d as f64;
        for (ci, cp) in copies.iter().enumerate() {
            if cp.allele == names[*a] || (part && spread() && cp.group == group[*a]) {
                let o = &mut out[ci];
                o.0 = Some(match (o.0, kind) {
                    (Some("gene"), _) | (_, "gene") => "gene",
                    _ => "3",
                });
                o.1.push(desc.clone());
            }
        }
    }
    out
}
