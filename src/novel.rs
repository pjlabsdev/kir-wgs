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
/// certain at most at 3 digits (the amino acids are known)
pub const CAP_PROTEIN: Option<&'static str> = Some("3");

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

/// KIR_NOVEL_SHARED=0: pairs that fit alleles of two genes equally never count for a site
fn shared() -> bool {
    std::env::var("KIR_NOVEL_SHARED").map_or(true, |v| v != "0")
}

/// KIR_NOVEL_SHARED_OWN=0: a site from shared reads stays on every gene the reads fit
fn shared_own() -> bool {
    std::env::var("KIR_NOVEL_SHARED_OWN").map_or(true, |v| v != "0")
}

/// own reads with the known base a gene needs to be cleared of a shared site (KIR_NOVEL_OWN_DEPTH,
/// default 0: no own read with the new base is enough; in NA18879 KIR2DL2 has no own read at c.5)
fn own_depth() -> usize {
    std::env::var("KIR_NOVEL_OWN_DEPTH").ok().and_then(|v| v.parse().ok()).unwrap_or(0)
}

/// KIR_NOVEL_SUPPORT=0: no check that reads carry the bases only the called allele has
fn support() -> bool {
    std::env::var("KIR_NOVEL_SUPPORT").map_or(true, |v| v != "0")
}

/// positions without a read that make a called allele uncertain (KIR_NOVEL_SUPPORT_MIN)
fn support_min() -> usize {
    std::env::var("KIR_NOVEL_SUPPORT_MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(2)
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

pub fn aa(c: &[u8]) -> u8 {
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

/// the 15-mers of a sequence as numbers, until f returns false
fn mers15(s: &[u8], mut f: impl FnMut(u32) -> bool) {
    let (mut v, mut l) = (0u32, 0);
    for &c in s {
        let c = match c { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => { l = 0; continue } };
        v = (v << 2 | c) & 0x3fff_ffff;
        l += 1;
        if l >= 15 && !f(v) {
            return;
        }
    }
}

#[derive(Default)]
struct Tally {
    depth: AHashMap<(usize, usize), usize>,
    /// (allele, cds position, variant) -> (reads, reads that fit only this allele)
    alt: AHashMap<(usize, usize, Vec<u8>), (usize, usize)>,
    /// from pairs that fit alleles of two genes equally: depth and (reads with the base)
    sdepth: AHashMap<(usize, usize), usize>,
    /// depth from clean reads that fit only this allele
    udepth: AHashMap<(usize, usize), usize>,
    salt: AHashMap<(usize, usize, Vec<u8>), usize>,
    /// sites of two alleles that the same place of a shared read gave: ((allele, position), (allele, position))
    slink: ahash::AHashSet<((usize, usize), (usize, usize))>,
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
    // only a pair with a base in an exon counts below: pairs without a 15-mer from an exon or its
    // surroundings (one read length) are not aligned (a third of the time, same result)
    let near: ahash::AHashSet<u32> = {
        let reach = pairs.iter().flat_map(|p| p.seq.iter().map(|s| s.len())).max().unwrap_or(0) + 40;
        let mut k = ahash::AHashSet::new();
        for (s, e) in seqs.iter().zip(&emap) {
            for x in e {
                let r = &s[x.0.saturating_sub(reach)..(x.1 + reach).min(s.len())];
                mers15(r, |v| { k.insert(v); true });
                mers15(&revcomp(r), |v| { k.insert(v); true });
            }
        }
        k
    };
    let t = pairs
        .par_chunks(2048)
        .map(|ch| {
            let mut t = Tally::default();
            for p in ch {
                let mut touches = false;
                for m in &p.seq {
                    mers15(m, |v| { touches |= near.contains(&v); !touches });
                }
                if !touches {
                    continue;
                }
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
                    // a pair that fits alleles of two genes equally says nothing about most sites,
                    // but a base that differs from all of them at the same place of the read is
                    // new for whichever gene the read is from (KIR2DS2 c.5C>T: exon 1 is the same
                    // in KIR2DL2 and KIR2DL3, 1 to 3 reads were left in 3 of 4 samples)
                    if shared() {
                        for m in 0..2 {
                            // per tied allele: places of the read (in read direction) with another base
                            let mut mm: Vec<(usize, Vec<(usize, Option<usize>, u8)>, bool)> = vec![];
                            for &a in &tied {
                                let Some(h) = best[a][m] else { continue };
                                let x = &hits[m][h];
                                let len = p.seq[m].len();
                                let (lc, rc) = if x.fwd { (x.q_st, len - x.q_en) } else { (len - x.q_en, x.q_st) };
                                let (lc, rc) = (if x.r_st <= 2 { 0 } else { lc }, if x.r_en + 2 >= seqs[a].len() { 0 } else { rc });
                                let clean = x.nm <= max_nm() && lc + rc <= 5 && x.ops.iter().all(|o| o.0 == b'=' || o.0 == b'X');
                                let qo: Vec<u8> = if x.fwd { p.seq[m].clone() } else { revcomp(&p.seq[m]) };
                                let cpos = |r: usize| emap[a].iter().find(|e| r >= e.0 && r < e.1).map(|e| e.2 + r - e.0);
                                let mut v = vec![];
                                if clean {
                                    for r in x.r_st..x.r_en {
                                        if let Some(c) = cpos(r) {
                                            *t.sdepth.entry((a, c)).or_default() += 1;
                                        }
                                    }
                                    let (mut i, mut j) = (if x.fwd { x.q_st } else { len - x.q_en }, x.r_st);
                                    for &(op, l) in &x.ops {
                                        for _ in 0..l as usize {
                                            if op == b'X' {
                                                v.push((if x.fwd { i } else { len - 1 - i }, cpos(j), qo[i]));
                                            }
                                            i += 1;
                                            j += 1;
                                        }
                                    }
                                }
                                mm.push((a, v, clean));
                            }
                            if mm.len() != tied.len() || mm.iter().any(|x| !x.2) {
                                continue;
                            }
                            for (a, v, _) in &mm {
                                for &(q, c, b) in v {
                                    let Some(c) = c else { continue };
                                    if mm.iter().all(|o| o.1.iter().any(|y| y.0 == q)) {
                                        *t.salt.entry((*a, c, vec![b])).or_default() += 1;
                                        for (a2, v2, _) in &mm {
                                            for &(q2, c2, _) in v2 {
                                                if let (true, Some(c2)) = (q2 == q && a2 != a, c2) {
                                                    t.slink.insert(((*a, c), (*a2, c2)));
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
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
                                if unique && clean {
                                    *t.udepth.entry((a, c)).or_default() += 1;
                                }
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
            for (k, v) in b.udepth {
                *a.udepth.entry(k).or_default() += v;
            }
            for (k, v) in b.sdepth {
                *a.sdepth.entry(k).or_default() += v;
            }
            for (k, v) in b.salt {
                *a.salt.entry(k).or_default() += v;
            }
            a.slink.extend(b.slink);
            for (k, v) in b.alt {
                let e = a.alt.entry(k).or_default();
                e.0 += v.0;
                e.1 += v.1;
            }
            a
        });
    let share = min_share();
    let mut keys: Vec<&(usize, usize, Vec<u8>)> = t.alt.keys().chain(t.salt.keys().filter(|k| !t.alt.contains_key(*k))).collect();
    keys.sort();
    let mut sites: Vec<(usize, usize, Vec<u8>, usize, usize, usize)> = keys
        .into_iter()
        .filter_map(|key| {
            let (a, c, v) = (&key.0, &key.1, &key.2);
            let (k, u) = t.alt.get(key).copied().unwrap_or((0, 0));
            let d = *t.depth.get(&(*a, *c)).unwrap_or(&0);
            // with the reads shared between two genes, counted only when they carry the base
            let (k, d) = match t.salt.get(key) {
                Some(&ks) => (k + ks, d + *t.sdepth.get(&(*a, *c)).unwrap_or(&0)),
                None => (k, d),
            };
            (k >= MIN_ALT && d >= min_depth() && k as f64 >= share * d as f64).then(|| (*a, *c, v.clone(), k, u, d))
        })
        .collect();
    sites.sort();
    // a site from reads shared between genes belongs to the gene whose own reads carry it too, when
    // the own reads of the other gene show its known base there; the two sites must come from the
    // same place of the same shared reads (KIR2DS2 c.5C>T was also put on
    // KIR2DL2 and KIR2DL3: development set: certain statements 1098 to 1087 without this rule, 1093 with it, certain but wrong 14 in both)
    if shared_own() {
        let own = |s: &(usize, usize, Vec<u8>, usize, usize, usize)| (t.alt.get(&(s.0, s.1, s.2.clone())).map_or(0, |x| x.0), *t.depth.get(&(s.0, s.1)).unwrap_or(&0));
        let is_shared = |s: &(usize, usize, Vec<u8>, usize, usize, usize)| t.salt.contains_key(&(s.0, s.1, s.2.clone()));
        let drop: Vec<bool> = sites
            .iter()
            .map(|s| {
                if std::env::var("KIR_NOVEL_DEBUG").map_or(false, |d| d == "shared") && is_shared(s) {
                    eprintln!("novshared\t{}\tc.{}\town {:?}\tall {} of {}", names[s.0], s.1 + 1, own(s), s.3, s.5);
                }
                is_shared(s) && own(s).0 == 0 && own(s).1 >= own_depth() && sites.iter().any(|o| group[o.0] != group[s.0] && is_shared(o) && o.2 == s.2 && t.slink.contains(&((s.0, s.1), (o.0, o.1))) && own(o).0 >= 1)
            })
            .collect();
        let mut i = 0;
        sites.retain(|_| {
            i += 1;
            !drop[i - 1]
        });
    }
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
    // a called allele whose own base at a coding position no read carries: where it differs from
    // every other called allele of its gene, the reads of its copy fit only it. None there while
    // the others are covered means the copy has the other base, and the call is not exact
    // (HG03041 KIR3DP1*077 next to *015: the copy is *003 with a new site, all reads at the two
    // sites of *077 fit *015)
    if support() {
        for a in 0..n {
            let ca = db.alleles[called[a]].cds.as_bytes();
            let others: Vec<usize> = (0..n).filter(|&b| b != a && group[b] == group[a]).collect();
            if others.is_empty() || others.iter().any(|&b| db.alleles[called[b]].cds.len() != ca.len()) {
                continue;
            }
            let mut bad: Vec<String> = vec![];
            for c in 0..ca.len() {
                if others.iter().any(|&b| db.alleles[called[b]].cds.as_bytes()[c] == ca[c]) {
                    continue;
                }
                let ud = *t.udepth.get(&(a, c)).unwrap_or(&0);
                let od = others.iter().map(|&b| *t.depth.get(&(b, c)).unwrap_or(&0)).max().unwrap_or(0);
                if ud == 0 && od >= min_depth() {
                    bad.push(format!("c.{} (no read with {}, {od} with another base)", c + 1, ca[c] as char));
                }
            }
            // one position alone was wrong more often than right (development set: 4 certain
            // statements lost, 1 of them wrong; check set 2 lost, none wrong)
            if bad.len() < support_min() {
                continue;
            }
            log(format!("unsupported {} {}", names[a], bad.join(", ")));
            for (ci, cp) in copies.iter().enumerate() {
                if cp.allele == names[a] {
                    out[ci].0 = Some("gene");
                    out[ci].1.extend(bad.iter().cloned());
                }
            }
        }
    }
    out
}
