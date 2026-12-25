//! Could a called copy hold a piece of another called gene instead? KIR genes take over short pieces
//! of each other (gene conversion). Such a copy has no base that the other genes lack, so its reads
//! look like theirs and neither the new sites (crate::novel) nor the words of the reads
//! (crate::spectrum) show it. Here every called copy is compared with itself carrying, in one place
//! of one exon, what another called copy has there, under the same mixture of all copies.
use crate::db::Db;
use crate::reads::Pair;
use crate::typing::Copy;
use ahash::{AHashMap, AHashSet};
use rayon::prelude::*;

/// differences of one exon taken over together, at most
const TRACT: usize = 8;
/// bases of the donor beside the exon
const SIDE: usize = 20;
/// every stretch of this length of a changed copy must be in some reads
const WORD: usize = 31;
/// bases before the first and behind the last exon
const FLANK: usize = 600;
const FAR: usize = 40;
/// what the words around the place may say against the change for it to be looked at with all pairs
const FIRST: f64 = -4.0;

/// a copy that explains the reads better with a piece of another called copy in one exon
/// log-likelihood a change must gain, and what the words must say (exon 1, others)
const GAIN: f64 = 8.0;
const FIRST_SHORT: f64 = 4.0;
const FIRST_LONG: f64 = -1.6;
/// score of an exchange from which on the called pair is not certain
const SWAP: f64 = -1.0;
/// the same when the reads show that one of the two copies is a new sequence: only the name of the
/// other one is asked
const BESIDE: f64 = -3.0;
/// and when one of them is certain only as a gene: of 87 such copies of the known samples 27 were new.
/// The exchange then has to be at least as likely as the call (HG01526, HG00260: a common KIR3DP1
/// next to a new one, called as another common one)
const BESIDE_OPEN: f64 = 0.0;

pub struct Change {
    /// the changed exon with FAR bases on each side
    pub around: Vec<u8>,
    /// the copy that gains most first, then the copies that could carry the piece in its place
    pub copies: Vec<usize>,
    /// log-likelihood of the changed copy minus that of the called one
    pub gain: f64,
    /// how much better the changed copy explains single pairs than every called copy does (log-likelihood,
    /// summed over the pairs with more than one difference in between)
    pub link: f64,
    /// what the words around the place say (see FIRST)
    pub first: f64,
    pub exon: u32,
    pub what: String,
    /// the protein stays the same
    pub silent: bool,
    /// the changed exon
    pub seq: Vec<u8>,
}

/// differences of two sequences as (start, end in a, start, end in b), by unit-cost alignment of the
/// whole of a to any part of b
fn diffs(a: &[u8], b: &[u8]) -> Vec<(usize, usize, usize, usize)> {
    let (n, m) = (a.len(), b.len());
    let mut d = vec![0u32; (n + 1) * (m + 1)];
    let at = |i: usize, j: usize| i * (m + 1) + j;
    for i in 0..=n {
        for j in 0..=m {
            d[at(i, j)] = if i == 0 { 0 } else if j == 0 { i as u32 } else { (d[at(i - 1, j - 1)] + (a[i - 1] != b[j - 1]) as u32).min(d[at(i - 1, j)] + 1).min(d[at(i, j - 1)] + 1) };
        }
    }
    let (mut i, mut j) = (n, (0..=m).min_by_key(|&j| d[at(n, j)]).unwrap());
    let mut v: Vec<(usize, usize, usize, usize)> = vec![];
    while i > 0 {
        let c = d[at(i, j)];
        let (pi, pj, same) = if i > 0 && j > 0 && c == d[at(i - 1, j - 1)] + (a[i - 1] != b[j - 1]) as u32 { (i - 1, j - 1, a[i - 1] == b[j - 1]) } else if i > 0 && c == d[at(i - 1, j)] + 1 { (i - 1, j, false) } else { (i, j - 1, false) };
        if !same {
            match v.last_mut() {
                Some(l) if l.0 == i && l.2 == j => (l.0, l.2) = (pi, pj),
                _ => v.push((pi, i, pj, j)),
            }
        }
        (i, j) = (pi, pj);
    }
    v.reverse();
    v
}

/// The changes and exchanges that count (KIR_CONVERT=0, KIR_SWAP=0 switch them off, as does a database
/// without the haplotype panel).
///
/// Exon 1 has 34 bases and its introns differ little between the genes, so uneven depth looks like an
/// exchange there: a change of it needs the words of the reads as well.
pub fn check(db: &Db, pairs: &[Pair], ty: &crate::typing::Typing, depth: f64, log: &dyn Fn(String)) -> (Vec<Change>, Vec<Swap>) {
    let on = |k: &str| db.rev > 0 && std::env::var(k).map_or(true, |v| v != "0");
    if ty.copies.is_empty() || !on("KIR_CONVERT") && !on("KIR_SWAP") {
        return (vec![], vec![]);
    }
    let debug = std::env::var("KIR_CONVERT_DEBUG").is_ok();
    let (lam, iw) = crate::typing::weights(db);
    let (mut c, mut s) = changes(db, pairs, &ty.copies, &ty.paths, depth, iw, lam, if debug { 3.0 } else { GAIN }, log);
    if debug {
        for d in &c {
            let n: Vec<String> = d.copies.iter().map(|&c| format!("{}={}={}", c, ty.copies[c].allele, ty.copies[c].cap.unwrap_or("-"))).collect();
            eprintln!("CV\t{}\t{:.1}\t{:.1}\t{}\t{}\t[{:.1}] {}\t{}", n.join(","), d.gain, d.link, if d.silent { "silent" } else { "protein" }, d.exon, d.first, d.what, String::from_utf8_lossy(&d.seq));
        }
        for x in s.iter().filter(|x| x.beside[0].max(x.beside[1]) > -12.0) {
            eprintln!("SB\t{}={}\t{}={}\t{:.1}\t{:.1}\t{:.1}\t{}", x.copies[0], ty.copies[x.copies[0]].allele, x.copies[1], ty.copies[x.copies[1]].allele, x.score, x.beside[0], x.beside[1], x.names.join(","));
        }
        for x in s.iter().filter(|x| x.score > -5.0) {
            eprintln!("SW\t{}={}\t{}={}\t{:.1}\t{}", x.copies[0], ty.copies[x.copies[0]].allele, x.copies[1], ty.copies[x.copies[1]].allele, x.score, x.what);
        }
    }
    c.retain(|d| on("KIR_CONVERT") && d.gain > GAIN && d.first > if d.exon == 1 { FIRST_SHORT } else { FIRST_LONG });
    if !on("KIR_SWAP_NEW") {
        s.iter_mut().for_each(|x| x.beside = [f64::MIN; 2]);
    }
    // the best exchange of two copies is enough, but any may take the name from a copy beside a new one
    let mut seen = AHashSet::new();
    s.retain(|x| on("KIR_SWAP") && (x.score > SWAP && seen.insert(x.copies) || x.beside[0].max(x.beside[1]) > BESIDE));
    (c, s)
}

fn changes(db: &Db, pairs: &[Pair], copies: &[Copy], paths: &[Vec<(usize, f64)>], depth: f64, iw: f64, lam: f64, least: f64, log: &dyn Fn(String)) -> (Vec<Change>, Vec<Swap>) {
    let one = depth / 2.0;
    let at: AHashMap<&str, usize> = db.alleles.iter().enumerate().map(|(i, a)| (a.name.as_str(), i)).collect();
    // the longest flanks of every gene
    let mut flanks: AHashMap<&str, (&[u8], &[u8])> = AHashMap::new();
    for a in &db.alleles {
        let (seq, ex, fi) = a.alt.as_ref().map_or((&a.seq, &a.exons, &a.filled), |x| (&x.seq, &x.exons, &x.filled));
        let all = || ex.iter().chain(fi.iter());
        if let (Some(from), Some(to)) = (all().map(|x| x.1).min(), all().map(|x| x.2).max()) {
            let f = flanks.entry(a.gene.as_str()).or_insert((&[], &[]));
            if from > f.0.len() { f.0 = &seq.as_bytes()[..from] }
            if seq.len() - to > f.1.len() { f.1 = &seq.as_bytes()[to..] }
        }
    }
    // body, exons (number, start, end) without pseudo-exons, the same masked
    type Body = (Vec<u8>, Vec<(u32, usize, usize)>);
    let body: Vec<Option<Body>> = copies
        .iter()
        .map(|c| {
            let a = &db.alleles[*at.get(c.allele.as_str())?];
            let (seq, ex, fi) = a.alt.as_ref().map_or((&a.seq, &a.exons, &a.filled), |x| (&x.seq, &x.exons, &x.filled));
            let mut e: Vec<(u32, usize, usize)> = ex.iter().chain(fi.iter()).copied().collect();
            e.sort_unstable();
            // with the flanks of the gene: exon 9 of KIR2DL4 and KIR2DL5 goes on where the other genes have
            // no exon any more, and their reads from there must not look like reads of a changed copy
            let (from, to) = (e.iter().map(|x| x.1).min()?, e.iter().map(|x| x.2).max()?);
            let (l, r) = flanks.get(a.gene.as_str()).copied().unwrap_or((&[], &[]));
            let own = (&seq.as_bytes()[..from], &seq.as_bytes()[to..]);
            let l = if own.0.len() >= l.len() { own.0 } else { l };
            let r = if own.1.len() >= r.len() { own.1 } else { r };
            let l = &l[l.len().saturating_sub(FLANK)..];
            let st = from as i64 - l.len() as i64;
            let mut s = l.to_vec();
            s.extend_from_slice(&seq.as_bytes()[from..to]);
            s.extend_from_slice(&r[..r.len().min(FLANK)]);
            Some((s, e.iter().filter(|x| !(x.0 == 3 && crate::spectrum::pseudo(&a.gene))).map(|x| (x.0, (x.1 as i64 - st) as usize, (x.2 as i64 - st) as usize)).collect()))
        })
        .collect();
    let mask = |b: &Body| -> Vec<u8> {
        let mut m = vec![b'N'; b.0.len()];
        for e in &b.1 {
            m[e.1..e.2].copy_from_slice(&b.0[e.1..e.2]);
        }
        m
    };
    let mut words: AHashMap<u64, u32> = AHashMap::new();
    {
        let mut v: Vec<u64> = pairs.par_iter().flat_map_iter(|p| {
            let mut v = vec![];
            for m in &p.seq {
                crate::spectrum::words::<WORD>(m, |_, k| v.push(k));
                crate::spectrum::words::<WORD>(&crate::spectrum::revcomp(m), |_, k| v.push(k));
            }
            v
        }).collect();
        v.par_sort_unstable();
        // a word of a single read is most often a read error
        for x in v.chunk_by(|a, b| a == b).filter(|x| x.len() > 1) {
            words.insert(x[0], x.len() as u32);
        }
    }
    // how many called copies have a word
    let mut has: AHashMap<u64, u32> = AHashMap::new();
    for b in body.iter().flatten() {
        let mut v: AHashSet<u64> = AHashSet::new();
        crate::spectrum::words::<WORD>(&b.0, |_, k| { v.insert(k); });
        for k in v {
            *has.entry(k).or_default() += 1;
        }
    }
    // a first look at the words around the place alone: log-likelihood of `add` copies more of them
    let score = |s: &[u8], add: f64| -> f64 {
        let (mut t, mut n) = (0.0, 0);
        crate::spectrum::words::<WORD>(s, |_, k| {
            let h = has.get(&k).copied().unwrap_or(0) as f64;
            t += words.get(&k).copied().unwrap_or(0) as f64 * (((h + add).max(0.0) + 0.02) / (h + 0.02)).ln() - add * one;
            n += 1;
        });
        t / n.max(1) as f64
    };
    let mut seqs: Vec<Body> = body.iter().map(|b| b.clone().unwrap_or_default()).collect();
    let n = seqs.len();
    // (copy, exon, what)
    let mut from: Vec<(usize, u32, String, f64)> = vec![];
    let places: Vec<(usize, &Body, &(u32, usize, usize))> = body.iter().enumerate().filter_map(|(c, b)| Some((c, b.as_ref()?))).flat_map(|(c, b)| b.1.iter().map(move |e| (c, b, e))).collect();
    let found: Vec<Vec<((usize, u32, String, f64), Body)>> = places
        .into_par_iter()
        .map(|(c, b, e)| {
            let mut out = vec![];
            let mine = &b.0[e.1..e.2];
            let mut seen: AHashSet<Vec<u8>> = AHashSet::new();
            seen.insert(mine.to_vec());
            let mut done: AHashSet<&[u8]> = AHashSet::new();
            for (o, x) in body.iter().enumerate() {
                let Some(x) = x else { continue };
                let Some(f) = x.1.iter().find(|f| f.0 == e.0) else { continue };
                // what lies behind the last exon of the donor can be coding here (exon 9 of KIR2DL4 is
                // 90 bases longer than that of KIR3DL1)
                let other = &x.0[f.1.saturating_sub(SIDE)..(f.1 + mine.len().max(f.2 - f.1) + SIDE).min(x.0.len())];
                if o == c || !done.insert(other) {
                    continue;
                }
                let d = diffs(mine, other);
                if d.len() * 6 > mine.len() + 6 {
                    continue;
                }
                for i in 0..d.len() {
                    for j in i..d.len().min(i + TRACT) {
                        let mut s = mine[..d[i].0].to_vec();
                        s.extend_from_slice(&other[d[i].2..d[j].3]);
                        s.extend_from_slice(&mine[d[j].1..]);
                        if !seen.insert(s.clone()) {
                            continue;
                        }
                        let mut w = b.0[..e.1].to_vec();
                        // seen in the reads, with the bases beside it
                        let mut near = b.0[(e.1 + d[i].0).saturating_sub(WORD - 1)..e.1 + d[i].0].to_vec();
                        near.extend_from_slice(&other[d[i].2..d[j].3]);
                        near.extend_from_slice(&b.0[e.1 + d[j].1..(e.1 + d[j].1 + WORD - 1).min(b.0.len())]);
                        let mut low = u32::MAX;
                        crate::spectrum::words::<WORD>(&near, |_, k| low = low.min(words.get(&k).copied().unwrap_or(0)));
                        if low < 4 || (low as f64) < 0.2 * one {
                            continue;
                        }
                        let old = &b.0[(e.1 + d[i].0).saturating_sub(WORD - 1)..(e.1 + d[j].1 + WORD - 1).min(b.0.len())];
                        let first = score(old, -1.0) + score(&near, 1.0);
                        if first < FIRST {
                            continue;
                        }
                        w.extend_from_slice(&s);
                        w.extend_from_slice(&b.0[e.2..]);
                        let shift = |p: usize| if p >= e.2 { p - (e.2 - e.1) + s.len() } else { p };
                        let ex = b.1.iter().map(|q| if q.0 == e.0 { (q.0, q.1, q.1 + s.len()) } else { (q.0, shift(q.1), shift(q.2)) }).collect();
                        out.push(((c, e.0, format!("exon {} bases {} to {} as in {}", e.0, d[i].0 + 1, d[j].1.max(d[i].0 + 1), copies[o].allele), first), (w, ex)));
                    }
                }
            }
            out
        })
        .collect();
    for (f, s) in found.into_iter().flatten() {
        from.push(f);
        seqs.push(s);
    }
    // pairs of the called copies
    let mates: Vec<[&[u8]; 2]> = pairs.iter().map(|p| [p.seq[0].as_slice(), p.seq[1].as_slice()]).collect();
    // the called copies: mates without alignment and the factor from the introns, on the path the
    // typing found where the pair belongs to the gene, else on the called entry
    let full: Vec<Vec<u8>> = seqs[..n].iter().map(|b| b.0.clone()).collect();
    let f = crate::typing::rows_of(&mates, &full, false, true);
    let ex: Vec<Vec<u8>> = seqs[..n].iter().map(mask).collect();
    let near = 3;
    let keep: Vec<usize> = (0..pairs.len()).filter(|&r| f[r].iter().any(|&v| v / 999 < 2 && v % 999 <= near + 7)).collect();
    let km: Vec<[&[u8]; 2]> = keep.iter().map(|&r| mates[r]).collect();
    let f: Vec<&Vec<u16>> = keep.iter().map(|&r| &f[r]).collect();
    let path: Vec<AHashMap<usize, f64>> = paths.iter().map(|v| v.iter().copied().collect()).collect();
    let x = crate::typing::rows_of(&km, &ex, true, true);
    let q: Vec<Vec<f64>> = (0..keep.len()).into_par_iter().map(|r| {
        let (f, x) = crate::typing::costs(f[r], &x[r], true);
        (0..n).map(|c| if f[c] == u16::MAX { 0.0 } else { (-lam * iw * (f[c] - x[c].min(f[c])) as f64).exp().max(path[c].get(&keep[r]).copied().unwrap_or(0.0)) }).collect()
    }).collect();
    // probability of every pair under the copy `of` with the exons of `seqs`
    let cost = |seqs: &[Body], of: &[usize]| -> Vec<Vec<f64>> {
        // with the called copies in front: what a mate without alignment costs depends on the row
        let ex: Vec<Vec<u8>> = ex.iter().cloned().chain(seqs.iter().map(mask)).collect();
        let x = crate::typing::rows_of(&km, &ex, true, true);
        x.par_iter().enumerate().map(|(r, x)| {
            let row: Vec<u16> = (0..n).chain(of.iter().copied()).map(|c| f[r][c]).collect();
            let (_, x) = crate::typing::costs(&row, x, true);
            x[n..].iter().zip(of).map(|(&x, &c)| (-lam * x as f64).exp() * q[r][c]).collect()
        }).collect()
    };
    let of: Vec<usize> = (0..n).chain(from.iter().map(|x| x.0)).collect();
    let p = cost(&seqs, &of);
    let floor = (-lam * crate::typing::floor_ed()).exp();
    let links: Vec<f64> = (0..from.len())
        .into_par_iter()
        .map(|v| p.iter().filter(|r| !r.is_empty()).map(|r| (r[n + v].max(floor) / r[..n].iter().fold(floor, |a, &b| a.max(b))).ln()).filter(|&x| x > 4.0).sum())
        .collect();
    let sw = swaps(db, copies, &body.iter().map(|b| b.clone().unwrap_or_default()).collect::<Vec<_>>(), &p, floor, &cost);
    log(format!("{} changed copies against {} pairs", from.len(), keep.len()));
    let cds = |b: &Body| -> Vec<u8> { b.1.iter().flat_map(|e| b.0[e.1..e.2].iter().copied()).collect() };
    let now: Vec<Vec<u8>> = seqs[..n].iter().map(cds).collect();
    // the best change is made, then the next is sought with it in place: a new sequence of one copy
    // makes the same piece look good in every copy whose reads it takes
    let rows: Vec<&Vec<f64>> = p.iter().filter(|r| !r.is_empty()).collect();
    let mut e: Vec<f64> = rows.iter().map(|r| r[..n].iter().sum::<f64>() + floor).collect();
    let mut cur: Vec<usize> = (0..n).collect();
    let gains = |e: &[f64], cur: &[usize]| -> Vec<f64> {
        (0..from.len()).into_par_iter().map(|v| {
            let c = cur[from[v].0];
            if c >= n { return f64::MIN; }
            crate::typing::sum_ln(rows.len(), |k| (e[k] - rows[k][c] + rows[k][n + v]).max(floor) / e[k])
        }).collect()
    };
    let mut g = gains(&e, &cur);
    let mut out: Vec<Change> = vec![];
    while let Some(v) = (0..from.len()).filter(|&v| g[v] > least).max_by(|&a, &b| g[a].partial_cmp(&g[b]).unwrap().then(b.cmp(&a))) {
        let c = from[v].0;
        for (k, r) in rows.iter().enumerate() {
            e[k] = (e[k] - r[cur[c]] + r[n + v]).max(floor);
        }
        cur[c] = n + v;
        let after = gains(&e, &cur);
        let mut copies = vec![c];
        for w in 0..from.len() {
            let o = from[w].0;
            if g[w] > g[v] - crate::typing::margin() && after[w] <= least && now[o] != now[c] && !copies.contains(&o) {
                copies.push(o);
            }
        }
        let new = cds(&seqs[n + v]);
        let silent = new.len() == now[c].len() && new.chunks(3).zip(now[c].chunks(3)).all(|(a, b)| a == b || a.len() == 3 && crate::novel::aa(a) == crate::novel::aa(b));
        let x = seqs[n + v].1.iter().find(|x| x.0 == from[v].1).unwrap();
        out.push(Change { around: seqs[n + v].0[x.1.saturating_sub(FAR)..(x.2 + FAR).min(seqs[n + v].0.len())].to_vec(), copies, gain: g[v], link: links[v], first: from[v].3, exon: from[v].1, what: from[v].2.clone(), silent, seq: seqs[n + v].0[x.1..x.2].to_vec() });
        g = after;
    }
    (out, sw)
}

/// Two copies of one gene with different coding sequences that are both known to IPD-KIR but on none of the
/// haplotypes of the panel (KIR_RARE_PAIR=0 switches the check off). Two such sequences in one sample are
/// less likely than a common one next to a new one that the reads cannot tell from them: of 9 such pairs
/// in 403 samples 2 were wrong with certainty in both copies (NA19083 KIR2DL4*013 and *00603, truth
/// *00102 and a new one; NA19091 KIR3DL3), against 1 in 400 of all other certain calls.
pub fn rare_pairs(db: &Db, copies: &[Copy]) -> Vec<[usize; 2]> {
    if db.rev == 0 || std::env::var("KIR_RARE_PAIR").map_or(false, |v| v == "0") {
        return vec![];
    }
    let seen: AHashSet<(&str, &str)> = db.alleles.iter().filter(|a| a.panel.as_ref().map_or(false, |p| !p.src.is_empty())).map(|a| (crate::db::cn_group(&a.gene), a.cds.as_str())).collect();
    let cds: Vec<Option<&str>> = copies.iter().map(|c| db.alleles.iter().find(|a| a.name == c.allele).map(|a| a.cds.as_str())).collect();
    let rare = |i: usize| cds[i].map_or(false, |s| !seen.contains(&(copies[i].group.as_str(), s)));
    let mut v = vec![];
    for i in 0..copies.len() {
        for j in i + 1..copies.len() {
            if copies[i].group == copies[j].group && cds[i] != cds[j] && rare(i) && rare(j) {
                v.push([i, j]);
            }
        }
    }
    v
}

/// two copies of one gene that explain the reads as well with a run of their differences exchanged
pub struct Swap {
    pub copies: [usize; 2],
    /// log-likelihood of the exchanged copies minus that of the called ones, with the frequencies
    pub score: f64,
    /// the same if the first (the second) called copy is a new sequence anyway: its name and the rarity
    /// of new sequences then count no more
    pub beside: [f64; 2],
    /// known names of the exchanged coding sequences
    pub names: Vec<String>,
    pub what: String,
}

impl Swap {
    /// does it count, given which copies are new sequences by their reads and which are certain only as
    /// a gene
    pub fn counts(&self, new: [bool; 2], open: [bool; 2]) -> bool {
        self.score > SWAP || new[0] != new[1] && self.beside[new[1] as usize] > BESIDE || open[0] != open[1] && self.beside[open[1] as usize] > BESIDE_OPEN
    }
}

/// The joint search over two copies knows only sequences of the database, so it cannot see that a
/// common sequence and a new one explain the reads as well as the two called ones: a new sequence
/// counts here as one of 10,000. Only exchanges with a new sequence are returned.
fn swaps(db: &Db, copies: &[Copy], body: &[(Vec<u8>, Vec<(u32, usize, usize)>)], p: &[Vec<f64>], floor: f64, cost: &dyn Fn(&[(Vec<u8>, Vec<(u32, usize, usize)>)], &[usize]) -> Vec<Vec<f64>>) -> Vec<Swap> {
    let mut res: Vec<Swap> = vec![];
    const NEW: f64 = 1e-4;
    let n = body.len();
    let mut count: AHashMap<(&str, &str), usize> = AHashMap::new();
    let mut total: AHashMap<&str, usize> = AHashMap::new();
    let mut name: AHashMap<(&str, &str), &str> = AHashMap::new();
    for a in &db.alleles {
        let g = crate::db::cn_group(&a.gene);
        name.entry((g, a.cds.as_str())).or_insert(a.name.as_str());
        if let Some(p) = &a.panel {
            *count.entry((g, a.cds.as_str())).or_default() += p.src.len();
            *total.entry(g).or_default() += p.src.len();
        }
    }
    let cds = |b: &(Vec<u8>, Vec<(u32, usize, usize)>)| -> String { b.1.iter().map(|e| std::str::from_utf8(&b.0[e.1..e.2]).unwrap()).collect() };
    for i in 0..n {
        for j in i + 1..n {
            if copies[i].group != copies[j].group || body[i].0.is_empty() || body[j].0.is_empty() {
                continue;
            }
            // differences: (exon of i, exon of j, d)
            let mut v: Vec<(usize, usize, (usize, usize, usize, usize))> = vec![];
            for (x, e) in body[i].1.iter().enumerate() {
                if let Some(y) = body[j].1.iter().position(|f| f.0 == e.0) {
                    let f = body[j].1[y];
                    let (a, b) = (&body[i].0[e.1..e.2], &body[j].0[f.1..f.2]);
                    if a != b {
                        v.extend(diffs(a, b).into_iter().map(|d| (x, y, d)));
                    }
                }
            }
            if v.len() < 2 {
                continue;
            }
            let g = copies[i].group.as_str();
            let share = |c: &str| -> f64 {
                match count.get(&(g, c)) {
                    Some(&k) => (k as f64 + 0.5) / total[g] as f64,
                    None if name.contains_key(&(g, c)) => 0.5 / total.get(g).copied().unwrap_or(1) as f64,
                    None => NEW,
                }
            };
            // a called entry is known, also where its exons were completed
            let known_share = |c: &str| share(c).max(0.5 / total.get(g).copied().unwrap_or(1) as f64);
            let mut seqs = vec![];
            let mut what = vec![];
            let now = (cds(&body[i]), cds(&body[j]));
            for a in 0..v.len() {
                for b in a..v.len() {
                    if b - a + 1 == v.len() || (a > 0 && b + 1 < v.len() && b - a >= TRACT) {
                        continue;
                    }
                    let make = |me: usize, ot: usize| -> (Vec<u8>, Vec<(u32, usize, usize)>) {
                        let (mut s, mut ex) = (body[me].0.clone(), body[me].1.clone());
                        for &(x, y, d) in v[a..=b].iter().rev() {
                            let (em, eo) = if me == i { (x, y) } else { (y, x) };
                            let (dm, dq) = if me == i { ((d.0, d.1), (d.2, d.3)) } else { ((d.2, d.3), (d.0, d.1)) };
                            let o = &body[ot].0[body[ot].1[eo].1..][dq.0..dq.1];
                            let st = body[me].1[em].1;
                            s.splice(st + dm.0..st + dm.1, o.iter().copied());
                            let by = (dq.1 - dq.0) as i64 - (dm.1 - dm.0) as i64;
                            for (k, e) in ex.iter_mut().enumerate() {
                                if k == em {
                                    e.2 = (e.2 as i64 + by) as usize;
                                } else if k > em {
                                    e.1 = (e.1 as i64 + by) as usize;
                                    e.2 = (e.2 as i64 + by) as usize;
                                }
                            }
                        }
                        (s, ex)
                    };
                    let (s1, s2) = (make(i, j), make(j, i));
                    what.push((a, b, cds(&s1), cds(&s2)));
                    seqs.push(s1);
                    seqs.push(s2);
                }
            }
            if seqs.is_empty() {
                continue;
            }
            let q = cost(&seqs, &(0..seqs.len()).map(|k| if k % 2 == 0 { i } else { j }).collect::<Vec<_>>());
            for (k, w) in what.iter().enumerate() {
                let known: Vec<String> = [&w.2, &w.3].iter().filter_map(|c| name.get(&(g, c.as_str()))).map(|x| x.to_string()).collect();
                if known.len() > 1 {
                    continue;
                }
                let gain: f64 = p.iter().zip(&q).filter(|(r, _)| !r.is_empty()).map(|(r, q)| {
                    let e: f64 = r[..n].iter().sum::<f64>() + floor;
                    let (x, y) = if q.is_empty() { (0.0, 0.0) } else { (q[2 * k], q[2 * k + 1]) };
                    ((e - r[i] - r[j] + x + y).max(floor) / e).ln()
                }).sum();
                let score = gain + (share(&w.2) * share(&w.3) / known_share(&now.0) / known_share(&now.1)).ln();
                let beside = [&now.0, &now.1].map(|c| score + (known_share(c) / NEW).ln());
                res.push(Swap { copies: [i, j], score, beside, what: format!("{} and a new sequence explain the reads as well as {} and {}", known.first().map_or("another", |x| x.as_str()), copies[i].allele, copies[j].allele), names: known });
            }
        }
    }
    res.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap().then(a.copies.cmp(&b.copies)).then(a.what.cmp(&b.what)));
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db::Allele;

    fn dna(n: usize, mut x: u64) -> Vec<u8> {
        (0..n).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 60) as usize & 3] }).collect()
    }

    /// other base at every place of `at`
    fn with(s: &[u8], at: &[usize]) -> Vec<u8> {
        let mut s = s.to_vec();
        for &i in at {
            s[i] = match s[i] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
        }
        s
    }

    /// one exon (number 4) of 180 bases in 780
    fn allele(name: &str, s: &[u8]) -> Allele {
        let seq = String::from_utf8(s.to_vec()).unwrap();
        Allele { name: name.into(), gene: name.split('*').next().unwrap().into(), cds: seq[300..480].into(), exons: vec![(4, 300, 480)], seq, genomic: true, backbone: None, filled: vec![], partial: false, alt: None, panel: None }
    }

    fn reads(s: &[u8]) -> Vec<Pair> {
        (0..s.len() - 300).step_by(4).map(|i| Pair { name: i.to_string(), seq: [s[i..i + 100].to_vec(), crate::spectrum::revcomp(&s[i + 200..i + 300])], qual: [vec![b'I'; 100], vec![b'I'; 100]] }).collect()
    }

    fn typing(v: &[&str]) -> crate::typing::Typing {
        let copy = |n: &&str| Copy { group: n.split('*').next().unwrap().into(), allele: n.to_string(), equal: vec![], close: vec![], novel: vec![], cap: None };
        crate::typing::Typing { copies: v.iter().map(copy).collect(), pairs_used: 0, paths: vec![vec![]; v.len()] }
    }

    /// two different sequences that no haplotype of the panel has, not one of them or twice the same
    #[test]
    fn two_rare_copies() {
        let s = dna(780, 3);
        let mut al: Vec<Allele> = (0..3).map(|i| allele(&format!("KIR2DL4*00{i}"), &with(&s, &[310 + i]))).collect();
        al.push(Allele { name: "KIR2DL4*000~7".into(), panel: Some(crate::panel::Entry { show: "KIR2DL4*000".into(), dist: 0, same_protein: true, src: vec!["S.h1".into()] }), ..al[0].clone() });
        let db = Db { schema: String::new(), release: String::new(), genes: vec![], alleles: al, cn_groups: vec!["KIR2DL4".into()], cn_kmers: vec![], flank_kmers: vec![], cn_shared: vec![], rev: 1 };
        let copy = |n: &str| Copy { group: "KIR2DL4".into(), allele: n.into(), equal: vec![], close: vec![], novel: vec![], cap: None };
        let pairs = |v: &[&str]| rare_pairs(&db, &v.iter().map(|n| copy(n)).collect::<Vec<_>>());
        assert_eq!(pairs(&["KIR2DL4*001", "KIR2DL4*000", "KIR2DL4*002"]), vec![[0, 2]]);
        assert!(pairs(&["KIR2DL4*001", "KIR2DL4*000~7"]).is_empty() && pairs(&["KIR2DL4*001", "KIR2DL4*001"]).is_empty());
    }

    /// an exchange that is too rare for two known copies counts beside a new one
    #[test]
    fn exchange_beside_a_new_copy() {
        let x = Swap { copies: [0, 1], score: -3.1, beside: [-0.7, 0.4], names: vec![], what: String::new() };
        let no = [false, false];
        assert!(!x.counts(no, no) && !x.counts([true, true], [true, true]));
        assert!(x.counts([true, false], no) && x.counts([false, true], no));
        assert!(!x.counts(no, [true, false]) && x.counts(no, [false, true]));
        assert!(Swap { score: -0.5, ..x }.counts(no, no));
    }

    #[test]
    fn differences() {
        assert_eq!(diffs(b"ACGTACGT", b"ACGTACGT"), []);
        assert_eq!(diffs(b"ACGTACGT", b"ACGAACGT"), [(3, 4, 3, 4)]);
        // the whole of the first in a part of the second, and a missing base
        assert_eq!(diffs(b"CCATTGAC", b"GGGCCATTGACTTT"), []);
        assert_eq!(diffs(b"CCATTGAC", b"GGCCATGACTT").len(), 1);
    }

    #[test]
    fn piece_of_another_gene() {
        let a = dna(780, 11);
        // the other gene: introns 3 % apart, three bases in the exon
        let b = with(&a, &[20, 60, 100, 140, 180, 220, 260, 330, 390, 450, 500, 540, 580, 620, 660, 700, 740]);
        let db = Db { schema: String::new(), release: String::new(), genes: vec![], alleles: vec![allele("KIR2DS1*001", &a), allele("KIR2DS5*001", &b)], cn_groups: vec![], cn_kmers: vec![], flank_kmers: vec![], cn_shared: vec![], rev: 1 };
        let ty = typing(&["KIR2DS1*001", "KIR2DS5*001"]);
        let run = |v: &[&[u8]]| check(&db, &v.iter().flat_map(|s| reads(s)).collect::<Vec<_>>(), &ty, 30.0, &|_| {}).0;
        assert!(run(&[&a, &b]).is_empty());
        // the first gene with the middle base of the second
        let c = with(&a, &[390]);
        let v = run(&[&c, &b]);
        assert_eq!(v.len(), 1);
        assert_eq!((v[0].copies.as_slice(), v[0].exon), ([0].as_slice(), 4));
        assert_eq!(v[0].seq, &c[300..480]);
        assert!(v[0].what.starts_with("exon 4 bases 91 to 91 as in KIR2DS5*001"), "{}", v[0].what);
        // a database of version 1.0 is typed as before
        let old = Db { rev: 0, ..db };
        assert!(check(&old, &reads(&c), &ty, 30.0, &|_| {}).0.is_empty());
    }
}
