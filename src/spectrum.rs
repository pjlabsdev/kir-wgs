//! Do the called copies together explain the reads? A check on the coding sequences that needs no
//! alignment and no decision which copy a read is from: the 21-mers of the called sequences of all
//! genes against those of the reads.
//!
//! - missing: a stretch of an exon whose 21-mers no read has, though their copies must give reads. The
//!   call has a base there that the sample does not (HG00253: KIR3DP1*00501 called with certainty,
//!   none of the 14 21-mers over c.443 in the reads).
//! - extra: a change between two called 21-mers of one exon that several reads carry alike and no
//!   called sequence has, insertions and deletions included (NA19043: four bases more in exon 8 of
//!   KIR2DL3). It belongs to one of the copies that have both 21-mers; when none of them is already
//!   known to be new, none of their names is certain beyond the gene.
//!
//! A change that crate::convert already gave to a copy is not looked for again.
//!
//! KIR_SPECTRUM=0 switches the check off.
use crate::db::Db;
use crate::reads::Pair;
use crate::typing::Copy;
use ahash::{AHashMap, AHashSet};
use rayon::prelude::*;

const K: usize = 21;
/// for sequences that no read has: longer, as the genes are so alike that 21-mers around a difference
/// are often there in another gene (KIR2DL4*023, c.589)
const LONG: usize = 31;
/// words in a row without reads
const RUN: usize = 8;
/// reads that carry the same change, and their share of what one copy gives
const MIN: usize = 4;
const SHARE: f64 = 0.25;
/// the same where the change can belong to several genes (HG02735: 5 reads, one of 5 copies, and all
/// five calls are right)
const SHARE_GENES: f64 = 0.5;
/// reads one copy must give before their absence rules a sequence out
const SURE: f64 = 8.0;
/// bases of the introns beside an exon
const EDGE: usize = 30;

fn mers(s: &[u8], f: impl FnMut(usize, u64)) {
    words::<K>(s, f)
}

pub fn words<const K: usize>(s: &[u8], mut f: impl FnMut(usize, u64)) {
    let mask: u64 = (1 << (2 * K)) - 1;
    let (mut v, mut l) = (0u64, 0);
    for (i, &c) in s.iter().enumerate() {
        let c = match c {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                l = 0;
                continue;
            }
        };
        v = (v << 2 | c) & mask;
        l += 1;
        if l >= K {
            f(i + 1 - K, v);
        }
    }
}

/// 21-mers and 31-mers in one: (place, length, word), the 31-mers with the highest bit set. The short
/// ones see a difference near the end of an exon, the long ones one that another gene has as well
fn both(s: &[u8], mut f: impl FnMut(usize, usize, u64)) {
    mers(s, |p, k| f(p, K, k));
    words::<LONG>(s, |p, k| f(p, LONG, k | 1 << 63));
}

/// the longest run of words without reads: (words, first base, base behind the last)
fn gap(s: &[u8], few: impl Fn(u64) -> bool) -> (usize, usize, usize) {
    let (mut run, mut len, mut worst) = (0, 0, (0, 0, 0));
    both(s, |p, n, k| {
        if n != len {
            (run, len) = (0, n);
        }
        run = if few(k) { run + 1 } else { 0 };
        if run > worst.0 {
            worst = (run, p + 1 - run, p + n);
        }
    });
    worst
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N' }).collect()
}

/// coding sequences of the database that the reads rule out, by allele: a stretch of an exon without
/// a single read, though one copy would give `one` of them. The mixture model alone sees only that
/// half of the reads should have looked otherwise, which is within the margin where 20 reads or
/// fewer cover the place (HG03225: KIR2DL4*023 beside KIR2DL4*00103, 23 reads against and none for it)
pub fn absent(db: &Db, pairs: &[Pair], depth: f64) -> Vec<bool> {
    let one = depth / 2.0;
    if one < SURE || std::env::var("KIR_SPECTRUM").map_or(db.rev == 0, |v| v == "0") {
        return vec![false; db.alleles.len()];
    }
    let exons = |a: &'_ crate::db::Allele, f: &mut dyn FnMut(&[u8])| {
        for x in a.exons.iter().filter(|x| !(x.0 == 3 && pseudo(&a.gene))) {
            f(&a.seq.as_bytes()[x.1..x.2]);
        }
    };
    let mut want: AHashSet<u64> = AHashSet::new();
    for a in &db.alleles {
        exons(a, &mut |s| both(s, |_, _, k| { want.insert(k); }));
    }
    let seen: AHashSet<u64> = pairs
        .par_chunks(1024)
        .map(|ch| {
            let mut v = AHashSet::new();
            for m in ch.iter().flat_map(|p| p.seq.iter()) {
                for s in [m.clone(), revcomp(m)] {
                    both(&s, |_, _, k| if want.contains(&k) { v.insert(k); });
                }
            }
            v
        })
        .reduce(AHashSet::new, |mut a, b| { a.extend(b); a });
    db.alleles
        .par_iter()
        .map(|a| {
            let mut out = false;
            exons(a, &mut |s| {
                out |= gap(s, |k| !seen.contains(&k)).0 >= RUN;
            });
            out
        })
        .collect()
}

/// for every copy what the reads say against its coding sequence. `depth`: 31-mer depth of two copies
/// (the flanks), `found`: changed exons that crate::convert already gave to a copy, `new`: copies with a new site from
/// crate::novel (the change is then most likely that site)
pub fn check(db: &Db, pairs: &[Pair], copies: &[Copy], depth: f64, new: &[bool], found: &[&[u8]], log: &dyn Fn(String)) -> Vec<Vec<String>> {
    let mut out = vec![vec![]; copies.len()];
    if copies.is_empty() || std::env::var("KIR_SPECTRUM").map_or(db.rev == 0, |v| v == "0") {
        return out;
    }
    let at: AHashMap<&str, usize> = db.alleles.iter().enumerate().map(|(i, a)| (a.name.as_str(), i)).collect();
    let al: Vec<Option<usize>> = copies.iter().map(|c| at.get(c.allele.as_str()).copied()).collect();
    // words of both lengths -> copies
    let mut long: AHashMap<u64, u32> = AHashMap::new();
    // 21-mer -> copies that have it anywhere; and its places in exons: (copy, start of the exon, place in the sequence)
    let mut have: AHashMap<u64, u32> = AHashMap::new();
    let mut place: AHashMap<u64, Vec<(u32, u32, u32)>> = AHashMap::new();
    let mut ends: AHashMap<(u32, u32), usize> = AHashMap::new();
    for (ci, a) in al.iter().enumerate() {
        let Some(a) = a.map(|i| &db.alleles[i]) else { continue };
        let (seq, exons) = match &a.alt {
            Some(x) => (x.seq.as_bytes(), &x.exons),
            None => (a.seq.as_bytes(), &a.exons),
        };
        let filled = a.alt.as_ref().map_or(&a.filled, |x| &x.filled);
        mers(seq, |_, k| *have.entry(k).or_default() += 1);
        both(seq, |_, _, k| *long.entry(k).or_default() += 1);
        for x in exons.iter().chain(filled.iter()) {
            if x.0 == 3 && pseudo(&a.gene) {
                continue;
            }
            // with EDGE bases of the introns, or a change near the end of an exon has no 21-mer behind it
            let st = x.1.saturating_sub(EDGE);
            mers(&seq[st..(x.2 + EDGE).min(seq.len())], |p, k| place.entry(k).or_default().push((ci as u32, x.1 as u32, (st + p) as u32)));
            ends.insert((ci as u32, x.1 as u32), x.2);
        }
    }
    for s in found {
        mers(s, |_, k| *have.entry(k).or_default() += 1);
    }
    // what the called genes have beside their coding sequence and a called entry may lack: exon 3 of the
    // genes with two domains, which is not translated, and what lies before the first exon and behind
    // the last (HG02145: the reads of KIR2DS3 behind its short exon 9 look like a new exon 9 of KIR2DL1)
    let mut dark: AHashSet<u64> = AHashSet::new();
    let genes: AHashSet<&str> = al.iter().flatten().map(|&i| db.alleles[i].gene.as_str()).collect();
    for a in db.alleles.iter().filter(|a| genes.contains(a.gene.as_str())) {
        let s = a.seq.as_bytes();
        let mut add = |from: usize, to: usize| mers(&s[from.min(to)..to], |_, k| { dark.insert(k); });
        for x in a.exons.iter().chain(a.filled.iter()).filter(|x| x.0 == 3 && pseudo(&a.gene)) {
            add(x.1.saturating_sub(EDGE), (x.2 + EDGE).min(s.len()));
        }
        if let (Some(from), Some(to)) = (a.exons.iter().chain(a.filled.iter()).map(|x| x.1).min(), a.exons.iter().chain(a.filled.iter()).map(|x| x.2).max()) {
            add(0, from);
            add(to.saturating_sub(K - 1), s.len());
        }
    }
    // copies of one DNA fragment made in the library carry the same error: reads count once per place of
    // the change in the read and strand (HG002: 4 reads of 3 fragments, an error behind five G;
    // KIR_SPECTRUM_PLACES=0: every read counts)
    let places = std::env::var("KIR_SPECTRUM_PLACES").map_or(true, |v| v != "0");
    // reads per called 21-mer of an exon; changes between two called 21-mers of an exon
    type Change = (u64, u64, Vec<u8>);
    let (seen, change): (AHashMap<u64, u32>, AHashMap<Change, Vec<(u32, bool)>>) = pairs
        .par_chunks(1024)
        .map(|ch| {
            let mut seen: AHashMap<u64, u32> = AHashMap::new();
            let mut change: AHashMap<Change, Vec<(u32, bool)>> = AHashMap::new();
            for p in ch {
                for m in &p.seq {
                    for (rc, s) in [(false, m.clone()), (true, revcomp(m))] {
                        let mut last: Option<(usize, u64)> = None;
                        let mut gap = false;
                        both(&s, |_, _, k| if long.contains_key(&k) { *seen.entry(k).or_default() += 1 });
                        mers(&s, |i, k| {
                            let known = have.contains_key(&k) || dark.contains(&k);
                            if place.contains_key(&k) {
                                if let (true, Some((j, l))) = (gap, last) {
                                    change.entry((l, k, s[j..i + K].to_vec())).or_default().push((j as u32, rc));
                                }
                                last = Some((i, k));
                                gap = false;
                            } else if known {
                                last = None;
                            } else {
                                gap = true;
                            }
                        });
                    }
                }
            }
            (seen, change)
        })
        .reduce(Default::default, |mut a, b| {
            for (k, v) in b.0 {
                *a.0.entry(k).or_default() += v;
            }
            for (k, v) in b.1 {
                a.1.entry(k).or_default().extend(v);
            }
            a
        });
    // depth of 21-mers of one copy (reads of 150 bases)
    let one = depth / 2.0 * 130.0 / 120.0;
    for (ci, a) in al.iter().enumerate() {
        let Some(a) = a.map(|i| &db.alleles[i]) else { continue };
        let (seq, exons) = match &a.alt {
            Some(x) => (x.seq.as_bytes(), &x.exons),
            None => (a.seq.as_bytes(), &a.exons),
        };
        for x in exons.iter().filter(|x| !(x.0 == 3 && pseudo(&a.gene))) {
            let worst = gap(&seq[x.1..x.2], |k| seen.get(&k).copied().unwrap_or(0) as f64 <= 0.05 * one * long[&k] as f64);
            if worst.0 >= RUN && one >= 5.0 {
                out[ci].push(format!("exon {}: no reads for bases {} to {} of the called sequence", x.0, worst.1 + 1, worst.2));
            }
        }
    }
    let missing: Vec<bool> = out.iter().map(|v| !v.is_empty()).collect();
    // then the other copies of the gene are open as well: they were chosen beside a sequence that the
    // sample does not have (HG00253: KIR3DP1*00301 beside *00501, truth *00302 and a new one)
    for ci in 0..copies.len() {
        if !missing[ci] && (0..copies.len()).any(|k| missing[k] && copies[k].group == copies[ci].group) {
            out[ci].push("another copy of the gene has a sequence without reads".to_string());
        }
    }
    let mut change: Vec<(Change, u32)> = change.into_iter().map(|(c, mut v)| {
        if places {
            v.sort_unstable();
            v.dedup();
        }
        (c, v.len() as u32)
    }).filter(|x| x.1 as usize >= MIN && x.1 as f64 >= SHARE * one).collect();
    change.sort();
    for ((l, r, s), n) in change {
        // copies with both 21-mers in one exon
        let mut who: Vec<(u32, String, u32)> = vec![];
        for x in &place[&l] {
            if let Some(y) = place[&r].iter().filter(|y| y.0 == x.0 && y.1 == x.1 && y.2 > x.2).min_by_key(|y| y.2) {
                let a = &db.alleles[al[x.0 as usize].unwrap()];
                let q = a.alt.as_ref().map_or(a.seq.as_bytes(), |z| z.seq.as_bytes());
                let t = &q[x.2 as usize..y.2 as usize + K];
                // in the exon itself
                let same = |z: &mut dyn Iterator<Item = (u8, u8)>| z.take_while(|b| b.0 == b.1).count();
                let a = same(&mut t.iter().copied().zip(s.iter().copied()));
                let b = same(&mut t[a..].iter().rev().copied().zip(s[a.min(s.len())..].iter().rev().copied()));
                let (from, to) = (x.2 as usize + a, x.2 as usize + t.len() - b);
                if to.max(from + 1) <= x.1 as usize || from >= ends[&(x.0, x.1)] {
                    continue;
                }
                if let Some(d) = crate::db::band_ed(t, &s, 30) {
                    who.push((x.0, describe(t, &s), d));
                }
            }
        }
        // the copies nearest to what the reads have: a change of one base in one gene can be four
        // changes seen from another
        let Some(near) = who.iter().map(|w| w.2).min() else { continue };
        who.retain(|w| w.2 == near);
        let genes: AHashSet<&str> = who.iter().map(|w| copies[w.0 as usize].group.as_str()).collect();
        if genes.len() > 1 && (n as f64) < SHARE_GENES * one {
            continue;
        }
        let known = who.iter().any(|w| new[w.0 as usize] || missing[w.0 as usize]);
        log(format!("change in {n} reads ({}): {}{}", String::from_utf8_lossy(&s), who.iter().map(|w| format!("{} {}", copies[w.0 as usize].allele, w.1)).collect::<Vec<_>>().join(", "), if known { " (a copy with a new coding sequence among them)" } else { "" }));
        if known {
            continue;
        }
        let set: AHashSet<u32> = who.iter().map(|w| w.0).collect();
        for (c, d, _) in &who {
            out[*c as usize].push(format!("{n} reads with {d}{}", if set.len() > 1 { format!(", from one of {} copies", set.len()) } else { String::new() }));
        }
    }
    for v in out.iter_mut() {
        v.sort();
        v.dedup();
    }
    out
}

/// exon 3 is no part of the coding sequence of the genes with two domains
pub fn pseudo(gene: &str) -> bool {
    gene.starts_with("KIR2D") && gene != "KIR2DL4" && gene != "KIR2DL5A" && gene != "KIR2DL5B"
}

/// the difference of two sequences with the same ends
fn describe(t: &[u8], s: &[u8]) -> String {
    let a = t.iter().zip(s).take_while(|x| x.0 == x.1).count();
    let b = t[a..].iter().rev().zip(s[a..].iter().rev()).take_while(|x| x.0 == x.1).count();
    let show = |x: &[u8]| if x.is_empty() { "-".to_string() } else { String::from_utf8_lossy(x).to_string() };
    format!("{} instead of {}", show(&s[a..s.len() - b]), show(&t[a..t.len() - b]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db::Allele;

    fn dna(n: usize, mut x: u64) -> Vec<u8> {
        (0..n).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 60) as usize & 3] }).collect()
    }

    fn allele(name: &str, s: &[u8]) -> Allele {
        let seq = String::from_utf8(s.to_vec()).unwrap();
        // one exon of 200 bases in 300
        Allele { name: name.into(), gene: name.split('*').next().unwrap().into(), cds: seq[50..s.len() - 50].into(), exons: vec![(1, 50, s.len() - 50)], seq, genomic: true, backbone: None, filled: vec![], partial: false, alt: None, panel: None }
    }

    /// reads of 100 bases from every third place, both mates alike
    fn reads(s: &[u8]) -> Vec<Pair> {
        (0..s.len() - 100).step_by(3).map(|i| Pair { name: i.to_string(), seq: [s[i..i + 100].to_vec(), vec![]], qual: [vec![b'I'; 100], vec![]] }).collect()
    }

    fn copy(name: &str) -> Copy {
        Copy { group: name.split('*').next().unwrap().into(), allele: name.into(), equal: vec![], close: vec![], novel: vec![], cap: None }
    }

    fn base() -> (Db, Vec<u8>, Vec<u8>) {
        let a = dna(300, 7);
        let mut b = a.clone();
        b[150] = if a[150] == b'A' { b'C' } else { b'A' };
        let db = Db { schema: String::new(), release: String::new(), genes: vec![], alleles: vec![allele("KIR3DL1*001", &a), allele("KIR3DL1*002", &b)], cn_groups: vec![], cn_kmers: vec![], flank_kmers: vec![], cn_shared: vec![], rev: 1 };
        (db, a, b)
    }

    #[test]
    fn sequence_without_reads_is_out() {
        let (mut db, a, b) = base();
        assert_eq!(absent(&db, &reads(&a), 30.0), [false, true]);
        let both: Vec<Pair> = reads(&a).into_iter().chain(reads(&b)).collect();
        assert_eq!(absent(&db, &both, 30.0), [false, false]);
        // too few reads to say so, and a database of version 1.0
        assert_eq!(absent(&db, &reads(&a), 10.0), [false, false]);
        db.rev = 0;
        assert_eq!(absent(&db, &reads(&a), 30.0), [false, false]);
    }

    #[test]
    fn call_that_does_not_explain_the_reads() {
        let (db, a, b) = base();
        let run = |r: &[Pair], c: &str| check(&db, r, &[copy(c)], 30.0, &[false], &[], &|_| {}).remove(0);
        assert!(run(&reads(&a), "KIR3DL1*001").is_empty());
        assert!(run(&reads(&a), "KIR3DL1*002").iter().any(|x| x.starts_with("exon 1: no reads for bases")));
        // both alleles in the reads, one called
        let both: Vec<Pair> = reads(&a).into_iter().chain(reads(&b)).collect();
        let v = run(&both, "KIR3DL1*001");
        assert!(v.len() == 1 && v[0].contains(" reads with "), "{v:?}");
        // four bases more, which no alignment to the call shows as a site
        let mut c = a.clone();
        c.splice(180..180, *b"GATC");
        let more: Vec<Pair> = reads(&a).into_iter().chain(reads(&c)).collect();
        assert!(run(&more, "KIR3DL1*001").iter().any(|x| x.contains("instead of -")), "{:?}", run(&more, "KIR3DL1*001"));
        // the same change outside the exon says nothing about the coding sequence
        let mut d = a.clone();
        d[30] = if a[30] == b'A' { b'C' } else { b'A' };
        let intron: Vec<Pair> = reads(&a).into_iter().chain(reads(&d)).collect();
        assert!(run(&intron, "KIR3DL1*001").is_empty());
    }
}
