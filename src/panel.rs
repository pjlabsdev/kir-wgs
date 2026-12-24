//! Haplotype panel: gene copies with introns and flanks from haplotype-resolved assemblies of the
//! Human Pangenome Reference Consortium (open data, no IPD-KIR sequences). IPD-KIR knows many
//! alleles only by their coding sequence, or on one intron background out of several; the panel
//! gives the introns that occur with a coding sequence, and coding sequences without a name.
//! Every entry is named on the user's machine from the IPD-KIR data of the database.
use crate::db::{band_ed, cn_group, Allele, Db};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::io::Read;

/// what a panel entry adds to an allele of the database
#[derive(Serialize, Deserialize, Clone)]
pub struct Entry {
    /// name shown: the known allele with this coding sequence, or the nearest one
    pub show: String,
    /// coding edits to `show` (0: known coding sequence)
    pub dist: u32,
    /// the protein is that of `show`
    pub same_protein: bool,
    /// haplotypes that carry this sequence (SAMPLE.HAP)
    pub src: Vec<String>,
}

/// SAMPLE.HAP <tab> gene <tab> ... <tab> exons num:st-en,... <tab> coding st-en,... <tab> place
struct Rec {
    src: String,
    gene: String,
    exons: Vec<(u32, usize, usize)>,
    cds: Vec<(usize, usize)>,
    seq: Vec<u8>,
}

fn parse(text: &str) -> Vec<Rec> {
    let mut v = vec![];
    let iv = |x: &str| -> Option<(usize, usize)> { let (a, b) = x.split_once('-')?; Some((a.parse().ok()?, b.parse().ok()?)) };
    for r in text.split('>').skip(1) {
        let Some((h, s)) = r.split_once('\n') else { continue };
        let c: Vec<&str> = h.split('\t').collect();
        if c.len() < 5 {
            continue;
        }
        let exons = c[3].split(',').filter_map(|x| { let (n, r) = x.split_once(':')?; let (a, b) = iv(r)?; Some((n.parse().ok()?, a, b)) }).collect();
        v.push(Rec { src: c[0].into(), gene: c[1].into(), exons, cds: c[4].split(',').filter_map(iv).collect(), seq: s.bytes().filter(|b| !b.is_ascii_whitespace()).collect() });
    }
    v
}

pub fn protein(c: &[u8]) -> Vec<u8> {
    let mut p = vec![];
    for k in c.chunks_exact(3) {
        let a = crate::novel::aa(k);
        if a == b'*' {
            break;
        }
        p.push(a);
    }
    p
}

/// The panel as one small text (gzip): a gene copy is written as copies out of everything before it.
/// One line per distinct gene copy: gene, haplotypes, exons, coding intervals, and the sequence as
/// `bases` and `shift:length;` (copy `length` bases; `shift` is the move against the place where the
/// last copy would go on, 0 after a mismatch). 60 MB of FASTA come down to well below 1 MB.
const HEAD: &str = "kir-wgs panel 1";
const SEED: usize = 24;

fn pack_text(recs: &[Rec]) -> String {
    use std::fmt::Write;
    let mut out = format!("{HEAD}\n");
    let mut all: Vec<u8> = vec![];
    let mut at: ahash::AHashMap<Vec<u8>, usize> = Default::default();
    for r in recs {
        let iv = |v: &[(usize, usize)]| v.iter().map(|x| format!("{}-{}", x.0, x.1)).collect::<Vec<_>>().join(",");
        let ex = r.exons.iter().map(|e| format!("{}:{}-{}", e.0, e.1, e.2)).collect::<Vec<_>>().join(",");
        let _ = write!(out, "{}\t{}\t{ex}\t{}\t", r.gene, r.src, iv(&r.cds));
        let s = &r.seq;
        let (mut i, mut next) = (0, 0usize);
        while i < s.len() {
            let run = |p: usize| s[i..].iter().zip(&all[p.min(all.len())..]).take_while(|(a, b)| a == b).count();
            let here = run(next);
            let (p, n) = if here >= 12 {
                (next, here)
            } else {
                match s.get(i..i + SEED).and_then(|k| at.get(k)) {
                    Some(&p) => (p, run(p)),
                    None => (0, 0),
                }
            };
            if n >= 12 {
                let _ = write!(out, "{}:{n};", p as i64 - next as i64);
                i += n;
                next = p + n;
            } else {
                out.push(s[i] as char);
                i += 1;
                next += 1;
            }
        }
        out.push('\n');
        let st = all.len();
        all.extend_from_slice(s);
        for p in st..all.len().saturating_sub(SEED - 1).max(st) {
            at.insert(all[p..p + SEED].to_vec(), p);
        }
    }
    out
}

fn unpack_text(t: &str) -> Result<Vec<Rec>, String> {
    let mut l = t.lines();
    if l.next() != Some(HEAD) {
        return Err("not a kir-wgs panel".into());
    }
    let mut all: Vec<u8> = vec![];
    let mut out = vec![];
    for (n, l) in l.enumerate() {
        let bad = || format!("panel line {}: damaged", n + 2);
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() != 5 {
            return Err(bad());
        }
        let st = all.len();
        let (mut next, mut num) = (0i64, String::new());
        let mut shift = 0i64;
        for ch in c[4].chars() {
            match ch {
                ':' => shift = std::mem::take(&mut num).parse().map_err(|_| bad())?,
                ';' => {
                    let len: usize = std::mem::take(&mut num).parse().map_err(|_| bad())?;
                    let p = usize::try_from(next + shift).map_err(|_| bad())?;
                    for k in p..p + len {
                        let b = *all.get(k).ok_or_else(bad)?;
                        all.push(b);
                    }
                    next = (p + len) as i64;
                }
                'A' | 'C' | 'G' | 'T' | 'N' => {
                    all.push(ch as u8);
                    next += 1;
                }
                _ => num.push(ch),
            }
        }
        let iv = |x: &str| -> Option<(usize, usize)> { let (a, b) = x.split_once('-')?; Some((a.parse().ok()?, b.parse().ok()?)) };
        let exons = c[2].split(',').filter_map(|x| { let (n, r) = x.split_once(':')?; let (a, b) = iv(r)?; Some((n.parse().ok()?, a, b)) }).collect();
        out.push(Rec { src: c[1].into(), gene: c[0].into(), exons, cds: c[3].split(',').filter_map(iv).collect(), seq: all[st..].to_vec() });
    }
    Ok(out)
}

/// FASTA of gene copies (kir-wgs-validate truth) to the panel file of the program
pub fn pack(paths: &[String]) -> Result<Vec<u8>, String> {
    let mut recs = vec![];
    for p in paths {
        recs.extend(load(&std::fs::read(p).map_err(|e| format!("{p}: {e}"))?).map_err(|e| format!("{p}: {e}"))?);
    }
    let t = pack_text(&distinct(recs));
    let mut o = flate2::write::GzEncoder::new(vec![], flate2::Compression::best());
    std::io::Write::write_all(&mut o, t.as_bytes()).map_err(|e| e.to_string())?;
    o.finish().map_err(|e| e.to_string())
}

/// one record per gene group and sequence (exons and BODY_PAD around them, as the typing uses it),
/// with all haplotypes that have it
fn distinct(recs: Vec<Rec>) -> Vec<Rec> {
    let mut at: std::collections::BTreeMap<(String, Vec<u8>), Rec> = Default::default();
    for r in recs {
        if r.exons.is_empty() {
            continue;
        }
        let st = r.exons.iter().map(|e| e.1).min().unwrap().saturating_sub(crate::typing::BODY_PAD);
        let en = (r.exons.iter().map(|e| e.2).max().unwrap() + crate::typing::BODY_PAD).min(r.seq.len());
        if r.exons.iter().any(|e| e.1 >= e.2) || en <= st || r.cds.iter().any(|c| c.0 < st || c.1 > en) {
            continue;
        }
        let k = (cn_group(&r.gene).to_string(), r.seq[st..en].to_vec());
        match at.get_mut(&k) {
            Some(x) => { x.src.push(','); x.src.push_str(&r.src); }
            None => {
                let v = Rec { src: r.src, gene: r.gene, exons: r.exons.iter().map(|e| (e.0, e.1 - st, e.2 - st)).collect(), cds: r.cds.iter().map(|c| (c.0 - st, c.1 - st)).collect(), seq: k.1.clone() };
                at.insert(k, v);
            }
        }
    }
    at.into_values().collect()
}

/// the panel that comes with the program
const PANEL: &[u8] = include_bytes!("../data/panel.txt.gz");

/// the panel in use: that of the program, or a file (KIR_PANEL), or none (KIR_PANEL=0)
pub fn add_default(db: &mut Db) -> Result<usize, String> {
    match std::env::var("KIR_PANEL").as_deref() {
        Ok("0") => Ok(0),
        Ok(p) => add(db, distinct(load(&std::fs::read(p).map_err(|e| format!("{p}: {e}"))?).map_err(|e| format!("{p}: {e}"))?)),
        Err(_) => add(db, load(PANEL)?),
    }
}

fn load(b: &[u8]) -> Result<Vec<Rec>, String> {
    let mut s = String::new();
    if b.starts_with(&[0x1f, 0x8b]) {
        flate2::read::MultiGzDecoder::new(b).read_to_string(&mut s).map_err(|e| e.to_string())?;
    } else {
        s = String::from_utf8(b.to_vec()).map_err(|e| e.to_string())?;
    }
    if s.starts_with('>') { Ok(parse(&s)) } else { unpack_text(&s) }
}

/// adds the panel to the database
fn add(db: &mut Db, recs: Vec<Rec>) -> Result<usize, String> {
    let items: Vec<_> = recs.into_iter().map(|r| {
        let cds: Vec<u8> = r.cds.iter().flat_map(|c| r.seq[c.0..c.1].to_vec()).collect();
        ((cn_group(&r.gene).to_string(), r.seq), (r.exons, cds, r.src.split(',').map(String::from).collect::<Vec<_>>()))
    }).collect();
    let known: Vec<(&Allele, Vec<u8>)> = db.alleles.iter().map(|a| (a, protein(a.cds.as_bytes()))).collect();
    let body = |a: &Allele| -> Vec<u8> {
        let st = a.exons.iter().map(|e| e.1).min().unwrap_or(0).saturating_sub(crate::typing::BODY_PAD);
        let en = (a.exons.iter().map(|e| e.2).max().unwrap_or(0) + crate::typing::BODY_PAD).min(a.seq.len());
        a.seq.as_bytes()[st..en].to_vec()
    };
    let new: Vec<Allele> = items
        .into_par_iter()
        .enumerate()
        .filter_map(|(k, ((grp, seq), (exons, cds, src)))| {
            let mine: Vec<&(&Allele, Vec<u8>)> = known.iter().filter(|(a, _)| cn_group(&a.gene) == grp).collect();
            let same: Vec<&Allele> = mine.iter().filter(|(a, _)| !a.partial && a.cds.as_bytes() == cds).map(|x| x.0).collect();
            let (show, dist, same_protein, gene) = if let Some(f) = same.first() {
                let exact = same.iter().find(|a| a.genomic && body(a) == seq);
                (exact.map_or_else(|| crate::kirdb::field(&f.name, 2), |a| a.name.clone()), 0, true, f.gene.clone())
            } else {
                let p = protein(&cds);
                // nearest coding sequence; one with the same protein first
                let b = mine.iter().filter(|(a, _)| !a.partial).filter_map(|(a, q)| Some((*q != p, band_ed(&cds, a.cds.as_bytes(), 60)?, *a))).min_by(|x, y| (x.0, x.1, &x.2.name).cmp(&(y.0, y.1, &y.2.name)))?;
                (b.2.name.clone(), b.1, !b.0, b.2.gene.clone())
            };
            Some(Allele {
                name: format!("{show}~{k}"),
                gene,
                seq: String::from_utf8(seq).ok()?,
                genomic: true,
                backbone: None,
                exons,
                filled: vec![],
                partial: false,
                cds: String::from_utf8(cds).ok()?,
                alt: None,
                panel: Some(Entry { show, dist, same_protein, src }),
            })
        })
        .collect();
    let n = new.len();
    db.alleles.extend(new);
    Ok(n)
}

/// panel entries in the calls get the name shown for them; a new coding sequence caps the name
pub fn names(db: &Db, copies: &mut [crate::typing::Copy]) {
    if db.alleles.iter().all(|a| a.panel.is_none()) {
        return;
    }
    let at: ahash::AHashMap<&str, &Entry> = db.alleles.iter().filter_map(|a| a.panel.as_ref().map(|p| (a.name.as_str(), p))).collect();
    for c in copies.iter_mut() {
        let mut cap = |e: &Entry| {
            if e.dist > 0 {
                c.cap = if e.same_protein && c.cap != crate::novel::CAP_GENE { Some("3") } else { crate::novel::CAP_GENE };
            }
        };
        for n in &c.close {
            if let Some(e) = at.get(n.as_str()) {
                cap(e);
            }
        }
        if let Some(e) = at.get(c.allele.as_str()) {
            cap(e);
            if e.dist > 0 {
                c.novel.push(format!("new coding sequence, {} from {} ({} haplotypes of the panel)", e.dist, e.show, e.src.len()));
            }
            c.allele = e.show.clone();
        }
        for v in [&mut c.close, &mut c.equal] {
            for n in v.iter_mut() {
                if let Some(e) = at.get(n.as_str()) {
                    *n = e.show.clone();
                }
            }
            v.sort();
            v.dedup();
            v.retain(|n| *n != c.allele);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the packed text gives back every record, copies inside a record and after an indel included
    #[test]
    fn pack_and_unpack() {
        let mut x: u64 = 5;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let base: Vec<u8> = (0..3000).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
        let mut recs = vec![];
        for k in 0..20 {
            let mut s = base.clone();
            for _ in 0..k {
                let p = (rnd() % 2900) as usize;
                s[p] = b"ACGT"[(rnd() % 4) as usize];
            }
            if k % 3 == 1 {
                s.drain(500..500 + k);
            }
            if k % 5 == 2 {
                let d = s[100..180].to_vec();
                s.splice(700..700, d);
            }
            recs.push(Rec { src: format!("S{k}.h1"), gene: "KIR2DL1".into(), exons: vec![(1, 100, 200), (2, 900, 1000)], cds: vec![(120, 200), (900, 950)], seq: s });
        }
        let t = pack_text(&recs);
        assert!(t.len() < 12000, "{}", t.len());
        let b = unpack_text(&t).unwrap();
        assert_eq!(b.len(), recs.len());
        for (x, y) in recs.iter().zip(&b) {
            assert!(x.src == y.src && x.gene == y.gene && x.exons == y.exons && x.cds == y.cds && x.seq == y.seq);
        }
        assert!(unpack_text(&t[..t.len() - 40]).is_err() || unpack_text(&t[..t.len() - 40]).unwrap().last().map(|r| r.seq.len()) != Some(recs[19].seq.len()));
    }

    /// the panel in the program reads, and holds gene copies only (exons inside the sequence)
    #[test]
    fn built_in_panel() {
        let v = load(PANEL).unwrap();
        assert!(v.len() > 1500);
        assert!(v.iter().all(|r| r.gene.starts_with("KIR") && r.exons.iter().all(|e| e.1 < e.2 && e.2 <= r.seq.len()) && !r.src.is_empty()));
    }
}
