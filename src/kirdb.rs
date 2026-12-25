//! IPD-KIR flat file `kir.dat` (EMBL format): every allele with its sequence, the CDS (from the
//! `CDS join(...)` feature, which is the official coding sequence even where an exon is marked
//! `/pseudo`), the exons and whether a genomic sequence (with introns) is present.
//! The IPD-KIR data are CC BY-ND: they are read on the user's machine and never shipped.
use std::io::BufRead;

#[derive(Clone, Debug)]
pub struct Exon {
    pub num: u32,
    pub st: usize,
    pub en: usize,
    pub pseudo: bool,
}

#[derive(Clone, Debug)]
pub struct Allele {
    /// official name, e.g. KIR2DL1*0010101
    pub name: String,
    /// KIR2DL1
    pub gene: String,
    /// IPD accession, e.g. KIR00001
    pub acc: String,
    /// upper-case sequence as given (genomic or coding)
    pub seq: Vec<u8>,
    /// 0-based half-open intervals of the CDS join
    pub cds: Vec<(usize, usize)>,
    pub exons: Vec<Exon>,
    /// the entry has introns (a genomic sequence)
    pub genomic: bool,
    /// protein translation of the entry
    pub protein: String,
}

impl Allele {
    pub fn cds_seq(&self) -> Vec<u8> {
        let mut v = vec![];
        for &(a, b) in &self.cds {
            if b <= self.seq.len() && a < b {
                v.extend_from_slice(&self.seq[a..b]);
            }
        }
        v
    }
    /// digits after the '*': "0010101"
    pub fn digits(&self) -> &str {
        self.name.split('*').nth(1).unwrap_or("")
    }
}

/// Entries that start inside the coding sequence (KIR2DL4*0010302 from base 29, KIR2DL1*01101 from
/// base 11, KIR3DL3*0020201 without exon 1) get the missing start of the complete genomic allele of the
/// gene with the nearest coding sequence: a genomic entry all that lies before its first base, an entry
/// without introns the rest of its first exon (whole missing exons are added when it gets its introns).
/// Without it exon 1 of such an entry was compared as if the bases did not exist, and a copy that
/// differs there from the entry was called with certainty (KIR2DL1*01101 for NA19391).
pub fn complete_starts(al: &mut [Allele]) -> usize {
    let cds: Vec<Vec<u8>> = al.iter().map(|a| a.cds_seq()).collect();
    let first = |a: &Allele| a.exons.iter().filter(|e| !e.pseudo).min_by_key(|e| e.st).map(|e| (e.num, e.st, e.en));
    let whole: Vec<usize> = (0..al.len()).filter(|&i| al[i].genomic && cds[i].starts_with(b"ATG") && first(&al[i]).map_or(false, |e| e.0 == 1)).collect();
    use rayon::prelude::*;
    let new: Vec<Option<Allele>> = (0..al.len())
        .into_par_iter()
        .map(|i| {
            let a = &al[i];
            if cds[i].is_empty() || cds[i].starts_with(b"ATG") {
                return None;
            }
            let f = first(a)?;
            // (edits, reference, bases missing in the first exon)
            let mut best: Option<(u32, usize, usize)> = None;
            for &j in whole.iter().filter(|&&j| al[j].gene == a.gene) {
                let Some(e) = al[j].exons.iter().find(|e| e.num == f.0) else { continue };
                let Some(m) = (e.en - e.st).checked_sub(f.2 - f.1) else { continue };
                let before: usize = al[j].cds.iter().filter(|c| c.1 <= e.st).map(|c| c.1 - c.0).sum();
                if before + m >= cds[j].len() {
                    continue;
                }
                let d = crate::db::band_ed(&cds[i], &cds[j][before + m..], 30).unwrap_or(u32::MAX);
                if d < best.map_or(u32::MAX, |x| x.0) {
                    best = Some((d, j, m));
                }
            }
            let (_, j, m) = best?;
            let r = &al[j];
            let e = r.exons.iter().find(|e| e.num == f.0)?;
            let mut b = a.clone();
            // bases of the reference that go before the entry, and how far they reach into the entry
            let (from, to) = if a.genomic { (0, (e.st + m).checked_sub(f.1)?) } else { (e.st, e.st + m) };
            let add = to - from;
            if add == 0 {
                return None;
            }
            b.seq = [&r.seq[from..to], &a.seq[..]].concat();
            for x in b.exons.iter_mut() {
                x.st += add;
                x.en += add;
            }
            for x in b.cds.iter_mut() {
                *x = (x.0 + add, x.1 + add);
            }
            b.cds.sort();
            let k = b.exons.iter().position(|x| x.num == f.0 && !x.pseudo)?;
            b.exons[k].st -= m;
            b.cds[0].0 -= m;
            if a.genomic {
                let lead: Vec<Exon> = r.exons.iter().filter(|x| x.en <= e.st).cloned().collect();
                b.exons.splice(0..0, lead);
                b.cds.splice(0..0, r.cds.iter().copied().filter(|c| c.1 <= e.st));
            }
            Some(b)
        })
        .collect();
    let mut n = 0;
    for (a, b) in al.iter_mut().zip(new) {
        if let Some(b) = b {
            *a = b;
            n += 1;
        }
    }
    n
}

/// Entries without introns that stop before the end of the coding sequence (KIR2DS3*005 after 14 of the
/// 42 bases of exon 9, KIR3DL1*018) get the missing end of their last exon from the complete genomic
/// allele of the gene with the nearest coding sequence. Without it the entry was compared as if the
/// bases were deleted: HG02727 has KIR2DS3*005 with the usual end of the gene.
pub fn complete_ends(al: &mut [Allele]) -> usize {
    let stop = |c: &[u8]| c.ends_with(b"TAA") || c.ends_with(b"TAG") || c.ends_with(b"TGA");
    let cds: Vec<Vec<u8>> = al.iter().map(|a| a.cds_seq()).collect();
    let whole: Vec<usize> = (0..al.len()).filter(|&i| al[i].genomic && cds[i].starts_with(b"ATG") && stop(&cds[i])).collect();
    let mut n = 0;
    for i in 0..al.len() {
        // (a pseudogene has no end of its coding sequence to compare with)
        if al[i].genomic || cds[i].is_empty() || stop(&cds[i]) || matches!(al[i].gene.as_str(), "KIR2DP1" | "KIR3DP1") {
            continue;
        }
        let Some(k) = (0..al[i].exons.len()).max_by_key(|&k| al[i].exons[k].en) else { continue };
        let last = al[i].exons[k].clone();
        // (edits, reference, bases missing at the end)
        let mut best: Option<(u32, usize, usize)> = None;
        for &j in whole.iter().filter(|&&j| al[j].gene == al[i].gene) {
            let Some(&(st, en)) = al[j].cds.last() else { continue };
            if !al[j].exons.iter().any(|e| e.num == last.num && e.st == st) {
                continue;
            }
            let Some(m) = (en - st).checked_sub(last.en - last.st).filter(|&m| m > 0) else { continue };
            let d = crate::db::band_ed(&cds[i], &cds[j][..cds[j].len() - m], 60).unwrap_or(u32::MAX);
            if d < best.map_or(u32::MAX, |x| x.0) {
                best = Some((d, j, m));
            }
        }
        let Some((_, j, m)) = best else { continue };
        let en = al[j].cds.last().unwrap().1;
        let add = al[j].seq[en - m..en].to_vec();
        let a = &mut al[i];
        a.seq.truncate(last.en);
        a.seq.extend(add);
        a.exons[k].en += m;
        a.cds.last_mut().unwrap().1 = last.en + m;
        n += 1;
    }
    n
}

/// field of a KIR allele name: 1 = protein (3 digits), 2 = coding (5), 3 = full (7 digits)
pub fn field(name: &str, k: usize) -> String {
    let (g, d) = name.split_once('*').unwrap_or((name, ""));
    // a panel entry carries "~number" behind the name (crate::panel)
    let d = d.split('~').next().unwrap_or("");
    let n = match k {
        1 => 3,
        2 => 5,
        _ => d.len(),
    };
    format!("{g}*{}", &d[..n.min(d.len())])
}

pub struct Db {
    pub release: String,
    pub alleles: Vec<Allele>,
}

fn ranges(s: &str) -> Vec<(usize, usize)> {
    // "join(269..302,1267..1302,...)" or "269..14228", possibly with < > marks
    let s = s.trim().trim_start_matches("join(").trim_end_matches(')');
    s.split(',')
        .filter_map(|p| {
            let p = p.trim().replace(['<', '>'], "");
            let (a, b) = p.split_once("..")?;
            Some((a.trim().parse::<usize>().ok()? - 1, b.trim().parse::<usize>().ok()?))
        })
        .collect()
}

pub fn read(path: &str) -> Result<Db, String> {
    let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let rd = std::io::BufReader::with_capacity(1 << 20, f);
    let mut out = vec![];
    let mut release = String::new();
    let mut cur: Option<Allele> = None;
    // the feature being read: its key and the text of its location (may span lines)
    let mut key = String::new();
    let mut loc = String::new();
    let mut in_loc = false;
    let mut in_tr = false;
    let mut in_sq = false;
    let finish_feature = |a: &mut Allele, key: &str, loc: &str| {
        if key == "CDS" {
            a.cds = ranges(loc);
        } else if key == "exon" {
            let mut parts = loc.split('#');
            let r = parts.next().unwrap_or("");
            let (mut num, mut pseudo) = (0, false);
            for p in parts {
                if p == "p" {
                    pseudo = true;
                } else {
                    num = p.parse().unwrap_or(0);
                }
            }
            if let Some(&(st, en)) = ranges(r).first() {
                a.exons.push(Exon { num, st, en, pseudo });
            }
        } else if key == "intron" {
            a.genomic = true;
        }
    };
    let mut first = true;
    for line in rd.lines() {
        let line = line.map_err(|e| format!("{path}: {e}"))?;
        if first {
            if !line.starts_with("ID   KIR") {
                return Err(format!("not an IPD-KIR kir.dat file: {path} (its first line must start with \"ID   KIR\")"));
            }
            first = false;
        }
        let tag = line.get(..2).unwrap_or("");
        match tag {
            "ID" => {
                if let Some(a) = cur.take() {
                    out.push(a);
                }
                let acc = line[5..].split(';').next().unwrap_or("").trim().to_string();
                cur = Some(Allele { name: String::new(), gene: String::new(), acc, seq: vec![], cds: vec![], exons: vec![], genomic: false, protein: String::new() });
                in_sq = false;
            }
            "CC" => {
                if let Some(p) = line.find("Release Version ") {
                    if release.is_empty() {
                        release = line[p + 16..].trim().to_string();
                    }
                }
            }
            "DE" => {
                let a = cur.as_mut().unwrap();
                if a.name.is_empty() {
                    let n: String = line[5..].chars().take_while(|&c| c != ',' && c != ' ').collect();
                    a.gene = n.split('*').next().unwrap_or("").to_string();
                    a.name = n;
                }
            }
            "FT" => {
                let a = cur.as_mut().unwrap();
                let body = &line[5..];
                if !body.starts_with(' ') {
                    // new feature
                    if !key.is_empty() {
                        finish_feature(a, &key, &loc);
                    }
                    let mut it = body.split_whitespace();
                    key = it.next().unwrap_or("").to_string();
                    loc = it.next().unwrap_or("").to_string();
                    in_loc = loc.ends_with(',');
                    in_tr = false;
                } else {
                    let t = body.trim();
                    if in_loc {
                        loc.push_str(t);
                        in_loc = t.ends_with(',');
                    } else if let Some(n) = t.strip_prefix("/number=\"") {
                        // the feature is finished only at the next key: number and pseudo mark travel
                        // with its location text as "#n" and "#p"
                        if key == "exon" {
                            let n: u32 = n.trim_end_matches('"').parse().unwrap_or(0);
                            loc = format!("{loc}#{n}");
                        }
                    } else if t == "/pseudo" && key == "exon" {
                        loc.push_str("#p");
                    } else if let Some(p) = t.strip_prefix("/translation=\"") {
                        a.protein.push_str(p.trim_end_matches('"'));
                        in_tr = !p.ends_with('"');
                    } else if in_tr {
                        a.protein.push_str(t.trim_end_matches('"'));
                        in_tr = !t.ends_with('"');
                    }
                }
            }
            "SQ" => {
                let a = cur.as_mut().unwrap();
                if !key.is_empty() {
                    finish_feature(a, &key, &loc);
                    key.clear();
                }
                in_sq = true;
            }
            "//" => {
                in_sq = false;
            }
            _ => {
                if in_sq && line.starts_with("     ") {
                    let a = cur.as_mut().unwrap();
                    a.seq.extend(line.bytes().filter(|c| c.is_ascii_alphabetic()).map(|c| c.to_ascii_uppercase()));
                }
            }
        }
    }
    if let Some(a) = cur.take() {
        out.push(a);
    }
    Ok(Db { release, alleles: out })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// an entry that stops in its last exon gets the rest from the nearest whole one, a genomic entry stays
    #[test]
    fn early_end_is_completed() {
        let ex = |num, st, en| Exon { num, st, en, pseudo: false };
        let al = |name: &str, seq: &[u8], cds: Vec<(usize, usize)>, exons: Vec<Exon>, genomic| Allele { name: name.into(), gene: "KIR2DS3".into(), acc: String::new(), seq: seq.to_vec(), cds, exons, genomic, protein: String::new() };
        let whole = al("KIR2DS3*001", b"TTATGCCAGTTTTAGACGGACTGATT", vec![(2, 9), (15, 24)], vec![ex(1, 2, 9), ex(2, 15, 24)], true);
        let far = al("KIR2DS3*002", b"TTATGTTAGTTTTAGCCGGCCTAATT", vec![(2, 9), (15, 24)], vec![ex(1, 2, 9), ex(2, 15, 24)], true);
        let short = al("KIR2DS3*005", b"ATGCCAGACGG", vec![(0, 7), (7, 11)], vec![ex(1, 0, 7), ex(2, 7, 11)], false);
        let mut v = vec![far, whole.clone(), short];
        assert_eq!(complete_ends(&mut v), 1);
        assert_eq!(v[2].cds_seq(), whole.cds_seq());
        assert_eq!((v[2].exons[1].st, v[2].exons[1].en), (7, 16));
        assert_eq!(v[1].seq, whole.seq);
        assert_eq!(complete_ends(&mut v), 0);
    }

    /// an entry that starts in its first exon gets what comes before from the nearest whole one
    #[test]
    fn late_start_is_completed() {
        let ex = |num, st, en| Exon { num, st, en, pseudo: false };
        let al = |name: &str, seq: &[u8], cds: Vec<(usize, usize)>, exons: Vec<Exon>, genomic| Allele { name: name.into(), gene: "KIR2DL4".into(), acc: String::new(), seq: seq.to_vec(), cds, exons, genomic, protein: String::new() };
        let whole = al("KIR2DL4*001", b"TTATGCCAGTTTTAGACGGACTGA", vec![(2, 9), (15, 24)], vec![ex(1, 2, 9), ex(2, 15, 24)], true);
        let far = al("KIR2DL4*002", b"TTATGTTAGTTTTAGCCGGCCTGA", vec![(2, 9), (15, 24)], vec![ex(1, 2, 9), ex(2, 15, 24)], true);
        // starts at the fourth base of exon 1, and one that is coding only
        let late = al("KIR2DL4*003", b"CCAGTTTTAGACGGACTGA", vec![(0, 4), (10, 19)], vec![ex(1, 0, 4), ex(2, 10, 19)], true);
        let cds = al("KIR2DL4*004", b"CCAGACGGACTGA", vec![(0, 4), (4, 13)], vec![ex(1, 0, 4), ex(2, 4, 13)], false);
        let mut v = vec![whole.clone(), far, late, cds];
        assert_eq!(complete_starts(&mut v), 2);
        assert_eq!(v[2].seq, whole.seq);
        for a in &v[2..] {
            assert_eq!(a.cds_seq(), whole.cds_seq(), "{}", a.name);
            assert_eq!(a.exons[0].en - a.exons[0].st, 7);
        }
    }
}
