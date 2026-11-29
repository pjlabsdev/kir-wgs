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

/// field of a KIR allele name: 1 = protein (3 digits), 2 = coding (5), 3 = full (7 digits)
pub fn field(name: &str, k: usize) -> String {
    let (g, d) = name.split_once('*').unwrap_or((name, ""));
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
