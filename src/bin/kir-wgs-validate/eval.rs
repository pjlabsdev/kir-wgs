//! Evaluation against the assembly truth: copy number per gene, alleles per copy (3 and 5 digits,
//! "certain but wrong"), and the distinct 3-digit alleles per gene for the comparison with T1K
//! (which reports alleles, not copies).
use std::collections::{BTreeMap, BTreeSet};

pub fn grp(g: &str) -> String {
    kirwgs::db::cn_group(g).to_string()
}

fn f(n: &str, k: usize) -> String {
    kirwgs::kirdb::field(n, k)
}

/// one gene copy of the truth
#[derive(Clone)]
pub struct TCopy {
    pub hap: String,
    /// 5-digit names with the same CDS (empty: new CDS)
    pub same5: BTreeSet<String>,
    /// 3-digit names with the same protein (empty: new protein)
    pub same3: BTreeSet<String>,
    /// nearest CDS when new
    pub nearest: String,
}

pub fn read_truth(dir: &str, s: &str) -> Option<BTreeMap<String, Vec<TCopy>>> {
    let mut files: Vec<String> = std::fs::read_dir(dir).ok()?.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().to_string()).filter(|n| n.starts_with(&format!("{s}.")) && n.ends_with(".tsv")).collect();
    files.sort();
    if files.len() != 2 {
        return None;
    }
    let mut t: BTreeMap<String, Vec<TCopy>> = BTreeMap::new();
    for fname in &files {
        let hap = fname.split('.').nth(1).unwrap_or("").to_string();
        for l in std::fs::read_to_string(format!("{dir}/{fname}")).ok()?.lines() {
            let c: Vec<&str> = l.split('\t').collect();
            if c.len() < 15 {
                continue;
            }
            let list = |x: &str| -> Vec<String> { if x == "-" { vec![] } else { x.split(',').map(|y| y.to_string()).collect() } };
            t.entry(grp(c[6])).or_default().push(TCopy {
                hap: hap.clone(),
                same5: list(c[11]).iter().map(|a| f(a, 2)).collect(),
                same3: list(c[14]).into_iter().collect(),
                nearest: c[13].to_string(),
            });
        }
    }
    Some(t)
}

pub struct Call {
    pub cn: BTreeMap<String, u32>,
    pub cn_certain: BTreeMap<String, bool>,
    /// group -> (allele, certain name, resolution)
    pub copies: BTreeMap<String, Vec<(String, String, String)>>,
}

pub fn read_call(path: &str) -> Option<Call> {
    let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).ok()?).ok()?;
    let mut c = Call { cn: BTreeMap::new(), cn_certain: BTreeMap::new(), copies: BTreeMap::new() };
    for x in v["copy_number"].as_array()? {
        let g = x["gene"].as_str()?.to_string();
        c.cn.insert(g.clone(), x["copies"].as_u64()? as u32);
        c.cn_certain.insert(g, x["certain"].as_bool()?);
    }
    for x in v["copies"].as_array()? {
        c.copies.entry(x["group"].as_str()?.to_string()).or_default().push((x["allele"].as_str()?.to_string(), x["certain"].as_str()?.to_string(), x["resolution"].as_str()?.to_string()));
    }
    Some(c)
}

/// T1K genotype file: gene -> distinct 3-digit alleles with quality above qmin
pub fn read_t1k(path: &str, qmin: f64) -> Option<BTreeMap<String, BTreeSet<String>>> {
    let mut m: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for l in std::fs::read_to_string(path).ok()?.lines() {
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() < 8 {
            continue;
        }
        for (a, q) in [(c[2], c[4]), (c[5], c[7])] {
            if a != "." && q.parse::<f64>().unwrap_or(-1.0) > qmin {
                m.entry(grp(c[0])).or_default().insert(f(a, 1));
            }
        }
    }
    Some(m)
}

fn perms(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = vec![];
    for p in perms(n - 1) {
        for i in 0..=p.len() {
            let mut q = p.clone();
            q.insert(i, n - 1);
            out.push(q);
        }
    }
    out
}

#[derive(Default)]
struct Tally {
    cn_ok: usize,
    cn_n: usize,
    copies: usize,
    /// copies whose protein is in IPD-KIR (a new protein cannot be named right at 3 digits)
    known3: usize,
    known5: usize,
    ok5: usize,
    ok3: usize,
    /// certain at 3 or more digits but the 3 digits are wrong
    cert3_wrong: usize,
    cert3: usize,
    /// certain at 5 or more digits but the 5 digits are wrong (known CDS)
    cert5_wrong: usize,
    cert5: usize,
}

/// eval TRUTHDIR OUTDIR LIST [T1KDIR]: prints the tables (TSV) on stdout and the errors on stderr
pub fn eval(truth: &str, out: &str, list: &str, t1k: Option<&str>) {
    let samples: Vec<String> = std::fs::read_to_string(list).unwrap_or_else(|e| panic!("{list}: {e}")).split_whitespace().map(|s| s.to_string()).collect();
    let mut tot = Tally::default();
    let mut per_gene: BTreeMap<String, Tally> = BTreeMap::new();
    let mut n = 0;
    // distinct 3-digit comparison: tool -> (presence ok, presence n, found, truth n, extra)
    let mut d3: BTreeMap<&str, [usize; 5]> = BTreeMap::new();
    let mut d3g: BTreeMap<(&str, String), [usize; 5]> = BTreeMap::new();
    let all_groups: Vec<String> = ["KIR2DL1", "KIR2DL2", "KIR2DL3", "KIR2DL4", "KIR2DL5", "KIR2DP1", "KIR2DS1", "KIR2DS2", "KIR2DS3", "KIR2DS4", "KIR2DS5", "KIR3DL1", "KIR3DL2", "KIR3DL3", "KIR3DP1", "KIR3DS1"].iter().map(|s| s.to_string()).collect();
    for s in &samples {
        let Some(t) = read_truth(truth, s) else { continue };
        let Some(c) = read_call(&format!("{out}/{s}.json")) else { continue };
        let tk = t1k.and_then(|d| read_t1k(&format!("{d}/{s}/{s}_genotype.tsv"), 0.0));
        if t1k.is_some() && tk.is_none() {
            continue;
        }
        n += 1;
        for g in &all_groups {
            let tg = t.get(g).cloned().unwrap_or_default();
            let cg = c.cn.get(g).copied().unwrap_or(0);
            let pg = per_gene.entry(g.clone()).or_default();
            let ok = cg as usize == tg.len();
            pg.cn_n += 1;
            tot.cn_n += 1;
            if ok {
                pg.cn_ok += 1;
                tot.cn_ok += 1;
            } else {
                eprintln!("CN\t{s}\t{g}\ttruth {}\tcall {cg}", tg.len());
            }
            let calls = c.copies.get(g).cloned().unwrap_or_default();
            // copies: best assignment when the number agrees
            if ok && !calls.is_empty() {
                // among assignments with the same number right, the one with the fewest wrong certain
                // statements: of a known and a new copy with the same nearest name, the uncertain call
                // is the new one (KIR2DS5 of HG01243)
                let mut best: Option<((usize, usize, usize), Vec<usize>)> = None;
                for p in perms(calls.len()) {
                    let sc = p.iter().enumerate().fold((0, 0, 0), |acc, (i, &j)| {
                        let (e5, e3, r) = (tg[i].same5.contains(&f(&calls[j].0, 2)), tg[i].same3.contains(&f(&calls[j].0, 1)), calls[j].2.as_str());
                        (acc.0 + e5 as usize, acc.1 + e3 as usize, acc.2 + !((r != "gene" && !e3) || ((r == "5" || r == "7") && !e5)) as usize)
                    });
                    if best.as_ref().map_or(true, |b| sc > b.0) {
                        best = Some((sc, p));
                    }
                }
                let (_, p) = best.unwrap();
                for (i, &j) in p.iter().enumerate() {
                    let (al, _cert, res) = &calls[j];
                    let tc = &tg[i];
                    let e5 = tc.same5.contains(&f(al, 2));
                    let e3 = tc.same3.contains(&f(al, 1));
                    for x in [&mut tot, &mut *pg] {
                        x.copies += 1;
                        if !tc.same5.is_empty() {
                            x.known5 += 1;
                            x.ok5 += e5 as usize;
                        }
                        if !tc.same3.is_empty() {
                            x.known3 += 1;
                            x.ok3 += e3 as usize;
                        }
                        // a certain statement is wrong also when the copy carries a protein (or a
                        // coding sequence) that is not in IPD-KIR: the name stated is not its name
                        if res != "gene" {
                            x.cert3 += 1;
                            x.cert3_wrong += !e3 as usize;
                        }
                        if res == "5" || res == "7" {
                            x.cert5 += 1;
                            x.cert5_wrong += !e5 as usize;
                        }
                    }
                    if !e3 || (!e5 && !tc.same5.is_empty()) {
                        let tn = if tc.same5.is_empty() { format!("new CDS, nearest {}", tc.nearest.split(',').next().unwrap_or("")) } else { tc.same5.iter().cloned().collect::<Vec<_>>().join(",") };
                        eprintln!("AL\t{s}\t{g}\t{al}\tres {res}\ttruth {tn}\t({})", tc.hap);
                    }
                }
            }
            // distinct 3-digit alleles: truth items are sets of equivalent names
            let titems: Vec<BTreeSet<String>> = {
                let mut v: Vec<BTreeSet<String>> = tg.iter().map(|x| if x.same3.is_empty() { [f(x.nearest.split(',').next().unwrap_or(""), 1)].into_iter().collect() } else { x.same3.clone() }).collect();
                v.sort();
                v.dedup();
                v
            };
            let mine: BTreeSet<String> = calls.iter().map(|x| f(&x.0, 1)).collect();
            let mut tools: Vec<(&str, BTreeSet<String>)> = vec![("kir-wgs", mine)];
            if let Some(tk) = &tk {
                tools.push(("T1K", tk.get(g).cloned().unwrap_or_default()));
            }
            for (tool, cs) in tools {
                let found = titems.iter().filter(|ti| ti.iter().any(|x| cs.contains(x))).count();
                let extra = cs.iter().filter(|c| !titems.iter().any(|ti| ti.contains(*c))).count();
                for e in [d3.entry(tool).or_default(), d3g.entry((tool, g.clone())).or_default()] {
                    e[0] += (titems.is_empty() == cs.is_empty()) as usize;
                    e[1] += 1;
                    e[2] += found;
                    e[3] += titems.len();
                    e[4] += extra;
                }
            }
        }
    }
    println!("# samples\t{n}");
    println!("gene\tcn_ok\tcn_n\tcopies\tknown3\tok3\tknown5\tok5\tcert3\tcert3_wrong\tcert5\tcert5_wrong");
    let row = |g: &str, x: &Tally| println!("{g}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", x.cn_ok, x.cn_n, x.copies, x.known3, x.ok3, x.known5, x.ok5, x.cert3, x.cert3_wrong, x.cert5, x.cert5_wrong);
    for (g, x) in &per_gene {
        row(g, x);
    }
    row("all", &tot);
    println!();
    println!("tool\tpresence_ok\tpresence_n\tdistinct3_found\tdistinct3_truth\tdistinct3_extra");
    for (tool, e) in &d3 {
        println!("{tool}\t{}\t{}\t{}\t{}\t{}", e[0], e[1], e[2], e[3], e[4]);
    }
    // the same per gene, rows TOOL/GENE
    for ((tool, g), e) in &d3g {
        println!("{tool}/{g}\t{}\t{}\t{}\t{}\t{}", e[0], e[1], e[2], e[3], e[4]);
    }
}
