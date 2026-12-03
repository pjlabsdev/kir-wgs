//! paper: the software report as PDF, typeset with Typst inside the program, from the files under
//! validation/results, so that the text cannot drift from the data.
//!
//!     cargo build --release --features paper
//!     kir-wgs-validate paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] > docs/paper/kir-wgs-report.pdf
//!
//! The text lives in report/main.typ; «key» marks a value computed here. The figures are SVG drawn
//! here; figure 1 is drawn from the same schema data as docs/ablauf.html (English labels).
use serde_json::Value;
use std::collections::HashMap;

const INK: &str = "#141413";
const SUB: &str = "#56544C";
const LINE: &str = "#D8D5CC";
const OK: &str = "#2A7350";
const BAD: &str = "#B3261E";
const GOLD: &str = "#a88600";
const GREY: &str = "#9A978E";
const PALE: &str = "#D9D6CD";
const FONT: &str = "'IBM Plex Mono', monospace";

const MAIN: &str = include_str!("report/main.typ");
const ABLAUF: &str = include_str!("../../../docs/ablauf.html");

const TITLE: &str = "kir-wgs: copy number and alleles of every KIR gene from whole-genome sequencing, with a statement of what is certain";

const GENES: [&str; 16] = ["KIR2DL1", "KIR2DL2", "KIR2DL3", "KIR2DL4", "KIR2DL5", "KIR2DP1", "KIR2DS1", "KIR2DS2", "KIR2DS3", "KIR2DS4", "KIR2DS5", "KIR3DL1", "KIR3DL2", "KIR3DL3", "KIR3DP1", "KIR3DS1"];

const REFS: [(&str, &str); 15] = [
    ("parham", "Parham P. MHC class I molecules and KIRs in human history, health and survival. Nat Rev Immunol. 2005;5(3):201–214."),
    ("uhrberg", "Uhrberg M, Valiante NM, Shum BP, et al. Human diversity in killer cell inhibitory receptor genes. Immunity. 1997;7(6):753–763."),
    ("jiang", "Jiang W, Johnson C, Jayaraman J, et al. Copy number variation leads to considerable diversity for B but not A haplotypes of the human KIR genes encoding NK cell receptors. Genome Res. 2012;22(10):1845–1854."),
    ("nomen", "Marsh SGE, Parham P, Dupont B, et al. Killer-cell immunoglobulin-like receptor (KIR) nomenclature report, 2002. Tissue Antigens. 2003;62(1):79–86."),
    ("ipd", "Robinson J, Waller MJ, Stoehr P, Marsh SGE. IPD: the Immuno Polymorphism Database. Nucleic Acids Res. 2005;33:D523–D526."),
    ("cooley", "Cooley S, Weisdorf DJ, Guethlein LA, et al. Donor selection for natural killer cell receptor genes leads to superior survival after unrelated transplantation for acute myelogenous leukemia. Blood. 2010;116(14):2411–2419."),
    ("hiby", "Hiby SE, Walker JJ, O'Shaughnessy KM, et al. Combinations of maternal KIR and fetal HLA-C genes influence the risk of preeclampsia and reproductive success. J Exp Med. 2004;200(8):957–965."),
    ("norman", "Norman PJ, Hollenbach JA, Nemat-Gorgani N, et al. Defining KIR and HLA class I genotypes at highest resolution via high-throughput sequencing. Am J Hum Genet. 2016;99(2):375–391."),
    ("ping", "Marin WM, Dandekar R, Augusto DG, et al. High-throughput interpretation of killer-cell immunoglobulin-like receptor short-read sequencing data with PING. PLoS Comput Biol. 2021;17(8):e1008904."),
    ("kpi", "Roe D, Kuang R. Accurate and efficient KIR gene and haplotype inference from genome sequencing reads with novel k-mer signatures. Front Immunol. 2020;11:583013."),
    ("t1k", "Song L, Bai G, Liu XS, Li B, Li H. Efficient and accurate KIR and HLA genotyping with massively parallel sequencing data. Genome Res. 2023;33(6):923–931."),
    ("hprc", "Liao WW, Asri M, Ebler J, et al. A draft human pangenome reference. Nature. 2023;617:312–324."),
    ("kgp", "Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440."),
    ("hgsvc", "Logsdon GA, Ebert P, Audano PA, et al. Complex genetic variation in nearly complete human genomes. Nature. 2025;644:430–441."),
    ("hlawgs", "Jungwirth P. hla-wgs: HLA typing from whole-genome sequencing that states how many fields of each allele are certain. PJ Labs software report. 2026. doi:10.5281/zenodo.24367469."),
];

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"))
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn text(x: f64, y: f64, s: &str, size: f64, anchor: &str, fill: &str, weight: u32) -> String {
    format!(r#"<text x="{x:.1}" y="{y:.1}" text-anchor="{anchor}" fill="{fill}" style="font-family:{FONT};font-size:{size}px;font-weight:{weight};">{}</text>"#, esc(s))
}

fn rect(x: f64, y: f64, w: f64, h: f64, fill: &str) -> String {
    format!(r#"<rect x="{x:.1}" y="{y:.1}" width="{:.1}" height="{h:.1}" fill="{fill}"/>"#, w.max(0.0))
}

fn line(x1: f64, y1: f64, x2: f64, y2: f64, stroke: &str, w: f64) -> String {
    format!(r#"<line x1="{x1:.1}" y1="{y1:.1}" x2="{x2:.1}" y2="{y2:.1}" stroke="{stroke}" stroke-width="{w}"/>"#)
}

fn svg(w: f64, h: f64, body: &[String]) -> String {
    format!(r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="100%" role="img">{}</svg>"#, body.concat())
}

/// one evaluation table of `kir-wgs-validate eval`: row -> column -> value
struct Eval {
    samples: i64,
    rows: HashMap<String, HashMap<String, i64>>,
}

impl Eval {
    fn load(path: &str) -> Eval {
        let t = read(path);
        let mut rows = HashMap::new();
        let mut head: Vec<String> = vec![];
        let mut samples = 0;
        for l in t.lines() {
            let c: Vec<&str> = l.split('\t').collect();
            if let Some(n) = l.strip_prefix("# samples\t") {
                samples = n.trim().parse().unwrap();
            } else if c[0] == "gene" || c[0] == "tool" {
                head = c.iter().map(|s| s.to_string()).collect();
            } else if c.len() == head.len() && c.len() > 1 {
                rows.insert(c[0].to_string(), head[1..].iter().zip(&c[1..]).map(|(h, v)| (h.clone(), v.parse().unwrap())).collect());
            }
        }
        Eval { samples, rows }
    }
    fn g(&self, row: &str, col: &str) -> i64 {
        *self.rows.get(row).and_then(|r| r.get(col)).unwrap_or_else(|| panic!("no {row} {col}"))
    }
}

/// figure 1: the function figure, from the schema data of docs/ablauf.html, English labels
fn fig_schema() -> String {
    let a = ABLAUF.find("id=\"schema-data\">").unwrap() + "id=\"schema-data\">".len();
    let b = a + ABLAUF[a..].find("</script>").unwrap();
    let d: Value = serde_json::from_str(&ABLAUF[a..b]).unwrap();
    let mut o = vec![format!(r#"<defs><marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L10 5L0 10z" fill="{INK}"/></marker></defs>"#)];
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        o.push(text(20.0, y, l["label_en"].as_str().unwrap(), 13.0, "start", GOLD, 500));
        o.push(line(20.0, y + 8.0, 1240.0, y + 8.0, LINE, 1.0));
    }
    let mut boxes: HashMap<String, (f64, f64, f64, f64)> = HashMap::new();
    for bx in d["boxes"].as_array().unwrap() {
        let f = |k: &str| bx[k].as_f64().unwrap();
        let (x, y, w, h) = (f("x"), f("y"), f("w"), f("h"));
        boxes.insert(bx["id"].as_str().unwrap().into(), (x, y, w, h));
        let kind = bx["kind"].as_str().unwrap();
        let gold = kind == "data" || kind == "core";
        let dash = if kind == "out" { r#" stroke-dasharray="4 3""# } else { "" };
        o.push(format!(r#"<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="none" stroke="{}" stroke-width="{}"{dash}/>"#, if gold { GOLD } else { INK }, if gold { 2.0 } else { 1.2 }));
        o.push(text(x + 10.0, y + 22.0, bx["title_en"].as_str().unwrap(), 13.0, "start", INK, 500));
        for (i, l) in bx["lines_en"].as_array().unwrap().iter().enumerate() {
            o.push(text(x + 10.0, y + 40.0 + i as f64 * 17.0, l.as_str().unwrap(), 11.5, "start", SUB, 400));
        }
    }
    // the same routing as the drawing script and tests/ablauf.rs
    for ar in d["arrows"].as_array().unwrap() {
        let (ax, ay, aw, ah) = boxes[ar["from"].as_str().unwrap()];
        let (cx, cy, cw, ch) = boxes[ar["to"].as_str().unwrap()];
        let (x1, y1, x2, y2) = if ar["route"] == "h" {
            let y = (ay.max(cy) + (ay + ah).min(cy + ch)) / 2.0;
            if cx >= ax + aw { (ax + aw, y, cx, y) } else { (ax, y, cx + cw, y) }
        } else {
            let x = (ax.max(cx) + (ax + aw).min(cx + cw)) / 2.0;
            if cy >= ay + ah { (x, ay + ah, x, cy) } else { (x, ay, x, cy + ch) }
        };
        o.push(format!(r#"<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK}" stroke-width="1.2" marker-end="url(#ar)"/>"#));
    }
    svg(1260.0, 660.0, &o)
}

/// figure 2: distinct 3-digit alleles per gene, missed and extra, kir-wgs against T1K
fn fig_t1k(e: &Eval, title: &str) -> String {
    let (w, top, rh) = (760.0, 58.0, 19.0);
    let h = top + rh * GENES.len() as f64 + 40.0;
    let mut o = vec![text(0.0, 14.0, title, 12.0, "start", INK, 500)];
    // two panels: missed (truth not found) and extra (reported, not in the truth)
    let max = GENES.iter().flat_map(|g| ["kir-wgs", "T1K"].map(|t| {
        let k = format!("{t}/{g}");
        (e.g(&k, "distinct3_truth") - e.g(&k, "distinct3_found")).max(e.g(&k, "distinct3_extra"))
    })).max().unwrap().max(1);
    // whole-number ticks: four steps of a whole size
    let step = (max + 3) / 4;
    let max = (step * 4) as f64;
    let (x0, pw) = (110.0, 290.0);
    for (p, (lab, x)) in [("missed", x0), ("extra", x0 + pw + 40.0)].iter().enumerate() {
        o.push(text(*x, 40.0, if p == 0 { "missed (in the truth, not reported)" } else { "extra (reported, not in the truth)" }, 10.5, "start", SUB, 500));
        let _ = lab;
        o.push(line(*x, top - 6.0, *x, top + rh * GENES.len() as f64, LINE, 1.0));
        for t in 0..=4 {
            let v = (step * t) as f64;
            let xx = x + pw * v / max;
            o.push(text(xx, top + rh * GENES.len() as f64 + 14.0, &format!("{v}"), 9.5, "middle", SUB, 400));
        }
    }
    for (i, g) in GENES.iter().enumerate() {
        let y = top + rh * i as f64;
        o.push(text(x0 - 8.0, y + 12.0, g, 10.5, "end", INK, 400));
        for (j, (t, c)) in [("kir-wgs", GOLD), ("T1K", GREY)].iter().enumerate() {
            let k = format!("{t}/{g}");
            let miss = (e.g(&k, "distinct3_truth") - e.g(&k, "distinct3_found")) as f64;
            let extra = e.g(&k, "distinct3_extra") as f64;
            let yy = y + 2.0 + j as f64 * 7.5;
            o.push(rect(x0, yy, pw * miss / max, 6.5, c));
            o.push(rect(x0 + pw + 40.0, yy, pw * extra / max, 6.5, c));
        }
    }
    let ly = h - 10.0;
    o.push(rect(x0, ly - 8.0, 10.0, 8.0, GOLD));
    o.push(text(x0 + 15.0, ly, "kir-wgs", 10.0, "start", INK, 400));
    o.push(rect(x0 + 90.0, ly - 8.0, 10.0, 8.0, GREY));
    o.push(text(x0 + 105.0, ly, "T1K 1.0.10", 10.0, "start", INK, 400));
    svg(w, h, &o)
}

/// figure 3: what kir-wgs reports as certain at 3 digits, per gene (copies with a known protein)
fn fig_cert(e: &Eval, title: &str) -> String {
    let (w, top, rh) = (760.0, 34.0, 19.0);
    let h = top + rh * GENES.len() as f64 + 40.0;
    let mut o = vec![text(0.0, 14.0, title, 12.0, "start", INK, 500)];
    let max = GENES.iter().map(|g| e.g(g, "copies")).max().unwrap().max(1) as f64;
    let (x0, pw) = (110.0, 560.0);
    for (i, g) in GENES.iter().enumerate() {
        let y = top + rh * i as f64;
        o.push(text(x0 - 8.0, y + 12.0, g, 10.5, "end", INK, 400));
        let right = (e.g(g, "cert3") - e.g(g, "cert3_wrong")) as f64;
        let wrong = e.g(g, "cert3_wrong") as f64;
        let open = (e.g(g, "known3") - e.g(g, "cert3")) as f64;
        let new = (e.g(g, "copies") - e.g(g, "known3")) as f64;
        let mut x = x0;
        for (v, c) in [(right, OK), (wrong, BAD), (open, GREY), (new, PALE)] {
            o.push(rect(x, y + 3.0, pw * v / max, 12.0, c));
            x += pw * v / max;
        }
        o.push(text(x + 5.0, y + 13.0, &format!("{}", e.g(g, "copies")), 9.5, "start", SUB, 400));
    }
    let ly = h - 10.0;
    let mut x = x0;
    for (lab, c) in [("certain, right", OK), ("certain, wrong", BAD), ("not certain", GREY), ("new protein", PALE)] {
        o.push(rect(x, ly - 8.0, 10.0, 8.0, c));
        o.push(text(x + 15.0, ly, lab, 10.0, "start", INK, 400));
        x += 30.0 + lab.len() as f64 * 6.0;
    }
    svg(w, h, &o)
}

/// quantile p of sorted values, linear interpolation between the order statistics
fn quantile(s: &[f64], p: f64) -> f64 {
    let h = (s.len() - 1) as f64 * p;
    let (lo, hi) = (h.floor() as usize, h.ceil() as usize);
    s[lo] + (h - lo as f64) * (s[hi] - s[lo])
}

/// a round axis end from 0: steps of 1, 2, 2.5 or 5 times a power of ten, at most five steps
fn axis(max: f64) -> (f64, usize) {
    let raw = max / 5.0;
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 2.5, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    let n = (max / step).ceil() as usize;
    (step, n)
}

/// figure 4: run time of every run, wall time and CPU time (user + sys), as box plots per tool,
/// from the raw table of kir-wgs-validate timing
fn fig_time(raw: &str) -> String {
    let mut head: Vec<&str> = vec![];
    let mut samples: Vec<String> = vec![];
    let mut runs: HashMap<String, (Vec<f64>, Vec<f64>)> = HashMap::new();
    for l in raw.lines() {
        let c: Vec<&str> = l.split('\t').collect();
        if head.is_empty() {
            head = c;
            continue;
        }
        let col = |k: &str| c[head.iter().position(|h| *h == k).unwrap_or_else(|| panic!("raw.tsv: no column {k}"))];
        if col("exit") != "0" {
            continue;
        }
        let num = |k: &str| col(k).parse::<f64>().unwrap();
        if !samples.iter().any(|x| x == col("sample")) {
            samples.push(col("sample").to_string());
        }
        let r = runs.entry(col("tool").to_string()).or_default();
        r.0.push(num("wall_s"));
        r.1.push(num("user_s") + num("sys_s"));
    }
    let tools = ["kir-wgs", "T1K"];
    let (w, top, rh) = (760.0, 58.0, 26.0);
    let bottom = top + rh * tools.len() as f64;
    let h = bottom + 46.0;
    let n_runs = runs.values().map(|r| r.0.len()).min().unwrap_or(0);
    let title = format!("Run time of every run, {} samples, {n_runs} runs per tool", samples.len());
    let mut o = vec![text(0.0, 14.0, &title, 12.0, "start", INK, 500)];
    let (x0, pw) = (110.0, 290.0);
    for (p, lab) in ["wall time (s)", "CPU time, user + sys (s)"].iter().enumerate() {
        let x = x0 + p as f64 * (pw + 40.0);
        let vals = |t: &str| -> Vec<f64> {
            let r = &runs[t];
            let mut v = if p == 0 { r.0.clone() } else { r.1.clone() };
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v
        };
        let max = tools.iter().map(|t| *vals(t).last().unwrap()).fold(0.0, f64::max);
        let (step, n) = axis(max);
        let end = step * n as f64;
        let sx = |v: f64| x + pw * v / end;
        o.push(text(x, 40.0, lab, 10.5, "start", SUB, 500));
        o.push(line(x, top - 6.0, x, bottom, LINE, 1.0));
        o.push(line(x, bottom, x + pw, bottom, LINE, 1.0));
        for t in 0..=n {
            let v = step * t as f64;
            o.push(line(sx(v), bottom, sx(v), bottom + 4.0, LINE, 1.0));
            o.push(text(sx(v), bottom + 16.0, &format!("{v}"), 9.5, "middle", SUB, 400));
        }
        for (i, t) in tools.iter().enumerate() {
            let v = vals(t);
            let (q1, med, q3) = (quantile(&v, 0.25), quantile(&v, 0.5), quantile(&v, 0.75));
            let iqr = q3 - q1;
            let lo = *v.iter().find(|x| **x >= q1 - 1.5 * iqr).unwrap();
            let hi = *v.iter().rev().find(|x| **x <= q3 + 1.5 * iqr).unwrap();
            let yc = top + rh * i as f64 + rh / 2.0 - 3.0;
            let (bh, filled) = (12.0, *t == "kir-wgs");
            let c = if filled { GOLD } else { GREY };
            o.push(line(sx(lo), yc, sx(q1), yc, INK, 1.0));
            o.push(line(sx(q3), yc, sx(hi), yc, INK, 1.0));
            o.push(line(sx(lo), yc - 4.0, sx(lo), yc + 4.0, INK, 1.0));
            o.push(line(sx(hi), yc - 4.0, sx(hi), yc + 4.0, INK, 1.0));
            o.push(format!(
                r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{bh:.1}" fill="{}" stroke="{c}" stroke-width="1.2"/>"#,
                sx(q1),
                yc - bh / 2.0,
                (sx(q3) - sx(q1)).max(0.0),
                if filled { c } else { "none" }
            ));
            o.push(line(sx(med), yc - bh / 2.0, sx(med), yc + bh / 2.0, INK, 1.6));
            for x in v.iter().filter(|x| **x < lo || **x > hi) {
                o.push(format!(r#"<circle cx="{:.1}" cy="{yc:.1}" r="2.6" fill="none" stroke="{INK}" stroke-width="1"/>"#, sx(*x)));
            }
            if p == 0 {
                o.push(text(x0 - 8.0, yc + 4.0, t, 10.5, "end", INK, 400));
            }
        }
    }
    let ly = h - 10.0;
    o.push(rect(x0, ly - 8.0, 10.0, 8.0, GOLD));
    o.push(text(x0 + 15.0, ly, "kir-wgs", 10.0, "start", INK, 400));
    o.push(format!(r#"<rect x="{:.1}" y="{:.1}" width="9" height="7" fill="none" stroke="{GREY}" stroke-width="1.2"/>"#, x0 + 90.5, ly - 7.5));
    o.push(text(x0 + 105.0, ly, "T1K 1.0.10", 10.0, "start", INK, 400));
    svg(w, h, &o)
}

fn cell(s: &str) -> String {
    format!("[{}]", s.replace('[', "\\[").replace(']', "\\]"))
}

/// table 1: per gene on the unseen set
fn gene_table(e: &Eval) -> String {
    let mut c: Vec<String> = ["Gene", "Copy number right", "Copies", "3 digits right (known protein)", "Certain, wrong", "Extra kir-wgs", "Extra T1K"].iter().map(|s| format!("[*{s}*]")).collect();
    let mut row = |g: &str, k: &str, kw: &str, t1: &str| {
        c.push(cell(g));
        c.push(cell(&format!("{} / {}", e.g(k, "cn_ok"), e.g(k, "cn_n"))));
        c.push(cell(&e.g(k, "copies").to_string()));
        c.push(cell(&format!("{} / {}", e.g(k, "ok3"), e.g(k, "known3"))));
        c.push(cell(&format!("{} / {}", e.g(k, "cert3_wrong"), e.g(k, "cert3"))));
        c.push(cell(&e.g(kw, "distinct3_extra").to_string()));
        c.push(cell(&e.g(t1, "distinct3_extra").to_string()));
    };
    for g in GENES {
        row(g, g, &format!("kir-wgs/{g}"), &format!("T1K/{g}"));
    }
    row("All", "all", "kir-wgs", "T1K");
    format!("table(columns: 7, align: (left, right, right, right, right, right, right), {})", c.join(", "))
}

fn pct(k: i64, n: i64) -> String {
    format!("{:.1} %", 100.0 * k as f64 / n.max(1) as f64)
}

/// share k of n with its 95 % interval (Wilson score): "1.4 % (0.8 to 2.5 %)"
fn pct_ci(k: i64, n: i64) -> String {
    let (k, n, z) = (k as f64, n.max(1) as f64, 1.96_f64);
    let p = k / n;
    let d = 1.0 + z * z / n;
    let c = (p + z * z / (2.0 * n)) / d;
    let h = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt() / d;
    format!("{:.1} % (95 % interval {:.1} to {:.1} %)", 100.0 * p, 100.0 * (c - h), 100.0 * (c + h))
}

/// [@a, @b] -> [1, 2] in order of first citation; the numbered list replaces «refs»
fn cite(page: &str) -> String {
    let mut order: Vec<String> = vec![];
    let mut out = String::new();
    let mut rest = page;
    while let Some(i) = rest.find("[@") {
        let j = rest[i..].find(']').expect("unclosed citation") + i;
        out.push_str(&rest[..i]);
        let nums: Vec<String> = rest[i + 1..j]
            .split(',')
            .map(|k| {
                let k = k.trim().trim_start_matches('@').to_string();
                assert!(REFS.iter().any(|r| r.0 == k), "unknown reference {k}");
                if !order.contains(&k) {
                    order.push(k.clone());
                }
                (order.iter().position(|x| *x == k).unwrap() + 1).to_string()
            })
            .collect();
        out.push_str(&format!("[{}]", nums.join(", ")));
        rest = &rest[j + 1..];
    }
    out.push_str(rest);
    for r in REFS {
        assert!(order.iter().any(|k| k == r.0), "reference {} is never cited", r.0);
    }
    let list: Vec<String> = order.iter().map(|k| format!("+ {}", REFS.iter().find(|r| r.0 == k).unwrap().1.replace('*', "\\*"))).collect();
    out.replace("«refs»", &format!("#set text(size: 7.4pt)\n#set enum(numbering: \"1.\")\n{}", list.join("\n")))
}

fn fill(tpl: &str, v: &HashMap<String, String>) -> String {
    let mut out = String::new();
    let mut rest = tpl;
    while let Some(i) = rest.find('«') {
        out.push_str(&rest[..i]);
        let j = rest[i..].find('»').expect("unclosed «") + i;
        let k = &rest[i + '«'.len_utf8()..j];
        if k == "refs" {
            out.push_str("«refs»");
        } else {
            out.push_str(v.get(k).unwrap_or_else(|| panic!("no value for «{k}»")));
        }
        rest = &rest[j + '»'.len_utf8()..];
    }
    out.push_str(rest);
    out
}

fn set_values(v: &mut HashMap<String, String>, p: &str, e: &Eval) {
    let mut put = |k: &str, s: String| {
        v.insert(format!("{p}_{k}"), s);
    };
    let a = |k: &str| e.g("all", k);
    put("n", e.samples.to_string());
    put("cn_ok", a("cn_ok").to_string());
    put("cn_n", a("cn_n").to_string());
    put("cn_pct", pct(a("cn_ok"), a("cn_n")));
    put("copies", a("copies").to_string());
    put("known3", a("known3").to_string());
    put("new3", (a("copies") - a("known3")).to_string());
    put("ok3", a("ok3").to_string());
    put("ok3_pct", pct(a("ok3"), a("known3")));
    put("cert3", a("cert3").to_string());
    put("cert3_wrong", a("cert3_wrong").to_string());
    put("cert3_pct", pct(a("cert3") - a("cert3_wrong"), a("cert3")));
    put("cert3_wrong_ci", pct_ci(a("cert3_wrong"), a("cert3")));
    put("cn_ci", pct_ci(a("cn_ok"), a("cn_n")));
    put("known5", a("known5").to_string());
    put("ok5", a("ok5").to_string());
    put("cert5", a("cert5").to_string());
    put("cert5_wrong", a("cert5_wrong").to_string());
    let t = |tool: &str, k: &str| e.g(tool, k);
    put("d3_truth", t("kir-wgs", "distinct3_truth").to_string());
    put("kw_found", t("kir-wgs", "distinct3_found").to_string());
    put("kw_extra", t("kir-wgs", "distinct3_extra").to_string());
    put("kw_found_pct", pct(t("kir-wgs", "distinct3_found"), t("kir-wgs", "distinct3_truth")));
    put("kw_found_ci", pct_ci(t("kir-wgs", "distinct3_found"), t("kir-wgs", "distinct3_truth")));
    put("t1k_found_ci", pct_ci(t("T1K", "distinct3_found"), t("T1K", "distinct3_truth")));
    put("t1k_found", t("T1K", "distinct3_found").to_string());
    put("t1k_extra", t("T1K", "distinct3_extra").to_string());
    put("t1k_found_pct", pct(t("T1K", "distinct3_found"), t("T1K", "distinct3_truth")));
    put("kw_pres", t("kir-wgs", "presence_ok").to_string());
    put("t1k_pres", t("T1K", "presence_ok").to_string());
    put("pres_n", t("kir-wgs", "presence_n").to_string());
}

fn values(res: &str, version: &str, date: &str, doi: &str) -> (HashMap<String, String>, [Eval; 3]) {
    let mut v: HashMap<String, String> = HashMap::new();
    v.insert("title".into(), TITLE.into());
    v.insert("version".into(), version.into());
    v.insert("date".into(), date.into());
    v.insert("doi".into(), doi.into());
    let sets = [Eval::load(&format!("{res}/dev/eval.tsv")), Eval::load(&format!("{res}/check/eval.tsv")), Eval::load(&format!("{res}/unseen/eval.tsv"))];
    for (p, e) in ["dev", "chk", "un"].iter().zip(&sets) {
        set_values(&mut v, p, e);
    }
    v.insert("n_all".into(), sets.iter().map(|e| e.samples).sum::<i64>().to_string());
    // lower depth: the same 10 samples at 30x, 15x and 10x
    for x in ["30", "15", "10"] {
        let e = Eval::load(&format!("{res}/depth/eval_{x}x.tsv"));
        set_values(&mut v, &format!("x{x}"), &e);
    }
    // the database
    let db = read(&format!("{res}/db-stat.tsv"));
    let rel = db.lines().find_map(|l| l.strip_prefix("release\t")).unwrap().trim().to_string();
    let (mut n, mut cds) = (0i64, 0i64);
    for l in db.lines().skip(2) {
        let c: Vec<&str> = l.split('\t').collect();
        n += c[1].parse::<i64>().unwrap();
        cds += c[3].parse::<i64>().unwrap();
    }
    v.insert("db".into(), rel);
    v.insert("db_entries".into(), n.to_string());
    v.insert("db_cds".into(), cds.to_string());
    // run time: kir-wgs-validate timing
    let tm = read(&format!("{res}/timing/timing.tsv"));
    for l in tm.lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        let p = if c[0] == "kir-wgs" { "t_kw" } else { "t_t1k" };
        v.insert(format!("{p}_wall"), c[4].into());
        v.insert(format!("{p}_cpu"), c[5].into());
        v.insert(format!("{p}_mb"), c[6].into());
        v.insert("t_n".into(), c[1].into());
        v.insert("t_runs".into(), c[2].into());
    }
    let tsv = read(&format!("{res}/timing/setup.txt"));
    v.insert("t_setup".into(), tsv.trim().into());
    v.insert("table_un".into(), gene_table(&sets[2]));
    (v, sets)
}

pub fn main(a: &[&str]) {
    let (mut version, mut date, mut doi, mut typ, mut html) = (env!("CARGO_PKG_VERSION").to_string(), "November 2026".to_string(), "10.5281/zenodo.24661388".to_string(), None, None);
    let mut i = 0;
    while i < a.len() {
        let v = a.get(i + 1).map(|s| s.to_string()).unwrap_or_else(|| panic!("{} needs a value", a[i]));
        match a[i] {
            "--version" => version = v,
            "--date" => date = v,
            "--doi" => doi = v,
            "--typ" => typ = Some(v),
            "--html" => html = Some(v),
            o => panic!("unknown option {o}"),
        }
        i += 2;
    }
    let res = std::env::var("KIR_RESULTS").unwrap_or_else(|_| format!("{}/validation/results", env!("CARGO_MANIFEST_DIR")));
    let (v, sets) = values(&res, &version, &date, &doi);
    let src = cite(&fill(MAIN, &v));
    if let Some(p) = typ {
        std::fs::write(&p, &src).expect("write .typ");
    }
    let un = sets[2].samples;
    let figs = vec![
        ("fig1.svg".to_string(), fig_schema().into_bytes()),
        ("fig2.svg".to_string(), fig_t1k(&sets[2], &format!("Distinct 3-digit alleles per gene, {un} unseen samples")).into_bytes()),
        ("fig3.svg".to_string(), fig_cert(&sets[2], &format!("Gene copies by what kir-wgs states at 3 digits, {un} unseen samples")).into_bytes()),
        ("fig4.svg".to_string(), fig_time(&read(&format!("{res}/timing/raw.tsv"))).into_bytes()),
    ];
    let (pdf, pages) = pdf_bytes(&src, &figs);
    if let Some(p) = html {
        std::fs::write(&p, html_page(&v["title"], &version, &pages)).expect("write .html");
    }
    use std::io::Write;
    std::io::stdout().write_all(&pdf).unwrap();
}

#[cfg(feature = "paper")]
fn pdf_bytes(src: &str, figs: &[(String, Vec<u8>)]) -> (Vec<u8>, Vec<String>) {
    crate::typ::pdf(src, figs, (2026, 11, 28))
}

/// the HTML version: the same pages as the PDF, one SVG per page, so that both show the same text
fn html_page(title: &str, version: &str, pages: &[String]) -> String {
    let mut h = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>{title}</title>\n<meta name=\"description\" content=\"kir-wgs software report, version {version}. Peter Jungwirth, PJ Labs.\">\n<style>body{{margin:0;background:#e8e6dc;font-family:'IBM Plex Mono',monospace}}header{{max-width:860px;margin:0 auto;padding:16px;font-size:13px;color:#141413}}header a{{color:#8a6d00}}.page{{max-width:860px;margin:0 auto 24px;background:#fff;box-shadow:0 1px 4px rgba(0,0,0,.2)}}.page svg{{display:block;width:100%;height:auto}}@media print{{header{{display:none}}.page{{box-shadow:none;margin:0;break-after:page}}}}</style>\n</head>\n<body>\n<header>{title} · version {version} · <a href=\"kir-wgs-report.pdf\">PDF</a></header>\n"
    );
    for p in pages {
        // drop the XML declaration of each page; the SVG goes inline
        let p = p.find("<svg").map_or(p.as_str(), |i| &p[i..]);
        h.push_str("<div class=\"page\">");
        h.push_str(p);
        h.push_str("</div>\n");
    }
    h.push_str("</body>\n</html>\n");
    h
}

#[cfg(not(feature = "paper"))]
fn pdf_bytes(_: &str, _: &[(String, Vec<u8>)]) -> (Vec<u8>, Vec<String>) {
    eprintln!("the report needs the Typst feature: cargo build --release --features paper");
    std::process::exit(2)
}
