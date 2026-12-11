//! The function figure docs/ablauf.html (English) and docs/ablauf.de.html (German): its schema is data (boxes, arrows from box to box). Every
//! arrow starts and ends at a box edge, crosses no other box, no two arrows overlap, every box but
//! the inputs has an arrow in, every text fits its box, and every number on the page with a
//! `data-v` source is the one in validation/results.
use serde_json::Value;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

struct B {
    id: String,
    x: f64,
    y: f64,
    w: f64,
    h: f64,
    kind: String,
}

/// the German page: the checks below look for German wording and number format; tests/ablauf_de.rs
/// keeps the English docs/ablauf.html in step with it
fn page() -> String {
    std::fs::read_to_string(format!("{ROOT}/docs/ablauf.de.html")).unwrap()
}

fn data() -> Value {
    let p = page();
    let a = p.find("<script type=\"application/json\" id=\"schema-data\">").unwrap();
    let a = a + p[a..].find('>').unwrap() + 1;
    let b = a + p[a..].find("</script>").unwrap();
    serde_json::from_str(&p[a..b]).unwrap()
}

/// the segment of an arrow, by the same rules as the drawing script
fn segment(a: &B, c: &B, route: &str) -> (f64, f64, f64, f64) {
    if route == "h" {
        let (lo, hi) = (a.y.max(c.y), (a.y + a.h).min(c.y + c.h));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px height", a.id, c.id);
        let y = (lo + hi) / 2.0;
        if c.x >= a.x + a.w { (a.x + a.w, y, c.x, y) } else {
            assert!(a.x >= c.x + c.w, "{} -> {}: boxes overlap horizontally", a.id, c.id);
            (a.x, y, c.x + c.w, y)
        }
    } else {
        let (lo, hi) = (a.x.max(c.x), (a.x + a.w).min(c.x + c.w));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px width", a.id, c.id);
        let x = (lo + hi) / 2.0;
        if c.y >= a.y + a.h { (x, a.y + a.h, x, c.y) } else {
            assert!(a.y >= c.y + c.h, "{} -> {}: boxes overlap vertically", a.id, c.id);
            (x, a.y, x, c.y + c.h)
        }
    }
}

/// an axis-parallel segment passes through the inside of a box (touching an edge is not)
fn crosses(s: (f64, f64, f64, f64), b: &B) -> bool {
    let (x1, x2) = (s.0.min(s.2), s.0.max(s.2));
    let (y1, y2) = (s.1.min(s.3), s.1.max(s.3));
    x2 > b.x && x1 < b.x + b.w && y2 > b.y && y1 < b.y + b.h
}

#[test]
fn schema_is_consistent() {
    let d = data();
    let boxes: Vec<B> = d["boxes"].as_array().unwrap().iter().map(|b| B {
        id: b["id"].as_str().unwrap().into(),
        x: b["x"].as_f64().unwrap(),
        y: b["y"].as_f64().unwrap(),
        w: b["w"].as_f64().unwrap(),
        h: b["h"].as_f64().unwrap(),
        kind: b["kind"].as_str().unwrap().into(),
    }).collect();
    let get = |id: &str| boxes.iter().find(|b| b.id == id).unwrap_or_else(|| panic!("no box {id}"));
    // boxes inside the picture, apart from each other, their text inside
    for (i, b) in boxes.iter().enumerate() {
        assert!(b.x >= 0.0 && b.y >= 0.0 && b.x + b.w <= 1260.0 && b.y + b.h <= 680.0, "{} outside", b.id);
        for c in &boxes[i + 1..] {
            let apart = b.x + b.w <= c.x || c.x + c.w <= b.x || b.y + b.h <= c.y || c.y + c.h <= b.y;
            assert!(apart, "{} and {} overlap", b.id, c.id);
        }
        let raw = &d["boxes"][i];
        // German on the page, English in the paper figure (kir-wgs-validate paper), same layout
        assert_eq!(raw["lines"].as_array().unwrap().len(), raw["lines_en"].as_array().unwrap().len(), "{}: lines_en", b.id);
        // IBM Plex Mono: 0.6 em per character, 8 units padding. The page draws the German text at 15
        // units (title at +22, lines from +40 every 19); the paper figure draws the English text at
        // 16.6 units (title at +24, lines from +44 every 20, 12 units below the last line), 6.7 pt in
        // the printed report, where 1260 units are 510 pt wide (the same as in paper.rs)
        for (tk, lk, size, first, step, pad) in [("title", "lines", 15.0, 40.0, 19.0, 5.0), ("title_en", "lines_en", 16.6, 44.0, 20.0, 12.0)] {
            let title = raw[tk].as_str().unwrap().chars().count() as f64 * size * 0.6;
            assert!(title <= b.w - 16.0, "{}: {tk} too wide", b.id);
            let lines = raw[lk].as_array().unwrap();
            for l in lines {
                assert!(l.as_str().unwrap().chars().count() as f64 * size * 0.6 <= b.w - 16.0, "{}: line too wide: {l}", b.id);
            }
            let last = if lines.is_empty() { first - 18.0 + pad } else { first + (lines.len() - 1) as f64 * step + pad };
            assert!(last <= b.h, "{}: {lk} too tall", b.id);
        }
    }
    // lane labels and lines lie between boxes
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        assert!(l["label_en"].as_str().is_some(), "lane {y} without label_en");
        for b in &boxes {
            assert!(!(y - 14.0 < b.y + b.h && y + 8.0 > b.y), "lane label at {y} touches box {}", b.id);
        }
    }
    let mut segs = vec![];
    for a in d["arrows"].as_array().unwrap() {
        let (f, t) = (get(a["from"].as_str().unwrap()), get(a["to"].as_str().unwrap()));
        let s = segment(f, t, a["route"].as_str().unwrap());
        for b in &boxes {
            if b.id != f.id && b.id != t.id {
                assert!(!crosses(s, b), "arrow {} -> {} crosses box {}", f.id, t.id, b.id);
            }
        }
        for (o, (of, ot)) in &segs {
            let o: &(f64, f64, f64, f64) = o;
            let same_line = (s.0 == s.2 && o.0 == o.2 && s.0 == o.0) || (s.1 == s.3 && o.1 == o.3 && s.1 == o.1);
            if same_line {
                let (a1, a2) = if s.0 == s.2 { (s.1.min(s.3), s.1.max(s.3)) } else { (s.0.min(s.2), s.0.max(s.2)) };
                let (b1, b2) = if o.0 == o.2 { (o.1.min(o.3), o.1.max(o.3)) } else { (o.0.min(o.2), o.0.max(o.2)) };
                assert!(a2 <= b1 || b2 <= a1, "arrows {} -> {} and {of} -> {ot} overlap", f.id, t.id);
            }
        }
        segs.push((s, (f.id.clone(), t.id.clone())));
    }
    // every box but the inputs has an arrow in; every input has an arrow out
    for b in &boxes {
        let into = segs.iter().any(|(_, (_, t))| *t == b.id);
        let out = segs.iter().any(|(_, (f, _))| *f == b.id);
        if b.kind == "in" {
            assert!(out && !into, "input {} must only have arrows out", b.id);
        } else {
            assert!(into, "box {} has no arrow in", b.id);
        }
        if b.kind == "out" {
            assert!(!out, "output {} has an arrow out", b.id);
        }
    }
}

/// names in the figure that the code must have
#[test]
fn names_match_code() {
    let p = page();
    let main = std::fs::read_to_string(format!("{ROOT}/src/main.rs")).unwrap();
    for ext in ["tsv", "json", "report.json", "html"] {
        assert!(main.contains(&format!("\"{ext}\"")), "output {ext} not written by src/main.rs");
    }
    for step in ["load_database", "read_input", "copy_number", "typing", "write_results"] {
        assert!(main.contains(&format!("begin(\"{step}\")")), "step {step} not in src/main.rs");
        assert!(p.contains(&format!("<code>{step}</code>")) || step == "copy_number" || step == "typing", "step {step} missing on the page");
    }
    let bamin = std::fs::read_to_string(format!("{ROOT}/src/bamin.rs")).unwrap();
    assert!(bamin.contains("(54_400_000, 55_100_000)") && p.contains("54.400.000-55.100.000"));
    assert!(bamin.contains("(54_911_500, 55_611_500)") && p.contains("54.911.500-55.611.500"));
    let reads = std::fs::read_to_string(format!("{ROOT}/src/reads.rs")).unwrap();
    assert!(reads.contains("unwrap_or(20)") && p.contains("mindestens 20 31-mere"));
}

/// every number with a data-v source is the value in validation/results
#[test]
fn numbers_from_validation() {
    let p = page();
    let mut n = 0;
    for (i, _) in p.match_indices("data-v=\"") {
        let r = &p[i + 8..];
        let src = &r[..r.find('"').unwrap()];
        let shown = &r[r.find('>').unwrap() + 1..r.find('<').unwrap()];
        let mut it = src.splitn(3, ':');
        let (file, row, col) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
        let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}")).unwrap();
        let want = if row == "#" {
            t.lines().find_map(|l| l.strip_prefix(&format!("# {col}\t"))).unwrap().trim().to_string()
        } else {
            // the header is the last line starting with "gene" or "tool" before the row
            let mut head: Vec<&str> = vec![];
            let mut val = None;
            for l in t.lines() {
                let c: Vec<&str> = l.split('\t').collect();
                if c[0] == "gene" || c[0] == "tool" {
                    head = c;
                } else if c[0] == row {
                    val = head.iter().position(|h| *h == col).map(|j| c[j].to_string());
                    if val.is_some() {
                        break;
                    }
                }
            }
            val.unwrap_or_else(|| panic!("{src}: not in {file}"))
        };
        assert_eq!(shown, want, "docs/ablauf.de.html shows {shown} for {src}, the file says {want}");
        n += 1;
    }
    assert!(n >= 8, "only {n} numbers with a source");
}

/// the validation tables of the README show the numbers of validation/results/{dev,check}/eval.tsv
#[test]
fn readme_numbers() {
    let r = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap();
    for (set, label) in [("dev", "development"), ("check", "check"), ("unseen", "unseen")] {
        let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{set}/eval.tsv")).unwrap();
        let get = |row: &str, col: &str| -> String {
            let mut head: Vec<&str> = vec![];
            for l in t.lines() {
                let c: Vec<&str> = l.split('\t').collect();
                if c[0] == "gene" || c[0] == "tool" {
                    head = c;
                } else if c[0] == row {
                    if let Some(j) = head.iter().position(|h| *h == col) {
                        return c[j].to_string();
                    }
                }
            }
            panic!("{set} {row} {col}")
        };
        let n = t.lines().find_map(|l| l.strip_prefix("# samples\t")).unwrap().trim();
        let a = r.find(&format!("| {n} {label} samples |")).unwrap_or_else(|| panic!("README.md has no table for {n} {label} samples"));
        let table = &r[a..a + r[a..].find("\n\n").unwrap_or(r.len() - a)];
        for want in [
            format!("| copy number right | {} / {} genes |", get("all", "cn_ok"), get("all", "cn_n")),
            format!("| alleles per copy right at 3 digits (known protein) | {} / {} |", get("all", "ok3"), get("all", "known3")),
            format!("| certain at 3 digits but wrong | {} / {} |", get("all", "cert3_wrong"), get("all", "cert3")),
            format!("| distinct 3-digit alleles found | {} / {} | {} / {} |", get("kir-wgs", "distinct3_found"), get("kir-wgs", "distinct3_truth"), get("T1K", "distinct3_found"), get("T1K", "distinct3_truth")),
            format!("| distinct 3-digit alleles wrong (extra) | {} | {} |", get("kir-wgs", "distinct3_extra"), get("T1K", "distinct3_extra")),
        ] {
            assert!(table.contains(&want), "README.md ({set}) does not show: {want}");
        }
    }
}
