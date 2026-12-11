//! The short sections at the top of README.md ("Quickstart", "Why this is different") must not
//! carry numbers of their own: every number in "Why this is different" has to stand in the tables
//! and text further down, which other tests check against validation/results. So a new measurement
//! cannot leave an old number at the top (rule of the PJ Labs tools; the same test is in hla-wgs,
//! kir-wgs, lpa-wgs, brca12-wgs and apoe-wgs).
const ROOT: &str = env!("CARGO_MANIFEST_DIR");

/// the text of the section with this heading, and the README without the top sections
fn split(readme: &str, heading: &str) -> (String, String) {
    let start = readme.find(&format!("\n## {heading}\n")).unwrap_or_else(|| panic!("README: no section {heading}"));
    let body = &readme[start + 1..];
    let end = body[3..].find("\n## ").map(|i| i + 3).unwrap_or(body.len());
    let quick = readme.find("\n## Quickstart\n").expect("README: no section Quickstart");
    assert!(quick < start, "README: Quickstart comes before {heading}");
    let rest = format!("{}{}", &readme[..quick], &body[end..]);
    (body[..end].to_string(), rest)
}

/// every number in a text: runs of digits, with thousands commas and a decimal point inside
fn numbers(t: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let flush = |cur: &mut String, out: &mut Vec<String>| {
        let n = cur.trim_end_matches([',', '.']).to_string();
        if !n.is_empty() {
            out.push(n);
        }
        cur.clear();
    };
    for c in t.chars() {
        if c.is_ascii_digit() || (!cur.is_empty() && (c == ',' || c == '.')) {
            cur.push(c);
        } else {
            flush(&mut cur, &mut out);
        }
    }
    flush(&mut cur, &mut out);
    out
}

#[test]
fn top_numbers_stand_below() {
    let readme = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let (why, rest) = split(&readme, "Why this is different");
    let below = numbers(&rest);
    let mut n = 0;
    for x in numbers(&why) {
        assert!(below.contains(&x), "README \"Why this is different\": the number {x} stands nowhere below");
        n += 1;
    }
    assert!(n >= 5, "README \"Why this is different\" should show the main numbers");
}
