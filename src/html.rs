//! `PREFIX.html`: the result as one self-contained page for reading and printing, in German and
//! English (switch at the top). It shows every value of `PREFIX.json` (and so of `PREFIX.tsv`) and
//! is built from it and from the report part, so page, report and files never disagree.
use serde_json::Value;

/// concept DOI of kir-wgs on Zenodo; empty until the first release has one
pub const DOI: &str = "";
pub const REPO: &str = "https://github.com/pjlabsdev/kir-wgs";

const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

const CSS: &str = "
:root{color-scheme:light dark;--bg:light-dark(#ffffff,#0e0e0e);--ink:light-dark(#141414,#ececec);--mut:light-dark(#5f5f5f,#a3a3a3);--line:light-dark(#d6d6d6,#333);--box:light-dark(#f6f6f4,#171717);--acc:light-dark(#a88600,#d7af00);--accbg:light-dark(#fbf4d9,#2a2408)}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.6 'IBM Plex Mono',ui-monospace,Menlo,monospace;font-weight:400}
b,strong,h1,h2,h3,th{font-weight:500}
.bar{position:sticky;top:0;z-index:5;background:var(--bg);border-bottom:1px solid var(--line)}
.bar-in{max-width:1080px;margin:0 auto;padding:10px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;font-size:13px}.brand i{font-style:normal;color:var(--acc)}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:999px;padding:2px;gap:2px}
.seg button{font:inherit;font-size:12px;background:none;border:0;border-radius:999px;color:var(--mut);padding:4px 12px;cursor:pointer}
body[data-lang=de] .seg button[data-set=de],body[data-lang=en] .seg button[data-set=en]{background:var(--accbg);color:var(--ink)}
main{max-width:1080px;margin:0 auto;padding:32px 24px 56px}
body[data-lang=de] main.l-en,body[data-lang=en] main.l-de{display:none}
h1{font-size:28px;line-height:1.2;margin:0}
h2{font-size:17px;margin:36px 0 10px;color:var(--acc)}
.ruo{display:inline-block;border:1px solid var(--acc);color:var(--acc);border-radius:999px;padding:2px 12px;font-size:11px;margin:12px 0 4px}
.head{display:grid;grid-template-columns:repeat(4,1fr);border:1px solid var(--line);border-radius:6px;margin-top:18px}
.head div{padding:10px 14px;border-right:1px solid var(--line);border-bottom:1px solid var(--line)}
.head div:nth-child(4n){border-right:0}.head span{display:block;font-size:11px;color:var(--mut)}.head b{display:block;overflow-wrap:anywhere}
ul.find{list-style:none;padding:0;margin:0}ul.find li{padding:8px 0;border-bottom:1px solid var(--line)}
.lv{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:8px;border:1px solid var(--acc)}.lv.certain{background:var(--acc)}.lv.partial{background:linear-gradient(90deg,var(--acc) 50%,transparent 50%)}
.sm{color:var(--mut);font-size:12px}
.wide{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{text-align:left;vertical-align:top;padding:7px 10px 7px 0;border-bottom:1px solid var(--line)}
th{color:var(--mut);font-size:12px}
td.n{text-align:right;white-space:nowrap}
.cert{font-weight:500;white-space:nowrap}.rest{color:var(--mut)}
details{margin:4px 0}summary{cursor:pointer;color:var(--mut);font-size:12px}
.bars{display:flex;gap:18px;align-items:flex-end;height:120px;margin:12px 0}
.bars div{display:flex;flex-direction:column;align-items:center;gap:4px;font-size:12px}.bars i{display:block;width:42px;background:var(--acc)}
.ok{color:var(--acc)}.bad{color:#c0392b}
.note{border-left:3px solid var(--acc);background:var(--accbg);padding:10px 14px;margin:14px 0}
a{color:var(--acc)}
footer{margin-top:40px;border-top:1px solid var(--line);padding-top:14px;color:var(--mut);font-size:12px}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-center{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace}}
@media print{.bar{display:none}details{display:block}details>summary{display:none}details>*{display:block}}
@media (max-width:720px){.head{grid-template-columns:repeat(2,1fr)}}
";

/// the name with its certain part bold and the rest grey: KIR2DL1*003|0201
fn name_html(allele: &str, certain: &str) -> String {
    match allele.strip_prefix(certain) {
        Some(rest) if certain.contains('*') => format!("<span class=\"cert\">{}</span><span class=\"rest\">{}</span>", esc(certain), esc(rest)),
        _ => format!("<span class=\"cert\">{}</span> <span class=\"rest\">({})</span>", esc(certain), esc(allele)),
    }
}

fn val(v: &Value) -> String {
    match v {
        Value::Null => "-".into(),
        Value::String(s) => s.clone(),
        Value::Bool(b) => if *b { "✓".into() } else { "✗".into() },
        x => x.to_string(),
    }
}

fn one(rep: &Value, part: &Value, de: bool) -> String {
    let m = part["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string();
    let r = |t: &Value| esc(&crate::report::resolve(&m, t));
    let k = |key: &str| r(&serde_json::json!({"key": key}));
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    let h = &part["head"];
    let mut o = String::new();
    o.push_str(&format!("<h1>{} · {}</h1>\n<div class=\"ruo\">{}</div>\n", k("title"), esc(h["sample"].as_str().unwrap_or("")), r(&h["notice"])));
    let inputs: Vec<String> = list(&h["inputs"]).iter().map(|x| esc(x["name"].as_str().unwrap_or(""))).collect();
    let cells = [
        (t("Programm", "Program"), format!("kir-wgs {}", esc(&val(&rep["version"])))),
        (t("Datenbank", "Database"), format!("IPD-KIR {}", esc(&val(&rep["ipd_kir"])))),
        (t("Eingabe", "Input"), if inputs.is_empty() { "-".into() } else { inputs.join(", ") }),
        (t("Laufzeit", "Run time"), h["runtime_s"].as_f64().map(|s| format!("{s:.1} s")).unwrap_or("-".into())),
        (t("Read-Paare", "Read pairs"), val(&rep["pairs"])),
        (t("Paare mit KIR-Sequenz", "Pairs with KIR sequence"), val(&rep["pairs_kept"])),
        (t("Paare in der Typisierung", "Pairs used for typing"), val(&rep["pairs_used"])),
        (t("Tiefe der Flanken", "Flank depth"), val(&rep["flank_depth"])),
    ];
    o.push_str("<div class=\"head\">");
    for (a, b) in cells {
        o.push_str(&format!("<div><span>{a}</span><b>{b}</b></div>"));
    }
    o.push_str("</div>\n");

    o.push_str(&format!("<h2>{}</h2>\n<ul class=\"find\">\n", k("sec-findings")));
    for f in list(&part["findings"]) {
        let lv = f["certainty"]["level"].as_str().unwrap_or("none");
        let pc: Vec<String> = list(&f["certainty"]["per_copy"]).iter().map(|x| r(x)).collect();
        o.push_str(&format!("<li><span class=\"lv {lv}\"></span>{}{}</li>\n", r(&f["text"]), if pc.is_empty() { String::new() } else { format!(" <span class=\"sm\">({})</span>", pc.join("; ")) }));
    }
    o.push_str("</ul>\n");

    // copy number and copies: every field of PREFIX.json
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"wide\"><table><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th><th>{}</th><th>{}</th><th>{}</th></tr>\n", k("sec-results"), k("col-gene"), k("col-copies"), k("col-ratio"), k("col-cn-certain"), t("31-mere / Median", "31-mers / median"), k("col-allele"), k("col-resolution")));
    for c in list(&rep["copy_number"]) {
        let g = c["gene"].as_str().unwrap_or("");
        let mine: Vec<Value> = list(&rep["copies"]).into_iter().filter(|x| x["group"] == g).collect();
        let al: Vec<String> = mine.iter().map(|x| {
            let eq = list(&x["equal"]).iter().map(|e| esc(&val(e))).collect::<Vec<_>>();
            let cl = list(&x["close"]).iter().map(|e| esc(&val(e))).collect::<Vec<_>>();
            let mut s = name_html(x["allele"].as_str().unwrap_or(""), x["certain"].as_str().unwrap_or(""));
            if x["gene"] != g {
                s.push_str(&format!(" <span class=\"sm\">{}</span>", esc(&val(&x["gene"]))));
            }
            if !eq.is_empty() || !cl.is_empty() {
                s.push_str(&format!("<details><summary>{} {}, {} {}</summary><div class=\"sm\">{}: {}<br>{}: {}</div></details>", eq.len(), t("gleich gut", "equally good"), cl.len(), t("nicht ausgeschlossen", "not ruled out"), k("col-equal"), if eq.is_empty() { "-".into() } else { eq.join(", ") }, t("Nicht ausgeschlossen", "Not ruled out"), if cl.is_empty() { "-".into() } else { cl.join(", ") }));
            }
            // new coding sites: the copy is a new allele near the call
            let nv = list(&x["novel"]).iter().map(|e| esc(&val(e))).collect::<Vec<_>>();
            if !nv.is_empty() {
                s.push_str(&format!("<div class=\"sm\">{}: {}</div>", t("Neue Stelle in der kodierenden Sequenz (neues Allel nahe dem genannten)", "New site in the coding sequence (a new allele near the one named)"), nv.join("; ")));
            }
            s
        }).collect();
        let res: Vec<String> = mine.iter().map(|x| r(&serde_json::json!({"key": format!("res-{}", x["resolution"].as_str().unwrap_or("gene"))}))).collect();
        o.push_str(&format!(
            "<tr><td><b>{}</b></td><td class=\"n\">{}</td><td class=\"n\">{:.2}</td><td>{}</td><td class=\"n\">{} / {}</td><td>{}</td><td class=\"sm\">{}</td></tr>\n",
            esc(g),
            val(&c["copies"]),
            c["ratio"].as_f64().unwrap_or(0.0),
            if c["certain"].as_bool().unwrap_or(false) { "<span class=\"ok\">✓</span>".to_string() } else { format!("<span class=\"bad\">{}</span>", t("unsicher", "uncertain")) },
            val(&c["kmers"]),
            val(&c["median"]),
            if al.is_empty() { "-".into() } else { al.join("<br>") },
            if res.is_empty() { "-".into() } else { res.join("<br>") }
        ));
    }
    o.push_str("</table></div>\n");
    for x in list(&part["results"]).iter().filter(|x| x["kind"] == "chart") {
        let ys = list(&x["chart"]["y"]["values"]);
        let max = ys.iter().filter_map(|v| v.as_u64()).max().unwrap_or(1).max(1);
        o.push_str(&format!("<h3 class=\"sm\">{}</h3><div class=\"bars\">", r(&x["title"])));
        for (xv, yv) in list(&x["chart"]["x"]["values"]).iter().zip(ys.iter()) {
            let n = yv.as_u64().unwrap_or(0);
            o.push_str(&format!("<div>{n}<i style=\"height:{}px\"></i>{}</div>", 4 + n * 90 / max, r(&serde_json::json!({"key": format!("res-{}", xv.as_str().unwrap_or(""))}))));
        }
        o.push_str("</div>\n");
    }

    o.push_str(&format!("<h2>{}</h2>\n<table>", k("sec-quality")));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() { Some(true) => "<span class=\"ok\">✓</span>", Some(false) => "<span class=\"bad\">!</span>", None => "" };
        o.push_str(&format!("<tr><td>{mark}</td><td>{}</td><td class=\"n\">{}</td><td class=\"sm\">{}</td></tr>", r(&q["label"]), esc(&val(&q["value"])), r(&q["requirement"])));
    }
    o.push_str("</table>\n");
    o.push_str(&format!("<h2>{}</h2>\n<p>{}</p>\n<p>{}</p>\n", k("sec-method"), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("<h2>{}</h2>\n<ul>", k("sec-validation")));
    for v in list(&part["validation"]) {
        o.push_str(&format!("<li>{}</li>", r(&v["text"])));
    }
    o.push_str(&format!("</ul>\n<h2>{}</h2>\n<ul>", k("sec-limits")));
    for l in list(&part["limits"]) {
        o.push_str(&format!("<li>{}</li>", r(&l["text"])));
    }
    o.push_str(&format!("</ul>\n<h2>{}</h2>\n<ul>", k("sec-references")));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| x["url"].as_str().unwrap_or("").to_string());
        o.push_str(&format!("<li>{} <a href=\"{}\">{}</a></li>", esc(x["apa"].as_str().unwrap_or("")), esc(&link), esc(&link)));
    }
    o.push_str("</ul>\n");
    let cite = if DOI.is_empty() { format!("<a href=\"{REPO}\">{REPO}</a>") } else { format!("DOI <a href=\"https://doi.org/{DOI}\">{DOI}</a>") };
    o.push_str(&format!(
        "<footer>kir-wgs {} · {} · {} {} · crc32 {}</footer>\n",
        esc(&val(&rep["version"])),
        cite,
        t("Ergebnisdatei", "Result file"),
        esc(&val(&h["result"]["file"])),
        esc(&val(&h["result"]["crc32"]))
    ));
    o
}

/// the page from the result and its report part; first language from `KIR_WGS_LANG` (de/en) or `LANG`
pub fn render(rep: &Value, part: &Value) -> String {
    let lang = std::env::var("KIR_WGS_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase();
    let first = if lang.starts_with("de") { "de" } else { "en" };
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500));
    format!(
        "<!DOCTYPE html>\n<html lang=\"{first}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>kir-wgs · {}</title>\n<style>{css}</style></head><body data-lang=\"{first}\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> kir-wgs</div><nav class=\"seg\"><button type=\"button\" data-set=\"de\">Deutsch</button><button type=\"button\" data-set=\"en\">English</button></nav></div></header>\n<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n<script>\nfunction setL(l){{document.body.dataset.lang=l;document.documentElement.lang=l;try{{localStorage.setItem('kir-wgs-lang',l)}}catch(e){{}}}}\ntry{{const s=localStorage.getItem('kir-wgs-lang');if(s==='de'||s==='en')setL(s)}}catch(e){{}}\ndocument.querySelectorAll('nav.seg button').forEach(b=>b.addEventListener('click',()=>setL(b.dataset.set)));\naddEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));\n</script></body></html>\n",
        esc(part["head"]["sample"].as_str().unwrap_or("")),
        one(rep, part, true),
        one(rep, part, false)
    )
}

/// write PREFIX.html (and PREFIX.report.json, which it is built from) from PREFIX.json
pub fn write(prefix: &str) -> Result<(), String> {
    let (_, rep) = crate::report::load(prefix)?;
    crate::report::write(prefix)?;
    let part: Value = serde_json::from_str(&std::fs::read_to_string(format!("{prefix}.report.json")).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let out = format!("{prefix}.html");
    std::fs::write(&out, render(&rep, &part)).map_err(|e| format!("{out}: {e}"))
}

/// `kir-wgs html PREFIX.json`: the page again, e.g. after an update of the program
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("KW-E001", "usage: kir-wgs html PREFIX.json") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    write(prefix).unwrap_or_else(|e| if e.contains(".json") { crate::errors::fail("KW-E021", &e) } else { crate::errors::fail("KW-E020", &e) });
    eprintln!("[html] wrote {prefix}.html");
}

#[cfg(test)]
mod tests {
    /// the page shows every allele name of the result and both languages
    #[test]
    fn page_shows_everything() {
        let rep = serde_json::json!({"schema": "genome.kir.v1", "version": "9", "ipd_kir": "2.15.0", "pairs": 5, "pairs_kept": 4, "pairs_used": 3, "flank_depth": 30.0,
            "copy_number": [{"gene": "KIR2DL5", "ratio": 1.0, "copies": 1, "certain": true, "kmers": 9, "median": 15.0}],
            "copies": [{"group": "KIR2DL5", "gene": "KIR2DL5B", "allele": "KIR2DL5B*0020101", "certain": "KIR2DL5B*002", "resolution": "3", "equal": ["KIR2DL5B*0020102"], "close": ["KIR2DL5B*0020102", "KIR2DL5B*0030101"]}]});
        let dir = std::env::temp_dir().join(format!("kir-wgs-html-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S2");
        std::fs::write(p.with_extension("json"), rep.to_string()).unwrap();
        super::write(p.to_str().unwrap()).unwrap();
        let h = std::fs::read_to_string(p.with_extension("html")).unwrap();
        for s in ["KIR2DL5B*002</span><span class=\"rest\">0101", "KIR2DL5B*0020102", "KIR2DL5B*0030101", "KIR2DL5B</span>", "lang=\"de\"", "lang=\"en\"", "Kernaussagen", "Key findings", "counter(pages)"] {
            assert!(h.contains(s), "{s} missing");
        }
        assert!(!h.contains("[kir") && !h.contains("[res") && !h.contains("{ $"), "unresolved message");
        std::fs::remove_dir_all(&dir).ok();
    }
}
