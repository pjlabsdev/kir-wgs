//! `PREFIX.html`: the result as one self-contained page for reading and printing, in German and
//! English (switch at the top), in the look of the hla-wgs page: a head card, a result tab and a
//! tab with details per gene. It shows every value of `PREFIX.json` (and so of `PREFIX.tsv`) and
//! is built from it and from the report part, so page, report and files never disagree. The
//! graphics (gene map, copy-number plot, resolution chart, allele-name diagrams) are inline SVG,
//! so the page needs nothing from the network.
use serde_json::{json, Value};

/// concept DOI of kir-wgs on Zenodo (all versions)
pub const DOI: &str = "10.5281/zenodo.24661388";
pub const REPO: &str = "https://github.com/pjlabsdev/kir-wgs";
pub const ORCID: &str = "0009-0001-3351-1179";

const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");

/// the gene loci in their usual order in the KIR cluster on 19q13.4, centromeric to telomeric; the
/// first six form the centromeric half, the rest the telomeric half (from KIR2DL4 on). Genes in one
/// entry are variants at the same place: KIR2DL2/KIR2DL3 and KIR3DL1/KIR3DS1 are alleles of one
/// locus (IPD-KIR; Gourraud et al. 2010). KIR2DS1 and KIR2DS4 are separate loci.
const LOCI: [&[&str]; 11] = [
    &["KIR3DL3"], &["KIR2DS2"], &["KIR2DL3", "KIR2DL2"], &["KIR2DP1"], &["KIR2DL1"], &["KIR3DP1"],
    &["KIR2DL4"], &["KIR3DL1", "KIR3DS1"], &["KIR2DS1"], &["KIR2DS4"], &["KIR3DL2"],
];
/// genes of B haplotypes that lie in the centromeric half (between KIR2DL2 and KIR2DP1) or in the
/// telomeric half (between KIR3DS1 and KIR2DS1), depending on the haplotype
const MOVING: [&str; 3] = ["KIR2DL5", "KIR2DS3", "KIR2DS5"];
/// framework genes: present on (nearly) every haplotype
const FRAME: [&str; 4] = ["KIR3DL3", "KIR3DP1", "KIR2DL4", "KIR3DL2"];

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

const CSS: &str = r#"
:root{--bg:#FAF9F5;--surface:#FFFFFF;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc:#a88600;--acc-t:#8a6e00;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:0 1px 2px rgba(20,20,19,.04),0 10px 28px rgba(20,20,19,.055);--r:14px;--ease:cubic-bezier(.22,.61,.36,1)}
@media (prefers-color-scheme:dark){:root{--bg:#1C1C1E;--surface:#2C2C2E;--fg:#FFFFFF;--mut:rgba(235,235,245,.72);--soft-fg:rgba(235,235,245,.55);--line:#38383A;--hair:rgba(255,255,255,.1);--acc-t:#d7af00;--ok:#30D158;--okdot:#30D158;--warn:#E38B69;--soft:#242426;--f1:#FB8A5C;--f2:#E3B341;--f3:#9BCB5A;--f4:#4FC3D9;--shadow:0 1px 2px rgba(0,0,0,.28),0 12px 30px rgba(0,0,0,.3)}}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--fg);font:400 14px/1.6 'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;-webkit-font-smoothing:antialiased}
.bar{position:sticky;top:0;z-index:5;background:color-mix(in srgb,var(--bg) 82%,transparent);-webkit-backdrop-filter:saturate(180%) blur(18px);backdrop-filter:saturate(180%) blur(18px);border-bottom:1px solid var(--hair)}
.bar-in{max-width:1000px;margin:0 auto;padding:12px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;letter-spacing:.02em;font-size:13px}.brand i{font-style:normal;color:var(--acc-t)}
.seg{display:inline-flex;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:3px;gap:2px}
.seg button,.seg label{font:inherit;font-size:12px;font-weight:500;background:none;border:0;border-radius:999px;color:var(--soft-fg);padding:5px 14px;cursor:pointer;transition:background 140ms var(--ease),color 140ms var(--ease)}
.seg button:hover,.seg label:hover{color:var(--fg)}
body:has(#L-de:checked) nav.lang label[for=L-de],body:has(#L-en:checked) nav.lang label[for=L-en],body:has(#T-r:checked) nav.tabs label[for=T-r],body:has(#T-d:checked) nav.tabs label[for=T-d]{background:var(--surface);color:var(--fg);box-shadow:0 1px 2px rgba(20,20,19,.12)}
main{max-width:1000px;margin:0 auto;padding:40px 24px 64px}
input.sw{position:absolute;opacity:0;width:1px;height:1px;pointer-events:none}body:has(#L-de:checked) main.l-en,body:has(#L-en:checked) main.l-de{display:none}
body:has(#T-r:checked) section.tab-d,body:has(#T-d:checked) section.tab-r{display:none}body:has(input.sw:focus-visible) .seg{outline:2px solid var(--acc);outline-offset:2px}
.eyebrow{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin-bottom:8px}
h1{font-size:30px;line-height:1.2;font-weight:500;margin:0;letter-spacing:-.01em}
h2{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--soft-fg);margin:40px 0 12px}
nav.tabs{margin:28px 0 4px}
.ruo{font-size:11px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--acc-t);border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);border-radius:999px;display:inline-block;padding:3px 12px;margin:0 0 22px}
.head{display:grid;grid-template-columns:repeat(4,1fr);gap:0;margin-top:22px;background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);overflow:hidden}
.head div{padding:12px 16px;border-right:1px solid var(--hair);border-bottom:1px solid var(--hair);min-width:0}.head div:nth-child(4n){border-right:0}.head div:nth-last-child(-n+4){border-bottom:0}
.head span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg)}.head b{display:block;font-weight:500;font-size:13px;margin-top:3px;overflow-wrap:anywhere}.head b span.nw{display:inline-block;max-width:100%;box-sizing:border-box;padding-left:2ch;text-indent:-2ch;font-size:inherit;letter-spacing:normal;text-transform:none;color:inherit;margin:0}
.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:28px}
.card{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);padding:18px 18px 16px;box-shadow:var(--shadow)}
.card b{display:block;font-size:26px;line-height:1.15;font-weight:500;letter-spacing:-.01em}
.card span{display:block;margin-top:6px;color:var(--soft-fg);font-size:12px;line-height:1.4}
.card.w b{color:var(--warn)}
.panel{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:6px 20px;overflow-x:auto}
.panel.fig{padding:16px 20px 10px}
table{width:100%;border-collapse:collapse}
th{font-weight:500;text-align:left;color:var(--soft-fg);font-size:11px;letter-spacing:.06em;text-transform:uppercase;border-bottom:1px solid var(--line);padding:12px 12px 10px 0}
td{border-bottom:1px solid var(--hair);padding:11px 12px 11px 0;vertical-align:top}
tr:last-child td{border-bottom:0}
td.g{font-weight:500;white-space:nowrap}
td.n{text-align:right;white-space:nowrap}
tr.absent td{color:var(--soft-fg)}tr.absent td.g{font-weight:400}
.copies{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(19em,100%),1fr));gap:6px 28px}
.full{display:block;color:var(--soft-fg);font-size:12px}
.nm{white-space:nowrap;font-weight:500;letter-spacing:.01em}.nm .gn{color:var(--soft-fg);font-weight:400}
.fd{-webkit-print-color-adjust:exact;print-color-adjust:exact}
.fd.k1{color:var(--f1)}.fd.k2{color:var(--f2)}.fd.k3{color:var(--f3)}
.fd.off{color:var(--soft-fg);font-weight:400}
.note{color:var(--soft-fg);font-size:12px;line-height:1.55}
.warn{color:var(--warn)}
.ok{color:var(--ok)}
a{color:var(--acc-t);text-decoration:none}a:hover{text-decoration:underline}
.alert{margin:22px 0 0;padding:12px 16px;border-radius:var(--r);background:color-mix(in srgb,var(--acc) 12%,var(--surface));border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);font-size:12px;line-height:1.55}
.kv{color:var(--mut);font-size:12px;margin:10px 0}
.kv b{color:var(--fg);font-weight:500}
ul.find{list-style:none;padding:0;margin:0}ul.find li{padding:10px 0;border-bottom:1px solid var(--hair);font-size:13px}ul.find li:last-child{border-bottom:0}
.lv{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:10px;border:1px solid var(--okdot);vertical-align:1px;-webkit-print-color-adjust:exact;print-color-adjust:exact}.lv.certain{background:var(--okdot)}.lv.partial{background:linear-gradient(90deg,var(--okdot) 50%,transparent 50%)}.lv.none{border-color:var(--line)}
details{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);margin:0 0 10px;padding:0 20px;box-shadow:0 1px 2px rgba(20,20,19,.04);transition:box-shadow 220ms var(--ease)}
details[open]{box-shadow:var(--shadow);padding-bottom:12px}
summary{cursor:pointer;list-style:none;padding:14px 0;display:flex;align-items:baseline;gap:12px;flex-wrap:wrap}summary::-webkit-details-marker{display:none}
summary:after{content:'';margin-left:auto;width:7px;height:7px;border-right:1.5px solid var(--soft-fg);border-bottom:1.5px solid var(--soft-fg);transform:rotate(-45deg);transition:transform 220ms var(--ease);align-self:center}
details[open] summary:after{transform:rotate(45deg)}
summary b{font-weight:500;min-width:6em}summary .c{color:var(--soft-fg);font-size:12px}
h4.ah{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin:18px 0 2px;padding-top:12px;border-top:1px solid var(--hair)}details h4.ah:first-of-type{border-top:0;padding-top:0}
.legend{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:16px 20px 6px;margin:0 0 14px;overflow-x:auto}.legend .note{margin:2px 0 10px}.legend h3{font-size:12px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg);margin:0 0 6px}
.alist{font-size:12px;color:var(--mut);margin:4px 0 10px;overflow-wrap:anywhere}.alist b{color:var(--fg);font-weight:500}
svg{-webkit-print-color-adjust:exact;print-color-adjust:exact;display:block;max-width:100%;height:auto;overflow:visible}
svg text{font-family:'IBM Plex Mono',ui-monospace,monospace}
@media (max-width:720px){.panel svg:not(.fdia){min-width:640px;max-width:none}}
svg.fdia{margin:6px 0 10px}
svg.fdia .fn{font:500 18px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--fg)}svg.fdia .fg{fill:var(--soft-fg);font-weight:400}
svg.fdia .br,svg.fdia .ln{fill:none!important;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
svg.fdia .k1{stroke:var(--f1);fill:var(--f1)}svg.fdia .k2{stroke:var(--f2);fill:var(--f2)}svg.fdia .k3{stroke:var(--f3);fill:var(--f3)}
svg.fdia tspan.fk1{fill:var(--f1)}svg.fdia tspan.fk2{fill:var(--f2)}svg.fdia tspan.fk3{fill:var(--f3)}svg.fdia tspan.off{fill:var(--soft-fg);font-weight:400}
svg.fdia .br.off,svg.fdia .ln.off{stroke:var(--line);stroke-dasharray:3 3}svg.fdia circle.off{fill:var(--line);stroke:none}svg.fdia circle{stroke:none}
svg.fdia .lb{font:400 12px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--mut)}svg.fdia .lb.off{fill:var(--soft-fg)}
svg .ax{font-size:11px;fill:var(--soft-fg)}svg .axt{font-size:11px;fill:var(--soft-fg);letter-spacing:.06em}
svg .grid{stroke:var(--line);stroke-width:1}svg .band{fill:var(--soft)}
svg .axl{stroke:var(--soft-fg);stroke-width:1}svg .ax.n{font-size:10px}
svg .bx .wh{stroke:var(--f4);stroke-width:1.4}svg .bx .bb{fill:color-mix(in srgb,var(--f4) 28%,var(--surface));stroke:var(--f4);stroke-width:1.4}svg .bx .md{stroke:var(--fg);stroke-width:2}
svg .bx.ref .wh,svg .bx.ref .bb{stroke:var(--soft-fg)}svg .bx.ref .bb{fill:var(--soft)}
svg .dot.ok{fill:var(--okdot)}svg .dot.bad{fill:var(--warn)}svg .dot.zero{fill:var(--surface);stroke:var(--soft-fg);stroke-width:1.4}
svg .vl{font-size:11px;fill:var(--mut);font-weight:500}svg .vl.bad{fill:var(--warn)}
svg .gb{stroke-width:1.4}svg .gb.a{fill:color-mix(in srgb,var(--f4) 16%,var(--surface));stroke:var(--f4)}svg .gb.b{fill:color-mix(in srgb,var(--acc) 18%,var(--surface));stroke:var(--acc)}svg .gb.no{fill:none;stroke:var(--line);stroke-dasharray:4 3}
svg .gt{font-size:11px;font-weight:500;fill:var(--fg)}svg .gt.no{fill:var(--soft-fg);font-weight:400}svg .gc{font-size:11px;fill:var(--mut)}svg .gc.bad{fill:var(--warn);font-weight:500}
svg .sep{stroke:var(--soft-fg);stroke-dasharray:2 3}svg .fw{stroke:var(--fg);stroke-width:2}
svg .rb.r-gene{fill:var(--soft-fg)}svg .rb.r-3{fill:var(--f1)}svg .rb.r-5{fill:var(--f2)}svg .rb.r-7{fill:var(--f3)}
.keys{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:11px;color:var(--soft-fg);margin:6px 0 4px}.keys i{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-2px;margin-right:6px;border:1.4px solid;-webkit-print-color-adjust:exact;print-color-adjust:exact}
.keys i.a{background:color-mix(in srgb,var(--f4) 16%,var(--surface));border-color:var(--f4)}.keys i.b{background:color-mix(in srgb,var(--acc) 18%,var(--surface));border-color:var(--acc)}.keys i.no{border-color:var(--line);border-style:dashed}.keys i.fw{border:0;border-top:2px solid var(--fg);border-radius:0;height:6px}
.keys i.ok{background:var(--okdot);border-color:var(--okdot);border-radius:50%}.keys i.bad{background:var(--warn);border-color:var(--warn);border-radius:50%}.keys i.band{background:var(--soft);border-color:var(--line)}.keys i.bxk{background:color-mix(in srgb,var(--f4) 28%,var(--surface));border-color:var(--f4)}
.prose{padding:8px 20px}.prose p,.prose li{margin:10px 0;color:var(--mut);font-size:13px;line-height:1.65}.prose ul{padding-left:18px}
.tip{cursor:help;text-decoration:underline dotted color-mix(in srgb,var(--soft-fg) 70%,transparent);text-underline-offset:3px;text-decoration-thickness:1px;outline:none}.tip:focus-visible{outline:2px solid var(--acc);outline-offset:2px;border-radius:3px}
#tt{position:fixed;z-index:50;max-width:min(420px,calc(100vw - 24px));background:var(--fg);color:var(--bg);font:400 11.5px/1.55 'IBM Plex Mono',ui-monospace,monospace;letter-spacing:0;text-transform:none;white-space:pre-line;padding:10px 12px;border-radius:10px;box-shadow:0 8px 28px rgba(20,20,19,.22);pointer-events:none;opacity:0;transform:translateY(2px);transition:opacity 120ms var(--ease),transform 120ms var(--ease)}#tt.on{opacity:1;transform:none}
footer{margin-top:48px;border-top:1px solid var(--line);padding-top:18px;color:var(--soft-fg);font-size:12px}
footer p{margin:6px 0}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}@bottom-left{content:'kir-wgs · RUO';font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}}
@media print{.bar,nav.tabs{display:none}summary:after{display:none}#tt{display:none}.tip{text-decoration:none}:root{--bg:#fff;--surface:#fff;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc-t:#8a6e00;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:none}main{padding:0;max-width:none}a{color:inherit}tr,summary,.kv,svg{break-inside:avoid}h2,h4{break-after:avoid}body{font-size:11px}.card,.panel,details,.legend{box-shadow:none}.head{grid-template-columns:repeat(4,1fr)}}
@media (max-width:720px){.cards{grid-template-columns:repeat(2,1fr)}h1{font-size:24px}.panel,details{padding-left:14px;padding-right:14px}#tt{max-width:calc(100vw - 16px)}.head{grid-template-columns:repeat(2,1fr)}.head div:nth-child(4n){border-right:1px solid var(--hair)}.head div:nth-child(2n){border-right:0}.head div:nth-last-child(-n+4){border-bottom:1px solid var(--hair)}.head div:nth-last-child(-n+2){border-bottom:0}}
"#;

const JS: &str = r#"
// the switches work without JavaScript (radio fields and CSS); the script only remembers the language
const L=document.getElementById('L-de'),E=document.getElementById('L-en');
try{const s=localStorage.getItem('kir-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}catch(e){}
function lang(){const l=L.checked?'de':'en';document.documentElement.lang=l;try{localStorage.setItem('kir-wgs-lang',l)}catch(e){}}
[L,E].forEach(x=>x.addEventListener('change',lang));lang();
document.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));
const tt=document.createElement('div');tt.id='tt';tt.setAttribute('role','tooltip');document.body.appendChild(tt);let cur=null;
function showT(el){cur=el;tt.textContent=el.dataset.tip;tt.classList.add('on');const r=el.getBoundingClientRect(),w=tt.offsetWidth,h=tt.offsetHeight;let x=Math.min(Math.max(8,r.left),innerWidth-w-8),y=r.bottom+8;if(y+h>innerHeight-8)y=Math.max(8,r.top-h-8);tt.style.left=x+'px';tt.style.top=y+'px'}
function hideT(){cur=null;tt.classList.remove('on')}
document.addEventListener('pointerover',e=>{if(e.pointerType!=='mouse')return;const el=e.target.closest('[data-tip]');if(el&&el!==cur)showT(el);else if(!el&&cur)hideT()});
document.addEventListener('focusin',e=>{const el=e.target.closest('[data-tip]');if(el)showT(el)});document.addEventListener('focusout',hideT);
document.addEventListener('click',e=>{const el=e.target.closest('[data-tip]');if(el&&el.tagName!=='A')showT(el);else if(!el)hideT()});
addEventListener('scroll',hideT,{passive:true});addEventListener('keydown',e=>{if(e.key==='Escape')hideT()});
addEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));
"#;

fn val(v: &Value) -> String {
    match v {
        Value::Null => "-".into(),
        Value::String(s) => s.clone(),
        Value::Bool(b) => if *b { "✓".into() } else { "✗".into() },
        x => x.to_string(),
    }
}

/// a label with an explanation shown on hover, focus or tap
fn tip(text: &str, explain: &str) -> String {
    format!("<span class=\"tip\" tabindex=\"0\" data-tip=\"{}\">{text}</span>", esc(explain))
}

/// the gene without the leading KIR, for narrow axis labels
fn short(g: &str) -> &str {
    g.strip_prefix("KIR").unwrap_or(g)
}

/// the allele name split into the part before the digits (`KIR2DL1*`) and its three fields:
/// digits 1–3 (protein), 4–5 (synonymous change in the coding sequence), 6–7 (outside it)
fn fields(allele: &str) -> (String, Vec<String>) {
    let Some((g, d)) = allele.split_once('*') else { return (allele.to_string(), vec![]) };
    let c: Vec<char> = d.chars().collect();
    let mut f = vec![];
    for (a, b) in [(0, 3), (3, 5), (5, usize::MAX)] {
        if a < c.len() {
            f.push(c[a..b.min(c.len())].iter().collect());
        }
    }
    (format!("{g}*"), f)
}

/// how many fields the resolution makes certain
fn n_on(res: &str) -> usize {
    match res {
        "7" => 3,
        "5" => 2,
        "3" => 1,
        _ => 0,
    }
}

/// the name with each field in its colour, the certain ones strong and the rest grey:
/// KIR2DL1*003|02|18; when the certain name is not a prefix of the allele, both are shown
fn name_html(allele: &str, certain: &str, res: &str) -> String {
    if !allele.starts_with(certain) || !allele.contains('*') {
        return format!("<span class=\"nm\">{}</span> <span class=\"c\">({})</span>", esc(certain), esc(allele));
    }
    let (g, f) = fields(allele);
    let on = n_on(res);
    let mut s = format!("<span class=\"nm\"><span class=\"gn\">{}</span>", esc(&g));
    for (i, x) in f.iter().enumerate() {
        s.push_str(&format!("<span class=\"fd k{}{}\">{}</span>", i + 1, if i < on { "" } else { " off" }, esc(x)));
    }
    s.push_str("</span>");
    s
}

/// the allele name with a bracket under each field and a line to what the field means and
/// whether the reads support it (the diagram of the hla-wgs page, for the KIR digits)
fn fdia(allele: &str, res: &str, de: bool) -> String {
    let (g, f) = fields(allele);
    if f.is_empty() {
        return String::new();
    }
    let on = n_on(res);
    let cw = 10.8;
    let n_chars = g.chars().count() + f.iter().map(|x| x.chars().count()).sum::<usize>();
    let lx = 4.0 + n_chars as f64 * cw + 26.0;
    let what = if de {
        ["Stellen 1–3 · Protein: andere Aminosäuren", "Stellen 4–5 · stille Änderung in der kodierenden Sequenz", "Stellen 6–7 · Änderung außerhalb der kodierenden Sequenz"]
    } else {
        ["Digits 1–3 · protein: other amino acids", "Digits 4–5 · silent change in the coding sequence", "Digits 6–7 · change outside the coding sequence"]
    };
    let (yes, no) = if de { ("✓ gesichert", "? nicht gesichert") } else { ("✓ supported", "? not supported") };
    let nf = f.len();
    let h = 50 + 24 * (nf - 1) + 14;
    let mut s = format!("<svg class=\"fdia\" viewBox=\"0 0 960 {h}\" width=\"960\" role=\"img\" aria-label=\"{}\"><text x=\"4\" y=\"20\" class=\"fn\"><tspan class=\"fg\">{}</tspan>", esc(allele), esc(&g));
    for (i, x) in f.iter().enumerate() {
        s.push_str(&format!("<tspan class=\"fk{}{}\">{}</tspan>", i + 1, if i < on { "" } else { " off" }, esc(x)));
    }
    s.push_str("</text>");
    let mut x = 4.0 + g.chars().count() as f64 * cw;
    for (i, fx) in f.iter().enumerate() {
        let w = fx.chars().count() as f64 * cw;
        let (a, b) = (x + 1.0, x + w - 1.0);
        let m = (a + b) / 2.0;
        let y = 50.0 + 24.0 * (nf - 1 - i) as f64;
        let off = if i < on { "" } else { " off" };
        let k = i + 1;
        s.push_str(&format!(
            "<path class=\"br k{k}{off}\" d=\"M{a:.1} 27 v5 H{b:.1} v-5\"/><path class=\"ln k{k}{off}\" d=\"M{m:.1} 32 V{y:.1} H{lx:.1}\"/><circle class=\"k{k}{off}\" cx=\"{lx:.1}\" cy=\"{y:.1}\" r=\"2.6\"/><text class=\"lb{off}\" x=\"{:.1}\" y=\"{:.1}\">{} · {}</text>",
            lx + 8.0,
            y + 4.0,
            what[i.min(2)],
            if i < on { yes } else { no }
        ));
        x += w;
    }
    s.push_str("</svg>");
    s
}

/// the gene loci in their order on the chromosome, as boxes: variants of one place stacked,
/// framework genes marked, genes of A haplotypes, genes only B haplotypes carry and absent genes
/// dashed; the three B genes whose place changes between haplotypes apart; in each box the copies
fn gene_map(rep: &Value, de: bool) -> String {
    let cn = rep["copy_number"].as_array().cloned().unwrap_or_default();
    let (w, step, bw, y0, bh) = (960.0, 66.0, 60.0, 30.0, 60.0);
    let gap = 28.0;
    let nl = LOCI.len() as f64;
    let mx = 2.0 + nl * step + gap;
    let mut s = format!("<svg viewBox=\"0 0 {w} 136\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", if de { "Gen-Karte der KIR-Region" } else { "Gene map of the KIR region" });
    s.push_str(&format!(
        "<text class=\"axt\" x=\"2\" y=\"12\">{}</text><text class=\"axt\" x=\"{:.1}\" y=\"12\" text-anchor=\"end\">{}</text><text class=\"axt\" x=\"{mx:.1}\" y=\"12\">{}</text>",
        if de { "◂ ZENTROMERISCH" } else { "◂ CENTROMERIC" },
        2.0 + nl * step - 6.0,
        if de { "TELOMERISCH ▸" } else { "TELOMERIC ▸" },
        if de { "LAGE WECHSELND" } else { "PLACE VARIES" }
    ));
    let gene_box = |s: &mut String, g: &str, x: f64, y: f64, h: f64, mv: bool| {
        let c = cn.iter().find(|c| c["gene"] == g);
        let n = c.and_then(|c| c["copies"].as_u64()).unwrap_or(0);
        let sure = c.and_then(|c| c["certain"].as_bool()).unwrap_or(true);
        let ratio = c.and_then(|c| c["ratio"].as_f64()).unwrap_or(0.0);
        let b = crate::report::B_GENES.contains(&g);
        let cls = if n == 0 { "no" } else if b { "b" } else { "a" };
        let mut title = if de {
            format!("{g} · Kopien {n} · Verhältnis {ratio:.2}{}{}", if sure { "" } else { " · Kopienzahl unsicher" }, if b { " · nur auf B-Haplotypen" } else { "" })
        } else {
            format!("{g} · copies {n} · ratio {ratio:.2}{}{}", if sure { "" } else { " · copy number uncertain" }, if b { " · only on B haplotypes" } else { "" })
        };
        if mv {
            title.push_str(if de { " · zentromerisch oder telomerisch, je nach Haplotyp" } else { " · centromeric or telomeric, depending on the haplotype" });
        }
        let cnt = format!("{}{}", if n == 0 { "–".to_string() } else { format!("×{n}") }, if sure { "" } else { "?" });
        let (ty, cy) = if h > 40.0 { (y + 25.0, y + 44.0) } else { (y + 18.0, y + 18.0) };
        let (tx, cx, anchor) = if h > 40.0 { (x + bw / 2.0, x + bw / 2.0, "middle") } else { (x + 6.0, x + bw - 5.0, "start") };
        s.push_str(&format!(
            "<g><title>{}</title><rect class=\"gb {cls}\" x=\"{x:.1}\" y=\"{y:.1}\" width=\"{bw}\" height=\"{h}\" rx=\"7\"/><text class=\"gt{}\" x=\"{tx:.1}\" y=\"{ty:.1}\" text-anchor=\"{anchor}\">{}</text><text class=\"gc{}\" x=\"{cx:.1}\" y=\"{cy:.1}\" text-anchor=\"{}\">{}</text></g>",
            esc(&title),
            if n == 0 { " no" } else { "" },
            esc(short(g)),
            if sure { "" } else { " bad" },
            if h > 40.0 { "middle" } else { "end" },
            cnt
        ));
    };
    for (i, locus) in LOCI.iter().enumerate() {
        let x = 2.0 + i as f64 * step;
        if i == 6 {
            s.push_str(&format!("<line class=\"sep\" x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\"/>", x - 3.0, y0 - 10.0, x - 3.0, y0 + bh + 26.0));
        }
        if locus.iter().any(|g| FRAME.contains(g)) {
            s.push_str(&format!("<line class=\"fw\" x1=\"{x:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\"/>", y0 - 6.0, x + bw, y0 - 6.0));
        }
        if locus.len() == 1 {
            gene_box(&mut s, locus[0], x, y0, bh, false);
        } else {
            let hh = (bh - 4.0) / 2.0;
            gene_box(&mut s, locus[0], x, y0, hh, false);
            gene_box(&mut s, locus[1], x, y0 + hh + 4.0, hh, false);
        }
    }
    for (i, g) in MOVING.iter().enumerate() {
        gene_box(&mut s, g, mx + i as f64 * step, y0, bh, true);
    }
    s.push_str(&format!(
        "<text class=\"ax\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text><text class=\"ax\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text></svg>",
        2.0 + 3.0 * step - 3.0,
        y0 + bh + 22.0,
        if de { "zentromerische Hälfte" } else { "centromeric half" },
        2.0 + (6.0 + nl) / 2.0 * step - 3.0,
        y0 + bh + 22.0,
        if de { "telomerische Hälfte" } else { "telomeric half" }
    ));
    s
}

/// the copy-number ratio of every gene against whole numbers, with the band of ±0.3 in which
/// the copy number counts as certain
fn cn_plot(rep: &Value, det: Option<&Value>, de: bool) -> String {
    let cn = rep["copy_number"].as_array().cloned().unwrap_or_default();
    if cn.is_empty() {
        return String::new();
    }
    // the box of each gene from PREFIX.details.json (same order and names as copy_number); the
    // flank box comes first, as the reference of two copies
    let boxes: Vec<Value> = det.and_then(|d| d["genes"].as_array().cloned()).unwrap_or_default();
    let gbox = |g: &str| boxes.iter().find(|b| b["gene"] == g).cloned();
    let flank = det.map(|d| d["flank"].clone()).filter(|f| f["box"].is_array());
    let max = cn.iter().filter_map(|c| c["ratio"].as_f64()).chain(boxes.iter().filter_map(|b| b["box"][4].as_f64())).chain(flank.iter().filter_map(|f| f["box"][4].as_f64())).fold(0.0, f64::max);
    let ymax = (max + 0.5).ceil().max(4.0);
    let (w, h, l, r, t, b) = (960.0, if det.is_some() { 286.0 } else { 270.0 }, 46.0, 10.0, 16.0, if det.is_some() { 60.0 } else { 44.0 });
    let pw = w - l - r;
    let ph = h - t - b;
    let y = |v: f64| t + ph * (1.0 - v / ymax);
    let cols = cn.len() + usize::from(flank.is_some());
    let step = pw / cols as f64;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", if de { "Kopienverhältnis je Gen" } else { "Copy-number ratio per gene" });
    for k in 0..=ymax as u32 {
        let k = k as f64;
        let (lo, hi) = ((k - 0.3).max(0.0), (k + 0.3).min(ymax));
        s.push_str(&format!("<rect class=\"band\" x=\"{l}\" y=\"{:.1}\" width=\"{pw}\" height=\"{:.1}\"/>", y(hi), y(lo) - y(hi)));
        s.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{0:.1}\" x2=\"{1}\" y2=\"{0:.1}\"/><text class=\"ax\" x=\"{2}\" y=\"{3:.1}\" text-anchor=\"end\">{k}</text>", y(k), l + pw, l - 8.0, y(k) + 4.0));
    }
    // axis line and ticks on the left
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{t}\" x2=\"{l}\" y2=\"{:.1}\"/>", t + ph));
    for k in 0..=ymax as u32 {
        s.push_str(&format!("<line class=\"axl\" x1=\"{:.1}\" y1=\"{1:.1}\" x2=\"{l}\" y2=\"{1:.1}\"/>", l - 4.0, y(k as f64)));
    }
    s.push_str(&format!(
        "<text class=\"axt\" transform=\"translate(12 {:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text>",
        t + ph / 2.0,
        if de { "KOPIENVERHÄLTNIS" } else { "COPY RATIO" }
    ));
    let nlab = |b: &Value| if b["n"].is_u64() { format!("n={}", b["n"]) } else { String::new() };
    let mut col = 0usize;
    if let Some(f) = &flank {
        let cx = l + 0.5 * step;
        let tip = if de { format!("Flanke · {} 31-mere · Median {:.2} (zwei Kopien) · {} außerhalb der Antennen", f["n"], num(&f["box"][2]), f["outside"]).replace('.', ",") } else { format!("flank · {} 31-mers · median {:.2} (two copies) · {} outside the whiskers", f["n"], num(&f["box"][2]), f["outside"]) };
        s.push_str(&format!("<g><title>{}</title>{}</g>", esc(&tip), boxmark(cx, (step * 0.5).min(26.0), &f["box"], &y, " ref")));
        s.push_str(&format!("<text class=\"ax\" x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text><text class=\"ax n\" x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", t + ph + 18.0, if de { "Flanke" } else { "flank" }, t + ph + 33.0, nlab(f)));
        col = 1;
    }
    for (i, c) in cn.iter().enumerate() {
        let g = c["gene"].as_str().unwrap_or("");
        let ratio = c["ratio"].as_f64().unwrap_or(0.0);
        let n = c["copies"].as_u64().unwrap_or(0);
        let sure = c["certain"].as_bool().unwrap_or(false);
        let cx = l + ((i + col) as f64 + 0.5) * step;
        let cls = if !sure { "bad" } else if n == 0 { "zero" } else { "ok" };
        let title = if de {
            format!("{g} · Verhältnis {ratio:.2} · Kopien {n} · {}", if sure { "sicher" } else { "unsicher: 0,3 oder mehr von einer ganzen Zahl" })
        } else {
            format!("{g} · ratio {ratio:.2} · copies {n} · {}", if sure { "certain" } else { "uncertain: 0.3 or more from a whole number" })
        };
        let bx = gbox(g);
        let title = match &bx {
            Some(b) if b["box"].is_array() => {
                let q: Vec<String> = (0..5).map(|i| format!("{:.2}", num(&b["box"][i]))).collect();
                if de {
                    format!("{title}\n{} 31-mere · Antennen {}–{} · Kasten {}–{} · Median {} · {} außerhalb der Antennen", b["n"], q[0], q[4], q[1], q[3], q[2], b["outside"]).replace('.', ",")
                } else {
                    format!("{title}\n{} 31-mers · whiskers {}–{} · box {}–{} · median {} · {} outside the whiskers", b["n"], q[0], q[4], q[1], q[3], q[2], b["outside"])
                }
            }
            _ => title,
        };
        let bm = bx.as_ref().map(|b| boxmark(cx, (step * 0.5).min(26.0), &b["box"], &y, "")).unwrap_or_default();
        s.push_str(&format!(
            "<g><title>{}</title><line class=\"grid\" x1=\"{cx:.1}\" y1=\"{:.1}\" x2=\"{cx:.1}\" y2=\"{:.1}\" stroke-dasharray=\"2 3\"/>{bm}<circle class=\"dot {cls}\" cx=\"{cx:.1}\" cy=\"{:.1}\" r=\"5.5\"/><text class=\"vl{}\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"{}\">{ratio:.2}</text><text class=\"ax\" x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>{}</g>",
            esc(&title),
            y(ratio) + 7.0,
            t + ph,
            y(ratio),
            if sure { "" } else { " bad" },
            cx,
            // above the upper whisker, so that the value never covers the box
            bx.as_ref().and_then(|b| b["box"][4].as_f64()).map_or(y(ratio), |top| y(top.max(ratio))) - 10.0,
            "middle",
            t + ph + 18.0,
            esc(short(g)),
            bx.map(|b| format!("<text class=\"ax n\" x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", t + ph + 33.0, nlab(&b))).unwrap_or_default()
        ));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 4.0, if de { "GEN (KIR…)" } else { "GENE (KIR…)" }));
    s
}

/// one box of a box plot at x (centre) with width w, from the five values of details::tukey:
/// whiskers to the furthest value within 1.5 x the box, box 25 % to 75 %, line at the median
fn boxmark(x: f64, w: f64, q: &Value, y: &dyn Fn(f64) -> f64, cls: &str) -> String {
    let v: Vec<f64> = q.as_array().map(|a| a.iter().map(num).collect()).unwrap_or_default();
    if v.len() != 5 {
        return String::new();
    }
    let (x0, hw) = (x - w / 2.0, w / 2.0);
    format!(
        "<g class=\"bx{cls}\"><line class=\"wh\" x1=\"{x:.1}\" y1=\"{:.1}\" x2=\"{x:.1}\" y2=\"{:.1}\"/><line class=\"wh\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><line class=\"wh\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><rect class=\"bb\" x=\"{x0:.1}\" y=\"{:.1}\" width=\"{w:.1}\" height=\"{:.1}\" rx=\"2\"/><line class=\"md\" x1=\"{x0:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/></g>",
        y(v[0]), y(v[4]),
        x - hw / 2.0, y(v[0]), x + hw / 2.0, y(v[0]),
        x - hw / 2.0, y(v[4]), x + hw / 2.0, y(v[4]),
        y(v[3]), (y(v[1]) - y(v[3])).max(1.0),
        y(v[2]), x0 + w, y(v[2])
    )
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(0.0)
}

/// gene copies per certain resolution as horizontal bars in the colours of the name fields
fn res_chart(xs: &[Value], ys: &[Value], label: &dyn Fn(&str) -> String) -> String {
    let max = ys.iter().filter_map(|v| v.as_u64()).max().unwrap_or(1).max(1) as f64;
    let rows = xs.len().min(ys.len());
    let (w, l, rh) = (960.0, 250.0, 30.0);
    let h = rows as f64 * rh + 6.0;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\">");
    for (i, (x, y)) in xs.iter().zip(ys.iter()).enumerate() {
        let k = x.as_str().unwrap_or("");
        let n = y.as_u64().unwrap_or(0);
        let yy = 4.0 + i as f64 * rh;
        let bw = ((w - l - 60.0) * n as f64 / max).max(if n > 0 { 3.0 } else { 0.0 });
        s.push_str(&format!(
            "<text class=\"ax\" x=\"0\" y=\"{:.1}\">{}</text><rect class=\"rb r-{}\" x=\"{l}\" y=\"{yy:.1}\" width=\"{bw:.1}\" height=\"18\" rx=\"4\"/><text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">{n}</text>",
            yy + 13.0,
            esc(&label(k)),
            esc(k),
            l + bw + 8.0,
            yy + 13.0
        ));
    }
    s.push_str("</svg>");
    s
}

/// the input line of the head, the same in all four tools: `FILE · ASSEMBLY · reference: built in`,
/// with a given FASTA its name instead of "built in"; for FASTQ the two file names and the
/// reference. kir-wgs reads GRCh37 in its own coordinates and does not lift over
fn input_line(h: &Value, asm: Option<&str>, de: bool) -> String {
    let names: Vec<String> = h["inputs"].as_array().map(|a| a.iter().map(|x| x["name"].as_str().unwrap_or("").to_string()).collect()).unwrap_or_default();
    let Some(first) = names.first() else { return "-".into() };
    let l = first.to_ascii_lowercase();
    let label = if de { "Referenz" } else { "reference" };
    let builtin = if de { "eingebaut" } else { "built&nbsp;in" };
    let mut parts = vec![];
    if l.ends_with(".bam") || l.ends_with(".cram") {
        parts.push(esc(first));
        if let Some(a) = asm {
            parts.push(esc(a));
        }
        parts.push(format!("{label}: {}", names.get(1).map_or_else(|| builtin.to_string(), |f| esc(f))));
    } else {
        parts.push(esc(&names.join(", ")));
        parts.push(format!("{label}: {builtin}"));
    }
    nw_join(&parts)
}

fn one(rep: &Value, part: &Value, det: Option<&Value>, asm: Option<&str>, de: bool) -> String {
    let m = part["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string();
    let r = |t: &Value| esc(&crate::report::resolve(&m, t));
    let k = |key: &str| r(&json!({"key": key}));
    let res_label = |x: &str| crate::report::resolve(&m, &json!({"key": format!("res-{x}")}));
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    let h = &part["head"];
    let cn = list(&rep["copy_number"]);
    let copies = list(&rep["copies"]);
    let mut o = String::new();

    // head: notice, title, the run in eight cells
    let sample = h["sample"].as_str().unwrap_or("");
    o.push_str(&format!("<div class=\"ruo\">{}</div>\n<div class=\"eyebrow\">{}</div><h1>{}</h1>\n", r(&h["notice"]), t("KIR-Typisierung aus dem Genom", "KIR typing from the genome"), esc(sample)));
    let in_tip: Vec<String> = list(&h["inputs"])
        .iter()
        .map(|x| format!("{} · {} bytes · crc32 {} ({})", x["name"].as_str().unwrap_or(""), val(&x["bytes"]), val(&x["crc32"]), val(&x["crc32_scope"])))
        .collect();
    let crc = h["result"]["crc32"].as_str().unwrap_or("").to_uppercase();
    let qok = part["quality"]["ok"].as_bool();
    let cells = [
        (tip(t("Probe", "Sample"), t("Name der Probe, aus dem Namen der Ausgabedateien.", "Name of the sample, from the name of the output files.")), esc(sample)),
        (
            tip(t("Berichtsnummer", "Report number"), t("Prüfsumme (CRC32) der Ergebnisdatei: gleiches Ergebnis, gleiche Nummer; jede Änderung gibt eine andere.", "Checksum (CRC32) of the result file: same result, same number; any change gives another.")),
            format!("KIR-{}", esc(&crc)),
        ),
        (tip(t("Eingabe", "Input"), &if in_tip.is_empty() { "-".to_string() } else { in_tip.join("\n") }), input_line(h, asm, de)),
        (tip(t("Laufzeit", "Run time"), t("Dauer des Laufs von der Eingabe bis zum Ergebnis.", "Time of the run from input to result.")), h["runtime_s"].as_f64().map(|s| format!("{s:.1} s")).unwrap_or("-".into())),
        (tip(t("Software", "Software"), &format!("kir-wgs {} · commit {}", val(&rep["version"]), val(&h["commit"]))), format!("kir-wgs {}", esc(&val(&rep["version"])))),
        (tip(t("Datenbank", "Database"), t("IPD-KIR: die Referenz aller benannten KIR-Allele.", "IPD-KIR: the reference of all named KIR alleles.")), format!("IPD-KIR {}", esc(&val(&rep["ipd_kir"])))),
        (
            tip(t("Tiefe der Flanken", "Flank depth"), t("Median der Zählungen (k-mer-Tiefe) der eindeutigen 31-mere aus den zwei Flanken der KIR-Region; diese Tiefe gilt als zwei Kopien. Eine k-mer-Tiefe ist kleiner als die Basentiefe.", "Median of the counts (k-mer depth) of the unique 31-mers from the two flanks of the KIR region; this depth counts as two copies. A k-mer depth is lower than the base depth.")),
            format!("{}", esc(&val(&rep["flank_depth"]))),
        ),
        (
            tip(t("Qualität", "Quality"), t("Bestanden, wenn alle Prüfungen der Tabelle „Qualität des Laufs“ erfüllt sind; sonst eingeschränkt.", "Passed when all checks of the table “Run quality” are met; otherwise limited.")),
            match qok {
                Some(true) => format!("<span class=\"ok\">{}</span>", t("bestanden", "passed")),
                Some(false) => format!("<span class=\"warn\">{}</span>", t("eingeschränkt", "limited")),
                None => "-".into(),
            },
        ),
    ];
    o.push_str("<div class=\"head\">");
    for (a, b) in cells {
        o.push_str(&format!("<div><span>{a}</span><b>{b}</b></div>"));
    }
    o.push_str("</div>\n");
    o.push_str(&format!("<nav class=\"tabs seg\"><label for=\"T-r\">{}</label><label for=\"T-d\">{}</label></nav>\n", t("Ergebnis", "Result"), t("Details je Gen", "Details per gene")));

    // ---- tab: result
    o.push_str("<section class=\"tab-r\">\n");
    let present = cn.iter().filter(|c| c["copies"].as_u64().unwrap_or(0) > 0).count();
    let bs: Vec<&str> = crate::report::B_GENES.iter().copied().filter(|g| cn.iter().any(|c| c["gene"] == *g && c["copies"].as_u64().unwrap_or(0) > 0)).collect();
    let protein = copies.iter().filter(|x| n_on(x["resolution"].as_str().unwrap_or("")) > 0).count();
    let unsure: Vec<String> = cn.iter().filter(|c| !c["certain"].as_bool().unwrap_or(false)).map(|c| c["gene"].as_str().unwrap_or("").to_string()).collect();
    let card = |w: bool, big: String, label: String| format!("<div class=\"card{}\"><b>{big}</b><span>{label}</span></div>", if w { " w" } else { "" });
    o.push_str("<div class=\"cards\">");
    o.push_str(&card(false, format!("{present} / {}", cn.len()), tip(t("Gene vorhanden", "genes present"), t("Gene mit mindestens einer Kopie, von allen KIR-Genen, deren Kopienzahl das Programm bestimmt (KIR2DL5A und B zusammen).", "Genes with at least one copy, of all KIR genes whose copy number the program determines (KIR2DL5A and B together)."))));
    o.push_str(&card(
        false,
        if bs.is_empty() { "A/A".into() } else { "B/x".into() },
        tip(
            t("KIR-Genotyp", "KIR genotype"),
            &if bs.is_empty() {
                t("A/A: kein Gen, das nur B-Haplotypen tragen (KIR2DL2, 2DL5, 2DS1, 2DS2, 2DS3, 2DS5, 3DS1).", "A/A: no gene that only B haplotypes carry (KIR2DL2, 2DL5, 2DS1, 2DS2, 2DS3, 2DS5, 3DS1).").to_string()
            } else {
                format!("{}: {}", t("B/x: mindestens ein Gen der B-Haplotypen ist vorhanden", "B/x: at least one gene of B haplotypes is present"), bs.join(", "))
            },
        ),
    ));
    o.push_str(&card(false, format!("{protein} / {}", copies.len()), tip(t("Genkopien bis zum Protein gesichert", "gene copies certain to the protein"), t("Genkopien, deren erste drei Stellen (das Protein) die Reads sicher stützen, von allen Genkopien.", "Gene copies whose first three digits (the protein) the reads support for certain, of all gene copies."))));
    o.push_str(&card(!unsure.is_empty(), unsure.len().to_string(), tip(t("Gene mit unsicherer Kopienzahl", "genes with uncertain copy number"), t("Kopienverhältnis 0,3 oder mehr von einer ganzen Zahl entfernt.", "Copy ratio 0.3 or more away from a whole number."))));
    o.push_str("</div>\n");
    o.push_str(&format!(
        "<div class=\"kv\">{}: <b>{}</b> · {}: <b>{}</b> · {}: <b>{}</b></div>\n",
        t("Read-Paare", "Read pairs"),
        esc(&val(&rep["pairs"])),
        t("mit KIR-Sequenz", "with KIR sequence"),
        esc(&val(&rep["pairs_kept"])),
        t("in der Typisierung", "used for typing"),
        esc(&val(&rep["pairs_used"]))
    ));
    for l in list(&part["limits"]).iter().filter(|l| l["sample"] == true) {
        o.push_str(&format!("<div class=\"alert\">{}</div>\n", r(&l["text"])));
    }

    // gene map
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel fig\">{}", t("Gen-Karte", "Gene map"), gene_map(rep, de)));
    o.push_str(&format!(
        "<div class=\"keys\"><span><i class=\"a\"></i>{}</span><span><i class=\"b\"></i>{}</span><span><i class=\"no\"></i>{}</span><span><i class=\"fw\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
        t("auch auf A-Haplotypen", "also on A haplotypes"),
        t("nur auf B-Haplotypen", "only on B haplotypes"),
        t("nicht vorhanden", "absent"),
        t("Rahmengen", "framework gene"),
        t(
            "Übliche Lage der Gene auf Chromosom 19q13.4, je Kasten die Kopienzahl dieser Probe, „?“ bei unsicherer Kopienzahl. Übereinander stehen Varianten derselben Stelle: KIR2DL2 und KIR2DL3 sowie KIR3DL1 und KIR3DS1 gelten als Allele je eines Genorts. KIR2DL5, KIR2DS3 und KIR2DS5 können je nach Haplotyp in der zentromerischen oder in der telomerischen Hälfte liegen (KIR2DL5B zentromerisch, KIR2DL5A telomerisch). Die Karte zeigt die übliche Ordnung, nicht die gemessene: Welche Gene auf demselben Chromosom liegen, bestimmen kurze Reads nicht.",
            "Usual place of the genes on chromosome 19q13.4, in each box the copy number of this sample, “?” when the copy number is uncertain. Stacked boxes are variants of the same place: KIR2DL2 and KIR2DL3 as well as KIR3DL1 and KIR3DS1 are regarded as alleles of one locus each. KIR2DL5, KIR2DS3 and KIR2DS5 can lie in the centromeric or in the telomeric half, depending on the haplotype (KIR2DL5B centromeric, KIR2DL5A telomeric). The map shows the usual order, not a measured one: short reads do not determine which genes lie on the same chromosome."
        )
    ));

    // summary table: every gene with its copies and alleles (every field of PREFIX.json)
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><table><thead><tr><th>{}</th><th>{}</th><th>{}</th></tr></thead><tbody>\n", k("sec-results"), k("col-gene"), k("col-copies"), t("Allele je Genkopie", "Alleles per gene copy")));
    for c in &cn {
        let g = c["gene"].as_str().unwrap_or("");
        let n = c["copies"].as_u64().unwrap_or(0);
        let sure = c["certain"].as_bool().unwrap_or(false);
        let mine: Vec<&Value> = copies.iter().filter(|x| x["group"] == g).collect();
        let gtip = format!(
            "{} {:.2} · {} {} · 31-{}: {} · {}: {}",
            t("Kopienverhältnis", "Copy ratio"),
            c["ratio"].as_f64().unwrap_or(0.0),
            k("col-cn-certain"),
            if sure { "✓" } else { t("unsicher", "uncertain") },
            t("mere", "mers"),
            val(&c["kmers"]),
            t("Median-Tiefe", "median depth"),
            val(&c["median"])
        );
        let al: Vec<String> = mine
            .iter()
            .map(|x| {
                let res = x["resolution"].as_str().unwrap_or("gene");
                let mut s = format!("<div>{}", name_html(x["allele"].as_str().unwrap_or(""), x["certain"].as_str().unwrap_or(""), res));
                s.push_str(&format!("<span class=\"full\">{}: {}</span>", t("gesichert", "certain"), esc(&res_label(res))));
                if !list(&x["novel"]).is_empty() {
                    s.push_str(&format!("<span class=\"full warn\">{}</span>", t("neue Stelle: neues Allel nahe dem genannten", "new site: a new allele near the one named")));
                }
                s.push_str("</div>");
                s
            })
            .collect();
        o.push_str(&format!(
            "<tr{}><td class=\"g\">{}</td><td>{}{}</td><td>{}</td></tr>\n",
            if n == 0 { " class=\"absent\"" } else { "" },
            tip(&esc(g), &gtip),
            n,
            if sure { String::new() } else { format!(" <span class=\"warn\">{}</span>", tip("?", t("Kopienzahl unsicher", "copy number uncertain"))) },
            if al.is_empty() { t("nicht vorhanden", "absent").to_string() } else { format!("<div class=\"copies\">{}</div>", al.join("")) }
        ));
    }
    o.push_str("</tbody></table></div>\n");
    o.push_str(&format!(
        "<p class=\"note\">{}</p>\n",
        t(
            "Farbige Stellen sind gesichert, graue nicht: Stellen 1–3 Protein, 4–5 stille Änderung in der kodierenden Sequenz, 6–7 außerhalb davon. Alle gleich guten und nicht ausgeschlossenen Allele stehen im Reiter „Details je Gen“.",
            "Coloured digits are supported, grey ones not: digits 1–3 protein, 4–5 silent change in the coding sequence, 6–7 outside it. All equally good alleles and those not ruled out are in the tab “Details per gene”."
        )
    ));

    // key findings of the report part
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><ul class=\"find\">\n", k("sec-findings")));
    for f in list(&part["findings"]) {
        let lv = f["certainty"]["level"].as_str().unwrap_or("none");
        let pc: Vec<String> = list(&f["certainty"]["per_copy"]).iter().map(|x| r(x)).collect();
        o.push_str(&format!("<li><span class=\"lv {lv}\"></span>{}{}</li>\n", r(&f["text"]), if pc.is_empty() { String::new() } else { format!(" <span class=\"note\">({})</span>", pc.join("; ")) }));
    }
    o.push_str("</ul></div>\n");

    // copy-number plot
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel fig\">{}", k("table-cn"), cn_plot(rep, det, de)));
    o.push_str(&format!(
        "<div class=\"keys\"><span><i class=\"ok\"></i>{}</span><span><i class=\"bad\"></i>{}</span><span><i class=\"band\"></i>{}</span>{}</div><p class=\"note\">{}{}</p></div>\n",
        t("Kopienzahl sicher", "copy number certain"),
        t("Kopienzahl unsicher", "copy number uncertain"),
        t("weniger als 0,3 von einer ganzen Zahl", "less than 0.3 from a whole number"),
        if det.is_some() {
            format!("<span><i class=\"bxk\"></i>{}</span>", t("Kopien je 31-mer: Kasten 25–75 %, Strich Median, Antennen bis zum äußersten Wert innerhalb 1,5 × Kastenlänge", "copies per 31-mer: box 25–75 %, line median, whiskers to the furthest value within 1.5 × the box length"))
        } else {
            String::new()
        },
        t(
            "Kopienverhältnis: Median-Tiefe der genspezifischen 31-mere geteilt durch die Tiefe der Flanken, mal zwei. Die Kopienzahl ist die nächste ganze Zahl; sie gilt als sicher, wenn das Verhältnis im grauen Band liegt.",
            "Copy ratio: median depth of the gene-specific 31-mers divided by the flank depth, times two. The copy number is the nearest whole number; it counts as certain when the ratio lies in the grey band."
        ),
        if det.is_some() {
            t(
                " Jedes 31-mer schätzt die Kopien für sich: 2 × Zählung / Flanken-Median; n ist die Zahl der 31-mere je Gen. Der graue Kasten links zeigt die Flanken selbst, sein Median ist per Definition 2. Ein schmaler Kasten heißt: alle Teile des Gens sind gleich oft da; ein breiter Kasten zeigt Teile, die in dieser Probe fehlen oder öfter vorkommen.",
                " Each 31-mer estimates the copies on its own: 2 × count / flank median; n is the number of 31-mers per gene. The grey box on the left shows the flanks themselves; its median is 2 by definition. A narrow box means every part of the gene is present equally often; a wide box shows parts that are missing or more frequent in this sample.",
            )
        } else {
            ""
        }
    ));

    // resolution chart
    for x in list(&part["results"]).iter().filter(|x| x["kind"] == "chart") {
        o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel fig\">{}</div>\n", r(&x["title"]), res_chart(&list(&x["chart"]["x"]["values"]), &list(&x["chart"]["y"]["values"]), &res_label)));
    }

    // quality
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><table>", k("sec-quality")));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() {
            Some(true) => "<span class=\"ok\">✓</span>",
            Some(false) => "<span class=\"warn\">!</span>",
            None => "",
        };
        o.push_str(&format!("<tr><td style=\"width:2em\">{mark}</td><td>{}</td><td class=\"n\">{}</td><td class=\"note\">{}</td></tr>", r(&q["label"]), esc(&val(&q["value"])), r(&q["requirement"])));
    }
    o.push_str("</table></div>\n");

    // method, validation, limits, references
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><p>{}</p><p>{}</p></div>\n", k("sec-method"), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-validation")));
    for v in list(&part["validation"]) {
        o.push_str(&format!("<li>{}</li>", r(&v["text"])));
    }
    o.push_str(&format!("</ul></div>\n<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-limits")));
    for l in list(&part["limits"]) {
        o.push_str(&format!("<li>{}</li>", r(&l["text"])));
    }
    o.push_str(&format!("</ul></div>\n<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-references")));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| x["url"].as_str().unwrap_or("").to_string());
        o.push_str(&format!("<li>{}{}</li>", esc(x["apa"].as_str().unwrap_or("")), if link.is_empty() { String::new() } else { format!(" <a href=\"{}\">{}</a>", esc(&link), esc(&link)) }));
    }
    o.push_str("</ul></div>\n</section>\n");

    // ---- tab: details per gene
    o.push_str(&format!(
        "<section class=\"tab-d\">\n<h2>{}</h2>\n<p class=\"note\">{}</p>\n",
        t("Details je Gen", "Details per gene"),
        t(
            "Genkopie 1, 2 … sind die Kopien eines Gens; welche auf welchem Chromosom liegt, sagt die Nummer nicht. Gleich gut: Allele, die die Reads genauso gut erklären; nicht ausgeschlossen: Allele, die die Reads nicht sicher ausschließen. Ein Gen anklicken, um es zu öffnen. Drucken druckt den offenen Reiter, diesen mit allen Genen geöffnet.",
            "Gene copy 1, 2 … are the copies of one gene; the number does not say which lies on which chromosome. Equally good: alleles that explain the reads just as well; not ruled out: alleles the reads do not rule out for certain. Click a gene to open it. Printing prints the tab that is open; this one with all genes opened."
        )
    ));
    // how to read a KIR allele name
    // the example is a copy of this result, drawn with what is certain for it
    let exc = copies.iter().find(|x| x["resolution"] == "5" || x["resolution"] == "7");
    let ex = exc.and_then(|x| x["allele"].as_str()).unwrap_or("KIR2DL1*0030201");
    let exres = exc.and_then(|x| x["resolution"].as_str()).unwrap_or("7");
    o.push_str(&format!(
        "<div class=\"legend\"><h3>{}</h3>{}<p class=\"note\">{}</p></div>\n",
        t("So liest man einen KIR-Allelnamen", "How to read a KIR allele name"),
        fdia(ex, exres, de),
        t(
            "Nach dem Gennamen und dem Stern: drei Stellen für das Protein (andere Aminosäuren), zwei für stille Änderungen in der kodierenden Sequenz, zwei für Änderungen außerhalb davon (Introns, untranslatierte Bereiche). Gesichert ist eine Stelle, wenn alle nicht ausgeschlossenen Allele in ihr übereinstimmen.",
            "After the gene name and the star: three digits for the protein (other amino acids), two for silent changes in the coding sequence, two for changes outside it (introns, untranslated regions). A digit is supported when all alleles not ruled out agree in it."
        )
    ));
    for c in &cn {
        let g = c["gene"].as_str().unwrap_or("");
        let n = c["copies"].as_u64().unwrap_or(0);
        let sure = c["certain"].as_bool().unwrap_or(false);
        let mine: Vec<&Value> = copies.iter().filter(|x| x["group"] == g).collect();
        let names: Vec<String> = mine.iter().map(|x| name_html(x["allele"].as_str().unwrap_or(""), x["certain"].as_str().unwrap_or(""), x["resolution"].as_str().unwrap_or("gene"))).collect();
        o.push_str(&format!(
            "<details><summary><b>{}</b><span class=\"c\">×{n}{}</span>{}</summary>\n",
            esc(g),
            if sure { "" } else { " ?" },
            if names.is_empty() { format!("<span class=\"c\">{}</span>", t("nicht vorhanden", "absent")) } else { names.join(" <span class=\"c\">·</span> ") }
        ));
        o.push_str(&format!(
            "<div class=\"kv\">{}: <b>{n}</b> · {}: <b>{:.2}</b> · {}: <b>{}</b> · {}: <b>{}</b> · {}: <b>{}</b></div>\n",
            k("col-copies"),
            k("col-ratio"),
            c["ratio"].as_f64().unwrap_or(0.0),
            k("col-cn-certain"),
            if sure { "<span class=\"ok\">✓</span>".to_string() } else { format!("<span class=\"warn\">{}</span>", t("unsicher", "uncertain")) },
            t("31-mere", "31-mers"),
            esc(&val(&c["kmers"])),
            t("Median-Tiefe", "median depth"),
            esc(&val(&c["median"]))
        ));
        for (i, x) in mine.iter().enumerate() {
            let res = x["resolution"].as_str().unwrap_or("gene");
            let allele = x["allele"].as_str().unwrap_or("");
            o.push_str(&format!("<h4 class=\"ah\">{} {}</h4>\n", t("Genkopie", "Gene copy"), i + 1));
            o.push_str(&fdia(allele, res, de));
            o.push_str(&format!(
                "<div class=\"kv\">{}: <b>{}</b> · {}: <b>{}</b> · {}: <b>{}</b>{}</div>\n",
                t("Bestes Allel", "Best allele"),
                esc(allele),
                k("col-certain"),
                esc(&val(&x["certain"])),
                k("col-resolution"),
                esc(&res_label(res)),
                if x["gene"] != g { format!(" · {}: <b>{}</b>", t("Gen", "Gene"), esc(&val(&x["gene"]))) } else { String::new() }
            ));
            let eq: Vec<String> = list(&x["equal"]).iter().map(|e| esc(&val(e))).collect();
            let cl: Vec<String> = list(&x["close"]).iter().map(|e| esc(&val(e))).collect();
            o.push_str(&format!("<div class=\"alist\"><b>{} ({})</b>: {}</div>\n", k("col-equal"), eq.len(), if eq.is_empty() { "-".into() } else { eq.join(", ") }));
            o.push_str(&format!("<div class=\"alist\"><b>{} ({})</b>: {}</div>\n", t("Nicht ausgeschlossen", "Not ruled out"), cl.len(), if cl.is_empty() { "-".into() } else { cl.join(", ") }));
            let nv: Vec<String> = list(&x["novel"]).iter().map(|e| esc(&val(e))).collect();
            if !nv.is_empty() {
                o.push_str(&format!("<div class=\"alert\">{}: {}</div>\n", t("Neue Stelle in der kodierenden Sequenz (neues Allel nahe dem genannten)", "New site in the coding sequence (a new allele near the one named)"), nv.join("; ")));
            }
        }
        o.push_str("</details>\n");
    }
    o.push_str("</section>\n");

    let cite = if DOI.is_empty() { format!("<a href=\"{REPO}\">{REPO}</a>") } else { format!("DOI <a href=\"https://doi.org/{DOI}\">{DOI}</a>") };
    o.push_str(&format!(
        "<footer><p>kir-wgs {} · Peter Jungwirth, PJ Labs, ORCID <a href=\"https://orcid.org/{ORCID}\">{ORCID}</a> · {} · {} {} · crc32 {}</p></footer>\n",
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
    render_with(rep, part, None)
}

/// the page with the box plots of PREFIX.details.json, when there is one
pub fn render_with(rep: &Value, part: &Value, det: Option<&Value>) -> String {
    render_page(rep, part, det, None)
}

/// the page with the assembly of the input (from the run log) in the input line
pub fn render_page(rep: &Value, part: &Value, det: Option<&Value>, asm: Option<&str>) -> String {
    let lang = std::env::var("KIR_WGS_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase();
    let first = if lang.starts_with("de") { "de" } else { "en" };
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500));
    let sample = esc(part["head"]["sample"].as_str().unwrap_or(""));
    let crc = esc(&part["head"]["result"]["crc32"].as_str().unwrap_or("").to_uppercase());
    let mut o = format!(
        "<!DOCTYPE html>\n<html lang=\"{first}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>kir-wgs · {sample}</title>\n<style>{css}\n@page{{@bottom-left{{content:'{sample} · KIR-{crc} · kir-wgs · RUO'}}}}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Ergebnis / Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> kir-wgs</div><nav class=\"seg lang\"><label for=\"L-de\">Deutsch</label><label for=\"L-en\">English</label></nav></div></header>\n",
        if first == "de" { " checked" } else { "" },
        if first == "en" { " checked" } else { "" }
    );
    o.push_str(&format!("<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n", one(rep, part, det, asm, true), one(rep, part, det, asm, false)));
    o.push_str("<script>");
    o.push_str(JS);
    o.push_str("</script></body></html>\n");
    o
}

/// write PREFIX.html (and PREFIX.report.json, which it is built from) from PREFIX.json
pub fn write(prefix: &str) -> Result<(), String> {
    let (_, rep) = crate::report::load(prefix)?;
    crate::report::write(prefix)?;
    let part: Value = serde_json::from_str(&std::fs::read_to_string(format!("{prefix}.report.json")).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let out = format!("{prefix}.html");
    std::fs::write(&out, render_page(&rep, &part, crate::details::load(prefix).as_ref(), assembly(prefix).as_deref())).map_err(|e| format!("{out}: {e}"))
}

/// the assembly of a BAM/CRAM input, as the run log next to the result records it
fn assembly(prefix: &str) -> Option<String> {
    let t = std::fs::read_to_string(format!("{prefix}.log.jsonl")).ok()?;
    t.lines()
        .filter_map(|l| serde_json::from_str::<Value>(l).ok())
        .find(|e| e["kind"] == "decision" && e["subject"] == "assembly")
        .and_then(|e| e["decision"].as_str().map(str::to_string))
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
        for s in [
            "<span class=\"gn\">KIR2DL5B*</span><span class=\"fd k1\">002</span><span class=\"fd k2 off\">01</span><span class=\"fd k3 off\">01</span>",
            "KIR2DL5B*0020101",
            "KIR2DL5B*0020102",
            "KIR2DL5B*0030101",
            "<b>KIR2DL5B</b>",
            "lang=\"de\"",
            "lang=\"en\"",
            "Kernaussagen",
            "Key findings",
            "counter(pages)",
            "class=\"fdia\"",
            "Gen-Karte",
            "Gene map",
            "Details je Gen",
            "<b>3</b>",
        ] {
            assert!(h.contains(s), "{s} missing");
        }
        assert!(!h.contains("[kir") && !h.contains("[res") && !h.contains("{ $"), "unresolved message");
        // language and tabs switch without JavaScript: radio fields with labels, shown and hidden by CSS
        for id in ["L-de", "L-en", "T-r", "T-d"] {
            assert_eq!(h.matches(&format!("id=\"{id}\"")).count(), 1, "{id}");
            assert!(h.contains(&format!("for=\"{id}\"")), "label for {id}");
        }
        for css in ["body:has(#L-de:checked) main.l-en", "body:has(#L-en:checked) main.l-de", "body:has(#T-r:checked) section.tab-d", "body:has(#T-d:checked) section.tab-r"] {
            assert!(h.contains(css), "{css}");
        }
        assert!(!h.contains("<button"), "no switch that needs a script");
        // without PREFIX.details.json (results of 1.0.0) no box; with it, one per gene and the flank box
        assert!(!h.contains("class=\"bx"), "box without details");
        let det = serde_json::json!({"schema": crate::details::SCHEMA, "flank_median": 30.0, "flank": {"n": 50, "box": [1.5, 1.8, 2.0, 2.2, 2.5], "outside": 3},
            "genes": [{"gene": "KIR2DL5", "n": 9, "box": [0.6, 0.9, 1.0, 1.1, 1.4], "outside": 1}]});
        std::fs::write(p.with_extension("details.json"), det.to_string()).unwrap();
        super::write(p.to_str().unwrap()).unwrap();
        let h = std::fs::read_to_string(p.with_extension("html")).unwrap();
        assert_eq!(h.matches("<g class=\"bx\">").count(), 2, "one box per gene and language");
        assert_eq!(h.matches("<g class=\"bx ref\">").count(), 2, "flank box per language");
        for s in ["n=9", "n=50", "1 außerhalb der Antennen", "1 outside the whiskers", "Flanke", "flank"] {
            assert!(h.contains(s), "{s} missing");
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    /// the input line: file, assembly from the run log and the reference, built in or the given FASTA
    #[test]
    fn input_line_names_file_assembly_and_reference() {
        let rep = serde_json::json!({"schema": "genome.kir.v1", "version": "9", "ipd_kir": "2.15.0", "pairs": 5, "pairs_kept": 4, "pairs_used": 3, "flank_depth": 30.0, "copy_number": [], "copies": []});
        let dir = std::env::temp_dir().join(format!("kir-wgs-input-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S3");
        std::fs::write(p.with_extension("json"), rep.to_string()).unwrap();
        let case = |inputs: serde_json::Value, asm: Option<&str>, de: &str, en: &str| {
            let mut log = serde_json::json!({"schema": "genome.log.v1", "seq": 1, "t": 0.0, "kind": "header", "commit": "x", "inputs": inputs}).to_string() + "\n";
            if let Some(a) = asm {
                log += &(serde_json::json!({"schema": "genome.log.v1", "seq": 2, "t": 0.1, "kind": "decision", "step": "read_input", "subject": "assembly", "decision": a, "reason": "", "values": {}}).to_string() + "\n");
            }
            std::fs::write(p.with_extension("log.jsonl"), log).unwrap();
            super::write(p.to_str().unwrap()).unwrap();
            let h = std::fs::read_to_string(p.with_extension("html")).unwrap();
            assert!(h.contains(&format!("<b>{de}</b>")), "{de}");
            assert!(h.contains(&format!("<b>{en}</b>")), "{en}");
            // the fingerprint tooltip stays
            assert!(h.contains("crc32 0000abcd (whole file)"), "tooltip");
        };
        let f = |n: &str| serde_json::json!({"name": n, "bytes": 10, "crc32": "0000abcd", "crc32_scope": "whole file"});
        case(serde_json::json!([f("kir_hg00438.cram")]), Some("GRCh38"), "kir_hg00438.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>", "kir_hg00438.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;reference: built&nbsp;in</span>");
        case(serde_json::json!([f("a.bam")]), Some("GRCh37"), "a.bam <span class=\"nw\">·&nbsp;GRCh37</span> <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>", "a.bam <span class=\"nw\">·&nbsp;GRCh37</span> <span class=\"nw\">·&nbsp;reference: built&nbsp;in</span>");
        case(serde_json::json!([f("a.cram"), f("hs38d1.fa")]), Some("GRCh38"), "a.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;Referenz: hs38d1.fa</span>", "a.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;reference: hs38d1.fa</span>");
        case(serde_json::json!([f("R1.fq.gz"), f("R2.fq.gz")]), None, "R1.fq.gz, R2.fq.gz <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>", "R1.fq.gz, R2.fq.gz <span class=\"nw\">·&nbsp;reference: built&nbsp;in</span>");
        std::fs::remove_dir_all(&dir).ok();
    }

    /// the gene map has every gene of the copy-number table once, variants of one place stacked
    #[test]
    fn gene_map_has_every_gene_once() {
        let genes = ["KIR2DL1", "KIR2DL2", "KIR2DL3", "KIR2DL4", "KIR2DL5", "KIR2DP1", "KIR2DS1", "KIR2DS2", "KIR2DS3", "KIR2DS4", "KIR2DS5", "KIR3DL1", "KIR3DL2", "KIR3DL3", "KIR3DP1", "KIR3DS1"];
        let mut all: Vec<&str> = super::LOCI.iter().flat_map(|l| l.iter().copied()).chain(super::MOVING.iter().copied()).collect();
        all.sort();
        assert_eq!(all, genes);
        let rep = serde_json::json!({"copy_number": genes.iter().map(|g| serde_json::json!({"gene": g, "ratio": 2.0, "copies": 2, "certain": true})).collect::<Vec<_>>()});
        let svg = super::gene_map(&rep, true);
        for g in genes {
            assert_eq!(svg.matches(&format!("<title>{g} ")).count(), 1, "{g}");
        }
    }

    /// the fields of a KIR allele name: three digits protein, two coding, the rest outside
    #[test]
    fn fields_of_a_name() {
        assert_eq!(super::fields("KIR2DL1*0030218"), ("KIR2DL1*".to_string(), vec!["003".to_string(), "02".to_string(), "18".to_string()]));
        assert_eq!(super::fields("KIR3DL1*017"), ("KIR3DL1*".to_string(), vec!["017".to_string()]));
        assert_eq!(super::fields("KIR3DP1"), ("KIR3DP1".to_string(), vec![]));
    }
}

/// the parts of the head cell "Input" (file, assembly, reference): each part is an inline block, so
/// a line breaks between parts first and a part breaks in itself only when it is wider than the cell;
/// the separator goes with the following part (the same in all four tools)
fn nw_join(parts: &[String]) -> String {
    parts.iter().enumerate().map(|(i, p)| if i == 0 { p.clone() } else { format!(" <span class=\"nw\">·&nbsp;{p}</span>") }).collect()
}
