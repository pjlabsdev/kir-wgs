//! `PREFIX.report.json`: the report part of a typing run (schema `genome.report.v1`). It holds the
//! presentation of the result, derived only from `PREFIX.json` (and, when it is there, the header of
//! the run log): head, key findings, result tables and a chart as data, run quality, method,
//! validation, limits and references. Texts are message keys with arguments; the messages in German
//! and English (Fluent syntax) travel in the part, so either language can be set without a new run.
//! The overall report of Genome assembles such parts and computes nothing itself.
use serde_json::{Map, Value, json};

pub const SCHEMA: &str = "genome.report.v1";

/// validation of this version on assembly truth; a test compares the numbers with
/// validation/results/<id>/eval.tsv (written by kir-wgs-validate eval)
pub struct Val {
    pub id: &'static str,
    pub samples: u64,
    pub cn_ok: u64,
    pub cn_n: u64,
    pub known3: u64,
    pub ok3: u64,
    pub cert3: u64,
    pub cert3_wrong: u64,
}
pub const VALIDATION: [Val; 3] = [
    Val { id: "dev", samples: 78, cn_ok: 1241, cn_n: 1248, known3: 1427, ok3: 1410, cert3: 1247, cert3_wrong: 1 },
    Val { id: "check", samples: 325, cn_ok: 5181, cn_n: 5200, known3: 6136, ok3: 6058, cert3: 5268, cert3_wrong: 5 },
    Val { id: "unseen", samples: 122, cn_ok: 1948, cn_n: 1952, known3: 2287, ok3: 2244, cert3: 1980, cert3_wrong: 6 },
];

/// genes that only B haplotypes carry (the usual A/B definition: a genotype without any of them is A/A)
/// lowest flank depth (31-mers) of a sample with known truth in validation/results/depth
pub const MIN_DEPTH: f64 = 8.0;
pub const B_GENES: [&str; 7] = ["KIR2DL2", "KIR2DL5", "KIR2DS1", "KIR2DS2", "KIR2DS3", "KIR2DS5", "KIR3DS1"];

/// (key, German, English); `{ $name }` is an argument
const MSG: &[(&str, &str, &str)] = &[
    ("title", "KIR-Typisierung", "KIR typing"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Vor jeder medizinischen Entscheidung ist eine Bestätigung durch ein akkreditiertes Labor nötig.", "Research use only (RUO). Not a medical device. Any medical decision needs confirmation by an accredited laboratory."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("kir-genotype-aa", "KIR-Genotyp A/A: kein Gen, das nur B-Haplotypen tragen", "KIR genotype A/A: no gene that only B haplotypes carry"),
    ("kir-genotype-bx", "KIR-Genotyp B/x: vorhanden sind { $genes }", "KIR genotype B/x: present are { $genes }"),
    ("kir-gene", "{ $gene }, Kopienzahl { $copies }: { $alleles }", "{ $gene }, copy number { $copies }: { $alleles }"),
    ("kir-gene-absent", "{ $gene }: nicht vorhanden", "{ $gene }: absent"),
    ("kir-cn-uncertain", "{ $gene }: Kopienzahl unsicher (Verhältnis { $ratio })", "{ $gene }: copy number uncertain (ratio { $ratio })"),
    ("certainty-res", "gesichert: { $res }", "certain: { $res }"),
    ("res-7", "ganzer Name", "the whole name"),
    ("res-5", "5 Stellen (kodierende Sequenz)", "5 digits (coding sequence)"),
    ("res-3", "3 Stellen (Protein)", "3 digits (protein)"),
    ("res-gene", "nur das Gen", "the gene only"),
    ("col-gene", "Gen", "Gene"),
    ("col-copies", "Kopien", "Copies"),
    ("col-ratio", "Kopienverhältnis", "Copy ratio"),
    ("col-cn-certain", "Kopienzahl sicher", "Copy number certain"),
    ("col-allele", "Bestes Allel", "Best allele"),
    ("col-certain", "Gesicherter Name", "Certain name"),
    ("col-resolution", "Auflösung", "Resolution"),
    ("col-equal", "Gleich gute Allele", "Equally good alleles"),
    ("table-copies", "Alle Genkopien", "All gene copies"),
    ("table-cn", "Kopienzahl je Gen", "Copy number per gene"),
    ("chart-resolution", "Genkopien nach gesicherter Auflösung", "Gene copies by certain resolution"),
    ("chart-copies", "Genkopien", "Gene copies"),
    ("qc-depth", "Tiefe der Flanken (31-mere)", "Depth of the flanks (31-mers)"),
    ("qc-depth-req", "Bezug für zwei Kopien; mindestens 8, darunter ist das Verfahren nicht geprüft", "reference for two copies; at least 8, the method is not validated below"),
    ("qc-cn", "Kopienzahl aller Gene sicher", "Copy number of every gene certain"),
    ("qc-cn-req", "Verhältnis weniger als 0,3 von einer ganzen Zahl entfernt", "ratio less than 0.3 from a whole number"),
    ("qc-release", "IPD-KIR-Version", "IPD-KIR release"),
    ("qc-release-req", "Version der Datenbank bekannt", "release of the database known"),
    ("qc-pairs", "Read-Paare gelesen", "Read pairs read"),
    ("qc-kept", "Read-Paare mit KIR-Sequenz", "Read pairs with KIR sequence"),
    ("qc-info", "zur Information", "for information"),
    ("method-text", "Die Kopienzahl jedes KIR-Gens folgt aus der Tiefe genspezifischer 31-mere im Verhältnis zu zwei Flanken der KIR-Region. Danach wählt das Programm für alle Genkopien gemeinsam die Allele der IPD-KIR-Datenbank, die die Reads am besten erklären, und gibt je Kopie nur die Stellen als gesichert an, in denen alle nicht ausgeschlossenen Allele übereinstimmen. Zeigen die Reads einer Kopie eine Stelle in der kodierenden Sequenz, die das genannte Allel nicht hat, gilt höchstens das Protein (3 Stellen) als gesichert, bei geänderter Aminosäure nur das Gen.", "The copy number of every KIR gene follows from the depth of gene-specific 31-mers relative to two flanks of the KIR region. The program then chooses, for all gene copies together, the alleles of the IPD-KIR database that explain the reads best, and reports per copy as certain only the digits in which all alleles not ruled out agree. When the reads of a copy show a site in the coding sequence that the named allele does not have, at most the protein (3 digits) counts as certain, and only the gene when the amino acid changes."),
    ("method-paper", "Forschungsbericht und Software: { $link }", "Research report and software: { $link }"),
    ("val-dev", "{ $samples } Genome mit assemblierten Haplotypen (HPRC, Entwicklung): Kopienzahl { $cn_ok } von { $cn_n } Genen richtig; 3 Stellen { $ok3 } von { $known3 } Genkopien richtig; als gesichert angegeben und falsch: { $cert3_wrong } von { $cert3 }", "{ $samples } genomes with assembled haplotypes (HPRC, development): copy number right for { $cn_ok } of { $cn_n } genes; 3 digits right for { $ok3 } of { $known3 } gene copies; given as certain but wrong: { $cert3_wrong } of { $cert3 }"),
    ("val-check", "{ $samples } weitere Genome (HPRC, HGSVC, PacBio HiFi; Prüfsatz): Kopienzahl { $cn_ok } von { $cn_n } Genen richtig; 3 Stellen { $ok3 } von { $known3 } Genkopien richtig; als gesichert angegeben und falsch: { $cert3_wrong } von { $cert3 }", "{ $samples } further genomes (HPRC, HGSVC, PacBio HiFi; check set): copy number right for { $cn_ok } of { $cn_n } genes; 3 digits right for { $ok3 } of { $known3 } gene copies; given as certain but wrong: { $cert3_wrong } of { $cert3 }"),
    ("val-unseen", "{ $samples } ungesehene Genome (HPRC Release 3, einmal mit der eingefrorenen Version gemessen): Kopienzahl { $cn_ok } von { $cn_n } Genen richtig; 3 Stellen { $ok3 } von { $known3 } Genkopien richtig; als gesichert angegeben und falsch: { $cert3_wrong } von { $cert3 }", "{ $samples } unseen genomes (HPRC release 3, measured once with the frozen version): copy number right for { $cn_ok } of { $cn_n } genes; 3 digits right for { $ok3 } of { $known3 } gene copies; given as certain but wrong: { $cert3_wrong } of { $cert3 }"),
    ("limit-phase", "Welche Allele auf demselben Chromosom liegen (Haplotyp), lässt sich mit kurzen Reads nicht sicher bestimmen; bei zwei Kopien eines Gens kann die Aufteilung der Stellen auf die Kopien offen sein.", "Which alleles lie on the same chromosome (haplotype) cannot be determined reliably with short reads; with two copies of a gene the split of the sites between the copies can stay open."),
    ("limit-new", "Allele, die nicht in IPD-KIR stehen, werden als das nächste bekannte Allel angegeben; die gesicherte Auflösung ist dann kürzer.", "Alleles that are not in IPD-KIR are given as the nearest known allele; the certain resolution is then shorter."),
    ("limit-2dl5", "KIR2DL5A und KIR2DL5B werden für die Kopienzahl zusammengezählt (KIR2DL5).", "KIR2DL5A and KIR2DL5B are counted together for the copy number (KIR2DL5)."),
    ("limit-cn-uncertain", "Unsichere Kopienzahl in dieser Probe: { $genes }.", "Uncertain copy number in this sample: { $genes }."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().map_or(true, |m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

/// all messages of one language in Fluent syntax
pub fn ftl(de: bool) -> String {
    MSG.iter().map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

/// a message with its arguments, from the Fluent text of the part (one line per message)
pub fn resolve(ftl: &str, t: &Value) -> String {
    let key = t["key"].as_str().unwrap_or("");
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")).map(|x| x.to_string())) else {
        return format!("[{key}]");
    };
    if let Some(args) = t["args"].as_object() {
        for (k, v) in args {
            let v = if v.is_object() { resolve(ftl, v) } else { v.as_str().map(|x| x.to_string()).unwrap_or_else(|| v.to_string()) };
            s = s.replace(&format!("{{ ${k} }}"), &v);
        }
    }
    s
}

fn s(v: &Value) -> String {
    v.as_str().unwrap_or("").to_string()
}

pub fn crc(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

/// the header of the run log next to the result, when there is one, and its last time stamp
pub fn log_info(prefix: &str) -> (Option<Value>, Option<f64>) {
    let Ok(t) = std::fs::read_to_string(format!("{prefix}.log.jsonl")) else { return (None, None) };
    let ev: Vec<Value> = t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect();
    let head = ev.iter().find(|e| e["kind"] == "header").cloned();
    let end = ev.iter().filter_map(|e| e["t"].as_f64()).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
    (head, end)
}

/// read PREFIX.json and check that it is a kir-wgs result
pub fn load(prefix: &str) -> Result<(Vec<u8>, Value), String> {
    let raw = std::fs::read(format!("{prefix}.json")).map_err(|e| format!("{prefix}.json: {e}"))?;
    let rep: Value = serde_json::from_slice(&raw).map_err(|e| format!("{prefix}.json: {e}"))?;
    if rep["schema"] != crate::output::SCHEMA {
        return Err(format!("{prefix}.json is not a kir-wgs result"));
    }
    Ok((raw, rep))
}

/// the report part from the result `PREFIX.json` (read from `prefix`)
pub fn build(prefix: &str) -> Result<Value, String> {
    let (raw, rep) = load(prefix)?;
    let empty = vec![];
    let cn = rep["copy_number"].as_array().unwrap_or(&empty);
    let copies = rep["copies"].as_array().unwrap_or(&empty);
    let sample = std::path::Path::new(prefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let (head_log, runtime) = log_info(prefix);
    let head = json!({
        "title": tx("title", json!({})),
        "tool": "kir-wgs",
        "version": rep["version"],
        "commit": head_log.as_ref().map(|h| h["commit"].clone()).unwrap_or(json!(option_env!("KIR_WGS_COMMIT"))),
        "sample": sample,
        "inputs": head_log.as_ref().map(|h| h["inputs"].clone()).unwrap_or(json!([])),
        "data": [{"name": "IPD-KIR", "version": rep["ipd_kir"]}],
        "runtime_s": runtime.map(|t| (t * 10.0).round() / 10.0),
        "result": {"file": format!("{sample}.json"), "schema": rep["schema"], "crc32": crc(&raw)},
        "notice": tx("ruo", json!({})),
    });

    // key findings: A/B genotype, then every gene
    let mut findings = vec![];
    let present = |g: &str| cn.iter().any(|c| c["gene"] == g && c["copies"].as_u64().unwrap_or(0) > 0);
    let bs: Vec<&str> = B_GENES.iter().copied().filter(|g| present(g)).collect();
    let all_certain = cn.iter().all(|c| c["certain"].as_bool().unwrap_or(false));
    let level = if all_certain { "certain" } else { "partial" };
    findings.push(if bs.is_empty() {
        json!({"id": "kir-genotype", "text": tx("kir-genotype-aa", json!({})), "certainty": {"level": level}, "source": {"file": format!("{sample}.json"), "path": "copy_number"}})
    } else {
        json!({"id": "kir-genotype", "text": tx("kir-genotype-bx", json!({"genes": bs.join(", ")})), "certainty": {"level": level}, "source": {"file": format!("{sample}.json"), "path": "copy_number"}})
    });
    let mut uncertain = vec![];
    for (ci, c) in cn.iter().enumerate() {
        let g = s(&c["gene"]);
        let n = c["copies"].as_u64().unwrap_or(0);
        let src = json!({"file": format!("{sample}.json"), "path": format!("copy_number[{ci}]")});
        if !c["certain"].as_bool().unwrap_or(false) {
            uncertain.push(g.clone());
            findings.push(json!({"id": format!("cn-{g}"), "text": tx("kir-cn-uncertain", json!({"gene": g, "ratio": format!("{:.2}", c["ratio"].as_f64().unwrap_or(0.0))})), "certainty": {"level": "partial"}, "source": src}));
        }
        if n == 0 {
            findings.push(json!({"id": format!("kir-{g}"), "text": tx("kir-gene-absent", json!({"gene": g})), "certainty": {"level": if c["certain"].as_bool().unwrap_or(false) { "certain" } else { "partial" }}, "source": src}));
            continue;
        }
        let mine: Vec<&Value> = copies.iter().filter(|x| x["group"] == g.as_str()).collect();
        let names: Vec<String> = mine.iter().map(|x| s(&x["certain"])).collect();
        let res: Vec<Value> = mine.iter().map(|x| tx("certainty-res", json!({"res": tx(&format!("res-{}", s(&x["resolution"])), json!({}))}))).collect();
        let lv = if mine.iter().all(|x| x["resolution"] != "gene") { "certain" } else if mine.iter().any(|x| x["resolution"] != "gene") { "partial" } else { "none" };
        findings.push(json!({"id": format!("kir-{g}"), "text": tx("kir-gene", json!({"gene": g, "copies": n, "alleles": names.join(", ")})), "certainty": {"level": lv, "per_copy": res}, "source": src}));
    }

    // results
    let mut rows = vec![];
    let mut by_res = [0u64; 4];
    for x in copies {
        let i = match x["resolution"].as_str() { Some("7") => 3, Some("5") => 2, Some("3") => 1, _ => 0 };
        by_res[i] += 1;
        rows.push(json!([x["group"], x["allele"], x["certain"], x["resolution"], x["equal"].as_array().map(|v| v.iter().map(s).collect::<Vec<_>>().join(", "))]));
    }
    let crows: Vec<Value> = cn.iter().map(|c| json!([c["gene"], c["copies"], (c["ratio"].as_f64().unwrap_or(0.0) * 100.0).round() / 100.0, c["certain"]])).collect();
    let col = |ks: &[&str]| ks.iter().map(|k| tx(k, json!({}))).collect::<Vec<_>>();
    let results = json!([
        {"id": "copy_number", "kind": "table", "title": tx("table-cn", json!({})), "columns": col(&["col-gene", "col-copies", "col-ratio", "col-cn-certain"]), "rows": crows},
        {"id": "copies", "kind": "table", "title": tx("table-copies", json!({})), "columns": col(&["col-gene", "col-allele", "col-certain", "col-resolution", "col-equal"]), "rows": rows},
        {"id": "resolution", "kind": "chart", "title": tx("chart-resolution", json!({})), "chart": {"type": "bar", "x": {"label": tx("col-resolution", json!({})), "values": ["gene", "3", "5", "7"]}, "y": {"label": tx("chart-copies", json!({})), "values": by_res}}},
    ]);

    let quality = vec![
        json!({"id": "flank_depth", "label": tx("qc-depth", json!({})), "value": rep["flank_depth"], "ok": rep["flank_depth"].as_f64().map(|d| d >= MIN_DEPTH), "requirement": tx("qc-depth-req", json!({}))}),
        json!({"id": "copy_number_certain", "label": tx("qc-cn", json!({})), "value": all_certain, "ok": all_certain, "requirement": tx("qc-cn-req", json!({}))}),
        json!({"id": "ipd_kir", "label": tx("qc-release", json!({})), "value": rep["ipd_kir"], "ok": rep["ipd_kir"].as_str().map_or(false, |r| !r.is_empty()), "requirement": tx("qc-release-req", json!({}))}),
        json!({"id": "pairs", "label": tx("qc-pairs", json!({})), "value": rep["pairs"], "ok": Value::Null, "requirement": tx("qc-info", json!({}))}),
        json!({"id": "pairs_kept", "label": tx("qc-kept", json!({})), "value": rep["pairs_kept"], "ok": Value::Null, "requirement": tx("qc-info", json!({}))}),
    ];
    let all_ok = quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    let validation: Vec<Value> = VALIDATION.iter().map(|v| json!({"id": v.id, "text": tx(&format!("val-{}", v.id), json!({"samples": v.samples, "cn_ok": v.cn_ok, "cn_n": v.cn_n, "ok3": v.ok3, "known3": v.known3, "cert3": v.cert3, "cert3_wrong": v.cert3_wrong})), "source": format!("validation/results/{}", v.id)})).collect();
    let mut limits: Vec<Value> = ["limit-phase", "limit-new", "limit-2dl5"].iter().map(|k| json!({"text": tx(k, json!({})), "sample": false})).collect();
    if !uncertain.is_empty() {
        limits.push(json!({"text": tx("limit-cn-uncertain", json!({"genes": uncertain.join(", ")})), "sample": true}));
    }
    let tool_ref = if crate::html::DOI.is_empty() {
        json!({"id": "kir-wgs", "apa": format!("Jungwirth, P. (2026). kir-wgs: KIR copy number and allele typing from whole-genome sequencing (Version {}) [Computer software].", s(&rep["version"])), "url": crate::html::REPO})
    } else {
        json!({"id": "kir-wgs", "apa": format!("Jungwirth, P. (2026). kir-wgs: KIR copy number and allele typing from whole-genome sequencing (Version {}) [Computer software]. Zenodo.", s(&rep["version"])), "doi": crate::html::DOI})
    };
    let refs = vec![
        tool_ref,
        json!({"id": "ipd", "apa": "Robinson, J., Waller, M. J., Stoehr, P., & Marsh, S. G. E. (2005). IPD—the Immuno Polymorphism Database. Nucleic Acids Research, 33(suppl_1), D523–D526.", "doi": "10.1093/nar/gki032"}),
        json!({"id": "kir-nomenclature", "apa": "Marsh, S. G. E., Parham, P., Dupont, B., et al. (2003). Killer-cell immunoglobulin-like receptor (KIR) nomenclature report, 2002. Tissue Antigens, 62(1), 79–86.", "doi": "10.1034/j.1399-0039.2003.00072.x"}),
        json!({"id": "hprc", "apa": "Liao, W.-W., Asri, M., Ebler, J., et al. (2023). A draft human pangenome reference. Nature, 617, 312–324.", "doi": "10.1038/s41586-023-05896-x"}),
        json!({"id": "kir-ld", "apa": "Gourraud, P.-A., Meenagh, A., Cambon-Thomsen, A., & Middleton, D. (2010). Linkage disequilibrium organization of the human KIR superlocus: implications for KIR data analyses. Immunogenetics, 62(11), 729–740.", "doi": "10.1007/s00251-010-0478-4"}),
        json!({"id": "hgsvc", "apa": "Logsdon, G. A., Ebert, P., Audano, P. A., et al. (2025). Complex genetic variation in nearly complete human genomes. Nature, 644, 430–441."}),
    ];
    let link = if crate::html::DOI.is_empty() { crate::html::REPO.to_string() } else { format!("https://doi.org/{}", crate::html::DOI) };
    let mut part = Map::new();
    part.insert("schema".into(), json!(SCHEMA));
    part.insert("head".into(), head);
    part.insert("findings".into(), json!(findings));
    part.insert("results".into(), results);
    part.insert("quality".into(), json!({"ok": all_ok, "items": quality}));
    part.insert("method".into(), json!({"text": tx("method-text", json!({})), "paper": {"text": tx("method-paper", json!({"link": link})), "doi": crate::html::DOI, "url": crate::html::REPO}}));
    part.insert("validation".into(), json!(validation));
    part.insert("limits".into(), json!(limits));
    part.insert("references".into(), json!(refs));
    part.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
    let body = serde_json::to_string(&Value::Object(part.clone())).unwrap();
    part.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(body.as_bytes())}));
    Ok(Value::Object(part))
}

/// write `PREFIX.report.json`
pub fn write(prefix: &str) -> Result<String, String> {
    let part = build(prefix)?;
    let out = format!("{prefix}.report.json");
    std::fs::write(&out, serde_json::to_string_pretty(&part).unwrap() + "\n").map_err(|e| format!("{out}: {e}"))?;
    Ok(out)
}

/// the part as plain text in one language (what a report shows, without layout)
pub fn text(part: &Value, de: bool) -> String {
    let m = s(&part["messages"][if de { "de" } else { "en" }]);
    let r = |t: &Value| resolve(&m, t);
    let h = &part["head"];
    let mut o = format!("{} · {} · kir-wgs {} ({})\n{}\n", r(&h["title"]), s(&h["sample"]), s(&h["version"]), s(&h["commit"]), r(&h["notice"]));
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-findings"}))));
    for f in list(&part["findings"]) {
        o.push_str(&format!("- {}", r(&f["text"])));
        let pc: Vec<String> = list(&f["certainty"]["per_copy"]).iter().map(|x| r(x)).collect();
        if !pc.is_empty() {
            o.push_str(&format!(" [{}]", pc.join("; ")));
        }
        o.push('\n');
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-results"}))));
    for x in list(&part["results"]) {
        match x["kind"].as_str() {
            Some("table") => {
                o.push_str(&format!("{}\n  {}\n", r(&x["title"]), list(&x["columns"]).iter().map(|c| r(c)).collect::<Vec<_>>().join(" | ")));
                for row in list(&x["rows"]) {
                    o.push_str(&format!("  {}\n", list(&row).iter().map(|v| v.as_str().map(|s| s.to_string()).unwrap_or_else(|| if v.is_null() { "-".into() } else { v.to_string() })).collect::<Vec<_>>().join(" | ")));
                }
            }
            Some("chart") => o.push_str(&format!("{}: {}\n", r(&x["title"]), list(&x["chart"]["x"]["values"]).iter().zip(list(&x["chart"]["y"]["values"])).map(|(a, b)| format!("{}: {b}", a.as_str().unwrap_or(""))).collect::<Vec<_>>().join(", "))),
            _ => {}
        }
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-quality"}))));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() { Some(true) => "ok", Some(false) => "!!", None => "  " };
        o.push_str(&format!("{mark} {}: {} ({})\n", r(&q["label"]), if q["value"].is_null() { "-".into() } else { q["value"].as_str().map(|x| x.to_string()).unwrap_or_else(|| q["value"].to_string()) }, r(&q["requirement"])));
    }
    o.push_str(&format!("\n{}\n{}\n{}\n", r(&json!({"key": "sec-method"})), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-validation"}))));
    for v in list(&part["validation"]) {
        o.push_str(&format!("- {}\n", r(&v["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-limits"}))));
    for l in list(&part["limits"]) {
        o.push_str(&format!("- {}\n", r(&l["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-references"}))));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| s(&x["url"]));
        o.push_str(&format!("- {} {link}\n", s(&x["apa"])));
    }
    o
}

/// `kir-wgs report PREFIX.json [--text de|en]`
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("KW-E001", "usage: kir-wgs report PREFIX.json [--text de|en]") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    if !std::path::Path::new(&format!("{prefix}.json")).is_file() {
        crate::errors::fail("KW-E021", &format!("{prefix}.json not found"));
    }
    let out = write(prefix).unwrap_or_else(|e| if e.contains("not a kir-wgs") || e.contains(".json:") { crate::errors::fail("KW-E021", &e) } else { crate::errors::fail("KW-E020", &e) });
    match a.iter().position(|x| x == "--text") {
        Some(i) => {
            let part: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
            print!("{}", text(&part, a.get(i + 1).map_or(false, |l| l == "de")));
        }
        None => eprintln!("[report] wrote {out}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vars(s: &str) -> Vec<String> {
        let mut v: Vec<String> = s.match_indices("{ $").map(|(i, _)| s[i + 3..].split(' ').next().unwrap().to_string()).collect();
        v.sort();
        v
    }

    /// both languages have every message with the same arguments
    #[test]
    fn messages_complete() {
        let mut seen = std::collections::HashSet::new();
        for (k, d, e) in MSG {
            assert!(seen.insert(*k), "{k} twice");
            assert_eq!(vars(d), vars(e), "{k}: arguments differ between German and English");
            assert!(!d.is_empty() && !e.is_empty());
        }
    }

    /// the validation numbers are those of validation/results
    #[test]
    fn validation_numbers() {
        let root = env!("CARGO_MANIFEST_DIR");
        for v in &VALIDATION {
            let t = std::fs::read_to_string(format!("{root}/validation/results/{}/eval.tsv", v.id)).unwrap();
            let n: u64 = t.lines().find_map(|l| l.strip_prefix("# samples\t")).unwrap().trim().parse().unwrap();
            let head: Vec<&str> = t.lines().find(|l| l.starts_with("gene\t")).unwrap().split('\t').collect();
            let row: Vec<&str> = t.lines().find(|l| l.starts_with("all\t")).unwrap().split('\t').collect();
            let m: std::collections::HashMap<&str, u64> = head.iter().copied().zip(row).skip(1).filter_map(|(h, x)| x.parse().ok().map(|x| (h, x))).collect();
            assert_eq!((v.samples, v.cn_ok, v.cn_n, v.known3, v.ok3, v.cert3, v.cert3_wrong), (n, m["cn_ok"], m["cn_n"], m["known3"], m["ok3"], m["cert3"], m["cert3_wrong"]), "{}", v.id);
        }
    }

    /// a part from a small result: every key resolves in both languages, the checksum holds
    #[test]
    fn part_from_result() {
        let dir = std::env::temp_dir().join(format!("kir-wgs-report-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S1");
        let p = p.to_str().unwrap();
        let rep = json!({"schema": "genome.kir.v1", "tool": "kir-wgs", "version": "9.9.9", "ipd_kir": "2.15.0", "sample": "S1", "pairs": 1000, "pairs_kept": 100, "pairs_used": 90, "flank_depth": 30.0,
            "copy_number": [
                {"gene": "KIR2DL1", "ratio": 2.0, "copies": 2, "certain": true, "kmers": 100, "median": 30.0},
                {"gene": "KIR2DS2", "ratio": 1.0, "copies": 1, "certain": true, "kmers": 100, "median": 15.0},
                {"gene": "KIR3DS1", "ratio": 0.0, "copies": 0, "certain": true, "kmers": 100, "median": 0.0},
                {"gene": "KIR2DS4", "ratio": 1.5, "copies": 2, "certain": false, "kmers": 100, "median": 22.0}],
            "copies": [
                {"group": "KIR2DL1", "gene": "KIR2DL1", "allele": "KIR2DL1*0030201", "certain": "KIR2DL1*00302", "resolution": "5", "equal": [], "close": []},
                {"group": "KIR2DL1", "gene": "KIR2DL1", "allele": "KIR2DL1*0020101", "certain": "KIR2DL1*002", "resolution": "3", "equal": [], "close": []},
                {"group": "KIR2DS2", "gene": "KIR2DS2", "allele": "KIR2DS2*0010101", "certain": "KIR2DS2", "resolution": "gene", "equal": ["KIR2DS2*0050101"], "close": []},
                {"group": "KIR2DS4", "gene": "KIR2DS4", "allele": "KIR2DS4*0010101", "certain": "KIR2DS4*0010101", "resolution": "7", "equal": [], "close": []},
                {"group": "KIR2DS4", "gene": "KIR2DS4", "allele": "KIR2DS4*0010101", "certain": "KIR2DS4*0010101", "resolution": "7", "equal": [], "close": []}]});
        std::fs::write(format!("{p}.json"), rep.to_string()).unwrap();
        let part = build(p).unwrap();
        let mut body = part.clone();
        let sum = body.as_object_mut().unwrap().remove("checksum").unwrap();
        assert_eq!(sum["value"], crc(serde_json::to_string(&body).unwrap().as_bytes()));
        for de in [true, false] {
            let t = text(&part, de);
            assert!(!t.contains("{ $") && !t.contains("[kir") && !t.contains("[res"), "unresolved text:\n{t}");
        }
        let en = text(&part, false);
        assert!(en.contains("KIR genotype B/x: present are KIR2DS2"), "{en}");
        assert!(en.contains("KIR2DL1, copy number 2: KIR2DL1*00302, KIR2DL1*002 [certain: 5 digits (coding sequence); certain: 3 digits (protein)]"), "{en}");
        assert!(en.contains("KIR3DS1: absent"), "{en}");
        assert!(en.contains("KIR2DS4: copy number uncertain (ratio 1.50)"), "{en}");
        assert_eq!(part["quality"]["ok"], false);
        let de = text(&part, true);
        assert!(de.contains("KIR-Genotyp B/x: vorhanden sind KIR2DS2") && de.contains("KIR3DS1: nicht vorhanden"), "{de}");
        std::fs::remove_dir_all(&dir).ok();
    }
}
