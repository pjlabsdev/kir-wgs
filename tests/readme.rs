//! The result tables and the run time in README.md must show the numbers in validation/results, so
//! that no old number stays behind after a new measurement (rule of the PJ Labs tools; lpa-wgs has
//! the same test).
const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn readme() -> String {
    std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap()
}

/// the fields of the line that starts with `key` and a tab in a kir-wgs-validate result file, by the
/// column names of the header line above it
fn res(file: &str, key: &str) -> std::collections::HashMap<String, String> {
    let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}")).unwrap();
    let lines: Vec<&str> = t.lines().collect();
    let i = lines.iter().position(|l| l.split('\t').next() == Some(key)).unwrap_or_else(|| panic!("{file}: no line {key}"));
    let head = lines[..i].iter().rev().find(|l| l.starts_with("gene\t") || l.starts_with("tool\t")).unwrap_or_else(|| panic!("{file}: no header above {key}"));
    head.split('\t').zip(lines[i].split('\t')).map(|(k, v)| (k.to_string(), v.to_string())).collect()
}

/// the cells of the README row `row` in the table whose header starts with `table`
fn row(table: &str, row: &str) -> Vec<String> {
    let t = readme();
    let i = t.find(&format!("| {table}")).unwrap_or_else(|| panic!("README: no table {table}"));
    let line = t[i..].lines().find(|l| l.starts_with(&format!("| {row} |"))).unwrap_or_else(|| panic!("README {table}: no row {row}"));
    line.trim_matches('|').split('|').skip(1).map(|c| c.trim().to_string()).collect()
}

#[test]
fn readme_tables_match_results() {
    for (table, dir) in [("development samples", "dev"), ("check samples", "check"), ("unseen samples", "unseen")] {
        let file = format!("{dir}/eval.tsv");
        let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}")).unwrap();
        let n = t.lines().next().unwrap().split('\t').nth(1).unwrap().to_string();
        let table = format!("{n} {table}");
        let all = res(&file, "all");
        let (ours, t1k) = (res(&file, "kir-wgs"), res(&file, "T1K"));
        let r = |k: &str, m: &std::collections::HashMap<String, String>| m[k].clone();
        assert_eq!(row(&table, "copy number right")[0], format!("{} / {} genes", r("cn_ok", &all), r("cn_n", &all)), "{table}: copy number");
        assert_eq!(row(&table, "alleles per copy right at 3 digits (known protein)")[0], format!("{} / {}", r("ok3", &all), r("known3", &all)), "{table}: alleles");
        assert_eq!(row(&table, "certain at 3 digits but wrong")[0], format!("{} / {}", r("cert3_wrong", &all), r("cert3", &all)), "{table}: certain but wrong");
        let found = row(&table, "distinct 3-digit alleles found");
        assert_eq!(found[0], format!("{} / {}", r("distinct3_found", &ours), r("distinct3_truth", &ours)), "{table}: distinct kir-wgs");
        assert_eq!(found[1], format!("{} / {}", r("distinct3_found", &t1k), r("distinct3_truth", &t1k)), "{table}: distinct T1K");
        let extra = row(&table, "distinct 3-digit alleles wrong (extra)");
        assert_eq!((extra[0].clone(), extra[1].clone()), (r("distinct3_extra", &ours), r("distinct3_extra", &t1k)), "{table}: extra");
    }
}

#[test]
fn readme_run_time_matches_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/validation/results/timing/timing.tsv")).unwrap();
    let get = |tool: &str| -> Vec<String> { t.lines().find(|l| l.starts_with(&format!("{tool}\t"))).unwrap().split('\t').map(String::from).collect() };
    let (k, o) = (get("kir-wgs"), get("T1K"));
    let want = format!("kir-wgs {} s wall, {} s CPU, {} MB; T1K {} s, {} s, {} MB", k[4], k[5], k[6], o[4], o[5], o[6]);
    let flat = readme().split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(flat.contains(&want), "README run time is not the one in validation/results/timing/timing.tsv: {want}");
    assert!(flat.contains(&format!("({} samples, 3 runs each", k[1])), "README: number of timed samples");
}
