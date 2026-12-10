//! `PREFIX.details.json` (schema `genome.kir.details.v1`): the measurements behind the copy
//! number, for the box plots of the result page. A file of its own, so that `PREFIX.json`
//! (schema `genome.kir.v1`, shipped with 1.0.0) stays unchanged.
use crate::db::Db;
use crate::reads::Input;
use serde_json::{Value, json};

pub const SCHEMA: &str = "genome.kir.details.v1";

/// the value at share p of the sorted values, linear between neighbours (the usual quantile)
pub fn quantile(v: &[f64], p: f64) -> f64 {
    let h = (v.len() - 1) as f64 * p;
    let lo = h.floor() as usize;
    let hi = (lo + 1).min(v.len() - 1);
    v[lo] + (h - lo as f64) * (v[hi] - v[lo])
}

/// a box plot after Tukey from sorted values: lower whisker, 25 %, median, 75 %, upper whisker;
/// the whiskers end at the furthest value within 1.5 x the interquartile range of the box
pub fn tukey(v: &[f64]) -> [f64; 5] {
    let (q1, md, q3) = (quantile(v, 0.25), quantile(v, 0.5), quantile(v, 0.75));
    let r = 1.5 * (q3 - q1);
    let lo = v.iter().copied().find(|&x| x >= q1 - r).unwrap_or(q1);
    let hi = v.iter().rev().copied().find(|&x| x <= q3 + r).unwrap_or(q3);
    [lo.min(q1), q1, md, q3, hi.max(q3)]
}

fn r3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

/// copies estimated by each 31-mer on its own (2 x count / flank median), as a box after Tukey
/// with the number of 31-mers and how many lie outside the whiskers
fn series(counts: &[u32], fm: f64) -> Value {
    if counts.is_empty() || fm <= 0.0 {
        return json!({"n": counts.len(), "box": Value::Null, "outside": 0});
    }
    let mut v: Vec<f64> = counts.iter().map(|&c| 2.0 * c as f64 / fm).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    let b = tukey(&v);
    let outside = v.iter().filter(|&&x| x < b[0] || x > b[4]).count();
    json!({"n": v.len(), "box": b.map(r3), "outside": outside})
}

/// everything the page shows beyond PREFIX.json, from the counts of this run
pub fn build(db: &Db, inp: &Input, fm: f64) -> Value {
    let genes: Vec<Value> = db
        .cn_groups
        .iter()
        .enumerate()
        .map(|(g, name)| {
            let mut s = series(&inp.gene_counts[g], fm);
            s["gene"] = json!(name);
            s
        })
        .collect();
    json!({"schema": SCHEMA, "version": env!("CARGO_PKG_VERSION"), "flank_median": fm, "flank": series(&inp.flank_counts, fm), "genes": genes})
}

pub fn write(prefix: &str, det: &Value) -> Result<(), String> {
    let out = format!("{prefix}.details.json");
    std::fs::write(&out, serde_json::to_string_pretty(det).map_err(|e| e.to_string())? + "\n").map_err(|e| format!("{out}: {e}"))
}

/// PREFIX.details.json if it is there (results of 1.0.0 have none: the page then shows the dots only)
pub fn load(prefix: &str) -> Option<Value> {
    let v: Value = serde_json::from_str(&std::fs::read_to_string(format!("{prefix}.details.json")).ok()?).ok()?;
    (v["schema"] == SCHEMA).then_some(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// quartiles interpolated, whiskers at the furthest value within 1.5 x the box
    #[test]
    fn box_after_tukey() {
        let v = [1.0, 2.0, 2.0, 2.0, 2.0, 3.0, 9.0];
        let b = tukey(&v);
        assert_eq!(b, [2.0, 2.0, 2.0, 2.5, 3.0]);
        let s = series(&[10, 10, 10, 10, 10, 15, 45], 10.0);
        assert_eq!(s["n"], 7);
        assert_eq!(s["box"], json!([2.0, 2.0, 2.0, 2.5, 3.0]));
        assert_eq!(s["outside"], 1);
        assert_eq!(series(&[], 10.0)["box"], Value::Null);
    }
}
