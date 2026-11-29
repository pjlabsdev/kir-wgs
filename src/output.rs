//! Result files: PREFIX.tsv (one line per gene copy, plus genes without copies) and PREFIX.json
//! (schema genome.kir.v1).
use crate::cn::GeneCn;
use crate::kirdb::field;
use crate::typing::Typing;
use serde::Serialize;

pub const SCHEMA: &str = "genome.kir.v1";

#[derive(Serialize)]
pub struct CopyOut {
    pub group: String,
    pub gene: String,
    /// best full-length name
    pub allele: String,
    /// the name up to the resolution that is certain: KIR2DL1*003 (3 digits, protein), KIR2DL1*00302
    /// (5 digits, coding sequence), the full name, or only the gene
    pub certain: String,
    /// "7" / "5" / "3" / "gene"
    pub resolution: String,
    pub equal: Vec<String>,
    /// alleles not ruled out (fit within the margin)
    pub close: Vec<String>,
    /// new coding sites: positions where the reads of this copy differ from the call (crate::novel)
    pub novel: Vec<String>,
}

#[derive(Serialize)]
pub struct Result {
    pub schema: String,
    pub tool: String,
    pub version: String,
    pub ipd_kir: String,
    pub sample: String,
    pub pairs: usize,
    pub pairs_kept: usize,
    pub pairs_used: usize,
    pub flank_depth: f64,
    pub copy_number: Vec<GeneCn>,
    pub copies: Vec<CopyOut>,
}

/// longest resolution at which the call and all equally good alternatives agree
pub fn certain(allele: &str, equal: &[String]) -> (String, String) {
    let gene = allele.split('*').next().unwrap_or("").to_string();
    if equal.iter().any(|e| e.split('*').next() != Some(gene.as_str())) {
        return (crate::db::cn_group(&gene).to_string(), "gene".into());
    }
    for (k, lab) in [(3usize, "7"), (2, "5"), (1, "3")] {
        if equal.iter().all(|e| field(e, k) == field(allele, k)) {
            return (field(allele, k), lab.into());
        }
    }
    (gene, "gene".into())
}

pub fn build(sample: &str, release: &str, pairs: usize, kept: usize, flank: f64, cn: Vec<GeneCn>, ty: &Typing) -> Result {
    let copies = ty
        .copies
        .iter()
        .map(|c| {
            let (mut cert, mut res) = certain(&c.allele, &c.close);
            // a new coding site: the coding sequence is not the call's, and the protein only if the
            // site keeps the amino acid
            match c.cap {
                Some("gene") if res != "gene" => (cert, res) = (crate::db::cn_group(c.allele.split('*').next().unwrap_or("")).to_string(), "gene".into()),
                Some("3") if res == "5" || res == "7" => (cert, res) = (field(&c.allele, 1), "3".into()),
                _ => {}
            }
            CopyOut { group: c.group.clone(), gene: c.allele.split('*').next().unwrap_or("").to_string(), allele: c.allele.clone(), certain: cert, resolution: res, equal: c.equal.clone(), close: c.close.clone(), novel: c.novel.clone() }
        })
        .collect();
    Result {
        schema: SCHEMA.into(),
        tool: "kir-wgs".into(),
        version: env!("CARGO_PKG_VERSION").into(),
        ipd_kir: release.into(),
        sample: sample.into(),
        pairs,
        pairs_kept: kept,
        pairs_used: ty.pairs_used,
        flank_depth: flank,
        copy_number: cn,
        copies,
    }
}

pub fn write(prefix: &str, r: &Result) -> std::result::Result<(), String> {
    let mut t = String::from("group\tcopies\tcopy_ratio\tcopies_certain\tgene\tallele\tcertain\tresolution\tequal\n");
    for c in &r.copy_number {
        let mine: Vec<&CopyOut> = r.copies.iter().filter(|x| x.group == c.gene).collect();
        if mine.is_empty() {
            t.push_str(&format!("{}\t{}\t{:.2}\t{}\t-\t-\t-\t-\t-\n", c.gene, c.copies, c.ratio, if c.certain { "yes" } else { "no" }));
        }
        for x in mine {
            t.push_str(&format!(
                "{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                c.gene,
                c.copies,
                c.ratio,
                if c.certain { "yes" } else { "no" },
                x.gene,
                x.allele,
                x.certain,
                x.resolution,
                if x.equal.is_empty() { "-".into() } else { x.equal.join(",") }
            ));
        }
    }
    let put = |path: String, body: &[u8]| -> std::result::Result<(), String> {
        let tmp = format!("{path}.tmp");
        std::fs::write(&tmp, body).map_err(|e| format!("{tmp}: {e}"))?;
        std::fs::rename(&tmp, &path).map_err(|e| format!("{path}: {e}"))
    };
    put(format!("{prefix}.tsv"), t.as_bytes())?;
    let mut j = serde_json::to_string_pretty(r).map_err(|e| e.to_string())?;
    j.push('\n');
    put(format!("{prefix}.json"), j.as_bytes())
}
