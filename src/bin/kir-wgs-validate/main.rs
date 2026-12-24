//! kir-wgs-validate: builds the truth from haplotype-resolved assemblies, runs the evaluations and
//! produces every number used in README, paper and pull requests.
mod bench;
mod eval;
#[cfg(feature = "paper")]
mod typ;
mod paper;
mod truth;

fn usage() -> ! {
    eprintln!(
        "kir-wgs-validate {}
  db-stat KIR.DAT                         alleles per gene, genomic and coding
  kir-contigs KIR.DAT OUT.fa < ASM.fa     KIR region of an assembly (contigs with KIR 31-mers, cropped)
  truth KIR.DAT SAMPLE HAP REGION.fa [COPIES.fa]  gene copies and nearest alleles of one haplotype (TSV on stdout)
  eval TRUTHDIR OUTDIR LIST [T1KDIR]      copy number and alleles against the truth (tables on stdout, errors on stderr)
  bench LIST REPS RAW.tsv NAME=CMD ...    run time of each command per sample ({{s}}), resumable
  timing RAW.tsv                          medians per tool from bench
  subsample R1 R2 FRAC OUT1 OUT2          the same fraction of read pairs from both files (lower depth)
  paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] > report.pdf   (needs --features paper)",
        env!("CARGO_PKG_VERSION")
    );
    std::process::exit(2)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let r: Vec<&str> = a.iter().map(|s| s.as_str()).collect();
    match r.first().copied() {
        Some("db-stat") if r.len() == 2 => truth::db_stat(r[1]),
        Some("kir-contigs") if r.len() == 3 => truth::kir_contigs(r[1], r[2]),
        Some("truth") if r.len() == 5 || r.len() == 6 => truth::truth(r[1], r[2], r[3], r[4], r.get(5).copied()),
        Some("eval") if r.len() == 4 || r.len() == 5 => eval::eval(r[1], r[2], r[3], r.get(4).copied()),
        Some("panel") if r.len() >= 3 => {
            let files: Vec<String> = r[2..].iter().map(|x| x.to_string()).collect();
            kirwgs::panel::pack(&files).and_then(|b| std::fs::write(r[1], b).map_err(|e| e.to_string())).unwrap_or_else(|e| { eprintln!("error: {e}"); std::process::exit(1) })
        }
        Some("bench") if r.len() >= 5 => bench::bench(r[1], r[2], r[3], &r[4..]),
        Some("timing") if r.len() == 2 => bench::timing(r[1]),
        Some("subsample") if r.len() == 6 => bench::subsample(r[1], r[2], r[3], r[4], r[5]),
        Some("paper") => paper::main(&r[1..]),
        _ => usage(),
    }
}
