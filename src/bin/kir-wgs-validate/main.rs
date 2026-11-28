//! kir-wgs-validate: builds the truth from haplotype-resolved assemblies, runs the evaluations and
//! produces every number used in README, paper and pull requests.
mod eval;
mod truth;

fn usage() -> ! {
    eprintln!(
        "kir-wgs-validate {}
  db-stat KIR.DAT                         alleles per gene, genomic and coding
  kir-contigs KIR.DAT OUT.fa < ASM.fa     KIR region of an assembly (contigs with KIR 31-mers, cropped)
  truth KIR.DAT SAMPLE HAP REGION.fa      gene copies and nearest alleles of one haplotype (TSV on stdout)
  eval TRUTHDIR OUTDIR LIST [T1KDIR]      copy number and alleles against the truth (tables on stdout, errors on stderr)",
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
        Some("truth") if r.len() == 5 => truth::truth(r[1], r[2], r[3], r[4]),
        Some("eval") if r.len() == 4 || r.len() == 5 => eval::eval(r[1], r[2], r[3], r.get(4).copied()),
        _ => usage(),
    }
}
