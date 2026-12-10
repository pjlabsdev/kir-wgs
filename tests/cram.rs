//! A CRAM decodes without reference FASTA through the reference built into the program
//! (refpack.rs) and gives the same reads as with the FASTA. The test file holds 446 records of the
//! 1000 Genomes 30x CRAM of HG00438 (GRCh38 chr19:54,740,000-54,741,500 and
//! chr19_KI270938v1_alt:100,000-100,800, re-compressed with samtools 1.21); the expected MD5 is that
//! of `kir-wgs extract` with the GRCh38 FASTA (Homo_sapiens_assembly38.fasta), which is too large
//! for the repository.
use md5::{Digest, Md5};

#[test]
fn cram_without_fasta_gives_the_reads_of_the_fasta() {
    let dir = env!("CARGO_MANIFEST_DIR");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_kir-wgs"))
        .args(["extract", &format!("{dir}/tests/data/kir_hg00438.cram")])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let md5: String = Md5::digest(&out.stdout).iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(md5, "f571a4b4e52cca6f3a00da5edf9222dd");
    assert!(String::from_utf8_lossy(&out.stderr).contains("446 records, 187 pairs, 68 unpaired"));
}
