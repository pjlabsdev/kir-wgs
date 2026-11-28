//! Small checks of the parts that need no IPD-KIR data (the data are CC BY-ND and are not shipped).
use kirwgs::db::{band_ed, kmers};
use kirwgs::kirdb::{field, read};
use kirwgs::output::certain;

/// a made-up entry in the IPD-KIR flat-file layout (not a real allele)
const DAT: &str = "ID   KIR99999; SV 1; standard; DNA; HUM; 40 BP.
XX
DE   KIR2DL9*0010203, Human Killer-cell Immunoglobulin-like Receptor
XX
CC   IPD-KIR Release Version 9.9.9
FH   Key             Location/Qualifiers
FT   CDS             join(3..8,
FT                   15..20)
FT                   /translation=\"MA\"
FT   UTR             1..2
FT   exon            3..8
FT                   /number=\"1\"
FT   intron          9..14
FT                   /number=\"1\"
FT   exon            15..20
FT                   /number=\"2\"
FT                   /pseudo
SQ   Sequence 20 BP; 5 A; 5 C; 5 G; 5 T; 0 other;
     acatggcgtt ttaagcatga                                              20
//
";

#[test]
fn reads_flat_file() {
    let p = std::env::temp_dir().join("kirwgs_units_test.dat");
    std::fs::write(&p, DAT).unwrap();
    let db = read(p.to_str().unwrap()).unwrap();
    assert_eq!(db.release, "9.9.9");
    let a = &db.alleles[0];
    assert_eq!(a.name, "KIR2DL9*0010203");
    assert_eq!(a.gene, "KIR2DL9");
    assert!(a.genomic);
    assert_eq!(a.cds, vec![(2, 8), (14, 20)]);
    assert_eq!(String::from_utf8(a.cds_seq()).unwrap(), "ATGGCGGCATGA");
    assert_eq!(a.exons.len(), 2);
    assert_eq!((a.exons[1].num, a.exons[1].pseudo), (2, true));
    assert_eq!(a.protein, "MA");
}

#[test]
fn rejects_other_files() {
    let p = std::env::temp_dir().join("kirwgs_units_test_bad.dat");
    std::fs::write(&p, "ID   HLA00001; SV 1\n").unwrap();
    assert!(read(p.to_str().unwrap()).is_err());
}

#[test]
fn name_fields() {
    assert_eq!(field("KIR2DL1*0030201", 1), "KIR2DL1*003");
    assert_eq!(field("KIR2DL1*0030201", 2), "KIR2DL1*00302");
    assert_eq!(field("KIR2DL1*0030201", 3), "KIR2DL1*0030201");
    assert_eq!(field("KIR3DL2*131N", 2), "KIR3DL2*131N");
}

#[test]
fn certain_resolution() {
    assert_eq!(certain("KIR2DL1*0030201", &[]), ("KIR2DL1*0030201".into(), "7".into()));
    assert_eq!(certain("KIR2DL1*0030201", &["KIR2DL1*0030202".into()]), ("KIR2DL1*00302".into(), "5".into()));
    assert_eq!(certain("KIR2DL1*0030201", &["KIR2DL1*00305".into()]), ("KIR2DL1*003".into(), "3".into()));
    assert_eq!(certain("KIR2DL1*0030201", &["KIR2DL1*004".into()]), ("KIR2DL1".into(), "gene".into()));
    assert_eq!(certain("KIR2DL5A*001", &["KIR2DL5B*002".into()]), ("KIR2DL5".into(), "gene".into()));
}

#[test]
fn banded_edit_distance() {
    assert_eq!(band_ed(b"ACGTACGT", b"ACGTACGT", 3), Some(0));
    assert_eq!(band_ed(b"ACGTACGT", b"ACGAACGT", 3), Some(1));
    assert_eq!(band_ed(b"ACGTACGT", b"ACGTCGT", 3), Some(1));
    assert_eq!(band_ed(b"ACGT", b"ACGTACGTAC", 3), None);
}

#[test]
fn canonical_kmers_are_strand_free() {
    let s = b"ACGTTGCAAGGCTTACCGATCGATCGGGATTACAGT";
    let rc: Vec<u8> = s.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
    let (mut a, mut b) = (vec![], vec![]);
    kmers(s, |_, k| a.push(k));
    kmers(&rc, |_, k| b.push(k));
    b.reverse();
    assert_eq!(a, b);
    assert_eq!(a.len(), s.len() - 30);
}
