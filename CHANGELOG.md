# Changelog

## Unreleased

## 1.0.0 (2026-11-29)

First version, rebuilt from hla-wgs (main 1954283) for the KIR genes.

- Database from the IPD-KIR flat file (`kir-wgs build-db kir.dat DBDIR`); the data are never shipped.
- Copy number of every KIR gene from gene-specific 31-mers against two flanks of the KIR region.
- Alleles per copy from a mixture model over all copies of all genes, with certainty per copy (3, 5 or 7 digits, or only the gene).
- Input: paired FASTQ, or indexed BAM/CRAM (KIR window of chr19, chr19 ALT contigs, unmapped reads). On HG00126 the BAM gives the byte-identical result of the FASTQ with the same reads.
- Stable error codes KW-E001 to KW-E099 (docs/manual/errors.md), run log genome.log.v1 (PREFIX.log.jsonl, PREFIX.log.txt), `kir-wgs diag`, `--trace GENE`.
- kir-wgs-validate: KIR region of an assembly, truth per haplotype, evaluation against the truth and against T1K.
- Development set (25 HPRC samples, assembly truth): copy number 400/400 genes right; distinct 3-digit alleles 375/398 found with 29 extra (T1K 1.0.10: 372/398, 32 extra).
- What counts as ruled out is measured on exon edits alone (`KIR_CERT_EXON=0` restores the margin on all edits, byte-identical to before): the introns of an allele known only by its CDS are its backbone's, and a known CDS often sits on a new intron background. 78 development samples: certain at 3 digits but wrong 95 -> 29, certain 1357 -> 1020; calls unchanged.
- kir-wgs-validate: `paper` (software report as PDF with Typst, from validation/results), `bench` and `timing` (run time and memory by wait4), and per-gene rows of the comparison with T1K.
- Intron weight 0.03 instead of 0.125 (`KIR_INTRON_W`), with a second fit at 0.125 that a call must agree with to be certain (`KIR_INTRON_CHECK`, `off` for none; `KIR_INTRON_W=0.125 KIR_INTRON_CHECK=off` gives the earlier result byte for byte). 78 development samples: alleles right at 3 digits 1298 -> 1319 of 1409; distinct 3-digit alleles found 1160 -> 1187 of 1278, extra 133 -> 115 (T1K 1.0.10: 1179 found, 128 extra); certain at 3 digits 1020 -> 1072 with 29 -> 30 wrong. Typing takes about 10 % longer.
- Background of a pair 1 edit instead of 6 (`KIR_FLOOR=6` for the earlier result): a few pairs from elsewhere no longer decide between alleles (KIR3DP1*003, which lacks exon 2). 78 development samples: distinct 3-digit alleles found 1187 -> 1203 of 1278, extra 115 -> 82; certain at 3 digits but wrong 30 -> 14. 30 check samples: found 445 -> 455 of 475, extra 34 -> 25 (T1K 454 and 25); certain but wrong 6 -> 0.
- A first frozen version was measured once on 115 further HPRC samples: certain at 3 digits but wrong 50 of 1785 with the corrected evaluation below. These samples then became check samples (145 with the first 30).
- Lower depth (10 development samples at 30x, 15x and 10x, `kir-wgs-validate subsample`): copy number 160, 159, 159 of 160; certain at 3 digits 147, 115, 65 with 0, 0, 0 wrong.
- Evaluation corrected (kir-wgs-validate eval): a copy reported as certain counts as wrong also when its protein is not in IPD-KIR. With this, the first frozen version had 47 of 1171 (development), 7 of 456 (first 30 check samples) and 50 of 1785 (115 further samples) certain 3-digit statements wrong, not 14, 0 and 21.
- Alleles whose entry lacks introns or flanks are completed with those of the nearest complete allele (`KIR_FILL_INTRONS=0` gives the earlier database byte for byte); the joint search for two copies takes its candidates per exon sequence (`KIR_PAIR_CLASS=0`); an allele whose entry lacks exons is certain only as a gene (`KIR_PARTIAL_CERT=1` as before); new coding sites in the reads of a copy shorten its certain name (`KIR_NOVEL=0`, src/novel.rs; `novel` per copy in PREFIX.json). With `KIR_NOVEL=0 KIR_PAIR_CLASS=0 KIR_PARTIAL_CERT=1` on the earlier database the TSV is byte-identical to before (3 samples). Development set (78): certain but wrong 47 to 19, alleles right at 3 digits 1351 to 1357 of 1409; first 30 check samples: 7 to 2, 540 to 545 of 558; 115 further samples: 50 to 13, 2026 to 2052 of 2126.
- New coding sites: a site is dropped when another called allele of the same gene has that base at that position (`KIR_NOVEL_CALLED=0` restores), and a read that runs over the end of the allele sequence counts (`KIR_NOVEL_EDGE=0` restores). Development set (78): certain statements 1086 to 1098, certain but wrong 19 to 18; check set (30): 451 to 454, certain but wrong 2 and 2.
- New coding sites in exons that two genes share: read pairs that fit alleles of two genes equally count for a site where the read differs from all of these alleles at the same place, and the site goes to the gene whose own reads carry it (`KIR_NOVEL_SHARED=0`, `KIR_NOVEL_SHARED_OWN=0` restore). This finds KIR2DS2 c.5C>T (exon 1 as in KIR2DL2 and KIR2DL3), certain but wrong in 4 development and 1 check sample before. Development set (78): certain but wrong 18 to 14, certain statements 1098 to 1093; check set (30): 2 to 1, 454 to 452.
- A called allele is certain only as a gene when, at two or more coding positions where it differs from every other called allele of its gene, no read fits only it (`KIR_NOVEL_SUPPORT=0` restores). Development set (78): certain but wrong 14 to 13, certain statements 1093 to 1091; check set (30): 1 and 1, 452 to 451.
- Final state on development and check: 78 development samples certain but wrong 13 of 1091, 145 check samples 11 of 2150.
- Unseen set, measured once with the frozen version (57 HGSVC3 samples, `validation/results/unseen`): copy number right 901/912 genes; alleles right at 3 digits 983/1035; certain at 3 digits but wrong 11/771; distinct 3-digit alleles found 893/954 with 67 extra (T1K 1.0.10: 880, 96 extra).
- Run time on the reads of the KIR region (5 samples, 4 threads): kir-wgs 15.4 s wall, 465 MB; T1K 19.4 s, 755 MB.
- Software report as PDF and HTML (`docs/paper`, `kir-wgs-validate paper --html`).
