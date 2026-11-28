# Changelog

## Unreleased

First version, rebuilt from hla-wgs (main 1954283) for the KIR genes.

- Database from the IPD-KIR flat file (`kir-wgs build-db kir.dat DBDIR`); the data are never shipped.
- Copy number of every KIR gene from gene-specific 31-mers against two flanks of the KIR region.
- Alleles per copy from a mixture model over all copies of all genes, with certainty per copy (3, 5 or 7 digits, or only the gene).
- Input: paired FASTQ, or indexed BAM/CRAM (KIR window of chr19, chr19 ALT contigs, unmapped reads). On HG00126 the BAM gives the byte-identical result of the FASTQ with the same reads.
- Stable error codes KW-E001 to KW-E099 (docs/manual/errors.md), run log genome.log.v1 (PREFIX.log.jsonl, PREFIX.log.txt), `kir-wgs diag`, `--trace GENE`.
- kir-wgs-validate: KIR region of an assembly, truth per haplotype, evaluation against the truth and against T1K.
- Development set (25 HPRC samples, assembly truth): copy number 400/400 genes right; distinct 3-digit alleles 375/398 found with 29 extra (T1K 1.0.10: 372/398, 32 extra).
