# kir-wgs

KIR typing from whole-genome sequencing reads: the copy number of every KIR gene and the alleles of
every copy, each with a statement of what is certain. A single Rust program, no external tool at
run time. The database is built on your computer from the IPD-KIR release (CC BY-ND, never
shipped). Research use only.

- **Input:** paired FASTQ, or an indexed BAM/CRAM (only the KIR region of chromosome 19, its ALT
  contigs and the unmapped reads are read). Both give the same result.
- **Copy number** of the 16 KIR genes (KIR2DL5A and KIR2DL5B together) from gene-specific 31-mers
  against two flanks of the KIR region.
- **Alleles** of every copy from a mixture model over all copies of all genes, with the certain
  part of each name: 7 digits, 5 (coding sequence), 3 (protein) or only the gene.
- **Output:** `PREFIX.tsv`, `PREFIX.json` (`genome.kir.v1`), a result page `PREFIX.html` in German
  and English, the report part `PREFIX.report.json` for Genome, and a run log with every decision
  and stable error codes.

## Validation (development set)

Truth: haplotype-resolved assemblies of the Human Pangenome Reference Consortium; reads: 30x
Illumina genomes of the same samples from the 1000 Genomes Project. Numbers from
`kir-wgs-validate eval` ([validation](validation/README.md), `validation/results/dev25`).

| 25 development samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 400 / 400 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 429 / 454 | (not reported) |
| distinct 3-digit alleles found | 375 / 398 | 372 / 398 |
| distinct 3-digit alleles wrong (extra) | 29 | 32 |

The check set (30 samples) and the unseen set (115 samples, measured once with the frozen
version) follow before the first release.

## Start

Download the package of your system from the releases page and start `kir-wgs-start.command`
(macOS, Linux) or `kir-wgs-start.bat` (Windows); see the [start file](docs/manual/start-file.md).
By hand:

    kir-wgs build-db kir.dat ref/kirdb
    kir-wgs ref/kirdb SAMPLE.cram out/SAMPLE 8 GRCh38.fa

## Documentation

- [How it works, step by step](docs/ablauf.html) (German; open the file in a browser)
- [Manual](docs/manual/README.md): commands, files, switches, run log, error codes, MCP server
- [Output formats](docs/output.md)
- [Validation](validation/README.md) and [changes](CHANGELOG.md)

## License

MIT, Peter Jungwirth, PJ Labs. IPD-KIR data: CC BY-ND, by the IPD-KIR database
(Robinson et al.); kir-wgs reads them, it does not distribute them.
