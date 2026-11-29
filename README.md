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

## Validation

Truth: haplotype-resolved assemblies of the Human Pangenome Reference Consortium; reads: 30x
Illumina genomes of the same samples from the 1000 Genomes Project. Numbers from
`kir-wgs-validate eval` ([validation](validation/README.md), `validation/results/dev`,
`validation/results/check` and `validation/results/unseen`). The development set set the parameters; the check set decided
every change as well, so neither is unseen.

| 78 development samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 1235 / 1248 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 1351 / 1409 | (not reported) |
| certain at 3 digits but wrong | 14 / 1138 | (not reported) |
| distinct 3-digit alleles found | 1203 / 1278 | 1179 / 1278 |
| distinct 3-digit alleles wrong (extra) | 82 | 128 |

| 30 check samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 475 / 480 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 540 / 558 | (not reported) |
| certain at 3 digits but wrong | 0 / 449 | (not reported) |
| distinct 3-digit alleles found | 455 / 475 | 454 / 475 |
| distinct 3-digit alleles wrong (extra) | 25 | 25 |

The unseen set was measured once with the frozen version (`validation/results/unseen`); nothing
was changed afterwards.

| 115 unseen samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 1813 / 1840 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 2026 / 2126 | (not reported) |
| certain at 3 digits but wrong | 21 / 1756 | (not reported) |
| distinct 3-digit alleles found | 1808 / 1918 | 1786 / 1918 |
| distinct 3-digit alleles wrong (extra) | 115 | 169 |

Run time on the reads of the KIR region (5 samples, 3 runs each, 4 threads, same machine):
kir-wgs 13.5 s wall, 39.8 s CPU, 468 MB; T1K 19.4 s, 63.3 s, 755 MB (`validation/results/timing`).

Software report: [PDF](docs/paper/kir-wgs-report.pdf), [HTML](docs/paper/kir-wgs-report.html).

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
