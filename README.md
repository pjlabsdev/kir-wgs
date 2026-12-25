# kir-wgs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24661388.svg)](https://doi.org/10.5281/zenodo.24661388)

KIR typing from whole-genome sequencing reads: the copy number of every KIR gene and the alleles of
every copy, each with a statement of what is certain. A single Rust program, no external tool at
run time. The database is built on your computer from the IPD-KIR release (CC BY-ND, never
shipped). Research use only.

Current release: 1.0.0 (29 November 2026). Software report:
[PDF](docs/paper/kir-wgs-report.pdf), [HTML](docs/paper/kir-wgs-report.html). Research page with
the report as full text (German and English):
[pjlabs.dev/forschung/kir-wgs](https://pjlabs.dev/forschung/kir-wgs). What changed since the
release is in the section "Unreleased" of [CHANGELOG.md](CHANGELOG.md); the numbers below are those
of the present state of this repository. Those of release 1.0.0 and its report are in
`validation/results-1.0.0`.

- **Input:** paired FASTQ, or an indexed BAM/CRAM (only the KIR region of chromosome 19, its ALT
  contigs and the unmapped reads are read). Both give the same result.
- **Copy number** of the 16 KIR genes (KIR2DL5A and KIR2DL5B together) from gene-specific 31-mers
  against two flanks of the KIR region.
- **Alleles** of every copy from a mixture model over all copies of all genes, with the certain
  part of each name: 7 digits, 5 (coding sequence), 3 (protein) or only the gene.
- **Output:** `PREFIX.tsv`, `PREFIX.json` (`genome.kir.v1`), a result page `PREFIX.html` in German
  and English (the language and tab switches work without a script), the report part `PREFIX.report.json` for Genome, and a run log with every decision
  and stable error codes. MCP server: `kir-wgs mcp`.
- **With hla-wgs:** `hla-wgs kir-ligands` joins the result with that of
  [hla-wgs](https://github.com/pjlabsdev/hla-wgs) for the same genome into the HLA-KIR
  receptor-ligand pairs.

## Quickstart

```bash
# macOS (Linux: kir-wgs-linux-x86_64.tar.gz; Windows: the .zip and kir-wgs-start.bat, see Start)
curl -fsSL https://github.com/pjlabsdev/kir-wgs/releases/latest/download/kir-wgs-macos.tar.gz | tar xz
bash kir-wgs/kir-wgs-start.command
# drag a BAM, CRAM or FASTQ (R1) into the window and press Enter; the result page opens
```

The first start builds the KIR database from IPD-KIR once. After that, the same thing from the
command line:

```bash
kir-wgs/kir-wgs kir-wgs/ref/kirdb sample.bam out/sample 8
open out/sample.html            # Linux: xdg-open
```

## Why this is different

- **Copy number and alleles in one step, with what is certain.** Every KIR gene gets its copy
  number, every copy its allele, cut to the digits the reads support (7, 5, 3 or only the gene).
- **Tested on genomes outside its development:** on 122 genomes with assembly truth, measured once
  with the frozen version, copy number right for 1948 / 1952 genes, and only 6 / 1980 alleles stated
  as certain at 3 digits were wrong.
- **Finds more alleles than T1K and invents fewer:** distinct 3-digit alleles found 1989 / 2047
  against 1899 / 2047, wrong extra alleles 56 against 175 (same 122 genomes).
- **Faster than T1K** on the reads of the KIR region: 8.4 s against 23.5 s wall, with about
  the same memory (798 MB against 776 MB).
- **One program, nothing else to install:** Rust, macOS, Linux and Windows; FASTQ, BAM and CRAM;
  MCP server for agents (`kir-wgs mcp`); `hla-wgs kir-ligands` joins the result with hla-wgs into
  HLA-KIR receptor-ligand pairs.

All numbers come from `validation/results` and are explained in the tables below.

## Validation

Truth: haplotype-resolved assemblies of the Human Pangenome Reference Consortium (HPRC),
release 2 for the development and part of the check set and release 3 (Verkko assemblies) for the
unseen set; the rest of the check set from the Human Genome Structural Variation Consortium (HGSVC3)
and from PacBio HiFi genomes of 1000 Genomes samples (hifiasm assemblies); reads: 30x Illumina
genomes of the same samples from the 1000 Genomes Project. Numbers from
`kir-wgs-validate eval`
([validation](validation/README.md), `validation/results/dev`, `validation/results/check` and
`validation/results/unseen`). The development set set the parameters; the check set decided
every change as well, so neither is unseen. A certain statement counts as wrong also when the
protein of the copy is not in IPD-KIR.

| 78 development samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 1241 / 1248 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 1410 / 1427 | (not reported) |
| certain at 3 digits but wrong | 1 / 1247 | (not reported) |
| distinct 3-digit alleles found | 1249 / 1278 | 1171 / 1278 |
| distinct 3-digit alleles wrong (extra) | 24 | 129 |

| 325 check samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 5181 / 5200 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 6058 / 6136 | (not reported) |
| certain at 3 digits but wrong | 5 / 5268 | (not reported) |
| distinct 3-digit alleles found | 5362 / 5459 | 5065 / 5459 |
| distinct 3-digit alleles wrong (extra) | 98 | 478 |

The unseen set took no part in development and was measured once with the frozen version
(`validation/results/unseen`); nothing that changes a result was altered afterwards. Samples that an
earlier version was measured on are part of the check set now. Samples of the haplotype panel are
measured without their own haplotypes, and samples with a parent or child in the panel also without
those.

| 122 unseen samples | kir-wgs | T1K 1.0.10 |
|---|---|---|
| copy number right | 1948 / 1952 genes | (not reported) |
| alleles per copy right at 3 digits (known protein) | 2244 / 2287 | (not reported) |
| certain at 3 digits but wrong | 6 / 1980 | (not reported) |
| distinct 3-digit alleles found | 1989 / 2047 | 1899 / 2047 |
| distinct 3-digit alleles wrong (extra) | 56 | 175 |

Run time on the reads of the KIR region (5 samples, 3 runs each, 4 threads, same machine):
kir-wgs 8.4 s wall, 28.0 s CPU, 798 MB; T1K 23.5 s, 81.2 s, 776 MB (`validation/results/timing`;
every run as a box plot in figure 4 of the report).

## Start

Download the package of your system from the
[releases page](https://github.com/pjlabsdev/kir-wgs/releases/latest) and start `kir-wgs-start.command`
(macOS, Linux) or `kir-wgs-start.bat` (Windows); see the [start file](docs/manual/start-file.md).
By hand:

    kir-wgs build-db kir.dat ref/kirdb
    kir-wgs ref/kirdb SAMPLE.cram out/SAMPLE 8   # GRCh38/GRCh37 built in; other reference: add REF.fa

## Documentation

- [How it works, step by step](docs/ablauf.html) (German: [docs/ablauf.de.html](docs/ablauf.de.html); open the file in a browser)
- [Manual](docs/manual/README.md): commands, files, switches, run log, error codes, MCP server
- [Output formats](docs/output.md)
- [Validation](validation/README.md) and [changes](CHANGELOG.md)

## License

MIT, Peter Jungwirth, PJ Labs. IPD-KIR data: CC BY-ND, by the IPD-KIR database
(Robinson et al.); kir-wgs reads them, it does not distribute them. The built-in haplotype panel
(`data/panel.txt.gz`) comes from the open assemblies of the Human Pangenome Reference Consortium
(release 2) and holds no IPD-KIR data.

## Contributing

Bug reports, validation results and code are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md).
Most wanted: validation against laboratory KIR typing, on other sequencing platforms and on long reads.

## Citation

Jungwirth P. kir-wgs: KIR copy number and allele typing from whole-genome sequencing with a per-copy
statement of what is certain. 2026. https://doi.org/10.5281/zenodo.24661388 (all versions)

Author: Peter Jungwirth, PJ Labs, ORCID [0009-0001-3351-1179](https://orcid.org/0009-0001-3351-1179)
