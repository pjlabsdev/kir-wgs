# Output

Every typing run writes, next to `OUTPREFIX`:

| File | Content |
|---|---|
| `PREFIX.tsv` | one line per gene copy, and one line for every gene without copies |
| `PREFIX.json` | the same as JSON, schema `genome.kir.v1` |
| `PREFIX.details.json` | the measurements behind the copy number for the box plots of the page, schema `genome.kir.details.v1` (below) |
| `PREFIX.report.json` | the report part for Genome ([report](manual/report.md)) |
| `PREFIX.html` | the result page in German and English ([html](manual/html.md)) |
| `PREFIX.log.jsonl`, `PREFIX.log.txt` | the [run log](manual/log.md) |

## PREFIX.tsv

| Column | Content |
|---|---|
| `group` | copy-number group (KIR2DL5 for KIR2DL5A and KIR2DL5B) |
| `copies` | copies of the group |
| `copy_ratio` | 2 x depth of the specific 31-mers / depth of the flanks |
| `copies_certain` | `yes` when the ratio is within 0.3 of a whole number |
| `gene` | gene of this copy (`-` for a group without copies) |
| `allele` | best full-length name |
| `certain` | the name up to the resolution that is certain |
| `resolution` | `7`, `5` (coding sequence), `3` (protein) or `gene` |
| `equal` | alleles that explain the reads equally well, comma-separated (`-` for none) |

## PREFIX.json (genome.kir.v1)

| Field | Content |
|---|---|
| `schema`, `tool`, `version` | `genome.kir.v1`, `kir-wgs`, the version |
| `ipd_kir` | IPD-KIR release of the database |
| `sample` | the file name of OUTPREFIX |
| `pairs`, `pairs_kept`, `pairs_used` | read pairs read, kept (KIR sequence), used in the typing |
| `flank_depth` | median depth of the flank 31-mers (two copies) |
| `copy_number[]` | per group: `gene`, `ratio`, `copies`, `certain`, `kmers` (specific 31-mers), `median` (their median depth) |
| `copies[]` | per gene copy: `group`, `gene`, `allele`, `certain`, `resolution`, `equal`, `close` (alleles not ruled out: fit within the margin) |

KIR names have up to 7 digits: 3 for the protein, 2 for the coding sequence, 2 for the rest of the gene
(`KIR2DL1*0030201`). A certain name `KIR2DL1*003` means: every allele not ruled out has the protein
003.

## PREFIX.details.json (genome.kir.details.v1)

A file of its own since 1.1.0, so that `PREFIX.json` (`genome.kir.v1`) stays as shipped. Each
31-mer estimates the copies on its own: 2 × its count / the flank median.

| Field | Content |
|---|---|
| `schema`, `version` | `genome.kir.details.v1`, the version |
| `flank_median` | median count of the flank 31-mers (two copies), as `flank_depth` in `PREFIX.json` |
| `flank` | the flank 31-mers themselves: `n`, `box`, `outside` (median 2 by definition) |
| `genes[]` | per copy-number group of `copy_number[]`: `gene`, `n` (31-mers), `box`, `outside` |

`box` is a box plot after Tukey: lower whisker, 25 %, median, 75 %, upper whisker. Quartiles are
interpolated between neighbouring values; the whiskers end at the furthest value within 1.5 × the
interquartile range; `outside` counts the values beyond them. The median of a gene is its `ratio`
in `PREFIX.json`. Results of 1.0.0 have no such file; `kir-wgs html` then draws the dots only.
