# Output

Every typing run writes, next to `OUTPREFIX`:

| File | Content |
|---|---|
| `PREFIX.tsv` | one line per gene copy, and one line for every gene without copies |
| `PREFIX.json` | the same as JSON, schema `genome.kir.v1` |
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
