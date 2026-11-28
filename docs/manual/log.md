# Run log

Every typing run writes a log next to its results:

- `PREFIX.log.jsonl`: one JSON object per line, schema `genome.log.v1`, for programs
- `PREFIX.log.txt`: the same events as readable lines, for people

Both are written line by line at once, so the log of an interrupted run is readable up to the
point where it stopped. The log names files without their folders and never holds read sequences,
base qualities or read names.

## Fields of every event

| Field | Meaning |
|---|---|
| `schema` | always `genome.log.v1` |
| `seq` | number of the event in the run, from 1 |
| `t` | seconds since the start of the run |
| `kind` | one of the kinds below |

## Kinds

| Kind | When | Further fields |
|---|---|---|
| `header` | after the database is loaded | `tool`, `version`, `commit`, `platform` (os, arch, cpus), `mode`, `command`, `parameters` (threads, input type, traced genes, recruitment minimum), `environment_set` (every `KIR_*` variable that is set), `defaults` (every switch with its default), `inputs` and `reference` (name, `bytes`, `crc32`, `crc32_scope`; the database with its IPD-KIR release) |
| `begin` | a step starts | `step` |
| `end` | a step ends | `step`, `seconds`, `peak_mb` (peak memory of the process so far; Linux only, otherwise null), `counts` |
| `decision` | the program decided something on its own | `step`, `subject`, `decision`, `reason`, `values` |
| `trace` | detail for genes named with `--trace` | `gene`, `what`, `values` |
| `note` | a message | `step`, `text` |
| `warn` | something to look at | `step`, `text` |
| `error` | the run ends with an error | `code`, `message`, `what`, `cause`, `fix` ([error codes](errors.md)) |
| `end_run` | last line of a finished run | `ok`, `seconds`, `peak_mb`, `outputs` (files written) |

A run that ends without `end_run` was interrupted (killed, power loss). A run that fails writes an
`error` event as its last line.

## Steps and their counts

| Step | Counts |
|---|---|
| `load_database` | `release`, `alleles`, `copy_number_groups` |
| `read_input` | `pairs` = `kept` + `dropped_not_kir` (a pair is kept when a mate shares enough 31-mers with a KIR allele); for BAM/CRAM a note with records, pairs and mates without partner |
| `copy_number` | `flank_median`, `groups`, `copies` (sum over all genes) |
| `typing` | `pairs_used` (kept pairs that align to an allele of a present gene), `copies` |
| `write_results` | `files` |

## Decisions

- `copy_number`: per gene its copies, with ratio, number of specific 31-mers, their median depth
  and the flank median, and whether the ratio is within 0.3 of a whole number.
- `typing`: per gene copy its certain name and resolution, with the number of alleles that are
  equally good and not ruled out.
- `read_input`: mates whose partner is outside the KIR window (BAM/CRAM) are left out.

## Following one gene

`--trace KIR2DL1` (or `KIR_TRACE=KIR2DL1,KIR3DL1`) adds `trace` events for the named genes: every
copy with its allele, the equally good alleles and those not ruled out.

## Diagnostic package

`kir-wgs diag PREFIX` writes `PREFIX.diag.tar` ([diag](diag.md)).
