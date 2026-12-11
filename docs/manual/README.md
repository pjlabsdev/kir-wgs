# kir-wgs manual

One page per command, per file format and per procedure. Every page is also readable without the
others. A test (`tests/manual.rs`) checks that every command of the program has its page, that every
environment switch is documented, and that every link in the manual and in the README resolves.

## Commands

| Command | Page |
|---|---|
| `kir-wgs build-refpack OUT.bin.gz GENOME.fa...` | [Building the built-in CRAM reference](build-refpack.md) |
| `kir-wgs extract INPUT.bam\|cram [REF.fa]` | [Extracting the input reads](extract.md) |
| `kir-wgs DBDIR R1.fq.gz R2.fq.gz OUTPREFIX [threads]`, `kir-wgs DBDIR INPUT.bam\|cram OUTPREFIX [threads] [REF.fa]` | [Typing](typing.md) |
| `kir-wgs build-db kir.dat DBDIR` | [Building the database](build-db.md) |
| `kir-wgs html PREFIX.json` | [Result page again](html.md) |
| `kir-wgs report PREFIX.json [--text de\|en]` | [Report part for Genome](report.md) |
| `kir-wgs diag OUTPREFIX` | [Diagnostic package](diag.md) |
| `kir-wgs update [--check]` | [Update](update.md) |
| `kir-wgs mcp` | [MCP server for agents](mcp.md) |
| `kir-wgs --version` (or `-V`) | the version of the program |
| `kir-wgs --check-db` DBDIR | whether this program can read the database (exit code 0), used by the [start file](start-file.md) |
| `kir-wgs-validate COMMAND` | [Validation](../../validation/README.md) |

## Files

| File | Page |
|---|---|
| `PREFIX.tsv`, `PREFIX.json` (`genome.kir.v1`), `PREFIX.details.json` (`genome.kir.details.v1`), `PREFIX.html` | [Output](../output.md) |
| `PREFIX.report.json` (`genome.report.v1`) | [Report part](report.md) |
| `PREFIX.log.jsonl`, `PREFIX.log.txt` | [Run log](log.md) |
| error codes `KW-Ennn` | [Error codes](errors.md) |
| `DBDIR/kirdb.json.gz` | [Database folder](database.md) |
| `KIR_*` environment variables | [Switches](switches.md) |

## Procedures

| Task | Page |
|---|---|
| First run with the start file, update, another IPD-KIR release | [Start file](start-file.md) |
| Set up, type, check a result, report a bug, follow a run with an agent | [Procedures](procedures.md) |
| Reproduce the validation | [Validation](../../validation/README.md) |

## How it works

- [Technical picture of every step](../ablauf.html) (German: [ablauf.de.html](../ablauf.de.html))
