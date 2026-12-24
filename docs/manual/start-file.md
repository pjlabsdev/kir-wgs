# Start file

The release packages hold a start file for every system:

| System | Start file |
|---|---|
| macOS | `kir-wgs-start.command` (double-click; opens in Terminal) |
| Linux | `./kir-wgs-start.command` in a terminal |
| Windows | `kir-wgs-start.bat`, which runs `kir-wgs-start.ps1` in PowerShell |

## What it does

1. Looks for the `kir-wgs` program next to itself, in `../target/release` or in `PATH`.
2. Checks for a newer release and offers the update.
3. On the first start: downloads `kir.dat` of IPD-KIR 2.16.0 and builds the database with
   [build-db](build-db.md) in `ref/kirdb` ([database folder](database.md)). Once, about a minute.
   A database in `ref/kirdb` that version 1.0 built has no haplotype panel and is built again; one in
   `KIR_WGS_DB` is left as it is.
4. Asks for the input: drag the FASTQ R1, BAM or CRAM into the window, or type the path. For a
   FASTQ R1 the R2 is found by its name; a CRAM against GRCh38 or GRCh37 needs no reference FASTA ([built in](build-refpack.md)).
5. Types into `~/Downloads/kir-wgs-<sample>` (a new folder if one with results exists), shows the
   progress and the result table, and opens `PREFIX.html`.

## Switches of the start file

| Variable | Effect |
|---|---|
| `KIR_WGS_DB` | use this database folder instead of `ref/kirdb` |
| `KIR_WGS_RELEASE` | another IPD-KIR release, e.g. `2150` (the branch name in github.com/ANHIG/IPDKIR): built once as `ref/kirdb_2150` |
| `KIR_WGS_LANG` | `de` or `en` for the start file and the result page |
| `KIR_WGS_NO_UPDATE=1` | no check for a newer release (start file and program, see [update](update.md)) |

All switches of the program itself are in [switches](switches.md).

## macOS: first start

The package is not notarized, so macOS refuses the first start. Open System Settings, Privacy &
Security, click "Open Anyway" at the bottom and confirm with your password (once).
