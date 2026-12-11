# Error codes

Every way a run of `kir-wgs` can end with an error has a stable code. The program prints it on stderr as
`error KW-Ennn: message` followed by what to do, writes it as an `error` event to the run log
(`PREFIX.log.jsonl`, see [run log](log.md)) and ends with exit code 1. A code never changes its meaning;
new situations get new numbers. The table in the source is `src/errors.rs`; a test checks that every code
there has a section here.

| Code | What |
|---|---|
| [KW-E001](#kw-e001) | wrong command line |
| [KW-E002](#kw-e002) | database not found |
| [KW-E003](#kw-e003) | database unreadable |
| [KW-E010](#kw-e010) | input file not found |
| [KW-E011](#kw-e011) | input file empty |
| [KW-E012](#kw-e012) | input is a folder |
| [KW-E013](#kw-e013) | index missing |
| [KW-E014](#kw-e014) | input damaged |
| [KW-E015](#kw-e015) | input not readable |
| [KW-E016](#kw-e016) | FASTQ format error |
| [KW-E017](#kw-e017) | reference needed for this CRAM |
| [KW-E018](#kw-e018) | too few reads of the KIR region |
| [KW-E019](#kw-e019) | unknown genome assembly |
| [KW-E020](#kw-e020) | results cannot be written |
| [KW-E021](#kw-e021) | result file unreadable |
| [KW-E030](#kw-e030) | not an IPD-KIR kir.dat |
| [KW-E031](#kw-e031) | database cannot be written |
| [KW-E099](#kw-e099) | internal error |

## KW-E001

**What:** wrong command line.

**Usual cause:** too few arguments or an unknown option.

**What to do:** run kir-wgs without arguments to see the usage lines, or use the start file.

## KW-E002

**What:** database not found.

**Usual cause:** the database folder named first does not exist or has no kirdb.json.gz.

**What to do:** build it with: kir-wgs build-db kir.dat DBDIR, or let the start file download it.

## KW-E003

**What:** database unreadable.

**Usual cause:** kirdb.json.gz is damaged, empty or from an incompatible version.

**What to do:** delete the database folder and build it again with kir-wgs build-db.

## KW-E010

**What:** input file not found.

**Usual cause:** a FASTQ, BAM, CRAM or reference path does not exist.

**What to do:** check the path; paths with spaces must be quoted.

## KW-E011

**What:** input file empty.

**Usual cause:** a file of size 0, often an interrupted download or copy.

**What to do:** copy or download the file again.

## KW-E012

**What:** input is a folder.

**Usual cause:** a folder was given where a file is expected.

**What to do:** give the file inside the folder.

## KW-E013

**What:** index missing.

**Usual cause:** a BAM or CRAM file needs its index (.bai, .csi or .crai) next to it.

**What to do:** create it with: samtools index FILE.

## KW-E014

**What:** input damaged.

**Usual cause:** the BAM or CRAM file is not valid or ends early (truncated download, failing disk).

**What to do:** check the file with samtools quickcheck and copy it again.

## KW-E015

**What:** input not readable.

**Usual cause:** reading failed again after all retries (disconnected drive, network share gone).

**What to do:** reconnect the drive or copy the input to a local disk; KIR_IO_RETRIES sets the number of retries.

## KW-E016

**What:** FASTQ format error.

**Usual cause:** a record is malformed, or the two FASTQ files do not hold the same pairs in the same order.

**What to do:** give the R1 and R2 files of the same run; check them with a FASTQ validator.

## KW-E017

**What:** reference needed for this CRAM.

**Usual cause:** the CRAM was compressed against a reference whose KIR part is not built into kir-wgs (neither GRCh38 nor GRCh37), or a read needs reference bases outside the built-in windows, or the given reference FASTA or its .fai is missing.

**What to do:** give the reference FASTA the CRAM was made with as last argument and create its index with samtools faidx.

## KW-E018

**What:** too few reads of the KIR region.

**Usual cause:** the flanks of the KIR region have (almost) no reads: wrong input, a targeted panel without KIR, or a very low depth.

**What to do:** give whole-genome reads, or BAM/CRAM with the KIR region of chromosome 19.

## KW-E019

**What:** unknown genome assembly.

**Usual cause:** chromosome 19 of the BAM/CRAM header has neither the GRCh38 nor the GRCh37 length (hs37d5, hg19): the reads are aligned to another assembly such as T2T-CHM13 or NCBI36, so the KIR window would be read at the wrong place.

**What to do:** give a BAM/CRAM aligned to GRCh38 or GRCh37, or give the FASTQ files.

## KW-E020

**What:** results cannot be written.

**Usual cause:** the output folder does not exist or is read-only, or the disk is full.

**What to do:** choose a writable folder with free space as OUTPREFIX.

## KW-E021

**What:** result file unreadable.

**Usual cause:** the JSON given to kir-wgs html or diag is missing or not a kir-wgs result.

**What to do:** give the PREFIX.json written by a typing run.

## KW-E030

**What:** not an IPD-KIR kir.dat.

**Usual cause:** build-db needs the kir.dat flat file of an IPD-KIR release.

**What to do:** download kir.dat of the IPD-KIR release (github.com/ANHIG/IPDKIR) and give its path.

## KW-E031

**What:** database cannot be written.

**Usual cause:** the database folder is read-only or the disk is full.

**What to do:** choose a writable folder with about 100 MB free.

## KW-E099

**What:** internal error.

**Usual cause:** a state the program does not expect (a bug).

**What to do:** send the diagnostic package (kir-wgs diag PREFIX) with a description to the issue tracker.
