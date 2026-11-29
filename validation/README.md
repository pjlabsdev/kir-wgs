# Validation

Every number in README, paper and pull requests comes from `kir-wgs-validate` and the files in
`validation/results`.

## Truth

Haplotype-resolved assemblies of the Human Pangenome Reference Consortium (HPRC release 2). For
each haplotype the KIR region is cut from the assembly and every gene copy is located with the
genomic alleles of IPD-KIR; its coding sequence gives the same-CDS (5 digits) and same-protein
(3 digits) names, or the nearest allele when the CDS is new.

## Samples

223 HPRC samples have both an assembly and a 30x Illumina genome of the 1000 Genomes Project
(`validation/samples/order.txt`). They are split once: development (`dev.txt`, 78), check
(`check.txt`, 30) and unseen (`unseen.txt`, 115). Changes are decided on development and check;
the unseen set is measured once with a frozen version.

## Commands

| Command | What it does |
|---|---|
| `db-stat KIR.DAT` | alleles per gene, genomic and coding |
| `kir-contigs KIR.DAT OUT.fa < ASM.fa` | the KIR region of an assembly: contigs with KIR 31-mers, cropped to 30 kb around them |
| `truth KIR.DAT SAMPLE HAP REGION.fa` | gene copies and nearest alleles of one haplotype (TSV on stdout) |
| `eval TRUTHDIR OUTDIR LIST [T1KDIR]` | copy number and alleles against the truth; tables on stdout (per gene, per tool, and per tool and gene as rows `TOOL/GENE`), every error on stderr |
| `bench LIST REPS RAW.tsv NAME=CMD ...` | run time: every command (`{s}` is the sample) through `sh -c`, tools alternating, wall and CPU time and peak memory from wait4, load average before each run; resumable (macOS, Linux) |
| `subsample R1 R2 FRAC OUT1 OUT2` | the same read pairs from both files, chosen by a checksum of the name (lower depth) |
| `timing RAW.tsv` | per tool the median over samples of the per-sample median, and the largest peak memory |
| `paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] [--html OUT.html]` | the software report as PDF on stdout (and the same pages as HTML), typeset with Typst from the files under `results` (`cargo build --release --features paper`); `KIR_RESULTS` sets another results folder |

## Comparison

T1K 1.0.10 (bioconda), index built with `t1k-build.pl --partial-intron-noseq` from the same
kir.dat, run with `--preset kir-wgs`. T1K reports distinct alleles per gene, not copies; the
comparison counts distinct 3-digit alleles found and extra.

## Results

| Folder | Content |
|---|---|
| `results/dev` | 78 development samples, `eval.tsv` from `kir-wgs-validate eval truth OUT validation/samples/dev.txt T1KDIR` |
| `results/check` | 30 check samples, the same with `check.txt` |
| `results/unseen` | 115 unseen samples, the same with `unseen.txt`, measured once with the frozen version (commit c94e41a) |
| `results/timing` | run time of kir-wgs and T1K: `raw.tsv` from `kir-wgs-validate bench samples.txt 3 raw.tsv ...` (both with 4 threads on the same FASTQ), `timing.tsv` from `kir-wgs-validate timing raw.tsv`, the machine in `setup.txt` |
| `results/depth` | lower depth: 10 development samples (`samples.txt`) at 30x, and with `subsample` at 0.5 (15x) and 0.333 (10x), kir-wgs and T1K on the same reads (`eval_30x.tsv`, `eval_15x.tsv`, `eval_10x.tsv`) |
| `results/db-stat.tsv` | alleles per gene of IPD-KIR 2.15.0 (`kir-wgs-validate db-stat kir.dat`) |
