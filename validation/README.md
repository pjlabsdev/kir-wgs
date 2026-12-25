# Validation

Every number in README, paper and pull requests comes from `kir-wgs-validate` and the files in
`validation/results`.

## Truth

Haplotype-resolved assemblies: Human Pangenome Reference Consortium (HPRC release 2) for the
development samples and 145 check samples, Human Genome Structural Variation Consortium (HGSVC3,
Verkko assemblies) for 57 check samples, and hifiasm assemblies of PacBio HiFi genomes of 1000
Genomes samples (open data, `s3://1000g-ont/1KGP_PacBio_WGS/Assembly`) for 62 check samples and the
unseen samples. For each haplotype the KIR region is cut from the assembly
(`kir-contigs`) and every gene copy is located with the genomic alleles of IPD-KIR (`truth`); its
coding sequence gives the same-CDS (5 digits) and same-protein (3 digits) names, or the nearest
allele when the CDS is new. A copy that kir-wgs reports as certain counts as wrong also when its
protein is not in IPD-KIR.

For the HGSVC3 assemblies only the contigs aligned to chr19:54.0-55.6 Mb or to a chromosome 19
ALT contig of GRCh38 were fetched (contig-to-reference BAM and indexed FASTA of the HGSVC3
release) and given to `kir-contigs`; for one haplotype this gave the same region as the whole
assembly.

## Samples

223 HPRC samples have both an assembly and a 30x Illumina genome of the 1000 Genomes Project
(`validation/samples/order.txt`). They were split once: development (`dev.txt`, 78), a first
check set (30) and 115 that were measured once with a first frozen version (commit c94e41a). The
errors found there led to further changes, so these 115 now belong to the check set (`check.txt`,
the first 145 names). Changes are decided on development and check.

The check set grew twice by samples that had been unseen until a frozen version was measured on them:
57 HGSVC3 samples that are not among the HPRC samples (without HG00268 and NA19434, one haplotype
has no contig with the KIR region), and 62 samples of the PacBio HiFi assemblies. Both had shown
errors that led to further changes, so they count as check samples now (`check.txt`, 264).

The unseen set (`unseen.txt`, 61) are further samples of the PacBio HiFi assemblies that are in none
of the other sets. They were chosen from the truth tables alone, before any typing: both haplotypes
on one contig from KIR3DL3 to KIR3DL2, each of the two once. Of 68 samples 7 did not meet this
(HG02126, HG02656, HG02954, HG03101, NA18740, NA19350, NA20807); by the same rule HG00366, HG01355,
HG01925, HG02686, HG03134, HG03137 and HG03617 were left out of the 62. The set was measured once
with the frozen version (`results/unseen`). Four of its six wrong certain statements were two pairs of
sequences that no known haplotype has; the rule `KIR_RARE_PAIR` was added for them afterwards. It only
takes certainty away. `results/dev` and `results/check` are from the version with it, `results/unseen`
stays as measured.

The haplotype panel of the program holds the gene copies of the 223 HPRC samples. Every one of them
is measured without its own haplotypes (`KIR_PANEL_SKIP=SAMPLE`), and the other samples with a
parent or child in the panel also without that: HG00731 and HG00732 (HG00733), HG01890 (HG01891),
HG02666 (HG02668), HG03371 (HG03369), HG03452 (HG03453), HG03520 (HG03521), NA19238 and NA19239
(NA19240), NA19836 (NA19835), HG02978 (HG02976), HG03451 (HG03453), HG03522 (HG03521), HG03642,
HG03679 and HG04215 (HG04204).

## Commands

| Command | What it does |
|---|---|
| `db-stat KIR.DAT` | alleles per gene, genomic and coding |
| `kir-contigs KIR.DAT OUT.fa < ASM.fa` | the KIR region of an assembly: contigs with KIR 31-mers, cropped to 30 kb around them |
| `truth KIR.DAT SAMPLE HAP REGION.fa` | gene copies and nearest alleles of one haplotype (TSV on stdout) |
| `panel OUT.gz COPIES.fa ...` | packs the gene copies that `truth` wrote (`SAMPLE.HAP.copies.fa`) into the haplotype panel of the program (`data/panel.txt.gz`) |
| `eval TRUTHDIR OUTDIR LIST [T1KDIR]` | copy number and alleles against the truth; tables on stdout (per gene, per tool, and per tool and gene as rows `TOOL/GENE`), every error on stderr |
| `bench LIST REPS RAW.tsv NAME=CMD ...` | run time: every command (`{s}` is the sample) through `sh -c`, tools alternating, wall and CPU time and peak memory from wait4, load average before each run; resumable (macOS, Linux) |
| `subsample R1 R2 FRAC OUT1 OUT2` | the same read pairs from both files, chosen by a checksum of the name (lower depth) |
| `timing RAW.tsv` | per tool the median over samples of the per-sample median, and the largest peak memory |
| `paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] [--html OUT.html]` | the software report as PDF on stdout (and the same pages as HTML), typeset with Typst from the files under `results` (`cargo build --release --features paper`); `KIR_RESULTS` sets another results folder |

## Comparison

T1K 1.0.10 (bioconda), index built with `t1k-build.pl --partial-intron-noseq` from the same
kir.dat (IPD-KIR 2.16.0), run with `--preset kir-wgs`. T1K reports distinct alleles per gene, not copies; the
comparison counts distinct 3-digit alleles found and extra.

## Results

| Folder | Content |
|---|---|
| `results/dev` | 78 development samples, `eval.tsv` from `kir-wgs-validate eval truth OUT validation/samples/dev.txt T1KDIR` |
| `results/check` | 264 check samples, the same with `check.txt` |
| `results/unseen` | 61 unseen samples (PacBio HiFi assemblies), the same with `unseen.txt`, measured once with the frozen version |
| `results/method-1.0` | the method of release 1.0.0 (commit 8fff775) with IPD-KIR 2.16.0 against the same truth, for the comparison before and after |
| `results/timing` | run time of kir-wgs and T1K: `raw.tsv` from `kir-wgs-validate bench samples.txt 3 raw.tsv ...` (both with 4 threads on the same FASTQ), `timing.tsv` from `kir-wgs-validate timing raw.tsv`, the machine in `setup.txt` |
| `results/depth` | lower depth: 10 development samples (`samples.txt`) at 30x, and with `subsample` at 0.5 (15x) and 0.333 (10x), kir-wgs and T1K on the same reads (`eval_30x.tsv`, `eval_15x.tsv`, `eval_10x.tsv`) |
| `results/db-stat.tsv` | alleles per gene of IPD-KIR 2.16.0 (`kir-wgs-validate db-stat kir.dat`) |
| `results-1.0.0` | the results of release 1.0.0 (IPD-KIR 2.15.0), from which its software report was made: `KIR_RESULTS=validation/results-1.0.0 kir-wgs-validate paper` |
