# Validation

Every number in README, paper and pull requests comes from `kir-wgs-validate` and the files in
`validation/results`.

## Truth

Haplotype-resolved assemblies: Human Pangenome Reference Consortium (HPRC release 2) for the
development samples and 145 check samples and release 3 (Verkko assemblies) for the unseen samples,
Human Genome Structural Variation Consortium (HGSVC3, Verkko assemblies) for 57 check samples, and
hifiasm assemblies of PacBio HiFi genomes of 1000 Genomes samples (open data,
`s3://1000g-ont/1KGP_PacBio_WGS/Assembly`) for 123 check samples. For each haplotype the KIR region
is cut from the assembly (`kir-contigs`) and every gene copy is located with the genomic alleles of IPD-KIR (`truth`); its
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

The check set grew three times by samples that had been unseen until a frozen version was measured on them:
57 HGSVC3 samples that are not among the HPRC samples (without HG00268 and NA19434, one haplotype
has no contig with the KIR region), 62 samples of the PacBio HiFi assemblies, and 61 further ones of these.
All three had shown errors that led to further changes, so they count as check samples now (`check.txt`, 325).

The samples of the PacBio HiFi assemblies were chosen from the truth tables alone, before any typing:
both haplotypes on one contig from KIR3DL3 to KIR3DL2, each of the two once. HG02126, HG02656,
HG02954, HG03101, NA18740, NA19350, NA20807, HG00366, HG01355, HG01925, HG02686, HG03134, HG03137 and
HG03617 did not meet this. When the 61 (the last names of `check.txt`) were still unseen, the version
before `KIR_RARE_PAIR` had 6 wrong statements among 1000 certain ones on them; four were two pairs of
sequences that no known haplotype has, and that rule was added for them. It only takes certainty away.

The unseen set (`unseen.txt`, 122) are samples of HPRC release 3
(`s3://human-pangenomics/submissions/bed38f3f-cac4-4703-9852-181bc362cea1--R3_verkko-v2.3.2_hybrid_assembly`)
that are in none of the other sets and have no relative there. Of 144 such samples of the 1000 Genomes
Project 8 were left out for a relative (HG00701, HG01067, HG01516, HG01522, HG03271, NA19118, NA19703,
NA19834), 12 by the same rule for the two haplotypes (HG01479, HG01796, HG03432, NA18511, NA18547,
NA18559, NA18870, NA18871, NA19035, NA19099, NA19314, NA19375), HG00119 because its assembly has a
further KIR contig that belongs to neither haplotype, and HG03366 because it has no 30x genome there.
The set was measured once with the frozen version (commit b8007fd, `results/unseen`). The only later
change of the program (faster, commit a8062d8) gives byte-identical results on all of them, so the
three sets are results of one version. Of the six wrong certain statements two are pairs of KIR3DL3
sequences that short reads cannot tell apart (HG01176, HG02589, both copies each), one is a KIR3DL2
that has exon 3 of KIR3DL3 (HG02337), and one is a KIR3DL2\*020 whose entry in IPD-KIR has no exon 1,
so that the truth counts its copy as new (HG00234). A rule for whole exons of another gene was tried
and dropped: it found HG02337 but took the certainty from two right names (HG04216, HG01457).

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
| `results/check` | 325 check samples, the same with `check.txt` |
| `results/unseen` | 122 unseen samples (HPRC release 3), the same with `unseen.txt`, measured once with the frozen version |
| `results/method-1.0` | the method of release 1.0.0 (commit 8fff775) with IPD-KIR 2.16.0 against the same truth, for the comparison before and after |
| `results/timing` | run time of kir-wgs and T1K: `raw.tsv` from `kir-wgs-validate bench samples.txt 3 raw.tsv ...` (both with 4 threads on the same FASTQ), `timing.tsv` from `kir-wgs-validate timing raw.tsv`, the machine in `setup.txt` |
| `results/depth` | lower depth: 10 development samples (`samples.txt`) at 30x, and with `subsample` at 0.5 (15x) and 0.333 (10x), kir-wgs and T1K on the same reads (`eval_30x.tsv`, `eval_15x.tsv`, `eval_10x.tsv`) |
| `results/db-stat.tsv` | alleles per gene of IPD-KIR 2.16.0 (`kir-wgs-validate db-stat kir.dat`) |
| `results-1.0.0` | the results of release 1.0.0 (IPD-KIR 2.15.0), from which its software report was made: `KIR_RESULTS=validation/results-1.0.0 kir-wgs-validate paper` |
