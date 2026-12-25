// kir-wgs software report. Marked values come from validation/results (kir-wgs-validate paper).
#set document(title: "«title»", author: "Peter Jungwirth")
#set page(
  paper: "a4",
  margin: (top: 18mm, bottom: 20mm, left: 15mm, right: 15mm),
  columns: 2,
  footer: context align(center, text(size: 7.5pt, fill: rgb("#56544C"))[#counter(page).display() / #counter(page).final().first()]),
)
#set columns(gutter: 6mm)
#set text(font: "IBM Plex Mono", size: 7.8pt, lang: "en", fill: rgb("#141413"))
#set par(justify: true, leading: 0.62em, spacing: 0.95em)
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 11pt, weight: 500, it.body))
#show heading.where(level: 2): it => block(above: 1.1em, below: 0.55em, text(size: 9.2pt, weight: 500, fill: rgb("#a88600"), it.body))
#show strong: set text(weight: 500)
#show figure.caption: it => align(left, text(size: 7.6pt, it))
#set figure(gap: 0.7em)
#set table(stroke: (x, y) => if y == 0 { (bottom: 0.6pt + rgb("#141413")) } else { (bottom: 0.3pt + rgb("#D8D5CC")) }, inset: (x: 4pt, y: 3pt))
#show table: set text(size: 7.4pt)

#place(top + left, scope: "parent", float: true, clearance: 1.2em)[
#grid(columns: (1fr, auto), align: (left + horizon, right + horizon),
  text(size: 11pt, weight: 500)[PJ Labs],
  text(size: 7.6pt, fill: rgb("#56544C"))[Software report · preprint \ Version «version» · «date»])
#line(length: 100%, stroke: 1.2pt + rgb("#a88600"))

#v(0.6em)
#text(size: 15pt, weight: 500)[«title»]
#v(0.3em)
*Peter Jungwirth, MSc* · PJ Labs, Austria · ORCID 0009-0001-3351-1179 \
#text(size: 7.6pt, fill: rgb("#56544C"))[Software: https://github.com/pjlabsdev/kir-wgs · DOI: «doi» · Licence: MIT]

#v(0.6em)
#block(fill: rgb("#F6F6F4"), inset: 9pt, radius: 2pt, width: 100%)[
*Summary.* The killer-cell immunoglobulin-like receptor (KIR) genes differ between people in which genes are present, in how many copies, and in their alleles. Short reads from whole-genome sequencing cover the region, but the genes are so similar that copy number and alleles are hard to separate. _kir-wgs_ is a single Rust program that reads paired FASTQ, BAM or CRAM, estimates the copy number of 16 KIR genes from gene-specific 31-mers against the depth of the flanking sequence, and assigns one allele to every copy with one mixture model over all copies of all genes. For every copy it states how many digits of the name the reads support. It was developed on haplotype-resolved assemblies of the Human Pangenome Reference Consortium and compared with T1K. On «un_n» genomes of its release 3 that were never used in development, the copy number was right for «un_cn_ok» of «un_cn_n» genes; of «un_d3_truth» distinct 3-digit alleles in the truth, kir-wgs found «un_kw_found» with «un_kw_extra» extra, and T1K «un_t1k_found» with «un_t1k_extra» extra. Of the copies it reported as certain at 3 digits, «un_cert3_wrong» of «un_cert3» were wrong.

*Availability.* Source code, the validation program and all result tables are available under the MIT licence at https://github.com/pjlabsdev/kir-wgs. The reference is built locally from the IPD-KIR release; no database sequences are distributed.
]

#block(stroke: (left: 2pt + rgb("#a88600")), inset: (left: 8pt, y: 4pt))[
*Highlights*
- One program without external tools at run time: FASTQ, BAM or CRAM in; copy number, alleles and the KIR A/B genotype out.
- Copy number right for «un_cn_pct» of genes in «un_n» unseen genomes.
- Every copy comes with the number of digits the reads support; «un_cert3_pct» of 3-digit statements right in unseen genomes.
- Fewer extra alleles than T1K on the same reads and the same truth.
- Research use only.
]

#block(fill: rgb("#FBF4D9"), inset: 7pt, radius: 2pt, width: 100%)[*Research use only.* kir-wgs is not a medical device and has not been clinically validated. Its output must not be used for donor selection or any other medical decision without confirmation by an accredited laboratory.]
]

#figure(placement: top, scope: "parent", image("fig1.svg", width: 100%), caption: [*How kir-wgs works.* Once per installation, the reference is built from the IPD-KIR release. For every sample, read pairs that share 31-mers with a KIR allele are collected, the copy number of every gene is estimated from its own 31-mers against the flanks, and one mixture model over all copies assigns the alleles. Every step and every decision is written to the run log. The same picture as an interactive page: `docs/ablauf.html`.]) <fig1>

= Introduction
The KIR genes on chromosome 19q13.4 encode receptors of natural killer cells that recognise HLA class I molecules [@parham]. The region varies between haplotypes in gene content, and individuals carry different sets of genes [@uhrberg]; haplotypes are grouped into A and B by gene content, and copy number variation adds to the diversity of B haplotypes in particular [@jiang]. Alleles are named with up to seven digits: three for the protein, two for synonymous changes in the coding sequence and two for changes outside it [@nomen]. The IPD-KIR database collects the known alleles [@ipd]. KIR genotypes have been associated with the outcome of haematopoietic cell transplantation [@cooley] and with disorders of pregnancy [@hiby].

The genes are highly similar to each other, which makes typing from short reads difficult. Approaches include targeted sequencing with dedicated interpretation pipelines [@norman, @ping], k-mer signatures for gene content and haplotypes [@kpi] and T1K, which genotypes KIR and HLA from whole-genome, exome and RNA sequencing [@t1k]. Whole-genome sequencing is now common, and the haplotype-resolved assemblies of the Human Pangenome Reference Consortium (HPRC) [@hprc] contain the complete KIR region of both haplotypes for samples that also have 30× short-read sequencing from the 1000 Genomes Project [@kgp]. This gives a truth that is independent of any typing program: which genes are present on each haplotype, how many copies, and the sequence of each copy.

_kir-wgs_ was built from the design of hla-wgs [@hlawgs], a program of the same author for HLA, and keeps its principle: a correct type where the data allow it, and per copy an explicit statement of how far the name can be trusted.

= Results
== Design
kir-wgs is one Rust program without run-time dependencies (@fig1). It reads paired FASTQ files or a coordinate-sorted BAM or CRAM file on GRCh38 or GRCh37; from alignments it takes the KIR region of chromosome 19, the chromosome 19 alternative contigs and the unmapped reads. The bases of both assemblies that a CRAM refers to there are built into the program, so a CRAM needs no reference FASTA. It reports 16 copy-number groups: the 15 genes KIR2DL1 to KIR3DS1 and KIR2DL5, whose two loci KIR2DL5A and KIR2DL5B are counted together. The output gives the copy number of every gene with the measured ratio and whether it is certain, one allele per copy with the name cut to the digits the reads support (_resolution_ gene, 3, 5 or 7), the alleles that are equally good or not ruled out, and the A/B genotype. It is written as TSV, JSON, a report part for a combined genome report and a result page in German and English.

== Copy number
The copy number was compared with the number of gene copies found in both assembled haplotypes, for every sample and all 16 groups, including the absence of a gene. It was right for «dev_cn_ok» of «dev_cn_n» genes in «dev_n» development samples, «chk_cn_ok» of «chk_cn_n» in «chk_n» check samples and «un_cn_ok» of «un_cn_n» («un_cn_pct») in «un_n» unseen samples. T1K reports the alleles present, not a copy number; for presence or absence of a gene, it agreed with the truth for «un_t1k_pres» of «un_pres_n» genes and kir-wgs for «un_kw_pres».

== Alleles
Where the copy number was right, the calls of a gene were matched to its assembled copies. Of the copies whose protein is in IPD-KIR, kir-wgs named «dev_ok3» of «dev_known3» right at 3 digits in the development samples, «chk_ok3» of «chk_known3» in the check samples and «un_ok3» of «un_known3» («un_ok3_pct») in the unseen samples. «un_new3» copies of the unseen samples carry a protein that is not in the database and cannot be named right at 3 digits.

Because T1K reports distinct alleles per gene rather than one allele per copy, both programs were also compared on the set of distinct 3-digit alleles of every gene (@fig2). Of «un_d3_truth» distinct alleles in the truth of the unseen samples, kir-wgs found «un_kw_found», «un_kw_found_ci», and reported «un_kw_extra» that are not in the truth; T1K 1.0.10, run on the same reads with an index from the same IPD-KIR release, found «un_t1k_found», «un_t1k_found_ci», with «un_t1k_extra» extra (@tab1). The intervals of the alleles found do not overlap, and kir-wgs reports fewer extra alleles.

#figure(placement: top, scope: "parent", image("fig2.svg", width: 100%), caption: [*Comparison with T1K.* Distinct 3-digit alleles per gene in the unseen samples that are in the truth but not reported (A, missed), and reported but not in the truth (B, extra). A short mark stands for 0. Truth: alleles of both assembled haplotypes.]) <fig2>

== Certainty
A copy is reported as certain at 3 digits when every allele that is not ruled out shares the first three digits with the call. Of these statements, «dev_cert3_wrong» of «dev_cert3» were wrong in the development samples, «chk_cert3_wrong» of «chk_cert3» in the check samples and «un_cert3_wrong» of «un_cert3» in the unseen samples, «un_cert3_wrong_ci» (@fig3). At 5 digits, «un_cert5_wrong» of «un_cert5» statements were wrong in the unseen samples.

#figure(placement: top, scope: "parent", image("fig3.svg", width: 100%), caption: [*What kir-wgs reports as certain.* Each bar is the set of assembled copies of one gene in the unseen samples where the copy number was right. Gold: certain at 3 digits and right. Black: certain and wrong. Grey: known protein, reported with fewer certain digits. Light grey: protein not in IPD-KIR. n: copies of the gene.]) <fig3>

#figure(placement: top, scope: "parent", kind: table, caption: [«un_n» unseen samples against both assembled haplotypes. Copy number right: genes with the right number of copies, including absent genes. 3 digits right: copies with a known protein named right. Certain, wrong: wrong 3-digit statements among those reported as certain. Extra: distinct 3-digit alleles reported but not in the truth.], «table_un») <tab1>

== Lower sequencing depth
For «x30_n» development samples, half and a third of the read pairs were kept (about 15× and 10×), chosen by a checksum of the read name so that both programs saw the same reads. The copy number was right for «x30_cn_ok», «x15_cn_ok» and «x10_cn_ok» of «x30_cn_n» genes at 30×, 15× and 10×, and the alleles of «x30_ok3», «x15_ok3» and «x10_ok3» copies were right at 3 digits. With less data, kir-wgs reported fewer copies as certain («x30_cert3», «x15_cert3» and «x10_cert3»), of which «x30_cert3_wrong», «x15_cert3_wrong» and «x10_cert3_wrong» were wrong. Of «x30_d3_truth» distinct 3-digit alleles, kir-wgs found «x30_kw_found», «x15_kw_found» and «x10_kw_found» with «x30_kw_extra», «x15_kw_extra» and «x10_kw_extra» extra, and T1K «x30_t1k_found», «x15_t1k_found» and «x10_t1k_found» with «x30_t1k_extra», «x15_t1k_extra» and «x10_t1k_extra» extra.

== Run time
On the reads of the KIR region of «t_n» samples («t_runs» runs per tool; «t_setup»), kir-wgs took a median of «t_kw_wall» s wall time and «t_kw_cpu» s CPU time with at most «t_kw_mb» MB of memory, and T1K «t_t1k_wall» s and «t_t1k_cpu» s with at most «t_t1k_mb» MB. Both were started the same way through the same measuring command (@fig4).

#figure(placement: top, scope: "parent", image("fig4.svg", width: 100%), caption: [*Run time and memory.* Wall time, CPU time (user and system) and peak memory of every run of kir-wgs and T1K on the same reads with the same number of threads. Each row holds all runs of one tool («t_runs» runs: «t_n» samples, each measured several times). Box: 25 % to 75 % of the runs, line: median, whiskers: to the furthest run within 1.5 times the interquartile range, dots: single runs.]) <fig4>

= Discussion
kir-wgs types the KIR genes from the short reads of a whole genome with one program and a statement of certainty for every copy. The copy number, which decides how many alleles a gene carries, comes from the depth of gene-specific 31-mers alone and does not depend on the alleles. The alleles of all genes are then fitted together, so that a read that fits two genes is shared between them in proportion to how well it fits.

Compared with T1K on the same truth, kir-wgs reports fewer alleles that are not there. Where it cannot separate alleles, it cuts the name to the common digits instead of choosing one. A user can tell from the output which part of a name the reads support. For the presence of a gene the two programs agreed about equally often with the truth («un_kw_pres» and «un_t1k_pres» of «un_pres_n»), and kir-wgs needed less time and about the same memory on the same reads.

On the unseen samples «un_cert3_wrong_ci» of the certain 3-digit statements were wrong («un_cert3_wrong» of «un_cert3»), against «dev_cert3_wrong_ci» in the development and «chk_cert3_wrong_ci» in the check samples. Table 1 gives them by gene. Most of these errors in the unseen samples were two copies of KIR3DL3 whose sites were joined wrongly, and copies whose coding sequence is not in IPD-KIR. With two copies of a gene, a base of the new copy that the other called allele also has cannot be told apart with short reads. KIR3DL3 and KIR3DL2, the genes with the most alleles, have the fewest copies named right, but kir-wgs reports about a third of their copies as uncertain at 3 digits.

= Limitations of the study
The truth comes from HPRC, HGSVC and hifiasm PacBio HiFi assemblies and is limited to the populations of the 1000 Genomes Project. The development and check samples were used to set the parameters and to decide changes; only the unseen set measures a frozen version, once. An assembly can itself be wrong in this region, and such errors count against both programs. Copies whose protein is not in IPD-KIR cannot be named right and are counted separately. kir-wgs was evaluated on 30× Illumina genomes; lower depth was measured only on «x30_n» samples down to about 10×, and other read lengths and sequencing chemistries were not measured. KIR2DL5A and KIR2DL5B are reported as one group.

= Methods
== Reference
`kir-wgs build-db` reads kir.dat of IPD-KIR «db» («db_entries» entries, «db_cds» with a coding sequence). Alleles known only by their coding sequence get the introns of the nearest genomic allele. For every copy-number group the 31-mers that occur in all of its alleles and in no other gene are kept for the copy number, and 31-mers of the flanking sequence on GRCh38 serve as the depth of two copies.

== Reads and copy number
Every read pair is scanned for 31-mers; a pair is kept when one mate shares at least 20 31-mers with a KIR allele. The copy number of a gene is two times the median count of its 31-mers divided by the median count of the flank 31-mers, rounded; it is uncertain when the ratio lies 0.3 or more from a whole number.

== Alleles
The kept pairs are aligned to one representative per 3-digit group and then to all alleles of the groups that fit best; the cost of a pair under an allele is the summed edit distance of both mates, with edits outside the exons weighted 0.03. An allele whose entry lacks introns or flanks that other alleles of the gene have is completed with those of the nearest complete allele, so that all alleles of a gene are compared over the same sequence. The genotype is the set of alleles, as many per group as it has copies, that maximises the likelihood of all pairs under one mixture over all copies, with a cost of 4.6 per edit and a background of 1 edit for pairs from elsewhere. It is found by a greedy start and coordinate ascent, and for two copies of a gene by a joint search over the 40 best pairs of alleles. Any allele or pair whose fit in place of the call, counted on exon edits alone, is less than 7 log-likelihood units worse is not ruled out, and a second fit with intron weight 0.125 must reach the same alleles; the resolution is the longest common prefix of the call with all of them.

Three checks on the reads can shorten the resolution further. First, all pairs are aligned to the called alleles alone, and a coding position where at least a quarter of the reads of an allele (at least 4 of at least 8, each with at most 3 differences) carry another base marks the copy as a new allele: certain at 3 digits when the amino acid stays the same, otherwise only as a gene. Pairs that fit another called gene almost as well do not count, and a base that another called allele of the same gene has at that position does not count either. Pairs that fit alleles of two genes equally count where the read differs from all of them at the same place; such a site goes to the gene whose own reads carry it. Second, a called allele is certain only as a gene when at two or more coding positions where it differs from every other called allele of its gene no read fits only it. Third, an allele whose entry does not contain all exons is certain only as a gene.

== Truth and evaluation
For each sample, the contigs of both haplotypes that contain KIR coding 31-mers are cut to the region, and every gene copy is located by aligning the genomic alleles; the coding sequence of each copy is compared with all alleles to find those with the same coding sequence (5 digits), the same protein (3 digits) or, for a new coding sequence, the nearest. The 223 HPRC samples with an assembly and a 30× genome of the 1000 Genomes Project were split once into three parts. «dev_n» development samples set the parameters. The other two parts belong to the check samples («chk_n»), together with 57 samples of the Human Genome Structural Variation Consortium (HGSVC3, Verkko assemblies) [@hgsvc] and 123 samples of the 1000 Genomes Project with a hifiasm assembly of PacBio HiFi reads; most of them were first measured once with an earlier frozen version, and the errors found there led to further changes, so they are no longer unseen. The unseen set are «un_n» samples of HPRC release 3 (Verkko assemblies) without a relative in the other sets; they were chosen from the assemblies alone (each haplotype on one contig from KIR3DL3 to KIR3DL2). The version was frozen and measured on them once, and nothing that changes a result was altered afterwards. A copy that kir-wgs reports as certain counts as wrong also when its protein is not in IPD-KIR. The reads were taken from the 1000 Genomes alignments: the KIR region on GRCh38, the chromosome 19 alternative contigs and the unmapped pairs. T1K 1.0.10 was run with `--preset kir-wgs` and an index built with `t1k-build.pl --partial-intron-noseq` from the same kir.dat; of its output, the alleles with a quality above 0 were counted. Intervals are 95 % Wilson score intervals; samples and genes are not independent draws, so they are a lower bound of the uncertainty. All numbers in this report are produced by `kir-wgs-validate` from the files under `validation/results`.

= Resource availability
*Lead contact:* Peter Jungwirth, PJ Labs (info\@pjlabs.dev).

*Materials availability:* This study did not generate new materials.

*Data and code availability:* The source code of kir-wgs and kir-wgs-validate, the sample lists and all result tables are available at https://github.com/pjlabsdev/kir-wgs under the MIT licence (DOI «doi»). The HPRC, HGSVC and 1000 Genomes PacBio HiFi assemblies and the 1000 Genomes alignments are public. IPD-KIR is available from the IPD project under its own terms and is not redistributed.

= Acknowledgements
The author thanks the Human Pangenome Reference Consortium, the Human Genome Structural Variation Consortium, the 1000 Genomes Project and the IPD-KIR curators for making their data available.

= Declaration of interests
The author declares no competing interests.

= References
«refs»
