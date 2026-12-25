# Typing

    kir-wgs DBDIR R1.fq.gz R2.fq.gz OUTPREFIX [threads]
    kir-wgs DBDIR INPUT.bam|INPUT.cram OUTPREFIX [threads] [REF.fa]

`DBDIR` is the folder built by [build-db](build-db.md). The reads are paired short reads of a whole
genome (Illumina, 2 x 150 bp, about 30x). FASTQ files may be plain or gzip. A BAM or CRAM needs its
index next to it (`.bai`, `.csi` or `.crai`). A CRAM against GRCh38 or GRCh37 is decoded with the
reference built into the program ([build-refpack](build-refpack.md)); only a CRAM against another
reference needs the reference FASTA it was compressed against, with its `.fai` index, as last
argument. `threads` is 4 when not given.
`--trace GENE[,GENE]` follows these genes in detail in the [run log](log.md).

## What happens

1. **Checks before reading** (preflight): database, inputs, index and output folder. A wrong path
   ends the run at once with its [error code](errors.md).
2. **Reading** (`read_input`). From FASTQ every pair is read. From BAM/CRAM only the reads of the
   KIR window are read through the index: GRCh38 chr19:54,400,000-55,100,000 (GRCh37
   chr19:54,911,500-55,611,500), every chr19 ALT contig and all unmapped reads; secondary and
   supplementary records are dropped and mates are paired by name. Both inputs give the same pairs
   in sequencing orientation, and the same result.
3. **Counting** on every pair: the 31-mers that are specific for one KIR gene and those of the two
   flanks of the KIR region (GRCh38 chr19:54,696,001-54,720,000 and 54,872,001-54,895,000). A pair
   is kept for typing when one mate shares at least 20 31-mers with a KIR allele
   (`KIR_RECRUIT_MIN`).
4. **Copy number** (`copy_number`): for every gene 2 x median depth of its specific 31-mers / median
   depth of the flank 31-mers. Then all genes together (`KIR_CN_JOINT`): the genes share many
   31-mers, and every 31-mer that a fixed set of genes carries says how many copies these genes have
   in sum; the ratios that fit all of them best are rounded. A copy number is marked uncertain when
   the ratio is more than 0.3 from a whole number. KIR2DL5A and KIR2DL5B count together as
   KIR2DL5. Without reads in the flanks (median below 2) the run ends with KW-E018.
5. **Alleles** (`typing`): one representative per 3-digit group decides which groups are present;
   then each kept pair is compared with every allele of the present genes, those of IPD-KIR and the
   gene copies of the [haplotype panel](database.md) (edit distance of both mates, edits in exons
   count fully, edits in introns 0.1). A mixture model over all copies of all genes, with a
   background of 1 edit for pairs from elsewhere, chooses as many alleles per gene as it has
   copies; it starts greedy, improves one copy at a time and, for two copies of one gene, searches
   the best pair jointly. How common a coding sequence is on the known haplotypes counts too
   (`KIR_PRIOR`).
6. **Mosaic model** (`KIR_MOSAIC`): the introns of a copy are often put together from several known
   copies, which no single entry has. A copy is now a coding sequence plus a path through the introns
   of all known copies of its gene; every change of the path costs 12 log-likelihood units. Other
   coding sequences are tried for every copy, for every two copies of a gene, also with their halves
   crossed over (`KIR_CROSSED`), and for two copies of genes that share reads (`KIR_CROSS`), also from
   any two known copies of both genes (`KIR_CROSS_FRESH`): KIR2DL5 and KIR3DP1 have the same first two
   exons and introns, and which start belongs to which gene can only be decided for both at once. The
   alleles of the other genes count as well (`KIR_LINK`): the two haplotypes of the sample are read as
   mosaics of the known ones, and an allele that sits next to the called neighbours there is more
   likely.
7. **Certainty**: coding sequences whose fit in the mosaic model is less than 14 log-likelihood
   units worse are not ruled out (`KIR_MOSAIC_MARGIN`); within one coding sequence the margin is 7
   (`KIR_MARGIN`). A rare allele is not certain either when a common one next to a new allele on the
   other copy explains the reads as well (`KIR_MOVED`). Two copies with the same coding bases that are
   only joined differently ask for 12 units more (`KIR_PHASE`), because few read pairs reach from one
   difference to the next. An alternative that has a stretch of an exon without a single read is ruled
   out whatever its fit (`KIR_SPECTRUM`, from about 15x). The certain name is the longest name prefix
   that the call and all alleles not ruled out share: 7 digits, 5 digits (coding sequence), 3 digits
   (protein) or only the gene.
8. **New coding sites** (`KIR_NOVEL`): all pairs are aligned once more to the called alleles
   alone. Where at least a quarter of the reads of an allele (at least 4 of at least 8, each with
   at most 3 differences) carry another base at a coding position, the copy is a new allele near
   this name: certain at 3 digits when the amino acid stays the same, otherwise only as a gene.
   Pairs that fit another called gene almost as well do not count, nor does a base that another
   called allele of the same gene has there. Pairs that fit alleles of two genes equally count
   where the read differs from all of them at the same place; the site goes to the gene whose own
   reads carry it. The sites are listed per copy in `PREFIX.json` (`novel`), on the result page
   and in the log.
9. **Reads for the called allele** (`KIR_NOVEL_SUPPORT`): a called allele is certain only as a
   gene when at two or more coding positions where it differs from every other called allele of
   its gene no read fits only it. An allele whose entry does not contain all exons is certain
   only as a gene as well (`KIR_PARTIAL_CERT`).
10. **Pieces of another gene** (`KIR_CONVERT`): KIR genes take over short pieces of each other (gene
   conversion). A copy with such a piece has no base that the other genes lack, so its reads look
   like theirs and step 8 does not see it. Every called copy is therefore compared with itself
   carrying, in one place of one exon, what another called copy has there (up to 8 neighbouring
   differences). A change counts when all pairs together fit at least 8 log-likelihood units better
   and the 31-mers around the place agree. The best change is made first and the next is sought with
   it in place, so one piece is given to one copy; where several copies could carry it equally well,
   all of them are marked. The copy is certain at 3 digits when the amino acids stay the same,
   otherwise only as a gene.
11. **A common and a new sequence** (`KIR_SWAP`): two copies of a gene are compared with the same two
   copies after an exchange of neighbouring differences. When the result is a known and a new coding
   sequence, and explains the reads about as well with the frequencies counted in (a new one as 1 in
   10,000), the called pair is not certain. When one of the two copies is a new sequence by its reads,
   or certain only as a gene, a new sequence is no longer rare in this comparison, and the name of the
   other copy is asked more strictly (`KIR_SWAP_NEW`). Two called sequences of a gene that are both on
   none of the known haplotypes are certain only as a gene (`KIR_RARE_PAIR`).
12. **Do the calls explain the reads?** (`KIR_SPECTRUM`): the 21-mers of the called coding sequences
   of all genes are compared with those of the reads, without any alignment. A called sequence with a
   stretch that no read has, or a change between two called 21-mers that several reads carry alike
   (insertions and deletions too) and no called allele has, makes the copy certain only as a gene.
   Reads of one DNA fragment count once (`KIR_SPECTRUM_PLACES`), and pieces found in step 10 are not
   reported again. What was found is listed in `novel` and in the log.
13. **Writing** `PREFIX.tsv`, `PREFIX.json`, `PREFIX.report.json` and `PREFIX.html`
   ([output](../output.md)).

A database built by version 1.0 has no haplotype panel and is typed as version 1.0 did; build it
again to get the present method. `KIR_PANEL=0` does the same with a present database.

## Time and memory

A 30x genome as BAM/CRAM: reading the KIR window takes a few seconds; typing about 30 s with 4
threads. Whole-genome FASTQ files are read completely, which takes longer than a BAM.
