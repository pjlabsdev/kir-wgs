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
   depth of the flank 31-mers, rounded. It is marked uncertain when the ratio is more than 0.3 from
   a whole number. KIR2DL5A and KIR2DL5B count together as KIR2DL5. Without reads in the flanks
   (median below 2) the run ends with KW-E018.
5. **Alleles** (`typing`): one representative per 3-digit group decides which groups are present;
   then each kept pair is compared with every allele of the present genes (edit distance of both
   mates, edits in exons count fully, edits in introns 0.03). A mixture model over all copies of
   all genes, with a background of 1 edit for pairs from elsewhere, chooses as many alleles per gene as it has copies; it starts greedy, improves one
   copy at a time and, for two copies of one gene, searches the best pair jointly.
6. **Certainty**: alleles whose fit is less than 7 log-likelihood units worse, counted on exon
   edits alone, are not ruled out (`KIR_MARGIN`, `KIR_CERT_EXON`); a second fit with intron weight
   0.125 must reach the same allele, or its allele is not ruled out either (`KIR_INTRON_CHECK`). The certain name is the longest name prefix that the call and all alleles not
   ruled out share: 7 digits, 5 digits (coding sequence), 3 digits (protein) or only the gene.
7. **New coding sites** (`KIR_NOVEL`): all pairs are aligned once more to the called alleles
   alone. Where at least a quarter of the reads of an allele (at least 4 of at least 8, each with
   at most 3 differences) carry another base at a coding position, the copy is a new allele near
   this name: certain at 3 digits when the amino acid stays the same, otherwise only as a gene.
   Pairs that fit another called gene almost as well do not count, nor does a base that another
   called allele of the same gene has there. Pairs that fit alleles of two genes equally count
   where the read differs from all of them at the same place; the site goes to the gene whose own
   reads carry it. The sites are listed per copy in `PREFIX.json` (`novel`), on the result page
   and in the log.
8. **Reads for the called allele** (`KIR_NOVEL_SUPPORT`): a called allele is certain only as a
   gene when at two or more coding positions where it differs from every other called allele of
   its gene no read fits only it. An allele whose entry does not contain all exons is certain
   only as a gene as well (`KIR_PARTIAL_CERT`).
9. **Writing** `PREFIX.tsv`, `PREFIX.json`, `PREFIX.report.json` and `PREFIX.html`
   ([output](../output.md)).

## Time and memory

A 30x genome as BAM/CRAM: reading the KIR window takes a few seconds; typing about 30 s with 4
threads. Whole-genome FASTQ files are read completely, which takes longer than a BAM.
