# Building the database

    kir-wgs build-db kir.dat DBDIR

`kir.dat` is the EMBL flat file of an IPD-KIR release, for example 2.16.0:
`https://raw.githubusercontent.com/ANHIG/IPDKIR/2160/kir.dat` (the [start file](start-file.md)
downloads it). IPD-KIR data are licensed CC BY-ND; kir-wgs never ships them, it builds the database
on the computer of the user.

What build-db does:

1. Reads every allele with its exons and coding sequence (2.16.0: 2352 entries, 2333 with a coding
   sequence, 17 genes).
2. Entries that start late (in exon 1, or only in exon 2) get their missing first bases from the
   complete allele with the nearest coding sequence (`KIR_STARTS`). Entries that stop before the
   end of the coding sequence (KIR2DS3\*005 after 14 of the 42 bases of exon 9) get the rest of their
   last exon in the same way (`KIR_ENDS`).
3. Alleles known only as coding sequence get the introns of the genomic allele of the same gene
   with the nearest coding sequence; these exons are marked as filled.
4. Collects the copy-number 31-mers per gene group: present in at least 90 % of the gene's genomic
   alleles, inside the gene body, absent from all other groups and from the flanks.
5. Adds the gene copies of the [haplotype panel](database.md#haplotype-panel) (`KIR_PANEL`), keeps the
   copy-number 31-mers that hold on its haplotypes (`KIR_CN_PANEL`) and collects the 31-mers that a
   fixed set of genes shares.
6. Writes `DBDIR/kirdb.json.gz` ([database folder](database.md)). About 1 minute.

Errors: KW-E010 (file not found), KW-E030 (not an IPD-KIR kir.dat), KW-E031 (folder not writable).
