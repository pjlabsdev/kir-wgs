# Building the database

    kir-wgs build-db kir.dat DBDIR

`kir.dat` is the EMBL flat file of an IPD-KIR release, for example 2.15.0:
`https://raw.githubusercontent.com/ANHIG/IPDKIR/2150/kir.dat` (the [start file](start-file.md)
downloads it). IPD-KIR data are licensed CC BY-ND; kir-wgs never ships them, it builds the database
on the computer of the user.

What build-db does:

1. Reads every allele with its exons and coding sequence (2.15.0: 2304 entries, 2285 with a coding
   sequence, 17 genes).
2. Alleles known only as coding sequence get the introns of the genomic allele of the same gene
   with the nearest coding sequence; these exons are marked as filled.
3. Collects the copy-number 31-mers per gene group: present in at least 90 % of the gene's genomic
   alleles, inside the gene body, absent from all other groups and from the flanks.
4. Writes `DBDIR/kirdb.json.gz` ([database folder](database.md)). About 1 minute.

Errors: KW-E010 (file not found), KW-E030 (not an IPD-KIR kir.dat), KW-E031 (folder not writable).
