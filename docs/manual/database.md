# Database folder

`DBDIR/kirdb.json.gz`, built by [build-db](build-db.md), holds (schema `kir-wgs.db.v1`):

| Field | Content |
|---|---|
| `schema` | `kir-wgs.db.v1` |
| `release` | IPD-KIR release of the kir.dat it was built from |
| `genes` | the gene names |
| `alleles` | per allele: name, gene, sequence, genomic or not, backbone (for coding-only alleles), exons, filled exons, coding sequence |
| `cn_groups` | copy-number groups (KIR2DL5A and KIR2DL5B are one group, KIR2DL5) |
| `cn_kmers` | per group the specific 31-mers (canonical, 2 bits per base) |
| `flank_kmers` | the 31-mers of the two flanks that occur once |
| `cn_shared` | 31-mers that a fixed set of groups carries once per copy, with this set (for the joint copy number) |
| `rev` | 1: with the haplotype panel; missing or 0: a database of version 1.0, typed as version 1.0 did |

The flanks come from GRCh38 (`data/flank_grch38.fa`, public domain). A database of another
schema is refused with KW-E003; build it again.

## Haplotype panel

`data/panel.txt.gz` (131 KB, built into the program) holds the KIR gene copies of 446 assembled
haplotypes of 223 people of the Human Pangenome Reference Consortium (open data, release 2): whole
genes with introns, found with `kir-wgs-validate truth` and packed with `kir-wgs-validate panel`.
It holds no IPD-KIR data; the names come from the kir.dat of the user when the database is built. An
entry of the panel is called `ALLELE~NUMBER` inside the program and shown under the IPD-KIR name of
its coding sequence; a coding sequence that is not in IPD-KIR is shown under the nearest name,
certain only as far as it agrees with it. `KIR_PANEL=0` leaves the panel out, `KIR_PANEL=FILE` takes
another one, `KIR_PANEL_SKIP=A,B` leaves out samples (a sample of the panel must be measured without
its own haplotypes).
