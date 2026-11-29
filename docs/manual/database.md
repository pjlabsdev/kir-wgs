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

The flanks come from GRCh38 (`data/flank_grch38.fa`, public domain). A database of another
schema is refused with KW-E003; build it again.
