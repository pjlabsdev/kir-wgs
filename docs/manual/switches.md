# Switches

Environment variables of kir-wgs. The run log header lists every switch with its default
(`defaults`) and every one that is set (`environment_set`).

## Switches that can change the result

Each switch restores an earlier behaviour or changes a measured setting; the defaults are the ones
measured best on the development and check sets ([validation](../../validation/README.md)).

| Variable | Default | Effect |
|---|---|---|
| `KIR_RECRUIT_MIN` | 20 | 31-mers a mate must share with a KIR allele for its pair to be kept; a single shared 31-mer would also keep reads of repeats (Alu, L1) from elsewhere in the genome |
| `KIR_INTRON_W` | 0.03 | weight of an edit outside the exons (exon edits count 1); 0.125 before |
| `KIR_INTRON_CHECK` | 0.125 | a second fit with this intron weight; a copy is certain only as far as both fits agree (`off`: no second fit) |
| `KIR_FLOOR` | 1 | background of a pair in edits: a pair explained worse by every allele adds little; 6 before |
| `KIR_MARGIN` | 7 | log-likelihood margin; alleles within it are not ruled out and shorten the certain name |
| `KIR_PAIR=0` | on | no joint search over two copies of a gene |
| `KIR_LEN=0` | on | no division of the pair probability by the allele length |
| `KIR_PAIR_CERT=0` | on | other allele pairs within the margin do not count as not ruled out |
| `KIR_CERT_EXON=0` | on | the margin is measured on all edits, introns weighted as in the fit, instead of on exon edits alone |

## Other switches

| Variable | Effect |
|---|---|
| `KIR_TRACE` | genes to follow in the run log, like `--trace` |
| `KIR_IO_RETRIES` | how often a failed read of a BAM/CRAM is retried (default 6; pauses 5, 10, 20 ... s) |
| `KIR_WGS_LANG` | first language of the result page, `de` or `en` |
| `KIR_WGS_COMMIT` | set at build time: the commit shown in the log and on the page |
| `KIR_TEST_IO_FAULT` | test only: the first read pass fails once after this many records |
| `KIR_DEBUG`, `KIR_FORCE`, `KIR_DUMP`, `KIR_DUMP_AL` | development only: details of the mixture model on stderr |
