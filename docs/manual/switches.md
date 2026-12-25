# Switches

Environment variables of kir-wgs. The run log header lists every switch with its default
(`defaults`) and every one that is set (`environment_set`).

## Switches that can change the result

Each switch restores an earlier behaviour or changes a measured setting; the defaults are the ones
measured best on the development and check sets ([validation](../../validation/README.md)).

| Variable | Default | Effect |
|---|---|---|
| `KIR_RECRUIT_MIN` | 20 | 31-mers a mate must share with a KIR allele for its pair to be kept; a single shared 31-mer would also keep reads of repeats (Alu, L1) from elsewhere in the genome |
| `KIR_INTRON_W` | 0.1 | weight of an edit outside the exons (exon edits count 1); 0.03 in version 1.0 |
| `KIR_INTRON_CHECK` | off | a second fit with this intron weight; a copy is certain only as far as both fits agree; 0.125 in version 1.0 |
| `KIR_FLOOR` | 1 | background of a pair in edits: a pair explained worse by every allele adds little; 6 before |
| `KIR_MARGIN` | 7 | log-likelihood margin; alleles within it are not ruled out and shorten the certain name |
| `KIR_PAIR=0` | on | no joint search over two copies of a gene |
| `KIR_LEN=0` | on | no division of the pair probability by the allele length |
| `KIR_PAIR_CERT=0` | on | other allele pairs within the margin do not count as not ruled out |
| `KIR_CERT_EXON=0` | on | the margin is measured on all edits, introns weighted as in the fit, instead of on exon edits alone |
| `KIR_PAIR_CLASS=0` | on | the pair search for what is not ruled out takes the 40 best alleles instead of the 40 best with different exons |
| `KIR_PARTIAL_CERT=1` | off | a call of an IPD-KIR entry that lacks exons can be certain beyond the gene, as before |
| `KIR_NOVEL=0` | on | no check for new coding sites (positions in the exons where the reads of a copy carry another base than the call); with the check, such a copy is certain only as a gene, or at 3 digits when the site keeps the amino acid |
| `KIR_NOVEL_SHARE` | 0.25 | share of the reads at a position that must carry the other base (at least 4 reads, depth at least 8) |
| `KIR_NOVEL_DEPTH` | 8 | reads that must cover a position for a new coding site |
| `KIR_NOVEL_NM` | 3 | differences a read may have to count for a new site |
| `KIR_NOVEL_GAP` | 20 | alignment score by which a pair must fit its gene better than any other called gene to count for a new site |
| `KIR_NOVEL_DEBUG` | none | debugging: `ALLELE:POS` prints the pairs that carry a site |
| `KIR_NOVEL_SPREAD=0` | on | a new site carried by less than three quarters of the reads caps only the copy it was seen on, not all copies of the gene |
| `KIR_NOVEL_CALLED=0` | on | a new coding site counts also when another called allele of the same gene has that base at that position |
| `KIR_NOVEL_EDGE=0` | on | a read that runs over the end of the allele sequence does not count for a new coding site |
| `KIR_NOVEL_SHARED=0` | on | read pairs that fit alleles of two genes equally never count for a new coding site; with the rule on, they count where the read differs from all of these alleles at the same place |
| `KIR_NOVEL_SHARED_OWN=0` | on | a site from shared read pairs stays on every gene the pairs fit; with the rule on, a gene without an own read that carries the base is cleared when another gene has one |
| `KIR_NOVEL_OWN_DEPTH` | 0 | own reads with the known base a gene needs to be cleared of a shared site |
| `KIR_NOVEL_SUPPORT=0` | on | no check that reads carry the bases only the called allele has; with the check, a called allele is certain only as a gene when at coding positions where it differs from every other called allele of its gene no read fits only it while the others are covered |
| `KIR_NOVEL_SUPPORT_MIN` | 2 | such positions without a read that make a called allele uncertain |
| `KIR_PANEL` | built in | `0`: no haplotype panel; the database is then typed as version 1.0 did (all switches below that name version 1.0 fall back too). A file name: another panel, made with `kir-wgs-validate panel` |
| `KIR_PANEL_SKIP` | none | samples whose haplotypes are left out of the panel (`A,B`); needed to measure a sample whose assembly is in the panel |
| `KIR_CN_JOINT=0` | on | copy number gene by gene from the gene's own 31-mers, as version 1.0, instead of all genes together |
| `KIR_CN_PANEL=0` | on | 31-mers for the copy number are not checked against the panel |
| `KIR_CN_PLACES` | 12 | windows of 150 bases per gene copy and set of genes that must carry 31-mers for the joint copy number |
| `KIR_PIECES=0` | on | every read is aligned to every whole allele sequence, as version 1.0, instead of once per distinct piece |
| `KIR_PSEUDO=0` | on | the pseudo-exon 3 of the two-domain genes counts as an exon, as version 1.0 |
| `KIR_LOST=0` | on | a mate that fits exons of other alleles but nothing of this one costs nothing in the exon view, as version 1.0 |
| `KIR_LAMBDA` | 10 | log-likelihood cost of one exon edit; 4.6 in version 1.0 |
| `KIR_PRIOR` | 1 | weight of how common a coding sequence is among the known haplotypes; 0 in version 1.0 |
| `KIR_PAIR_CDS` | 40 | coding sequences the pair search takes besides the best alleles; 0 in version 1.0 |
| `KIR_MOSAIC` | 12 | introns may be put together from several known copies, at this cost per change; `0`: only whole known copies, as version 1.0 |
| `KIR_MOSAIC_MARGIN` | 14 | log-likelihood margin of the mosaic model: coding sequences within it are not ruled out; `0`: `KIR_MARGIN` alone |
| `KIR_CROSS=0` | on | no search over copies of two genes that share reads (KIR2DL5 and KIR3DP1) |
| `KIR_CROSS_FRESH=0` | on | the search over copies of two genes starts only from the paths already found, not also from other known copies of both genes |
| `KIR_CROSSED=0` | on | no search for pairs with crossed-over halves (KIR3DL3\*001+\*007 against \*003+\*019) |
| `KIR_LINK=0` | on | the alleles of the other genes say nothing about those of one gene |
| `KIR_MOVED` | 2 | margin by which a rare allele is not certain when a common allele next to a new allele explains the reads as well; `0`: off |
| `KIR_PHASE` | 12 | added to the margin when two copies of a gene and an alternative pair have the same coding bases, only joined differently; `0`: the usual margin |
| `KIR_BODY_LENGTH=0` | on | the mosaic model weights a read pair by the whole length of the entry that stands for a coding sequence, flanks included, instead of the length from the first to the last exon of the entries with the same exons |
| `KIR_SPECTRUM=0` | on | no check whether the called coding sequences together explain the 21-mers of the reads, and alternatives without a single read stay possible |
| `KIR_SPECTRUM_PLACES=0` | on | in that check every read counts, also several reads of one DNA fragment (same place, same strand) |
| `KIR_CONVERT=0` | on | no check whether a called copy holds a piece of another called gene in one exon |
| `KIR_RARE_PAIR=0` | on | two different sequences of a gene that are on none of the haplotypes of the panel can both be certain |
| `KIR_SWAP_NEW=0` | on | the check of `KIR_SWAP` takes a new sequence as rare also when one of the two copies is new or certain only as a gene |
| `KIR_SWAP=0` | on | no check whether a known and a new coding sequence explain the reads as well as two called copies |
| `KIR_ENDS=0` | on | read by `build-db`: entries that stop before the end of the coding sequence keep their short last exon, which then counts as a deletion |
| `KIR_STARTS=0` | on | read by `build-db`: entries that start late keep their missing first bases, as version 1.0 |
| `KIR_FILL_INTRONS=0` | on | read by `build-db`: no completed second sequence for entries that lack introns (the earlier database, byte for byte) |

## Other switches

| Variable | Effect |
|---|---|
| `KIR_TRACE` | genes to follow in the run log, like `--trace` |
| `KIR_BUILTIN_REF=0` | a CRAM needs its reference FASTA again, as before; by default GRCh38 and GRCh37 decode with the [built-in reference](build-refpack.md), with the same reads or an error |
| `KIR_IO_RETRIES` | how often a failed read of a BAM/CRAM is retried (default 6; pauses 5, 10, 20 ... s) |
| `KIR_WGS_LANG` | first language of the result page, `de` or `en` |
| `KIR_WGS_COMMIT` | set at build time: the commit shown in the log and on the page |
| `KIR_TEST_IO_FAULT` | test only: the first read pass fails once after this many records |
| `KIR_DEBUG`, `KIR_FORCE`, `KIR_FORCE_PAIRS`, `KIR_DUMP`, `KIR_DUMP_AL`, `KIR_MOSAIC_DEBUG`, `KIR_CONVERT_DEBUG` | development only: details of the mixture model on stderr |
