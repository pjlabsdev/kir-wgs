# Result page again

    kir-wgs html PREFIX.json

Writes `PREFIX.html` (and `PREFIX.report.json`, which the page is built from) again from
`PREFIX.json`, for example after an update of the program. The page is one self-contained file
(fonts included), switchable between German and English at the top; the first language follows
`KIR_WGS_LANG` (`de` or `en`) or `LANG`. Language and tab switch without a script (the page
also works where scripts are off); the script only remembers the language. It has the layout of the hla-wgs page: a head card (sample,
report number, input, run time, software, database, flank depth, quality) and two tabs. The input reads `FILE · GRCh38 · reference: built in` (German `Referenz: eingebaut`), with a given FASTA its file name instead of "built in"; the assembly (GRCh38 or GRCh37 from the length of chr19, read in its own coordinates, not lifted over) comes from the run log next to the result. For FASTQ it names both files and the reference. The tooltip gives size and CRC32 of every input. The tab
*Result* holds summary cards, a gene map of the KIR region, a table of every gene with the alleles
of its copies (supported digits in colour, the rest grey), the key findings, a plot of the copy
ratio of every gene against whole numbers (with `PREFIX.details.json` next to it: a box plot per gene of
the copies each 31-mer estimates, the flank box as the reference of two copies, n per gene), the resolution chart, quality, method, validation,
limits and references. The tab *Details per gene* shows for every gene copy a diagram of the allele
name (digits 1–3 protein, 4–5 coding, 6–7 outside the coding sequence, each supported or not). All
graphics are inline SVG. It shows every value of `PREFIX.json`: the copy number
of every gene with its ratio and 31-mer counts, every gene copy with its best allele, certain name,
resolution, the equally good alleles and those not ruled out, the run quality, method, validation,
limits and references. Printing gives page numbers `n / N`. Error KW-E021 when the file is not a
kir-wgs result.
