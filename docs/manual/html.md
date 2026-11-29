# Result page again

    kir-wgs html PREFIX.json

Writes `PREFIX.html` (and `PREFIX.report.json`, which the page is built from) again from
`PREFIX.json`, for example after an update of the program. The page is one self-contained file
(fonts included), switchable between German and English at the top; the first language follows
`KIR_WGS_LANG` (`de` or `en`) or `LANG`. It shows every value of `PREFIX.json`: the copy number
of every gene with its ratio and 31-mer counts, every gene copy with its best allele, certain name,
resolution, the equally good alleles and those not ruled out, the run quality, method, validation,
limits and references. Printing gives page numbers `n / N`. Error KW-E021 when the file is not a
kir-wgs result.
