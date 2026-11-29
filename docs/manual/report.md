# Report part for Genome

    kir-wgs report PREFIX.json [--text de|en]

Every typing run writes `PREFIX.report.json` (schema `genome.report.v1`), the part of the overall
report of Genome. It is derived only from `PREFIX.json` and the header of the run log; Genome
assembles the parts and computes nothing itself. `kir-wgs report` writes it again; `--text de` or
`--text en` also prints it as plain text.

| Field | Content |
|---|---|
| `head` | title, tool, version, commit, sample, inputs (name, size, crc32), IPD-KIR release, run time, the result file with its crc32, the research-use notice |
| `findings` | the KIR genotype A/A or B/x (B/x when one of KIR2DL2, KIR2DL5, KIR2DS1, KIR2DS2, KIR2DS3, KIR2DS5, KIR3DS1 is present), then per gene its copies and certain names, or absent, or uncertain copy number; each with `certainty` and `source` (path in `PREFIX.json`) |
| `results` | tables of the copy number and of all gene copies, and a chart of the gene copies by certain resolution |
| `quality` | flank depth, copy number certain for every gene, IPD-KIR release, read pairs; `ok` false when a requirement fails |
| `method`, `validation`, `limits`, `references` | texts; the validation numbers come from `validation/results` (a test compares them) |
| `messages` | all texts in German and English (Fluent syntax); texts in the part are keys with arguments |
| `checksum` | crc32 of the part as compact JSON without this field |
