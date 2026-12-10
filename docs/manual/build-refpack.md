# Building the built-in CRAM reference

    kir-wgs build-refpack OUT.bin.gz GENOME.fa...

A CRAM file stores most read bases as differences to the reference it was compressed against, so
decoding needs that reference at the place of each read. kir-wgs reads only the KIR window of
chromosome 19 (with its ALT contigs) and the unmapped reads, so it carries exactly these reference
bases inside the program (`data/refpack.bin.gz`). A CRAM against GRCh38 or GRCh37 is then typed
without a reference FASTA.

This command builds that file from the assemblies' FASTA files (each with its `.fai` index). The
shipped file was built from GRCh38 with ALT contigs (`Homo_sapiens_assembly38.fasta`, the same
sequences as `GRCh38_full_analysis_set_plus_decoy_hla` and hs38DH) and from GRCh37
(`Homo_sapiens_assembly19.fasta`, chromosome 19, the same sequence as hs37d5 and hg19):

| Contigs | What is kept |
|---|---|
| chr19 / 19 | the KIR window that kir-wgs reads, plus 100 kb on each side |
| chr19 ALT contigs | whole contig (43) |

3.3 MB, 45 contigs. For every contig the file also holds its length and the MD5 of its whole
sequence, so the contigs of a CRAM header are recognised by their `M5` tag (by name and length
when the tag is missing), with and without `chr`.

## How a CRAM is decoded without FASTA

- Every header contig is given in full length: the built-in bases where known, byte 0 elsewhere.
- The bundled noodles-cram (`vendor/noodles-cram`, one change, see its `PATCH.md`) checks the MD5
  of every slice that lies inside the known bases, as with a FASTA, and skips the check for slices
  that reach into the unknown part.
- A read whose decoded bases contain byte 0 used reference bases that are not built in. kir-wgs
  then stops with [KW-E017](errors.md#kw-e017) instead of typing wrong bases. So a run without
  FASTA gives the same reads as with the FASTA, or it stops.
- A CRAM against another reference (its KIR contigs are not in the file) also stops with KW-E017;
  give the reference FASTA as last argument then.

Checked: two 1000 Genomes 30x CRAMs (HG00438, HG00621, GRCh38, KIR window and chromosome 19 ALT
contigs) and one GRCh37 CRAM (HG00096, KIR window) give byte-identical read pairs with and without
FASTA (`kir-wgs extract`); `KIR_BUILTIN_REF=0` restores the old behaviour (FASTA required).
