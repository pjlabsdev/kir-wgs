# Procedures

## Set up

Download the package of your system from the releases page, unpack it and start the
[start file](start-file.md). It builds the database on the first start. By hand:

    kir-wgs build-db kir.dat ref/kirdb

## Type a sample

    kir-wgs ref/kirdb SAMPLE.bam out/SAMPLE 8
    kir-wgs ref/kirdb SAMPLE.cram out/SAMPLE 8 GRCh38.fa
    kir-wgs ref/kirdb SAMPLE_R1.fq.gz SAMPLE_R2.fq.gz out/SAMPLE 8

The results are `out/SAMPLE.tsv`, `.json`, `.report.json` and `.html` ([output](../output.md)).

## Check a result

1. Open `PREFIX.html`. Genes with an uncertain copy number are marked; look at their ratio.
2. A gene copy with resolution `gene` or `3` has several alleles not ruled out; the page lists them.
3. The run log says why: `kir-wgs` writes every decision with its values ([run log](log.md)).
   `--trace KIR2DL1` adds the details of one gene.

## Report a bug

    kir-wgs diag out/SAMPLE

and attach `out/SAMPLE.diag.tar` ([diag](diag.md)) to an issue. It holds no reads and no results.

## Follow a run with an agent

Add the [MCP server](mcp.md) to the agent and ask it to run and explain a sample.

## Reproduce the validation

See [validation](../../validation/README.md).
