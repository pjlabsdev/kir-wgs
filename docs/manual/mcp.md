# MCP server

`kir-wgs mcp` is a Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line).
With it Claude and other agents can start kir-wgs, follow a run and read what it did. It shows the
same data as the result files and the [run log](log.md), never other data. It works only on this
computer: it starts kir-wgs itself as a child process and reads files, nothing leaves the machine.
Runs it started are stopped when the server ends.

Claude Code: `claude mcp add kir-wgs -- /path/to/kir-wgs mcp`. Claude Desktop, in
`claude_desktop_config.json`:

    {"mcpServers": {"kir-wgs": {"command": "/path/to/kir-wgs", "args": ["mcp"]}}}

The only action that changes something is `run_cancel` (marked `destructiveHint`). `run_start`
writes the result files of a new run.

## run_start

Start a typing run. Arguments: `db` (database folder), `inputs` (two FASTQ files, or one BAM/CRAM),
`prefix` (output prefix), optional `threads` (default 4), `reference` (FASTA for CRAM), `trace`
(genes to follow, e.g. `KIR2DL1,KIR3DL1`). Returns `run_id`, `prefix` and the path of the log.

## run_status

State of a run: `running`, `finished`, `failed`, `cancelled`, or for a run not started by this
server (given by `prefix`) `running or interrupted`. With the last step, the last `progress` event,
the `error` event with its [code](errors.md) when the run failed, and the `end_run` event.

## run_cancel

Stops a run this server started. Its partial files stay; its log ends without `end_run`.

## result_read

The result of a finished run: `PREFIX.json` (schema `genome.kir.v1`, see [output](../output.md)).
`gene` limits it to one copy-number group (for example `KIR2DL5`, which also selects its copies of
KIR2DL5A and KIR2DL5B).

## log_read

Events of `PREFIX.log.jsonl`, filtered by `kind`, `step`, `contains` (text anywhere in the event)
and `after_seq` (only newer events, for following a run). At most `limit` events (default 200), the
last ones when more match; `matched` gives the number.

## explain

Everything the run recorded about one gene: a summary line per decision (copy number, certain name
of every copy), the `decision` events with their values, the copy-number values (ratio, 31-mers,
median, flank median), `trace` events (with `--trace`), errors, and the gene's entries from the
result.

## version

Version and commit of kir-wgs, the schemas of database, log, result and report part, and for `db`
the schema, IPD-KIR release and number of alleles of that database folder.

## Resources

- `kir-wgs://manual/index` and one resource per page of the [manual](README.md), named like the
  page (`kir-wgs://manual/typing`, `.../log`, `.../errors`, `.../switches`, ...), and
  `kir-wgs://manual/output` for the [output formats](../output.md)
- `file://PREFIX.json`, `.details.json`, `.report.json`, `.tsv`, `.html`, `.log.jsonl`, `.log.txt` of the runs this
  server started; other files cannot be read through the server
