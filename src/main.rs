use kirwgs::{db, errors, runlog};
use serde_json::json;

mod update;

const TOOL: update::Tool = update::Tool { name: "kir-wgs", package: "kir-wgs", repo: "pjlabsdev/kir-wgs", no_update: "KIR_WGS_NO_UPDATE", lang: "KIR_WGS_LANG", version: env!("CARGO_PKG_VERSION") };

fn usage() -> ! {
    eprintln!(
        "kir-wgs {}
  kir-wgs DBDIR R1.fq.gz R2.fq.gz OUTPREFIX [threads]
  kir-wgs DBDIR INPUT.bam|INPUT.cram OUTPREFIX [threads] [REF.fa (CRAM, optional)]
  kir-wgs build-db kir.dat DBDIR
  kir-wgs html PREFIX.json   (result page again)
  kir-wgs report PREFIX.json [--text de|en]   (report part PREFIX.report.json again, optionally as text)
  kir-wgs diag OUTPREFIX   (run log and version as OUTPREFIX.diag.tar for a bug report)
  kir-wgs mcp   (MCP server over stdio for Claude and other agents)
  kir-wgs update [--check]   (newer release from GitHub into the folder of this program)
  (--trace GENE[,GENE] follows these genes in detail in the run log)",
        env!("CARGO_PKG_VERSION")
    );
    errors::fail("KW-E001", "too few arguments or an unknown command")
}

enum Input {
    Fastq(String, String),
    Aligned(String, Option<String>),
}

/// codes for: not found, empty, folder
fn need_c(p: &str, what: &str, c: [&str; 3]) {
    match std::fs::metadata(p) {
        Err(e) => errors::fail(c[0], &format!("{what} not found: {p} ({e})")),
        Ok(m) if m.is_file() && m.len() == 0 => errors::fail(c[1], &format!("{what} is empty: {p}")),
        Ok(m) if m.is_dir() => errors::fail(c[2], &format!("{what} is a folder, not a file: {p}")),
        Ok(_) => {}
    }
}

fn need(p: &str, what: &str) {
    need_c(p, what, ["KW-E010", "KW-E011", "KW-E012"])
}

/// everything that can be known before the first read is checked here, so that a wrong path or a
/// read-only folder is reported at once and not after minutes of reading
fn preflight(dbdir: &str, input: &Input, out: &str) {
    if !std::path::Path::new(dbdir).is_dir() && !dbdir.ends_with(".json.gz") {
        errors::fail("KW-E002", &format!("database folder not found: {dbdir}"));
    }
    let dbfile = if dbdir.ends_with(".json.gz") { dbdir.to_string() } else { format!("{dbdir}/kirdb.json.gz") };
    need_c(&dbfile, "database file", ["KW-E002", "KW-E003", "KW-E003"]);
    match input {
        Input::Fastq(r1, r2) => {
            need(r1, "FASTQ R1");
            need(r2, "FASTQ R2");
        }
        Input::Aligned(p, reference) => {
            need(p, "input file");
            let l = p.to_ascii_lowercase();
            let cands: Vec<String> = if l.ends_with(".cram") { vec![format!("{p}.crai")] } else { vec![format!("{p}.bai"), format!("{p}.csi"), format!("{}.bai", &p[..p.len() - 4])] };
            if !cands.iter().any(|c| std::path::Path::new(c).is_file()) {
                errors::fail("KW-E013", &format!("index not found for {p}: expected {} (create it with: samtools index)", cands.join(" or ")));
            }
            if let Some(r) = reference {
                need_c(r, "reference FASTA", ["KW-E017", "KW-E011", "KW-E012"]);
                need_c(&format!("{r}.fai"), "reference FASTA index", ["KW-E017", "KW-E011", "KW-E012"]);
            }
        }
    }
    let probe = format!("{out}.tsv");
    let existed = std::path::Path::new(&probe).exists();
    match std::fs::OpenOptions::new().append(true).create(true).open(&probe) {
        Ok(_) => {
            if !existed {
                let _ = std::fs::remove_file(&probe);
            }
        }
        Err(e) => errors::fail("KW-E020", &format!("cannot write results to {probe}: {e}")),
    }
}

fn main() {
    errors::install_panic_hook();
    let mut a: Vec<String> = std::env::args().collect();
    // --trace GENE[,GENE]: follow these copy-number groups in detail in the run log (also KIR_TRACE)
    let mut trace: Vec<String> = std::env::var("KIR_TRACE").map(|v| v.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()).unwrap_or_default();
    while let Some(i) = a.iter().position(|x| x == "--trace") {
        if i + 1 >= a.len() {
            errors::fail("KW-E001", "--trace needs a gene, e.g. --trace KIR2DL1 or --trace KIR2DL1,KIR3DL1");
        }
        trace.extend(a[i + 1].split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()));
        a.drain(i..i + 2);
    }
    runlog::set_trace(trace.clone());
    match a.get(1).map(|s| s.as_str()) {
        Some("--version") | Some("-V") => println!("kir-wgs {}", env!("CARGO_PKG_VERSION")),
        // for the start file: can this program read the database? (exit 0 yes, 1 no)
        Some("--check-db") => match a.get(2).map(|d| db::load(d)) {
            // "rev 0": built by version 1.0, without the haplotype panel; the start file builds it again
            Some(Ok(d)) => println!("kir-wgs database {} IPD-KIR {} rev {}", d.schema, d.release, d.rev),
            Some(Err(e)) => errors::fail("KW-E003", &e),
            None => errors::fail("KW-E001", "usage: kir-wgs --check-db DBDIR"),
        },
        Some("diag") => runlog::diag(&a[2..]),
        // newer release from GitHub into the folder of this program (--check: only look)
        Some("update") => update::run(&TOOL, &a[2..]),
        Some("mcp") => kirwgs::mcp::run(),
        Some("html") => kirwgs::html::run(&a[2..]),
        Some("report") => kirwgs::report::run(&a[2..]),
        // the read pairs kir-wgs takes from a BAM/CRAM, as interleaved FASTQ on stdout; used to
        // check that a CRAM decodes to the same reads with and without reference FASTA
        Some("extract") if a.len() >= 3 => {
            let mut col = kirwgs::reads::Collector::dump(Box::new(std::io::BufWriter::new(std::io::stdout())));
            let (n, pairs, single) = kirwgs::bamin::stream(&a[2], a.get(3).map(|s| s.as_str()), 4, &mut col);
            drop(col);
            eprintln!("{n} records, {pairs} pairs, {single} unpaired");
        }
        Some("build-refpack") => {
            if a.len() < 4 {
                errors::fail("KW-E001", "usage: kir-wgs build-refpack OUT.bin.gz GENOME.fa... (GRCh38 and GRCh37 FASTA files with .fai)");
            }
            if let Err(e) = kirwgs::refpack::build(&a[2], &a[3..]) {
                eprintln!("build-refpack: {e}");
                std::process::exit(1);
            }
        }
        Some("build-db") => {
            if a.len() != 4 {
                errors::fail("KW-E001", "usage: kir-wgs build-db kir.dat DBDIR");
            }
            need(&a[2], "kir.dat");
            if let Err((code, e)) = db::build(&a[2], &a[3]) {
                errors::fail(code, &e);
            }
            eprintln!("database written to {}/kirdb.json.gz", a[3].trim_end_matches('/'));
        }
        Some(_) if a.len() >= 4 => run(&a, trace),
        _ => usage(),
    }
}

fn base(x: &str) -> String {
    std::path::Path::new(x).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

fn run(a: &[String], trace: Vec<String>) {
    let aligned = {
        let l = a[2].to_ascii_lowercase();
        l.ends_with(".bam") || l.ends_with(".cram")
    };
    if !aligned && a.len() < 5 {
        usage();
    }
    let (input, out, ti) = if aligned { (Input::Aligned(a[2].clone(), a.get(5).cloned()), a[3].clone(), 4) } else { (Input::Fastq(a[2].clone(), a[3].clone()), a[4].clone(), 5) };
    let threads: usize = a.get(ti).and_then(|x| x.parse().ok()).unwrap_or(4).max(1);
    // the run log starts first, so that a failed check is in it too (when the folder is writable)
    // in a terminal: offer a newer release before the run (KIR_WGS_NO_UPDATE=1 switches it off)
    update::on_start(&TOOL);
    let _ = runlog::start(&out);
    preflight(&a[1], &input, &out);
    if !runlog::active() {
        errors::fail("KW-E020", &format!("cannot write the run log {out}.log.jsonl"));
    }
    let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    let t0 = std::time::Instant::now();
    let log = |s: &str| {
        eprintln!("[{:6.1}s] {s}", t0.elapsed().as_secs_f64());
    };

    let st = runlog::begin("load_database");
    let db = db::load(&a[1]).unwrap_or_else(|e| errors::fail("KW-E003", &e));
    st.end(json!({"release": db.release, "alleles": db.alleles.len(), "copy_number_groups": db.cn_groups.len()}));
    {
        let mut inputs = match &input {
            Input::Fastq(r1, r2) => vec![runlog::file_info(r1), runlog::file_info(r2)],
            Input::Aligned(p, _) => vec![runlog::file_info(p)],
        };
        if let Input::Aligned(_, Some(r)) = &input {
            inputs.push(runlog::file_info(r));
        }
        let dbfile = if a[1].ends_with(".json.gz") { a[1].clone() } else { format!("{}/kirdb.json.gz", a[1].trim_end_matches('/')) };
        runlog::header(
            "short reads",
            a,
            json!({"threads": threads, "input_type": if aligned { "BAM/CRAM" } else { "paired FASTQ" }, "trace": trace, "recruit_min": kirwgs::reads::recruit_min()}),
            inputs,
            json!({"database": runlog::file_info(&dbfile), "ipd_kir": db.release}),
        );
    }

    let st = runlog::begin("read_input");
    let inp = match &input {
        Input::Fastq(r1, r2) => kirwgs::reads::read_fastq(&db, r1, r2).unwrap_or_else(|(code, e)| errors::fail(code, &e)),
        Input::Aligned(p, r) => {
            let mut col = kirwgs::reads::Collector::new(&db);
            let (records, pairs, single) = kirwgs::bamin::stream(p, r.as_deref(), threads, &mut col);
            runlog::note("read_input", &format!("{records} records, {pairs} pairs, {single} mates without partner"));
            if single > 0 {
                runlog::decision("read_input", "unpaired mates", "left out", "their partner is outside the KIR window and not unmapped", json!({"mates": single}));
            }
            col.finish()
        }
    };
    st.end(json!({"pairs": inp.total, "kept": inp.pairs.len(), "dropped_not_kir": inp.total - inp.pairs.len()}));
    log(&format!("pairs {} kept {}", inp.total, inp.pairs.len()));

    let st = runlog::begin("copy_number");
    let (fm, cn) = kirwgs::cn::estimate(&db, &inp);
    // the flanks set the depth of two copies: without reads there, no copy number can be given
    if fm < 2.0 {
        errors::fail("KW-E018", &format!("median depth of the flank 31-mers is {fm} (at least 2 needed); the input has (almost) no reads of the KIR region"));
    }
    for c in &cn {
        runlog::decision("copy_number", &c.gene, &format!("{} copies", c.copies), if c.certain { "ratio within 0.3 of a whole number" } else { "ratio between two whole numbers: copy number uncertain" }, json!({"ratio": (c.ratio * 1000.0).round() / 1000.0, "kmers": c.kmers, "median": c.median, "flank_median": fm}));
    }
    st.end(json!({"flank_median": fm, "groups": cn.len(), "copies": cn.iter().map(|c| c.copies).sum::<u32>()}));
    log(&format!("flank median {fm}"));

    let st = runlog::begin("typing");
    let mut ty = kirwgs::typing::run(&db, &inp.pairs, &cn, fm as f64, &|m| log(&m));
    let nv = kirwgs::novel::check(&db, &inp.pairs, &ty.copies, &|m| log(&m));
    for (c, (cap, sites)) in ty.copies.iter_mut().zip(nv) {
        c.cap = cap;
        c.novel = sites;
        if let Some(cap) = c.cap {
            runlog::decision("typing", &c.group, &format!("{} is a new allele near this name", c.allele), if cap == "3" { "reads carry a new coding site that keeps the amino acid: certain at most at 3 digits" } else { "reads carry a new coding site: only the gene is certain" }, json!({"sites": c.novel}));
        }
    }
    // do the called sequences together explain the reads? (crate::spectrum)
    let new: Vec<bool> = ty.copies.iter().map(|c| c.cap == kirwgs::novel::CAP_GENE).collect();
    // a copy with a piece of another gene, which the check for new sites takes for that gene's reads
    // (crate::convert)
    let (changes, swaps) = kirwgs::convert::check(&db, &inp.pairs, &ty, fm as f64, &|m| log(&m));
    let around: Vec<&[u8]> = changes.iter().map(|d| d.around.as_slice()).collect();
    let sp = kirwgs::spectrum::check(&db, &inp.pairs, &ty.copies, fm as f64, &new, &around, &|m| log(&m));
    // two copies of a gene with new sites, one of them with another protein: which copy a site is on is
    // then open (HG00140: KIR3DL3*014 and *001 called, truth *01307 and a new one)
    let open: Vec<bool> = ty.copies.iter().map(|c| !c.novel.is_empty() && ty.copies.iter().zip(&new).any(|(o, &n)| n && o.group == c.group)).collect();
    for ((c, v), open) in ty.copies.iter_mut().zip(sp).zip(open) {
        if open && db.rev > 0 && std::env::var("KIR_SPECTRUM").map_or(true, |v| v != "0") {
            c.cap = kirwgs::novel::CAP_GENE;
        }
        if !v.is_empty() {
            c.cap = kirwgs::novel::CAP_GENE;
            runlog::decision("typing", &c.group, &format!("{} does not explain all reads", c.allele), "the reads carry a coding sequence that no called copy has: only the gene is certain", json!({"sites": v}));
            c.novel.extend(v);
        }
    }
    for d in &changes {
        for &i in &d.copies {
            let c = &mut ty.copies[i];
            let text = format!("{}{}{}", d.what, if d.silent { ", same amino acids" } else { "" }, if d.copies.len() > 1 { format!(", on one of {} copies", d.copies.len()) } else { String::new() });
            if !(d.silent && c.cap.is_some()) {
                c.cap = if d.silent { kirwgs::novel::CAP_PROTEIN } else { kirwgs::novel::CAP_GENE };
            }
            runlog::decision("typing", &c.group, &format!("{} holds a piece of another gene", c.allele), if d.silent { "the reads fit better with it, the amino acids stay: certain at most at 3 digits" } else { "the reads fit better with it: only the gene is certain" }, json!({"site": text, "log_likelihood": (d.gain * 10.0).round() / 10.0}));
            c.novel.push(text);
        }
    }
    // an entry that lacks exons (IPD-KIR has 235 of them) names a protein that is not fully known:
    // the reads can fit it, but the name cannot be certain. In the evaluation such a call never
    // equals the coding sequence of an assembled copy: 78 development samples 42 certain calls of
    // such entries, 30 check samples 8, 115 further samples 37 (KIR_PARTIAL_CERT=1: as before)
    if std::env::var("KIR_PARTIAL_CERT").map_or(true, |v| v != "1") {
        for c in ty.copies.iter_mut() {
            if db.alleles.iter().any(|a| a.name == c.allele && a.partial) {
                c.cap = kirwgs::novel::CAP_GENE;
                runlog::decision("typing", &c.group, &format!("{} is an entry without all exons", c.allele), "its protein is not fully known: only the gene is certain", json!({}));
            }
        }
    }
    for p in kirwgs::convert::rare_pairs(&db, &ty.copies) {
        for (i, o) in [(p[0], p[1]), (p[1], p[0])] {
            let other = ty.copies[o].allele.clone();
            let c = &mut ty.copies[i];
            c.cap = kirwgs::novel::CAP_GENE;
            runlog::decision("typing", &c.group, &format!("{} next to {other}", c.allele), "both are on none of the known haplotypes, a common sequence next to a new one is more likely: only the gene is certain", json!({}));
        }
    }
    // copies that are a new sequence by their reads
    let new: Vec<bool> = ty.copies.iter().map(|c| !c.novel.is_empty()).collect();
    // and those of which only the gene is certain, also because the call is a sequence of the panel
    // that is not in IPD-KIR
    let mut named = ty.copies.clone();
    kirwgs::panel::names(&db, &mut named);
    let open: Vec<bool> = named.iter().map(|c| c.cap == kirwgs::novel::CAP_GENE || kirwgs::output::certain(&c.allele, &c.close).1 == "gene").collect();
    let mut told = std::collections::HashSet::new();
    for x in swaps.iter().filter(|x| x.counts(x.copies.map(|c| new[c]), x.copies.map(|c| open[c]))) {
        for &i in &x.copies {
            let c = &mut ty.copies[i];
            // the first three digits stay when the exchanged copies still have them
            let three = |s: &str| s.split('*').nth(1).map(|d| d.chars().take(3).collect::<String>());
            let keep = x.names.iter().any(|n| three(n) == three(&c.allele));
            if !(keep && c.cap.is_some()) {
                c.cap = if keep { kirwgs::novel::CAP_PROTEIN } else { kirwgs::novel::CAP_GENE };
            }
            if told.insert(i) {
                runlog::decision("typing", &c.group, &format!("{} may be another sequence", c.allele), &x.what, json!({"log_likelihood": (x.score * 10.0).round() / 10.0}));
            }
        }
    }
    kirwgs::panel::names(&db, &mut ty.copies);
    for c in &ty.copies {
        runlog::trace(&c.group, "copy", json!({"allele": c.allele, "equal": c.equal, "close": c.close}));
    }
    st.end(json!({"pairs_used": ty.pairs_used, "copies": ty.copies.len()}));

    let st = runlog::begin("write_results");
    let res = kirwgs::output::build(&base(&out), &db.release, inp.total, inp.pairs.len(), fm, cn, &ty);
    for c in &res.copies {
        runlog::decision("typing", &c.group, &format!("{} certain as {}", c.allele, c.certain), &format!("resolution {}: all alleles not ruled out agree up to here", c.resolution), json!({"close": c.close.len(), "equal": c.equal.len()}));
    }
    if let Err(e) = kirwgs::output::write(&out, &res) {
        errors::fail("KW-E020", &e);
    }
    // the measurements behind the copy number for the box plots (genome.kir.details.v1)
    if let Err(e) = kirwgs::details::write(&out, &kirwgs::details::build(&db, &inp, fm)) {
        errors::fail("KW-E020", &e);
    }
    // the report part for the overall report of Genome (genome.report.v1) and the page, from PREFIX.json
    if let Err(e) = kirwgs::html::write(&out) {
        errors::fail("KW-E020", &format!("cannot write the result page: {e}"));
    }
    let outputs: Vec<String> = ["tsv", "json", "details.json", "report.json", "html"].iter().map(|e| format!("{}.{e}", base(&out))).collect();
    st.end(json!({"files": outputs.len()}));
    log("total");
    runlog::finish(true, outputs);
}
