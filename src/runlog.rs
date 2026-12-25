//! Run log, schema genome.log.v1: one event stream per run, written line by line at once as
//! PREFIX.log.jsonl (for programs) and PREFIX.log.txt (for people), so that an interrupted run stays
//! readable. Header with version, commit, platform, all parameters and the inputs with size and
//! checksum; every step with start, end, time, memory and counts; every automatic decision with its
//! reason and the measured value; progress with an estimate of the time left; errors with their code.
//! The log never holds read sequences or base qualities.

use serde_json::{Value, json};
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

pub const SCHEMA: &str = "genome.log.v1";

struct Sink {
    json: std::fs::File,
    txt: std::fs::File,
    seq: u64,
}

static SINK: Mutex<Option<Sink>> = Mutex::new(None);
static T0: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();
/// genes followed in detail (KIR_TRACE=KIR2DL1,KIR3DL2 or --trace KIR2DL1)
static TRACE: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();

pub fn secs() -> f64 {
    T0.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// open PREFIX.log.jsonl and PREFIX.log.txt (replacing older ones)
pub fn start(prefix: &str) -> std::io::Result<()> {
    secs();
    let json = std::fs::File::create(format!("{prefix}.log.jsonl"))?;
    let txt = std::fs::File::create(format!("{prefix}.log.txt"))?;
    *SINK.lock().unwrap() = Some(Sink { json, txt, seq: 0 });
    Ok(())
}

pub fn active() -> bool {
    SINK.lock().map(|s| s.is_some()).unwrap_or(false)
}

pub fn set_trace(genes: Vec<String>) {
    let _ = TRACE.set(genes);
}

pub fn traced(g: &str) -> bool {
    TRACE.get().map_or(false, |v| v.iter().any(|x| x == g))
}

/// one event: `kind` plus the fields of `v` (an object) in the JSON line, `text` in the text line
pub fn emit(kind: &str, v: Value, text: &str) {
    let Ok(mut guard) = SINK.lock() else { return };
    let Some(s) = guard.as_mut() else { return };
    s.seq += 1;
    let t = secs();
    let mut o = json!({"schema": SCHEMA, "seq": s.seq, "t": (t * 1000.0).round() / 1000.0, "kind": kind});
    if let (Some(m), Value::Object(add)) = (o.as_object_mut(), v) {
        for (k, x) in add {
            m.insert(k, x);
        }
    }
    let _ = s.json.write_all(format!("{o}\n").as_bytes());
    let _ = s.txt.write_all(format!("[{t:8.1}s] {kind:<8} {text}\n").as_bytes());
}

/// free text of a step (what the program also prints on stderr)
pub fn note(step: &str, text: &str) {
    emit("note", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

pub fn warn(step: &str, text: &str) {
    emit("warn", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

pub fn error(code: &str, msg: &str) {
    let c = crate::errors::find(code);
    emit(
        "error",
        json!({"code": code, "message": msg, "what": c.map(|c| c.what), "cause": c.map(|c| c.cause), "fix": c.map(|c| c.fix)}),
        &format!("{code} {msg}{}", c.map(|c| format!(" | what to do: {}", c.fix)).unwrap_or_default()),
    );
}

/// a decision the program took on its own: what, the reason and the measured values
pub fn decision(step: &str, subject: &str, what: &str, reason: &str, values: Value) {
    emit("decision", json!({"step": step, "subject": subject, "decision": what, "reason": reason, "values": values}), &format!("{step} {subject}: {what} ({reason})"));
}

/// detail for a traced gene only
pub fn trace(gene: &str, what: &str, values: Value) {
    if traced(gene) {
        emit("trace", json!({"gene": gene, "what": what, "values": values}), &format!("{gene} {what} {values}"));
    }
}

/// `since`: start of the step in seconds of the run (secs()), for the estimate of the time left
pub fn progress(step: &str, done: usize, total: usize, since: f64) {
    let t = secs() - since;
    let left = if done > 0 && done < total { Some(((t / done as f64) * (total - done) as f64 * 10.0).round() / 10.0) } else { None };
    emit(
        "progress",
        json!({"step": step, "done": done, "total": total, "eta_s": left}),
        &format!("{step} {done}/{total}{}", left.map(|l| format!(", about {l:.0}s left")).unwrap_or_default()),
    );
}

/// peak resident memory in MB where the system tells it without extra libraries (Linux)
pub fn peak_mb() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let l = s.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: f64 = l.split_whitespace().nth(1)?.parse().ok()?;
    Some((kb / 1024.0).round())
}

/// a step: `begin` writes its start, `end` its duration, peak memory and counts
pub struct Step {
    name: String,
    t: f64,
}

pub fn begin(name: &str) -> Step {
    emit("begin", json!({"step": name}), name);
    Step { name: name.to_string(), t: secs() }
}

impl Step {
    pub fn end(self, counts: Value) {
        let d = secs() - self.t;
        let mem = peak_mb();
        let txt = match &counts {
            Value::Object(m) if !m.is_empty() => format!("{} {:.1}s {}", self.name, d, m.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(" ")),
            _ => format!("{} {:.1}s", self.name, d),
        };
        emit("end", json!({"step": self.name, "seconds": (d * 1000.0).round() / 1000.0, "peak_mb": mem, "counts": counts}), &txt);
    }
}

/// CRC-32 of a file; above 2 GiB only of the first and last 64 MiB (named in `scope`), so that a
/// whole-genome BAM is not read twice
pub fn checksum(p: &str) -> Option<(u64, String, &'static str)> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::fs::File::open(p).ok()?;
    let size = f.metadata().ok()?.len();
    let mut c = flate2::Crc::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut feed = |f: &mut std::fs::File, mut n: u64| -> Option<()> {
        while n > 0 {
            let k = f.read(&mut buf[..(n.min(1 << 20)) as usize]).ok()?;
            if k == 0 {
                break;
            }
            c.update(&buf[..k]);
            n -= k as u64;
        }
        Some(())
    };
    let part: u64 = 64 << 20;
    let scope = if size > (2u64 << 30) {
        feed(&mut f, part)?;
        f.seek(SeekFrom::Start(size - part)).ok()?;
        feed(&mut f, part)?;
        "first and last 64 MiB"
    } else {
        feed(&mut f, size)?;
        "whole file"
    };
    Some((size, format!("{:08x}", c.sum()), scope))
}

/// description of a file for the header: name without folders, size, CRC-32
pub fn file_info(p: &str) -> Value {
    let name = std::path::Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    match checksum(p) {
        Some((size, crc, scope)) => json!({"name": name, "bytes": size, "crc32": crc, "crc32_scope": scope}),
        None => json!({"name": name, "bytes": Value::Null}),
    }
}

/// every switch the program reads, with its default; the header lists them all and which are set
pub const KNOBS: &[(&str, &str)] = &[
    ("KIR_RECRUIT_MIN", "20 (31-mers a mate must share with a KIR allele)"),
    ("KIR_INTRON_W", "0.1 (weight of edits outside the exons; 0.03 without panel)"),
    ("KIR_INTRON_CHECK", "off (second fit with this intron weight; 0.125 without panel)"),
    ("KIR_FLOOR", "1 (background of a pair, in edits)"),
    ("KIR_MARGIN", "7 (log-likelihood margin for alleles not ruled out)"),
    ("KIR_PAIR", "on (joint search over two copies of a gene)"),
    ("KIR_LEN", "on (pair probability divided by the allele length)"),
    ("KIR_PAIR_CERT", "on (other allele pairs within the margin count as not ruled out)"),
    ("KIR_CERT_EXON", "on (the margin is measured on exon edits alone)"),
    ("KIR_PAIR_CLASS", "on (pair search for certainty: one candidate per set of equal exons)"),
    ("KIR_PARTIAL_CERT", "off (1: a call of an entry without all exons can be certain)"),
    ("KIR_NOVEL", "on (0: no check for new coding sites)"),
    ("KIR_NOVEL_SHARE", "0.25"),
    ("KIR_NOVEL_DEPTH", "8 (reads that must cover a position for a new site)"),
    ("KIR_NOVEL_NM", "3 (differences a read may have to count for a new site)"),
    ("KIR_NOVEL_GAP", "20 (alignment score a pair must be better on its gene than on another)"),
    ("KIR_NOVEL_DEBUG", "none (debugging)"),
    ("KIR_NOVEL_SPREAD", "on (0: a new site caps only the copy it was seen on)"),
    ("KIR_NOVEL_CALLED", "on (0: a site counts also when another called allele of the gene has that base)"),
    ("KIR_NOVEL_EDGE", "on (0: a read that runs over the end of the sequence does not count for a new site)"),
    ("KIR_NOVEL_SHARED", "on (0: pairs that fit alleles of two genes equally never count for a new site)"),
    ("KIR_NOVEL_SHARED_OWN", "on (0: a site from shared pairs stays on every gene the pairs fit)"),
    ("KIR_NOVEL_OWN_DEPTH", "0 (own reads with the known base that clear a gene of a shared site)"),
    ("KIR_NOVEL_SUPPORT", "on (0: no check that reads carry the bases only the called allele has)"),
    ("KIR_NOVEL_SUPPORT_MIN", "2 (positions without a read that make a called allele uncertain)"),
    ("KIR_FILL_INTRONS", "on (build-db; 0: no completed sequences for entries that lack introns)"),
    ("KIR_PANEL", "built in (0: none, typed as version 1.0; or a file)"),
    ("KIR_PANEL_SKIP", "none (samples left out of the panel)"),
    ("KIR_CN_JOINT", "on (0: copy number gene by gene)"),
    ("KIR_CN_PANEL", "on (0: copy-number 31-mers not checked against the panel)"),
    ("KIR_CN_PLACES", "12 (windows per set of genes for the joint copy number)"),
    ("KIR_PIECES", "on (0: alignment to whole allele sequences)"),
    ("KIR_PSEUDO", "on (0: the pseudo-exon 3 counts as an exon)"),
    ("KIR_LOST", "on (0: a mate without alignment costs nothing in the exon view)"),
    ("KIR_LAMBDA", "10 (cost of an exon edit; 4.6 without panel)"),
    ("KIR_PRIOR", "1 (weight of the allele frequency; 0 without panel)"),
    ("KIR_PAIR_CDS", "40 (coding sequences in the pair search; 0 without panel)"),
    ("KIR_MOSAIC", "12 (cost of a change between intron backgrounds; 0: off, as without panel)"),
    ("KIR_MOSAIC_MARGIN", "14 (margin of the mosaic model)"),
    ("KIR_CROSS_FRESH", "on (0: two genes at once only from the paths found)"),
    ("KIR_CROSS", "on (0: no search over copies of two genes)"),
    ("KIR_CROSSED", "on (0: no search for crossed pairs)"),
    ("KIR_LINK", "on (0: neighbouring genes not used)"),
    ("KIR_MOVED", "2 (margin for a rare allele beside a possible new one; 0: off)"),
    ("KIR_PHASE", "12 (added to the margin for the same coding bases in another phase; 0: off)"),
    ("KIR_BODY_LENGTH", "on (0: mosaic model weights by the length of the entry with its flanks)"),
    ("KIR_SPECTRUM", "on (0: 21-mers of the reads not compared with the call)"),
    ("KIR_SPECTRUM_PLACES", "on (0: reads of one DNA fragment count each)"),
    ("KIR_CONVERT", "on (0: no check for pieces of another called gene)"),
    ("KIR_RARE_PAIR", "on (0: two sequences of a gene that no known haplotype has can both be certain)"),
    ("KIR_SWAP_NEW", "on (0: a copy beside a new sequence is judged like any other)"),
    ("KIR_SWAP", "on (0: no check for a common and a new sequence in place of two copies)"),
    ("KIR_CONVERT_DEBUG", "none (debugging)"),
    ("KIR_ENDS", "on (0: entries that stop early are not completed; read by build-db)"),
    ("KIR_STARTS", "on (0: entries that start late are not completed; read by build-db)"),
    ("KIR_TRACE", "none"),
    ("KIR_FORCE", "none (debugging)"),
    ("KIR_DEBUG", "none (debugging)"),
    ("KIR_DUMP", "none (debugging)"),
    ("KIR_IO_RETRIES", "6"),
];

/// header of a run: tool, version, commit, platform, command, parameters, inputs, reference
pub fn header(mode: &str, args: &[String], params: Value, inputs: Vec<Value>, reference: Value) {
    let set: serde_json::Map<String, Value> = std::env::vars().filter(|(k, _)| k.starts_with("KIR_")).map(|(k, v)| (k, json!(v))).collect();
    let defaults: serde_json::Map<String, Value> = KNOBS.iter().map(|(k, d)| (k.to_string(), json!(d))).collect();
    let v = json!({
        "tool": "kir-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("KIR_WGS_COMMIT").unwrap_or("unknown"),
        "platform": {"os": std::env::consts::OS, "arch": std::env::consts::ARCH, "cpus": std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0)},
        "mode": mode,
        // file names only, no folders
        "command": args.iter().enumerate().map(|(i, a)| if i == 0 { "kir-wgs".to_string() } else { a.rsplit(['/', '\\']).next().unwrap_or(a).to_string() }).collect::<Vec<_>>(),
        "parameters": params, "environment_set": set, "defaults": defaults,
        "inputs": inputs, "reference": reference,
    });
    let text = format!(
        "kir-wgs {} ({}) {} {}/{}, inputs: {}",
        env!("CARGO_PKG_VERSION"),
        option_env!("KIR_WGS_COMMIT").unwrap_or("unknown"),
        mode,
        std::env::consts::OS,
        std::env::consts::ARCH,
        v["inputs"].as_array().map(|a| a.iter().map(|x| format!("{} {} B crc32 {}", x["name"].as_str().unwrap_or("?"), x["bytes"], x["crc32"].as_str().unwrap_or("-"))).collect::<Vec<_>>().join(", ")).unwrap_or_default()
    );
    emit("header", v, &text);
}

pub fn finish(ok: bool, outputs: Vec<String>) {
    emit("end_run", json!({"ok": ok, "seconds": (secs() * 1000.0).round() / 1000.0, "peak_mb": peak_mb(), "outputs": outputs}), &format!("run {} after {:.1}s", if ok { "finished" } else { "failed" }, secs()));
}

/// `kir-wgs diag PREFIX`: PREFIX.diag.tar with the run log and the program version, no results and
/// no reads, for a bug report
pub fn diag(args: &[String]) {
    let Some(prefix) = args.first() else { crate::errors::fail("KW-E001", "usage: kir-wgs diag PREFIX") };
    let prefix = prefix.trim_end_matches(".json").trim_end_matches(".log.jsonl");
    let mut files: Vec<(String, Vec<u8>)> = vec![];
    for ext in ["log.jsonl", "log.txt"] {
        let p = format!("{prefix}.{ext}");
        match std::fs::read(&p) {
            Ok(b) => files.push((format!("diag.{ext}"), b)),
            Err(e) => crate::errors::fail("KW-E021", &format!("{p}: {e}")),
        }
    }
    let ver = format!("kir-wgs {}\ncommit {}\nos {} {}\n", env!("CARGO_PKG_VERSION"), option_env!("KIR_WGS_COMMIT").unwrap_or("unknown"), std::env::consts::OS, std::env::consts::ARCH);
    files.push(("version.txt".into(), ver.into_bytes()));
    let out = format!("{prefix}.diag.tar");
    std::fs::write(&out, tar(&files)).unwrap_or_else(|e| crate::errors::fail("KW-E020", &format!("{out}: {e}")));
    println!("{out}");
}

/// a plain ustar archive (readable by tar, 7-Zip, Windows Explorer)
pub fn tar(files: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut o = vec![];
    for (name, data) in files {
        let mut h = [0u8; 512];
        h[..name.len().min(100)].copy_from_slice(&name.as_bytes()[..name.len().min(100)]);
        let put = |h: &mut [u8; 512], at: usize, len: usize, s: &str| h[at..at + s.len().min(len)].copy_from_slice(&s.as_bytes()[..s.len().min(len)]);
        put(&mut h, 100, 8, "0000644\0");
        put(&mut h, 108, 8, "0000000\0");
        put(&mut h, 116, 8, "0000000\0");
        put(&mut h, 124, 12, &format!("{:011o}\0", data.len()));
        put(&mut h, 136, 12, &format!("{:011o}\0", std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)));
        h[148..156].copy_from_slice(b"        ");
        h[156] = b'0';
        put(&mut h, 257, 6, "ustar\0");
        put(&mut h, 263, 2, "00");
        let sum: u32 = h.iter().map(|&b| b as u32).sum();
        put(&mut h, 148, 8, &format!("{sum:06o}\0 "));
        o.extend_from_slice(&h);
        o.extend_from_slice(data);
        o.resize(o.len().div_ceil(512) * 512, 0);
    }
    o.resize(o.len() + 1024, 0);
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_lines_and_tar() {
        let d = std::env::temp_dir().join(format!("kirwgs_log_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let pre = d.join("s").to_string_lossy().into_owned();
        start(&pre).unwrap();
        header("test", &["x".into()], json!({"threads": 1}), vec![file_info(&format!("{pre}.log.txt"))], json!({}));
        let s = begin("panel");
        s.end(json!({"pairs_in": 3, "kept": 2, "dropped_no_kmer": 1}));
        decision("typing", "KIR2DL1 copy 1", "five digits", "an allele with another seventh digit within the margin", json!({"margin": 7.0}));
        error("KW-E099", "test");
        finish(true, vec![]);
        let j = std::fs::read_to_string(format!("{pre}.log.jsonl")).unwrap();
        let lines: Vec<Value> = j.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
        assert_eq!(lines.len(), 6);
        assert!(lines.iter().all(|l| l["schema"] == SCHEMA));
        assert_eq!(lines[0]["kind"], "header");
        assert_eq!(lines[2]["counts"]["kept"], 2);
        assert_eq!(lines[4]["fix"], crate::errors::find("KW-E099").unwrap().fix);
        let t = std::fs::read_to_string(format!("{pre}.log.txt")).unwrap();
        assert_eq!(t.lines().count(), 6);
        let a = tar(&[("a.txt".into(), b"hello".to_vec())]);
        assert_eq!(a.len() % 512, 0);
        assert_eq!(&a[257..262], b"ustar");
        let _ = std::fs::remove_dir_all(&d);
    }
}
