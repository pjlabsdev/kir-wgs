//! Stable error codes. Every way a run can end with an error has a code here, with what happened,
//! the usual cause and what to do. The codes never change their meaning; new ones get new numbers.
//! docs/manual/errors.md documents each code (a test checks that every code is there).

pub struct Code {
    pub code: &'static str,
    pub what: &'static str,
    pub cause: &'static str,
    pub fix: &'static str,
}

pub const CODES: &[Code] = &[
    Code { code: "KW-E001", what: "wrong command line", cause: "too few arguments or an unknown option", fix: "run kir-wgs without arguments to see the usage lines, or use the start file" },
    Code { code: "KW-E002", what: "database not found", cause: "the database folder named first does not exist or has no kirdb.json.gz", fix: "build it with: kir-wgs build-db kir.dat DBDIR, or let the start file download it" },
    Code { code: "KW-E003", what: "database unreadable", cause: "kirdb.json.gz is damaged, empty or from an incompatible version", fix: "delete the database folder and build it again with kir-wgs build-db" },
    Code { code: "KW-E010", what: "input file not found", cause: "a FASTQ, BAM, CRAM or reference path does not exist", fix: "check the path; paths with spaces must be quoted" },
    Code { code: "KW-E011", what: "input file empty", cause: "a file of size 0, often an interrupted download or copy", fix: "copy or download the file again" },
    Code { code: "KW-E012", what: "input is a folder", cause: "a folder was given where a file is expected", fix: "give the file inside the folder" },
    Code { code: "KW-E013", what: "index missing", cause: "a BAM or CRAM file needs its index (.bai, .csi or .crai) next to it", fix: "create it with: samtools index FILE" },
    Code { code: "KW-E014", what: "input damaged", cause: "the BAM or CRAM file is not valid or ends early (truncated download, failing disk)", fix: "check the file with samtools quickcheck and copy it again" },
    Code { code: "KW-E015", what: "input not readable", cause: "reading failed again after all retries (disconnected drive, network share gone)", fix: "reconnect the drive or copy the input to a local disk; KIR_IO_RETRIES sets the number of retries" },
    Code { code: "KW-E016", what: "FASTQ format error", cause: "a record is malformed, or the two FASTQ files do not hold the same pairs in the same order", fix: "give the R1 and R2 files of the same run; check them with a FASTQ validator" },
    Code { code: "KW-E017", what: "reference needed for this CRAM", cause: "the CRAM was compressed against a reference whose KIR part is not built into kir-wgs (neither GRCh38 nor GRCh37), or a read needs reference bases outside the built-in windows, or the given reference FASTA or its .fai is missing", fix: "give the reference FASTA the CRAM was made with as last argument and create its index with samtools faidx" },
    Code { code: "KW-E018", what: "too few reads of the KIR region", cause: "the flanks of the KIR region have (almost) no reads: wrong input, a targeted panel without KIR, or a very low depth", fix: "give whole-genome reads, or BAM/CRAM with the KIR region of chromosome 19" },
    Code { code: "KW-E019", what: "unknown genome assembly", cause: "chromosome 19 of the BAM/CRAM header has neither the GRCh38 nor the GRCh37 length (hs37d5, hg19): the reads are aligned to another assembly such as T2T-CHM13 or NCBI36, so the KIR window would be read at the wrong place", fix: "give a BAM/CRAM aligned to GRCh38 or GRCh37, or give the FASTQ files" },
    Code { code: "KW-E020", what: "results cannot be written", cause: "the output folder does not exist or is read-only, or the disk is full", fix: "choose a writable folder with free space as OUTPREFIX" },
    Code { code: "KW-E021", what: "result file unreadable", cause: "the JSON given to kir-wgs html or diag is missing or not a kir-wgs result", fix: "give the PREFIX.json written by a typing run" },
    Code { code: "KW-E030", what: "not an IPD-KIR kir.dat", cause: "build-db needs the kir.dat flat file of an IPD-KIR release", fix: "download kir.dat of the IPD-KIR release (github.com/ANHIG/IPDKIR) and give its path" },
    Code { code: "KW-E031", what: "database cannot be written", cause: "the database folder is read-only or the disk is full", fix: "choose a writable folder with about 100 MB free" },
    Code { code: "KW-E099", what: "internal error", cause: "a state the program does not expect (a bug)", fix: "send the diagnostic package (kir-wgs diag PREFIX) with a description to the issue tracker" },
];

pub fn find(code: &str) -> Option<&'static Code> {
    CODES.iter().find(|c| c.code == code)
}

/// end the run: message on stderr with the code and what to do, event in the run log, exit code 1
pub fn fail(code: &str, msg: &str) -> ! {
    let c = find(code);
    eprintln!("error {code}: {msg}");
    if let Some(c) = c {
        eprintln!("  what to do: {}", c.fix);
    }
    crate::runlog::error(code, msg);
    std::process::exit(1)
}

/// panics become KW-E099 with their place in the code, in the log and on stderr
pub fn install_panic_hook() {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        crate::runlog::error("KW-E099", &format!("{msg} at {at}"));
        prev(info);
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_unique_and_documented() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/manual/errors.md")).unwrap();
        let mut seen = std::collections::HashSet::new();
        for c in CODES {
            assert!(seen.insert(c.code), "{} twice", c.code);
            assert!(doc.contains(&format!("## {}", c.code)), "{} missing in docs/manual/errors.md", c.code);
        }
    }

    /// every code the program can raise is in the table, and nothing ends a run without a code
    #[test]
    fn codes_in_source_known() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/src");
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.extension().map_or(true, |x| x != "rs") {
                continue;
            }
            let s = std::fs::read_to_string(&p).unwrap();
            for (i, _) in s.match_indices("\"KW-E") {
                let code = &s[i + 1..(i + 8).min(s.len())];
                if !code[4..].bytes().all(|b| b.is_ascii_digit()) {
                    continue;
                }
                assert!(find(code).is_some(), "{} in {} not in CODES", code, p.display());
            }
            if !p.ends_with("errors.rs") {
                assert!(!s.contains(concat!("util::", "die(")), "{} still ends a run without a code", p.display());
            }
        }
    }
}
