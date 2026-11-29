//! Run time of kir-wgs and the comparison tool, measured the same way for both: every command is
//! started through `sh -c`, and wall time, CPU time and peak memory come from wait4 for that
//! process and its children. Tools alternate per sample and repeat, so that a slow phase of the
//! machine hits both. The load average before each run is written next to it, so that a run
//! under load can be found and repeated.
//!
//!     bench LIST REPS RAW.tsv NAME=CMD [NAME=CMD ...]   ({s} in CMD is the sample; resumable)
//!     timing RAW.tsv                                    (medians per tool, TSV on stdout)
use std::collections::BTreeMap;
use std::io::Write;

#[cfg(unix)]
fn run(cmd: &str) -> (f64, f64, f64, f64, i32) {
    use std::os::unix::process::ExitStatusExt;
    let t0 = std::time::Instant::now();
    let child = std::process::Command::new("sh").arg("-c").arg(cmd).spawn().expect("sh");
    let mut status = 0;
    let mut ru: libc::rusage = unsafe { std::mem::zeroed() };
    let r = unsafe { libc::wait4(child.id() as i32, &mut status, 0, &mut ru) };
    assert!(r > 0, "wait4 failed");
    let wall = t0.elapsed().as_secs_f64();
    let tv = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 / 1e6;
    // ru_maxrss: kilobytes on Linux, bytes on macOS
    let mb = if cfg!(target_os = "macos") { ru.ru_maxrss as f64 / 1048576.0 } else { ru.ru_maxrss as f64 / 1024.0 };
    let code = std::process::ExitStatus::from_raw(status).code().unwrap_or(-1);
    (wall, tv(ru.ru_utime), tv(ru.ru_stime), mb, code)
}

#[cfg(not(unix))]
fn run(_: &str) -> (f64, f64, f64, f64, i32) {
    eprintln!("bench runs on macOS and Linux");
    std::process::exit(2)
}

fn load() -> String {
    std::fs::read_to_string("/proc/loadavg").ok().and_then(|l| l.split_whitespace().next().map(String::from)).unwrap_or_else(|| {
        std::process::Command::new("sysctl").args(["-n", "vm.loadavg"]).output().ok().and_then(|o| String::from_utf8_lossy(&o.stdout).split_whitespace().nth(1).map(String::from)).unwrap_or_else(|| "-".into())
    })
}

pub fn bench(list: &str, reps: &str, raw: &str, tools: &[&str]) {
    let samples: Vec<String> = std::fs::read_to_string(list).unwrap_or_else(|e| panic!("{list}: {e}")).split_whitespace().map(String::from).collect();
    let reps: usize = reps.parse().expect("REPS");
    let tools: Vec<(&str, &str)> = tools.iter().map(|t| t.split_once('=').expect("NAME=CMD")).collect();
    let done: std::collections::HashSet<(String, String, String)> = std::fs::read_to_string(raw)
        .unwrap_or_default()
        .lines()
        .filter_map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c.len() >= 3 && c[0] != "tool").then(|| (c[0].to_string(), c[1].to_string(), c[2].to_string()))
        })
        .collect();
    let new = !std::path::Path::new(raw).exists();
    let mut f = std::fs::OpenOptions::new().append(true).create(true).open(raw).expect("RAW.tsv");
    if new {
        writeln!(f, "tool\tsample\trep\twall_s\tuser_s\tsys_s\tmaxrss_mb\tload_before\texit").unwrap();
    }
    for s in &samples {
        for r in 1..=reps {
            // alternate which tool goes first
            let order: Vec<&(&str, &str)> = if r % 2 == 1 { tools.iter().collect() } else { tools.iter().rev().collect() };
            for (name, cmd) in order {
                if done.contains(&(name.to_string(), s.clone(), r.to_string())) {
                    continue;
                }
                let l = load();
                let (w, u, sy, m, code) = run(&cmd.replace("{s}", s));
                writeln!(f, "{name}\t{s}\t{r}\t{w:.3}\t{u:.3}\t{sy:.3}\t{m:.1}\t{l}\t{code}").unwrap();
                f.flush().unwrap();
                eprintln!("{name} {s} {r}: wall {w:.1} s, cpu {:.1} s, {m:.0} MB", u + sy);
            }
        }
    }
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
}

/// per tool: median over samples of the per-sample median of the repeats; peak memory is the
/// largest of all runs. Runs that failed are counted and left out.
pub fn timing(raw: &str) {
    let t = std::fs::read_to_string(raw).unwrap_or_else(|e| panic!("{raw}: {e}"));
    // tool -> sample -> [(wall, cpu, mb)]
    let mut m: BTreeMap<String, BTreeMap<String, Vec<(f64, f64, f64)>>> = BTreeMap::new();
    let mut failed: BTreeMap<String, usize> = BTreeMap::new();
    for l in t.lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() < 9 {
            continue;
        }
        if c[8] != "0" {
            *failed.entry(c[0].into()).or_default() += 1;
            continue;
        }
        let p = |i: usize| c[i].parse::<f64>().unwrap();
        m.entry(c[0].into()).or_default().entry(c[1].into()).or_default().push((p(3), p(4) + p(5), p(6)));
    }
    println!("tool\tsamples\truns\tfailed\twall_s\tcpu_s\tmaxrss_mb");
    for (tool, per) in &m {
        let wall = median(per.values().map(|v| median(v.iter().map(|x| x.0).collect())).collect());
        let cpu = median(per.values().map(|v| median(v.iter().map(|x| x.1).collect())).collect());
        let mb = per.values().flatten().map(|x| x.2).fold(0.0, f64::max);
        let runs: usize = per.values().map(|v| v.len()).sum();
        println!("{tool}\t{}\t{runs}\t{}\t{wall:.1}\t{cpu:.1}\t{mb:.0}", per.len(), failed.get(tool).unwrap_or(&0));
    }
}

/// subsample R1 R2 FRAC OUT1 OUT2: keep a read pair when crc32(name) mod 1000 < FRAC * 1000, so
/// that R1 and R2 keep the same pairs and a smaller fraction is a subset of a larger one (lower
/// depth for the robustness measurement)
pub fn subsample(r1: &str, r2: &str, frac: &str, o1: &str, o2: &str) {
    use std::io::{BufRead, BufReader};
    let frac: f64 = frac.parse().expect("FRAC");
    let lim = (frac * 1000.0) as u32;
    for (i, o) in [(r1, o1), (r2, o2)] {
        let f = std::fs::File::open(i).unwrap_or_else(|e| panic!("{i}: {e}"));
        let rd: Box<dyn std::io::Read> = if i.ends_with(".gz") { Box::new(flate2::read::MultiGzDecoder::new(f)) } else { Box::new(f) };
        let mut rd = BufReader::new(rd);
        let mut w = flate2::write::GzEncoder::new(std::fs::File::create(o).unwrap_or_else(|e| panic!("{o}: {e}")), flate2::Compression::fast());
        let mut rec = [String::new(), String::new(), String::new(), String::new()];
        loop {
            for l in rec.iter_mut() {
                l.clear();
            }
            if rd.read_line(&mut rec[0]).unwrap() == 0 {
                break;
            }
            for l in rec[1..].iter_mut() {
                rd.read_line(l).unwrap();
            }
            let name = rec[0][1..].split_whitespace().next().unwrap_or("");
            let name = name.rsplit_once('/').map_or(name, |(a, _)| a);
            let mut c = flate2::Crc::new();
            c.update(name.as_bytes());
            if c.sum() % 1000 < lim {
                for l in &rec {
                    w.write_all(l.as_bytes()).unwrap();
                }
            }
        }
        w.finish().unwrap();
    }
}
