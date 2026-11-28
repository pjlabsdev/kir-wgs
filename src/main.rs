use kirwgs::db;

fn usage() -> ! {
    eprintln!(
        "kir-wgs {}
  kir-wgs build-db kir.dat OUTDIR
  kir-wgs DBDIR R1.fq.gz R2.fq.gz OUTPREFIX [threads]",
        env!("CARGO_PKG_VERSION")
    );
    std::process::exit(2)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("--version") => println!("kir-wgs {}", env!("CARGO_PKG_VERSION")),
        Some("build-db") if a.len() == 3 => {
            if let Err(e) = db::build(&a[1], &a[2]) {
                eprintln!("{e}");
                std::process::exit(1);
            }
        }
        Some(_) if a.len() >= 4 => run(&a),
        _ => usage(),
    }
}

fn fail(e: String) -> ! {
    eprintln!("{e}");
    std::process::exit(1)
}

fn run(a: &[String]) {
    let t0 = std::time::Instant::now();
    if let Some(n) = a.get(4).and_then(|x| x.parse::<usize>().ok()) {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(n.max(1)).build_global();
    }
    let db = db::load(&a[0]).unwrap_or_else(|e| fail(e));
    let inp = kirwgs::reads::read_fastq(&db, &a[1], &a[2]).unwrap_or_else(|e| fail(e));
    eprintln!("pairs {} kept {} ({:.1} s)", inp.total, inp.pairs.len(), t0.elapsed().as_secs_f64());
    let (fm, cn) = kirwgs::cn::estimate(&db, &inp);
    eprintln!("flank median {fm}");
    let ty = kirwgs::typing::run(&db, &inp.pairs, &cn, &|m| eprintln!("{m}"));
    eprintln!("pairs used {} ({:.1} s)", ty.pairs_used, t0.elapsed().as_secs_f64());
    for c in &ty.copies {
        println!("allele\t{}\t{}\t{}", c.group, c.allele, c.equal.len());
    }
    let sample = std::path::Path::new(&a[3]).file_name().map(|x| x.to_string_lossy().to_string()).unwrap_or_default();
    let res = kirwgs::output::build(&sample, &db.release, inp.total, inp.pairs.len(), fm, cn.clone(), &ty);
    if let Err(e) = kirwgs::output::write(&a[3], &res) {
        fail(e);
    }
    for c in &cn {
        println!("{}\t{:.2}\t{}\t{}\t{}\t{}", c.gene, c.ratio, c.copies, c.certain, c.kmers, c.median);
    }
}
