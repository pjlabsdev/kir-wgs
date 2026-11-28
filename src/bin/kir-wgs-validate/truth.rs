//! Truth from haplotype-resolved assemblies: the KIR region of each haplotype, the gene copies in
//! it and, for every copy, the alleles with the same coding sequence, the same protein, and the
//! nearest coding sequence when none is identical (a new allele).
use ahash::{AHashMap, AHashSet};
use gc_panel::{revcomp, Index, Opts};
use kirwgs::kirdb;
use std::io::{BufRead, BufWriter, Write};

fn load(dat: &str) -> kirdb::Db {
    kirdb::read(dat).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1)
    })
}

pub fn db_stat(dat: &str) {
    let db = load(dat);
    let mut m: std::collections::BTreeMap<&str, (usize, usize, usize)> = Default::default();
    for a in &db.alleles {
        let e = m.entry(&a.gene).or_default();
        e.0 += 1;
        if a.genomic {
            e.1 += 1;
        }
        if !a.cds.is_empty() {
            e.2 += 1;
        }
    }
    println!("release\t{}", db.release);
    println!("gene\talleles\tgenomic\twith_cds");
    for (g, (n, gn, c)) in m {
        println!("{g}\t{n}\t{gn}\t{c}");
    }
}

const K: usize = 31;

fn enc(s: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &c in s {
        v = v << 2
            | match c {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
    }
    Some(v)
}

/// contigs of an assembly (FASTA on stdin) with KIR coding 31-mers, cropped to the hits plus 30 kb
pub fn kir_contigs(dat: &str, out: &str) {
    let db = load(dat);
    let mut set: AHashSet<u64> = AHashSet::new();
    for a in &db.alleles {
        let c = a.cds_seq();
        for s in [c.clone(), revcomp(&c)] {
            for j in 0..(s.len() + 1).saturating_sub(K) {
                if let Some(v) = enc(&s[j..j + K]) {
                    set.insert(v);
                }
            }
        }
    }
    let tmp = format!("{out}.tmp");
    let mut o = BufWriter::new(std::fs::File::create(&tmp).unwrap());
    let mut name: Option<String> = None;
    let mut buf: Vec<u8> = vec![];
    let mut kept = 0;
    let mut flush = |name: &Option<String>, buf: &mut Vec<u8>, o: &mut BufWriter<std::fs::File>| {
        let Some(n) = name else { return };
        buf.make_ascii_uppercase();
        let mut hits: Vec<usize> = vec![];
        let mut j = 0;
        while j + K <= buf.len() {
            if let Some(v) = enc(&buf[j..j + K]) {
                if set.contains(&v) {
                    hits.push(j);
                }
            }
            j += 16;
        }
        if hits.len() < 20 {
            return;
        }
        // clusters of hits no more than 100 kb apart: KIR genes lie within ~20 kb of each other
        let mut st = 0;
        for i in 1..=hits.len() {
            if i == hits.len() || hits[i] - hits[i - 1] > 100_000 {
                if i - st >= 20 {
                    let a = hits[st].saturating_sub(30_000);
                    let b = (hits[i - 1] + 30_000).min(buf.len());
                    writeln!(o, ">{n}:{}-{} hits={}", a + 1, b, i - st).unwrap();
                    o.write_all(&buf[a..b]).unwrap();
                    o.write_all(b"\n").unwrap();
                    eprintln!("keep {n}:{}-{} hits {}", a + 1, b, i - st);
                    kept += 1;
                }
                st = i;
            }
        }
    };
    for l in std::io::stdin().lock().lines() {
        let l = l.unwrap();
        if let Some(h) = l.strip_prefix('>') {
            flush(&name, &mut buf, &mut o);
            name = Some(h.split_whitespace().next().unwrap_or("").to_string());
            buf.clear();
        } else {
            buf.extend_from_slice(l.trim_end().as_bytes());
        }
    }
    flush(&name, &mut buf, &mut o);
    o.flush().unwrap();
    drop(o);
    std::fs::rename(&tmp, out).unwrap();
    eprintln!("contigs kept: {kept}");
}

fn read_fasta(path: &str) -> Vec<(String, Vec<u8>)> {
    let mut v: Vec<(String, Vec<u8>)> = vec![];
    for l in std::io::BufReader::new(std::fs::File::open(path).unwrap()).lines() {
        let l = l.unwrap();
        if let Some(h) = l.strip_prefix('>') {
            v.push((h.split_whitespace().next().unwrap_or("").to_string(), vec![]));
        } else if let Some(x) = v.last_mut() {
            x.1.extend(l.trim_end().bytes().map(|c| c.to_ascii_uppercase()));
        }
    }
    v
}

/// edit distance with a band of w around the diagonal; None when the lengths differ by more than w
pub fn band_ed(a: &[u8], b: &[u8], w: usize) -> Option<u32> {
    let (n, m) = (a.len(), b.len());
    if n.abs_diff(m) > w {
        return None;
    }
    const INF: u32 = u32::MAX / 2;
    let width = 2 * w + 1;
    // row i, column j stored at j - i + w
    let mut prev = vec![INF; width];
    let mut cur = vec![INF; width];
    for j in 0..=w.min(m) {
        prev[j + w] = j as u32;
    }
    for i in 1..=n {
        cur.iter_mut().for_each(|x| *x = INF);
        let lo = i.saturating_sub(w);
        let hi = (i + w).min(m);
        for j in lo..=hi {
            let k = j + w - i;
            let mut best = INF;
            if j == 0 {
                best = i as u32;
            } else {
                // diagonal: (i-1, j-1) is at the same k in prev
                let d = prev[k] + (a[i - 1] != b[j - 1]) as u32;
                best = best.min(d);
                // left: (i, j-1) at k-1 in cur
                if k > 0 {
                    best = best.min(cur[k - 1] + 1);
                }
            }
            // up: (i-1, j) at k+1 in prev
            if k + 1 < width {
                best = best.min(prev[k + 1] + 1);
            }
            cur[k] = best;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let v = prev[m + w - n];
    (v < INF).then_some(v)
}

fn translate(c: &[u8]) -> String {
    const AA: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    let mut s = String::new();
    for k in c.chunks(3) {
        if k.len() < 3 {
            break;
        }
        match enc(k) {
            Some(v) => {
                let aa = AA[v as usize] as char;
                if aa == '*' {
                    break;
                }
                s.push(aa)
            }
            None => s.push('X'),
        }
    }
    s
}

/// query position -> target position along the alignment ops (query in target orientation)
fn project(h: &gc_panel::Hit, qpos: usize) -> Option<usize> {
    if qpos < h.q_st || qpos > h.q_en {
        return None;
    }
    let (mut i, mut j) = (h.q_st, h.r_st);
    for &(op, l) in &h.ops {
        let l = l as usize;
        match op {
            b'=' | b'X' => {
                if qpos < i + l {
                    return Some(j + (qpos - i));
                }
                i += l;
                j += l;
            }
            b'I' => {
                if qpos < i + l {
                    return Some(j);
                }
                i += l;
            }
            _ => j += l,
        }
    }
    Some(j)
}

struct Locus {
    seq: usize,
    r_st: usize,
    r_en: usize,
    /// best genomic allele, its edit count and aligned length
    best: usize,
    nm: usize,
    alen: usize,
    hit: gc_panel::Hit,
}

pub fn truth(dat: &str, sample: &str, hap: &str, region: &str) {
    let db = load(dat);
    let al = &db.alleles;
    let ctg = read_fasta(region);
    // both strands as separate sequences: only forward hits are used
    let mut names = vec![];
    let mut seqs = vec![];
    for (n, s) in &ctg {
        names.push(format!("{n}\t+"));
        seqs.push(s.clone());
        names.push(format!("{n}\t-"));
        seqs.push(revcomp(s));
    }
    let mut opts = Opts::asm10();
    opts.max_align = 200;
    opts.per_group = 0;
    opts.chain_ratio = 0.0;
    let idx = Index::new(names.clone(), seqs.clone(), opts);
    let gal: Vec<usize> = (0..al.len()).filter(|&i| al[i].genomic && !al[i].cds.is_empty()).collect();
    use rayon::prelude::*;
    // every forward hit that spans the allele's CDS from first to last base
    let hits: Vec<(usize, gc_panel::Hit)> = gal
        .par_iter()
        .flat_map_iter(|&i| {
            let a = &al[i];
            let (c0, c1) = (a.cds[0].0, a.cds.last().unwrap().1);
            idx.map(&a.seq).into_iter().filter(move |h| h.fwd && h.q_st <= c0 && h.q_en >= c1).map(move |h| (i, h))
        })
        .collect();
    // loci: overlapping hits on the same sequence; best = fewest edits per aligned base
    let mut loci: Vec<Locus> = vec![];
    let mut hs = hits;
    hs.sort_by(|a, b| {
        let ra = a.1.nm as f64 / (a.1.q_en - a.1.q_st) as f64;
        let rb = b.1.nm as f64 / (b.1.q_en - b.1.q_st) as f64;
        ra.partial_cmp(&rb).unwrap().then((b.1.q_en - b.1.q_st).cmp(&(a.1.q_en - a.1.q_st))).then(a.0.cmp(&b.0))
    });
    for (i, h) in hs {
        let ov = loci.iter().position(|l| {
            if l.seq != h.seq {
                return false;
            }
            let o = l.r_en.min(h.r_en).saturating_sub(l.r_st.max(h.r_st));
            o * 2 > (h.r_en - h.r_st).min(l.r_en - l.r_st)
        });
        if ov.is_none() {
            // a locus on the other strand at the same place is the same locus
            let other = h.seq ^ 1;
            let len = seqs[h.seq].len();
            let (a, b) = (len - h.r_en, len - h.r_st);
            if loci.iter().any(|l| l.seq == other && l.r_en.min(b).saturating_sub(l.r_st.max(a)) * 2 > (b - a).min(l.r_en - l.r_st)) {
                continue;
            }
            loci.push(Locus { seq: h.seq, r_st: h.r_st, r_en: h.r_en, best: i, nm: h.nm, alen: h.q_en - h.q_st, hit: h });
        }
    }
    // coding sequences of all alleles, grouped by sequence
    let mut by_cds: AHashMap<Vec<u8>, Vec<usize>> = AHashMap::new();
    let mut by_prot: AHashMap<String, Vec<usize>> = AHashMap::new();
    for (i, a) in al.iter().enumerate() {
        if a.cds.is_empty() {
            continue;
        }
        by_cds.entry(a.cds_seq()).or_default().push(i);
        by_prot.entry(translate(&a.cds_seq())).or_default().push(i);
    }
    let cds_list: Vec<(&Vec<u8>, &Vec<usize>)> = by_cds.iter().collect();
    let mut o = std::io::stdout().lock();
    loci.sort_by_key(|l| (l.seq / 2, if l.seq % 2 == 0 { l.r_st } else { seqs[l.seq].len() - l.r_en }));
    for l in &loci {
        let a = &al[l.best];
        // the locus CDS: the best allele's CDS intervals projected onto the assembly
        let mut cds = vec![];
        let mut ok = true;
        for &(x, y) in &a.cds {
            match (project(&l.hit, x), project(&l.hit, y)) {
                (Some(p), Some(q)) if p <= q => cds.extend_from_slice(&seqs[l.seq][p..q]),
                _ => ok = false,
            }
        }
        let (n, strand) = names[l.seq].split_once('\t').unwrap();
        let len = seqs[l.seq].len();
        let (st, en) = if strand == "+" { (l.r_st, l.r_en) } else { (len - l.r_en, len - l.r_st) };
        let prot = translate(&cds);
        let (same_cds, dist, nearest) = match by_cds.get(&cds) {
            Some(v) => (v.iter().map(|&i| al[i].name.clone()).collect::<Vec<_>>(), 0, String::new()),
            None => {
                let mut best = (u32::MAX, vec![]);
                for (s, v) in &cds_list {
                    if let Some(d) = band_ed(&cds, s, 40) {
                        if d < best.0 {
                            best = (d, v.to_vec());
                        } else if d == best.0 {
                            best.1.extend(v.iter());
                        }
                    }
                }
                let mut nn: Vec<String> = best.1.iter().map(|&i| al[i].name.clone()).collect();
                nn.sort();
                (vec![], best.0, nn.join(","))
            }
        };
        let same_prot: Vec<String> = {
            let mut v: Vec<String> = by_prot.get(&prot).map(|v| v.iter().map(|&i| kirdb::field(&al[i].name, 1)).collect()).unwrap_or_default();
            v.sort();
            v.dedup();
            v
        };
        let gene = if let Some(x) = same_cds.first() { x.split('*').next().unwrap().to_string() } else { nearest.split('*').next().unwrap_or("").to_string() };
        let mut sc = same_cds.clone();
        sc.sort();
        writeln!(
            o,
            "{sample}\t{hap}\t{n}\t{}\t{en}\t{strand}\t{gene}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            st + 1,
            a.name,
            l.nm,
            l.alen,
            if ok { "ok" } else { "partial" },
            if sc.is_empty() { "-".into() } else { sc.join(",") },
            if sc.is_empty() { dist.to_string() } else { "0".into() },
            if nearest.is_empty() { "-".into() } else { nearest },
            if same_prot.is_empty() { "-".into() } else { same_prot.join(",") }
        )
        .unwrap();
    }
}

