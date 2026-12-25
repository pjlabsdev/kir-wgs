//! Reads x sequences matrix of summed mate semi-global edit distances; 999 = mate without
//! alignment. `raw` is taken over unchanged from hla-wgs (src/kern.rs, main 1954283).
use rayon::prelude::*;

const K: usize = 15;
const STEP: usize = 3; // query k-mer sampling step
const BAND: usize = 24; // extra text on each side of the anchored window (indel room)
const NOHIT: u16 = 999;
pub const MAXED: u32 = 20; // per-mate cost above this counts as not aligned (HLAKERN_MAXED=20 in v16)

fn code(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            0 => 3,
            1 => 2,
            2 => 1,
            3 => 0,
            x => x,
        })
        .collect()
}

fn kmer_at(s: &[u8], i: usize) -> Option<u64> {
    let mut v: u64 = 0;
    for &c in &s[i..i + K] {
        if c > 3 {
            return None;
        }
        v = (v << 2) | c as u64;
    }
    Some(v)
}

struct Target {
    seq: Vec<u8>,
}

/// one k-mer index over all targets: sorted (kmer, target, pos); k-mers occurring more than
/// 8 times within one target are dropped (repeats)
struct Index {
    /// k-mer -> range in hits
    at: ahash::AHashMap<u64, (u32, u32)>,
    hits: Vec<(u32, u32)>,
}

impl Index {
    fn new(targets: &[Target]) -> Self {
        let maxlen = targets.iter().map(|t| t.seq.len()).max().unwrap_or(0);
        if targets.len() >= 1 << TBITS || maxlen >= 1 << PBITS {
            return Self::new_tuples(targets);
        }
        // (k-mer, target, position) packed into one u64 that sorts in the same order as the tuple
        let mut all: Vec<u64> = Vec::with_capacity(targets.iter().map(|t| t.seq.len()).sum());
        let mask = (1u64 << (2 * K)) - 1;
        for (ti, t) in targets.iter().enumerate() {
            let (mut v, mut l) = (0u64, 0usize);
            for (i, &c) in t.seq.iter().enumerate() {
                if c > 3 {
                    l = 0;
                    continue;
                }
                v = ((v << 2) | c as u64) & mask;
                l += 1;
                if l >= K {
                    all.push(v << (TBITS + PBITS) | (ti as u64) << PBITS | (i + 1 - K) as u64);
                }
            }
        }
        radix_sort(&mut all);
        // k-mers occurring more than 8 times within one target are dropped: (k-mer, target) runs
        let pm = (1u64 << PBITS) - 1;
        let mut hits: Vec<(u32, u32)> = Vec::with_capacity(all.len());
        let mut at = ahash::AHashMap::with_capacity(all.len() / 2 + 1);
        let mut a = 0;
        while a < all.len() {
            let k = all[a] >> (TBITS + PBITS);
            let st = hits.len();
            let mut b = a;
            while b < all.len() && all[b] >> (TBITS + PBITS) == k {
                let kt = all[b] >> PBITS;
                let mut c = b;
                while c < all.len() && all[c] >> PBITS == kt {
                    c += 1;
                }
                if c - b <= 8 {
                    let t = (kt & ((1u64 << TBITS) - 1)) as u32;
                    hits.extend(all[b..c].iter().map(|&x| (t, (x & pm) as u32)));
                }
                b = c;
            }
            if hits.len() > st {
                at.insert(k, (st as u32, (hits.len() - st) as u32));
            }
            a = b;
        }
        Index { at, hits }
    }

    /// the same with tuples, for more than 4095 targets or targets of 4 Mb and more
    fn new_tuples(targets: &[Target]) -> Self {
        let mut all: Vec<(u64, u32, u32)> = targets
            .par_iter()
            .enumerate()
            .flat_map_iter(|(ti, t)| {
                let mut v: Vec<(u64, u32, u32)> = vec![];
                if t.seq.len() >= K {
                    for i in 0..=t.seq.len() - K {
                        if let Some(k) = kmer_at(&t.seq, i) {
                            v.push((k, ti as u32, i as u32));
                        }
                    }
                }
                v.sort_unstable();
                let mut out = vec![];
                let mut a = 0;
                while a < v.len() {
                    let mut b = a;
                    while b < v.len() && v[b].0 == v[a].0 {
                        b += 1;
                    }
                    if b - a <= 8 {
                        out.extend_from_slice(&v[a..b]);
                    }
                    a = b;
                }
                out.into_iter()
            })
            .collect();
        all.par_sort_unstable();
        let mut at = ahash::AHashMap::with_capacity(all.len() / 2 + 1);
        let mut a = 0;
        while a < all.len() {
            let mut b = a + 1;
            while b < all.len() && all[b].0 == all[a].0 {
                b += 1;
            }
            at.insert(all[a].0, (a as u32, (b - a) as u32));
            a = b;
        }
        Index { at, hits: all.iter().map(|x| (x.1, x.2)).collect() }
    }
    fn get(&self, k: u64) -> &[(u32, u32)] {
        match self.at.get(&k) {
            Some(&(a, n)) => &self.hits[a as usize..(a + n) as usize],
            None => &[],
        }
    }
}

const TBITS: u32 = 12;
const PBITS: u32 = 64 - 2 * K as u32 - TBITS;

/// LSD radix sort of u64 values, 16 bits per pass (small inputs: comparison sort)
fn radix_sort(v: &mut Vec<u64>) {
    if v.len() < 1 << 14 {
        v.sort_unstable();
        return;
    }
    let mut tmp = vec![0u64; v.len()];
    let mut cnt = vec![0usize; 1 << 16];
    for pass in 0..4 {
        let sh = pass * 16;
        cnt.iter_mut().for_each(|c| *c = 0);
        for &x in v.iter() {
            cnt[(x >> sh & 0xffff) as usize] += 1;
        }
        let mut sum = 0;
        for c in cnt.iter_mut() {
            let n = *c;
            *c = sum;
            sum += n;
        }
        for &x in v.iter() {
            let d = (x >> sh & 0xffff) as usize;
            tmp[cnt[d]] = x;
            cnt[d] += 1;
        }
        std::mem::swap(v, &mut tmp);
    }
}

/// per target: up to two best (strand, diagonal) anchors for one mate
fn anchors(idx: &Index, nt: usize, fw: &[u8], rc: &[u8]) -> Vec<Vec<(u8, i64)>> {
    // votes as (target, strand, diagonal bucket), grouped by target with a counting sort
    let mut h: Vec<(u32, u8, i64)> = vec![];
    for (st, q) in [fw, rc].iter().enumerate() {
        if q.len() < K {
            continue;
        }
        let mut i = 0;
        while i + K <= q.len() {
            if let Some(k) = kmer_at(q, i) {
                for &(t, p) in idx.get(k) {
                    h.push((t, st as u8, (p as i64 - i as i64).div_euclid(8)));
                }
            }
            i += STEP;
        }
    }
    let mut start = vec![0u32; nt + 1];
    for x in &h {
        start[x.0 as usize + 1] += 1;
    }
    for t in 0..nt {
        start[t + 1] += start[t];
    }
    let mut fill = start.clone();
    let mut g: Vec<(u8, i64)> = vec![(0, 0); h.len()];
    for x in &h {
        let f = &mut fill[x.0 as usize];
        g[*f as usize] = (x.1, x.2);
        *f += 1;
    }
    let mut out: Vec<Vec<(u8, i64)>> = vec![vec![]; nt];
    let mut cnt: Vec<(u32, u8, i64)> = vec![];
    for t in 0..nt {
        let v = &mut g[start[t] as usize..start[t + 1] as usize];
        if v.is_empty() {
            continue;
        }
        v.sort_unstable();
        cnt.clear();
        let mut a = 0;
        while a < v.len() {
            let mut b = a;
            while b < v.len() && v[b] == v[a] {
                b += 1;
            }
            cnt.push(((b - a) as u32, v[a].0, v[a].1));
            a = b;
        }
        // top two diagonals per strand (as many votes first, then lower diagonal)
        cnt.sort_by(|x, y| x.1.cmp(&y.1).then(y.0.cmp(&x.0)).then(x.2.cmp(&y.2)));
        let mut sel = vec![];
        for st in 0..2u8 {
            sel.extend(cnt.iter().filter(|c| c.1 == st).take(2).map(|c| (c.1, c.2 * 8)));
        }
        out[t] = sel;
    }
    out
}

/// Myers/Hyyro bit-parallel semi-global edit distance (myers_peq with the pattern's peq_of): pattern q fully aligned,
/// free start/end in text. Text symbol 4 (N / padding) matches everything.
/// match vectors of a pattern per text symbol 0..4; padding rows (beyond m) match everything
fn peq_of(q: &[u8]) -> Vec<[u64; 5]> {
    let m = q.len();
    let w = (m + 63) / 64;
    let mut peq = vec![[0u64; 5]; w];
    for b in 0..w {
        for c in 0..5u8 {
            let mut v = 0u64;
            for r in 0..64 {
                let i = b * 64 + r;
                if i >= m || c == 4 || q[i] == c || q[i] > 3 {
                    v |= 1u64 << r;
                }
            }
            peq[b][c as usize] = v;
        }
    }
    peq
}

fn myers_peq(peq: &[[u64; 5]], m: usize, text: &[u8]) -> u32 {
    let w = peq.len();
    let mut pv = vec![!0u64; w];
    let mut mv = vec![0u64; w];
    let mut score: i64 = m as i64; // score at row m (bit (m-1)%64 of the last block)
    let mut best = score;
    let lastbit = ((m - 1) % 64) as u32;
    for &tc in text {
        let c = if tc > 3 { 4 } else { tc as usize };
        let mut hin: i64 = 0; // free start in text: top row is 0
        let mut dlast: i64 = 0;
        for b in 0..w {
            let mut eq = peq[b][c];
            let p = pv[b];
            let mm = mv[b];
            let xv = eq | mm;
            if hin < 0 {
                eq |= 1;
            }
            let xh = (((eq & p).wrapping_add(p)) ^ p) | eq;
            let mut ph = mm | !(xh | p);
            let mut mh = p & xh;
            let mut hout = 0i64;
            if ph >> 63 == 1 {
                hout = 1;
            }
            if mh >> 63 == 1 {
                hout = -1;
            }
            if b == w - 1 {
                dlast = ((ph >> lastbit) & 1) as i64 - ((mh >> lastbit) & 1) as i64;
            }
            ph <<= 1;
            mh <<= 1;
            if hin < 0 {
                mh |= 1;
            } else if hin > 0 {
                ph |= 1;
            }
            pv[b] = mh | !(xv | ph);
            mv[b] = ph & xv;
            hin = hout;
        }
        score += dlast;
        if score < best {
            best = score;
        }
    }
    best as u32
}

/// best cost of one mate against one target given its anchors; windows already scored for
/// this mate are reused (alleles of one gene share most windows)
fn mate_cost(
    t: &Target,
    q: [&[u8]; 2],
    peq: &[Vec<[u64; 5]>; 2],
    anc: &[(u8, i64)],
    cache: &mut ahash::AHashMap<(u8, Vec<u8>), u32>,
    win: &mut Vec<u8>,
) -> u16 {
    let mut best: Option<u32> = None;
    let l = t.seq.len() as i64;
    for &(st, d) in anc {
        let qq = q[st as usize];
        let s = d - BAND as i64;
        let e = d + qq.len() as i64 + BAND as i64 + 8;
        // text window; positions outside the target are wildcards (free overhang)
        win.clear();
        if s >= 0 && e <= l {
            win.extend_from_slice(&t.seq[s as usize..e as usize]);
        } else {
            for p in s..e {
                win.push(if p < 0 || p >= l { 4 } else { t.seq[p as usize] });
            }
        }
        let key = (st, std::mem::take(win));
        let c = match cache.get(&key) {
            Some(&c) => {
                *win = key.1;
                c
            }
            None => {
                let c = myers_peq(&peq[st as usize], qq.len(), &key.1);
                cache.insert(key, c);
                c
            }
        };
        if best.map_or(true, |b| c < b) {
            best = Some(c);
        }
    }
    match best {
        Some(c) if c <= MAXED => c.min(NOHIT as u32 - 1) as u16,
        _ => NOHIT,
    }
}


/// raw matrix (row-major, reads x seqs), exactly as hlakern wrote it
pub fn raw(reads: &[[&[u8]; 2]], seqs: &[&[u8]]) -> Vec<u16> {
    let targets: Vec<Target> = seqs.iter().map(|s| Target { seq: s.iter().map(|&c| code(c)).collect() }).collect();
    let idx = Index::new(&targets);
    let nt = targets.len();
    let rows: Vec<Vec<u16>> = reads
        .par_iter()
        .map(|mates| {
            let mut row = vec![0u16; nt];
            for m in mates.iter() {
                if m.is_empty() {
                    continue;
                }
                let m: Vec<u8> = m.iter().map(|&c| code(c)).collect();
                let rc = revcomp(&m);
                let anc = anchors(&idx, nt, &m, &rc);
                let peq = [peq_of(&m), peq_of(&rc)];
                let mut cache: ahash::AHashMap<(u8, Vec<u8>), u32> = ahash::AHashMap::new();
                let mut win = vec![];
                for (j, t) in targets.iter().enumerate() {
                    let c = mate_cost(t, [m.as_slice(), rc.as_slice()], &peq, &anc[j], &mut cache, &mut win);
                    row[j] = row[j].saturating_add(c);
                }
            }
            row
        })
        .collect();
    rows.concat()
}

/// distinct pieces of the targets. Alleles of one gene share most of their sequence, so every target is
/// cut where a k-mer of its own content says so (the same places in every allele), and a piece with
/// `flank` bases around it is stored once, with the targets that have it.
struct Pieces {
    /// text with flanks (4 beyond the target)
    text: Vec<Vec<u8>>,
    targets: Vec<Vec<u32>>,
    /// k-mer -> range in hits; hits: (piece, position of the k-mer in the text)
    at: ahash::AHashMap<u64, (u32, u32)>,
    hits: Vec<(u32, u32)>,
}

const CUT: u64 = 256; // mean length of a piece

impl Pieces {
    fn new(seqs: &[Vec<u8>], flank: usize) -> Self {
        let mask = (1u64 << (2 * K)) - 1;
        // pieces of every target as (start, end) of the k-mer starts they own; runs of N own none
        let cuts: Vec<Vec<(usize, usize)>> = seqs
            .par_iter()
            .map(|s| {
                let (mut v, mut l, mut st, mut out) = (0u64, 0usize, None, vec![]);
                for (i, &c) in s.iter().enumerate() {
                    if c > 3 {
                        l = 0;
                        if let Some(a) = st.take() {
                            out.push((a, i + 1 - K));
                        }
                        continue;
                    }
                    v = ((v << 2) | c as u64) & mask;
                    l += 1;
                    if l >= K {
                        let p = i + 1 - K;
                        match st {
                            None => st = Some(p),
                            Some(a) if (v.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) % CUT == 0 => {
                                out.push((a, p));
                                st = Some(p);
                            }
                            _ => {}
                        }
                    }
                }
                if let Some(a) = st {
                    out.push((a, s.len() + 1 - K));
                }
                out
            })
            .collect();
        let (mut text, mut targets, mut owns): (Vec<Vec<u8>>, Vec<Vec<u32>>, Vec<usize>) = (vec![], vec![], vec![]);
        let mut seen: ahash::AHashMap<Vec<u8>, u32> = ahash::AHashMap::new();
        for (t, c) in cuts.iter().enumerate() {
            let s = &seqs[t];
            for &(a, b) in c {
                let get = |p: i64| if p < 0 || p >= s.len() as i64 { 4 } else { s[p as usize] };
                let x: Vec<u8> = (a as i64 - flank as i64..(b + K - 1 + flank) as i64).map(get).collect();
                let id = *seen.entry(x).or_insert_with_key(|x| {
                    text.push(x.clone());
                    targets.push(vec![]);
                    owns.push(b - a);
                    text.len() as u32 - 1
                });
                if targets[id as usize].last() != Some(&(t as u32)) {
                    targets[id as usize].push(t as u32);
                }
            }
        }
        let mut all: Vec<(u64, u32, u32)> = vec![];
        for (i, x) in text.iter().enumerate() {
            let mut v: Vec<(u64, u32, u32)> = (flank..flank + owns[i]).filter_map(|p| Some((kmer_at(x, p)?, i as u32, p as u32))).collect();
            v.sort_unstable();
            // a k-mer more than twice in one piece is a repeat
            for r in v.chunk_by(|a, b| a.0 == b.0) {
                if r.len() <= 2 {
                    all.extend_from_slice(r);
                }
            }
        }
        all.par_sort_unstable();
        let mut at = ahash::AHashMap::with_capacity(all.len() / 4 + 1);
        let mut n = 0u32;
        for r in all.chunk_by(|a, b| a.0 == b.0) {
            at.insert(r[0].0, (n, r.len() as u32));
            n += r.len() as u32;
        }
        Pieces { text, targets, at, hits: all.iter().map(|x| (x.1, x.2)).collect() }
    }
}

const SIDE: usize = 32; // text on each side of the window (indel room)

/// symbol behind the end of a shorter text of a batch: matches nothing, so no alignment gets better by it
/// (D(i, j + 1) = D(i, j) + 1 at best)
const PAD: u8 = 5;
const LANES: usize = 4;

/// match vectors as in peq_of, by symbol, with an empty row for PAD
fn peq_flat(q: &[u8], w: usize, peq: &mut Vec<[u64; 8]>) {
    peq.clear();
    peq.resize(w, [0; 8]);
    for (i, &c) in q.iter().enumerate() {
        let (b, bit) = (i / 64, 1u64 << (i % 64));
        if c > 3 {
            peq[b][..4].iter_mut().for_each(|v| *v |= bit);
        } else {
            peq[b][c as usize] |= bit;
        }
    }
    for i in q.len()..64 * w {
        peq[w - 1][..4].iter_mut().for_each(|v| *v |= 1 << (i % 64));
    }
    peq.iter_mut().for_each(|v| v[4] = !0);
}

/// myers_peq for LANES texts at once, W words per column. The carries between the words are kept as
/// bits, so that the lanes have no branches and the loop vectorises.
#[inline(always)]
fn myers_lanes<const W: usize>(peq: &[[u64; 8]], m: usize, text: &[[u8; LANES]]) -> [u32; LANES] {
    let peq: &[[u64; 8]; W] = peq.try_into().unwrap();
    let mut pv = [[!0u64; LANES]; W];
    let mut mv = [[0u64; LANES]; W];
    let mut score = [m as i64; LANES];
    let mut best = score;
    let last = (m - 1) % 64;
    for t in text {
        let mut up = [0u64; LANES];
        let mut down = [0u64; LANES];
        for b in 0..W {
            let mut eq = [0u64; LANES];
            for l in 0..LANES {
                eq[l] = peq[b][(t[l] & 7) as usize];
            }
            let (p, n) = (&mut pv[b], &mut mv[b]);
            for l in 0..LANES {
                let xv = eq[l] | n[l];
                let e = eq[l] | down[l];
                let xh = ((e & p[l]).wrapping_add(p[l]) ^ p[l]) | e;
                let ph = n[l] | !(xh | p[l]);
                let mh = p[l] & xh;
                if b == W - 1 {
                    score[l] += ((ph >> last) & 1) as i64 - ((mh >> last) & 1) as i64;
                }
                let (u, d) = (ph >> 63, mh >> 63);
                let ph = (ph << 1) | up[l];
                let mh = (mh << 1) | down[l];
                p[l] = mh | !(xv | ph);
                n[l] = ph & xv;
                (up[l], down[l]) = (u, d);
            }
        }
        for l in 0..LANES {
            best[l] = if score[l] < best[l] { score[l] } else { best[l] };
        }
    }
    best.map(|x| x as u32)
}

/// costs of a pattern against many texts, as from myers_peq
fn costs(q: &[u8], peq: &mut Vec<[u64; 8]>, texts: &[&[u8]], lanes: &mut Vec<[u8; LANES]>, out: &mut Vec<u32>) {
    let w = q.len().div_ceil(64);
    out.clear();
    if w > 4 {
        let peq = peq_of(q);
        out.extend(texts.iter().map(|t| myers_peq(&peq, q.len(), t)));
        return;
    }
    peq_flat(q, w, peq);
    for ch in texts.chunks(LANES) {
        lanes.clear();
        lanes.resize(ch.iter().map(|t| t.len()).max().unwrap_or(0), [PAD; LANES]);
        for (l, t) in ch.iter().enumerate() {
            for (x, &c) in lanes.iter_mut().zip(*t) {
                x[l] = c;
            }
        }
        let r = gc_sys::with_avx2(
            #[inline(always)]
            || match w {
                1 => myers_lanes::<1>(peq, q.len(), lanes),
                2 => myers_lanes::<2>(peq, q.len(), lanes),
                3 => myers_lanes::<3>(peq, q.len(), lanes),
                _ => myers_lanes::<4>(peq, q.len(), lanes),
            },
        );
        out.extend_from_slice(&r[..ch.len()]);
    }
}

/// work space of one thread for `pieces`
#[derive(Default)]
struct Work<'a> {
    /// per piece and strand: first diagonal seen and the k-mers on it
    first: Vec<(i32, u32)>,
    /// pieces with a k-mer, and the k-mers on other diagonals
    seen: Vec<u32>,
    more: Vec<(u32, i32)>,
    texts: Vec<&'a [u8]>,
    /// (piece, text)
    uses: Vec<(u32, u32)>,
    known: ahash::AHashMap<&'a [u8], u32>,
    peq: Vec<[u64; 8]>,
    lanes: Vec<[u8; LANES]>,
    cost: Vec<u32>,
    best: Vec<u16>,
}

/// the matrix of `raw` over the distinct pieces of the targets
pub fn pieces(reads: &[[&[u8]; 2]], seqs: &[&[u8]]) -> Vec<u16> {
    let seqs: Vec<Vec<u8>> = seqs.par_iter().map(|s| s.iter().map(|&c| code(c)).collect()).collect();
    let nt = seqs.len();
    let longest = reads.iter().flat_map(|m| m.iter().map(|x| x.len())).max().unwrap_or(0);
    let px = Pieces::new(&seqs, longest + SIDE);
    let mut out = vec![0u16; reads.len() * nt];
    let fresh = || Work { first: vec![(0, 0); px.text.len()], ..Default::default() };
    out.par_chunks_mut(nt.max(1)).zip(reads.par_iter()).for_each_init(fresh, |w, (row, mates)| {
        for m in mates.iter() {
            if m.is_empty() {
                continue;
            }
            let m: Vec<u8> = m.iter().map(|&c| code(c)).collect();
            let rc = revcomp(&m);
            w.best.clear();
            w.best.resize(nt, NOHIT);
            for q in [m.as_slice(), rc.as_slice()] {
                w.seen.clear();
                w.more.clear();
                let mut i = 0;
                while i + K <= q.len() {
                    if let Some(&(a, n)) = kmer_at(q, i).and_then(|k| px.at.get(&k)) {
                        for &(p, x) in &px.hits[a as usize..(a + n) as usize] {
                            let d = x as i32 - i as i32;
                            let f = &mut w.first[p as usize];
                            if f.1 == 0 {
                                *f = (d, 1);
                                w.seen.push(p);
                            } else if f.0 == d {
                                f.1 += 1;
                            } else {
                                w.more.push((p, d));
                            }
                        }
                    }
                    i += STEP;
                }
                if w.seen.is_empty() {
                    continue;
                }
                w.uses.clear();
                w.texts.clear();
                w.known.clear();
                let mut add = |p: u32, d: i32| {
                    let x = &px.text[p as usize];
                    let t = &x[(d - SIDE as i32).max(0) as usize..((d + (m.len() + SIDE) as i32) as usize).min(x.len())];
                    let id = *w.known.entry(t).or_insert_with(|| {
                        w.texts.push(t);
                        w.texts.len() as u32 - 1
                    });
                    w.uses.push((p, id));
                };
                // the two diagonals with most k-mers, SIDE / 2 or more apart; most pieces have only one
                w.more.sort_unstable();
                for g in w.more.chunk_by(|a, b| a.0 == b.0) {
                    let f = &mut w.first[g[0].0 as usize];
                    let mut d: Vec<(usize, i32)> = g.chunk_by(|a, b| a.1 == b.1).map(|x| (x.len(), x[0].1)).collect();
                    d.push((f.1 as usize, f.0));
                    f.1 = 0;
                    d.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
                    add(g[0].0, d[0].1);
                    if let Some(x) = d.iter().find(|x| (x.1 - d[0].1).unsigned_abs() as usize >= SIDE / 2) {
                        add(g[0].0, x.1);
                    }
                }
                for &p in &w.seen {
                    let f = std::mem::take(&mut w.first[p as usize]);
                    if f.1 > 0 {
                        add(p, f.0);
                    }
                }
                costs(q, &mut w.peq, &w.texts, &mut w.lanes, &mut w.cost);
                for &(p, x) in &w.uses {
                    let c = w.cost[x as usize];
                    if c <= MAXED {
                        for &t in &px.targets[p as usize] {
                            let b = &mut w.best[t as usize];
                            *b = (*b).min(c as u16);
                        }
                    }
                }
            }
            for (r, b) in row.iter_mut().zip(&w.best) {
                *r = r.saturating_add(*b);
            }
        }
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the packed radix index equals the tuple index (same k-mers, same hits in the same order)
    #[test]
    fn packed_index_equals_tuple_index() {
        let mut x: u64 = 7;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for case in 0..20 {
            let nt = 1 + (rnd() % 40) as usize;
            let base: Vec<u8> = (0..2000 + case * 300).map(|_| (rnd() % 4) as u8).collect();
            let targets: Vec<Target> = (0..nt)
                .map(|_| {
                    let mut s = base.clone();
                    for _ in 0..(rnd() % 30) {
                        let i = (rnd() as usize) % s.len();
                        s[i] = (rnd() % 5) as u8;
                    }
                    // a repeat so that the more-than-8 filter is used
                    let r: Vec<u8> = s[100..115].to_vec();
                    for _ in 0..(rnd() % 12) {
                        s.extend_from_slice(&r);
                    }
                    Target { seq: s }
                })
                .collect();
            let a = Index::new(&targets);
            let b = Index::new_tuples(&targets);
            assert_eq!(a.at.len(), b.at.len());
            for (k, _) in b.at.iter() {
                assert_eq!(a.get(*k), b.get(*k));
            }
        }
    }

    /// several texts at once cost what each costs alone: all lengths of read and text, unknown bases on
    /// both sides, more and fewer texts than lanes
    #[test]
    fn lanes_equal_single_texts() {
        let mut x: u64 = 23;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let (mut peq, mut lanes, mut got) = (vec![], vec![], vec![]);
        for case in 0..400usize {
            let m = 1 + (rnd() as usize) % 300;
            let q: Vec<u8> = (0..m).map(|_| if rnd() % 80 == 0 { 4 } else { (rnd() % 4) as u8 }).collect();
            let texts: Vec<Vec<u8>> = (0..case % 11)
                .map(|_| {
                    let mut t: Vec<u8> = (0..rnd() % 40).map(|_| (rnd() % 4) as u8).collect();
                    t.extend_from_slice(&q);
                    for _ in 0..rnd() % 20 {
                        let i = (rnd() as usize) % t.len();
                        match rnd() % 3 {
                            0 if t.len() > 1 => { t.remove(i); }
                            1 => t.insert(i, (rnd() % 5) as u8),
                            _ => t[i] = (rnd() % 5) as u8,
                        }
                    }
                    t.truncate(1 + (rnd() as usize) % (t.len() + 60));
                    t.extend((0..rnd() % 40).map(|_| (rnd() % 5) as u8));
                    t
                })
                .collect();
            let v: Vec<&[u8]> = texts.iter().map(|t| t.as_slice()).collect();
            costs(&q, &mut peq, &v, &mut lanes, &mut got);
            let one = peq_of(&q);
            assert_eq!(got, v.iter().map(|t| myers_peq(&one, m, t)).collect::<Vec<_>>(), "read of {m}");
        }
    }

    /// over distinct pieces no cost is higher than over whole sequences, and a read with few errors
    /// from one of the sequences has the same cost
    #[test]
    fn pieces_equal_whole_sequences() {
        let mut x: u64 = 11;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let base: Vec<u8> = (0..6000).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
        let mut seqs: Vec<Vec<u8>> = vec![];
        for k in 0..12 {
            let mut s = base.clone();
            for _ in 0..30 {
                let p = (rnd() % 5900) as usize;
                s[p] = b"ACGT"[(rnd() % 4) as usize];
            }
            s.drain(1000 + 50 * k..1000 + 53 * k);
            if k % 4 == 3 {
                for b in s[2000..3500].iter_mut() {
                    *b = b'N';
                }
            }
            seqs.push(s);
        }
        let mut reads: Vec<[Vec<u8>; 2]> = vec![];
        for _ in 0..300 {
            let s = &seqs[(rnd() % 12) as usize];
            let p = (rnd() as usize) % (s.len() - 450);
            let mut a = s[p..p + 150].to_vec();
            for _ in 0..rnd() % 4 {
                let q = (rnd() % 150) as usize;
                a[q] = b"ACGT"[(rnd() % 4) as usize];
            }
            let b: Vec<u8> = s[p + 300..p + 450].iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => *x }).collect();
            if !a.contains(&b'N') && !b.contains(&b'N') {
                reads.push([a, b]);
            }
        }
        let r: Vec<[&[u8]; 2]> = reads.iter().map(|x| [x[0].as_slice(), x[1].as_slice()]).collect();
        let t: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (old, new) = (raw(&r, &t), pieces(&r, &t));
        assert!(old.len() == new.len() && r.len() > 200);
        let higher = old.iter().zip(&new).filter(|(a, b)| b > a).count();
        let differ = old.iter().zip(&new).filter(|(a, b)| a != b).count();
        assert!(higher == 0 && differ * 200 < old.len(), "{higher} higher, {differ} of {} differ", old.len());
    }
}
