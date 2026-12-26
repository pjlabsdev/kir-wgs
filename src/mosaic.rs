//! Introns as a mosaic. The coding sequence of a copy is one of the known ones, but its introns are
//! often pieced together from several known gene copies (recombination, gene conversion), and no
//! entry has this combination: the true allele then loses against a wrong one with fitting introns
//! (57 of 88 wrong known alleles on 223 samples). So a copy is a coding sequence plus a path through
//! the introns of all entries of its gene, and every switch of the path costs a fixed amount.
use crate::db::Db;
use crate::reads::Pair;
use rayon::prelude::*;

/// positions of the exons, to bring places on different entries into one coordinate
pub struct Places {
    /// per candidate: (start of the exon in the entry, start in the reference entry)
    anchors: Vec<Vec<(i64, i64)>>,
    end: usize,
}

impl Places {
    pub fn new(db: &Db, cand: &[usize], seqs: &[Vec<u8>]) -> Self {
        let ex = |a: usize| -> Vec<(u32, i64)> {
            let a = &db.alleles[a];
            let (e, f) = match &a.alt {
                Some(x) => (&x.exons, &x.filled),
                None => (&a.exons, &a.filled),
            };
            let st = e.iter().chain(f.iter()).map(|x| x.1).min().unwrap_or(0).saturating_sub(crate::typing::BODY_PAD);
            let mut v: Vec<(u32, i64)> = e.iter().chain(f.iter()).map(|x| (x.0, (x.1 - st) as i64)).collect();
            v.sort_unstable();
            v
        };
        let r = cand.iter().copied().max_by_key(|&a| (db.alleles[a].genomic, ex(a).len(), seqs[a].len(), std::cmp::Reverse(a)));
        let end = r.map_or(0, |a| seqs[a].len());
        let r = r.map(ex).unwrap_or_default();
        let anchors = cand.iter().map(|&a| ex(a).iter().filter_map(|x| Some((x.1, r.iter().find(|y| y.0 == x.0)?.1))).collect()).collect();
        Places { anchors, end }
    }

    /// length of the reference entry
    pub fn end(&self) -> f64 {
        self.end as f64
    }

    /// middle of the pair on candidate j with sequence s, in reference coordinates
    pub fn of(&self, s: &[u8], j: usize, p: &Pair) -> f64 {
        let mut at: Vec<i64> = vec![];
        for m in &p.seq {
            let rc: Vec<u8> = m.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N' }).collect();
            'mate: for q in [m, &rc] {
                for i in (0..q.len().saturating_sub(30)).step_by(15) {
                    if let Some(x) = memchr::memmem::find(s, &q[i..i + 31]) {
                        at.push(x as i64 + q.len() as i64 / 2 - i as i64);
                        break 'mate;
                    }
                }
            }
        }
        if at.is_empty() {
            return -1.0;
        }
        let x = at.iter().sum::<i64>() / at.len() as i64;
        match self.anchors[j].iter().min_by_key(|a| (a.0 - x).abs()) {
            Some(a) => (x - a.0 + a.1) as f64,
            None => x as f64,
        }
    }
}

/// one copy number group: its pairs and candidates
pub struct Group<'a> {
    pub db: &'a Db,
    pub cand: &'a [usize],
    /// the pairs of the group, as numbers of all pairs
    pub pairs: &'a [usize],
    /// probability of every pair from the exon edits, per candidate
    pub exon: Vec<Vec<f64>>,
    /// the same from the edits outside the exons
    pub intron: Vec<Vec<f64>>,
    pub place: Vec<f64>,
    /// length of every candidate
    pub len: Vec<usize>,
    pub prior: Vec<f64>,
    /// cost of one switch, as log-likelihood
    pub switch: f64,
}

/// one copy: its class (coding sequence), the intron factor of every pair on its path, switches
#[derive(Clone)]
pub struct Hap {
    class: usize,
    q: Vec<f64>,
    cost: f64,
}

/// a group with its classes and backgrounds
pub struct Ready<'a> {
    g: Group<'a>,
    /// candidates of every class (same coding sequence); the first stands for its exons
    of: Vec<Vec<usize>>,
    class: Vec<usize>,
    /// one candidate per distinct set of introns, and the classes it was seen with
    bg: Vec<usize>,
    member: Vec<Vec<usize>>,
    /// pairs in the order of their places
    ord: Vec<usize>,
    /// per place: the distinct intron factors there
    vals: Vec<Vec<f64>>,
    blocks: Vec<Block>,
}

/// BLOCK places in a row: there the many backgrounds are only a few different ones (about 25 of
/// 450 in 32 places), so a path is searched among those (10 times faster, same result)
struct Block {
    /// first and last place
    at: (usize, usize),
    /// which pattern every background has
    pat: Vec<u16>,
    /// background that stands for a pattern
    rep: Vec<usize>,
    /// per place and pattern: which of the intron factors
    which: Vec<u8>,
}

const BLOCK: usize = 32;

const CLASSES: usize = 40;
const COMBOS: usize = 8;
/// the same for two genes at once
const CROSS: usize = 24;
/// classes in the search for crossed paths
const CROSSED: usize = 30;
/// how many times more often a coding sequence must be on known haplotypes than a rare one
const RARE: usize = 5;
/// pairs tried from scratch for the certainty
const FRESH: usize = 10;
/// what new paths can gain for another coding sequence, at most, to be tried at all
const SETTLE: f64 = 15.0;
/// pairs two genes must share to be searched together
const SHARED: usize = 20;
/// sets of copies searched at the same time
const AHEAD: usize = 8;

impl<'a> Ready<'a> {
    pub fn new(g: Group<'a>) -> Self {
        let mut ord: Vec<usize> = (0..g.pairs.len()).collect();
        ord.sort_by(|&a, &b| g.place[a].partial_cmp(&g.place[b]).unwrap().then(a.cmp(&b)));
        let mut at: ahash::AHashMap<&str, usize> = Default::default();
        let mut of: Vec<Vec<usize>> = vec![];
        let mut class: Vec<usize> = vec![];
        for (j, &a) in g.cand.iter().enumerate() {
            let c = *at.entry(g.db.alleles[a].cds.as_str()).or_insert_with(|| {
                of.push(vec![]);
                of.len() - 1
            });
            of[c].push(j);
            class.push(c);
        }
        // the longest entry of a class stands for it: a short one gives every pair more weight
        // (typing divides by the length), and has no place for pairs beyond its end
        for v in of.iter_mut() {
            let i = (0..v.len()).max_by_key(|&i| (g.db.alleles[g.cand[v[i]]].genomic, g.len[v[i]], std::cmp::Reverse(i))).unwrap();
            v.swap(0, i);
        }
        let mut seen: ahash::AHashMap<Vec<u64>, usize> = Default::default();
        let mut bg: Vec<usize> = vec![];
        let mut member: Vec<Vec<usize>> = vec![];
        for j in 0..g.cand.len() {
            let k: Vec<u64> = g.intron[j].iter().map(|v| v.to_bits()).collect();
            let b = *seen.entry(k).or_insert_with(|| {
                bg.push(j);
                member.push(vec![]);
                bg.len() - 1
            });
            if g.db.alleles[g.cand[j]].genomic && !member[b].contains(&class[j]) {
                member[b].push(class[j]);
            }
        }
        let mut vals: Vec<Vec<f64>> = vec![];
        let mut which: Vec<u8> = vec![];
        for &k in &ord {
            let mut v: Vec<f64> = vec![];
            for &b in &bg {
                let x = g.intron[b][k];
                let i = v.iter().position(|&y| y == x).unwrap_or_else(|| {
                    if v.len() < 256 { v.push(x) }
                    v.len() - 1
                });
                which.push(i as u8);
            }
            vals.push(v);
        }
        let nb = bg.len();
        let mut blocks: Vec<Block> = vec![];
        for i in (0..ord.len()).step_by(BLOCK) {
            let at = (i, (i + BLOCK).min(ord.len()));
            let mut seen: ahash::AHashMap<Vec<u8>, u16> = Default::default();
            let mut rep = vec![];
            let mut pat = vec![];
            for b in 0..nb {
                let n = seen.len() as u16;
                pat.push(*seen.entry((at.0..at.1).map(|i| which[i * nb + b]).collect()).or_insert_with(|| {
                    rep.push(b);
                    n
                }));
            }
            let w = (at.0..at.1).flat_map(|i| rep.iter().map(move |&b| i * nb + b)).map(|x| which[x]).collect();
            blocks.push(Block { at, pat, rep, which: w });
        }
        Ready { g, of, class, bg, member, ord, vals, blocks }
    }

    fn x(&self, c: usize) -> &Vec<f64> {
        &self.g.exon[self.of[c][0]]
    }

    fn prior(&self, c: usize) -> f64 {
        self.g.prior[self.of[c][0]]
    }

    fn start(&self, j: usize) -> Hap {
        Hap { class: self.class[j], q: self.g.intron[j].clone(), cost: 0.0 }
    }

    fn name(&self, c: usize) -> &str {
        &self.g.db.alleles[self.g.cand[self.of[c][0]]].name
    }

    /// adds (sign 1) or takes away (-1) what a copy gives its pairs
    fn put(&self, e: &mut [f64], h: &Hap, sign: f64) {
        let x = self.x(h.class);
        for (k, &r) in self.g.pairs.iter().enumerate() {
            e[r] = e[r] + sign * x[k] * h.q[k];
        }
    }

    /// what the pairs of the group get from everything in e and the background
    fn rest(&self, e: &[f64], floor: f64) -> Vec<f64> {
        self.g.pairs.iter().map(|&r| e[r].max(0.0) + floor).collect()
    }

    /// best path of a copy with class c, given what the others give
    fn path(&self, c: usize, rest: &[f64]) -> Hap {
        const NONE: u32 = u32::MAX;
        let (n, nb, sw) = (self.ord.len(), self.bg.len(), self.g.switch);
        let mut s: Vec<f64> = (0..nb).map(|b| if self.member[b].contains(&c) { 0.0 } else { -sw }).collect();
        let xc = self.x(c);
        let mut ll: Vec<f64> = vec![];
        // per block: the best background of every pattern at its start; per place and pattern the
        // pattern a switch came from (doubled, plus 1 when that one had switched within the block
        // itself); per background whether it ends the block with a switch in it
        let mut back: Vec<(Vec<usize>, Vec<u32>, Vec<bool>)> = Vec::with_capacity(self.blocks.len());
        for bl in &self.blocks {
            let np = bl.rep.len();
            // stay: from the start of the block without a switch; come: with one
            let (mut stay, mut come, mut sum) = (vec![f64::MIN; np], vec![f64::MIN; np], vec![0.0; np]);
            let mut first = vec![0usize; np];
            for (b, &p) in bl.pat.iter().enumerate() {
                if s[b] > stay[p as usize] {
                    stay[p as usize] = s[b];
                    first[p as usize] = b;
                }
            }
            let mut from = vec![NONE; (bl.at.1 - bl.at.0) * np];
            for i in bl.at.0..bl.at.1 {
                let k = self.ord[i];
                let inv = xc[k] / rest[k];
                ll.clear();
                ll.extend(self.vals[i].iter().map(|v| (1.0 + v * inv).ln()));
                let r = (i - bl.at.0) * np;
                if i > 0 {
                    let (mut top, mut tp) = (f64::MIN, 0);
                    for p in 0..np {
                        if stay[p] > top {
                            top = stay[p];
                            tp = 2 * p as u32;
                        }
                        if come[p] > top {
                            top = come[p];
                            tp = 2 * p as u32 + 1;
                        }
                    }
                    for (c, f) in come.iter_mut().zip(&mut from[r..r + np]) {
                        if top - sw > *c {
                            *c = top - sw;
                            *f = tp;
                        }
                    }
                }
                for (p, &w) in bl.which[r..r + np].iter().enumerate() {
                    let l = ll[w as usize];
                    stay[p] += l;
                    come[p] += l;
                    sum[p] += l;
                }
            }
            let end = bl.pat.iter().zip(&mut s).map(|(&p, s)| {
                let v = *s + sum[p as usize];
                let c = come[p as usize];
                *s = v.max(c);
                c > v
            }).collect();
            back.push((first, from, end));
        }
        let mut b = (0..nb).fold(0, |x, y| if s[y] > s[x] { y } else { x });
        let mut q = vec![0.0; n];
        let mut cost = 0.0;
        for (bl, (first, from, end)) in self.blocks.iter().zip(&back).rev() {
            let np = bl.rep.len();
            let mut p = bl.pat[b] as usize;
            let mut came = end[b];
            for i in (bl.at.0..bl.at.1).rev() {
                let x = (i - bl.at.0) * np + p;
                q[self.ord[i]] = self.vals[i][bl.which[x] as usize];
                if came && from[x] != NONE {
                    cost += sw;
                    p = from[x] as usize / 2;
                    came = from[x] % 2 == 1;
                    if !came {
                        b = first[p];
                    }
                }
            }
        }
        if !self.member[b].contains(&c) {
            cost += sw;
        }
        Hap { class: c, q, cost }
    }

    /// the best classes of one copy on its path, given the rest
    fn single(&self, h: &Hap, rest: &[f64]) -> Vec<(f64, usize)> {
        let n = rest.len();
        let f: Vec<f64> = h.q.iter().zip(rest).map(|(q, r)| q / r).collect();
        let mut v: Vec<(f64, usize)> = (0..self.of.len()).into_par_iter().map(|c| { let xc = self.x(c); (self.prior(c) + crate::typing::sum_ln(n, |k| 1.0 + xc[k] * f[k]), c) }).collect();
        v.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        v.truncate(CLASSES);
        v
    }
}

/// all groups together
pub struct Model<'a> {
    pub groups: Vec<Option<Ready<'a>>>,
    pub floor: f64,
    /// other coding sequences whose fit is less than this worse are not ruled out
    pub margin: f64,
    /// two genes at once
    pub cross: bool,
    /// pairs of alleles from scratch
    pub fresh: bool,
    /// the same for two genes at once
    pub fresh_two: bool,
    /// margin for a rare allele that may be a common one next to a new one
    pub moved: f64,
    /// log-likelihood added to the margin for the same bases in another phase
    pub phase: f64,
    /// candidates of every group that the reads rule out (crate::spectrum)
    pub absent: Vec<Vec<bool>>,
    pub debug: bool,
    /// known haplotypes, for what the genes say about each other
    pub known: Option<crate::linkage::Known>,
    pub linked: Vec<Option<crate::linkage::Prior>>,
    /// after `fit`: the intron factor of every pair of a group on the path of every copy
    pub paths: Vec<Vec<Vec<f64>>>,
}

/// how much rarer (log) the same bases in another phase may be to ask for the wider margin: 10 times
const RARER: f64 = 2.303;

/// a copy: (group, copy within the group)
type At = (usize, usize);

/// what the copies give together, and what they cost
#[derive(Clone)]
struct State {
    haps: Vec<Vec<std::sync::Arc<Hap>>>,
    e: Vec<f64>,
}

impl<'a> Model<'a> {
    /// the known haplotypes of the panel, by the classes of the groups
    pub fn know(&mut self, db: &Db, names: &[String]) {
        let mut copies = vec![];
        let mut n = vec![1; names.len()];
        for (g, r) in self.groups.iter().enumerate() {
            let mut add = |a: usize, c: usize| {
                if let Some(p) = &db.alleles[a].panel {
                    copies.extend(p.src.iter().map(|h| (h.clone(), g, c)));
                }
            };
            match r {
                Some(r) => {
                    n[g] = r.of.len();
                    (0..r.g.cand.len()).for_each(|j| add(r.g.cand[j], r.class[j]));
                }
                // a gene the sample does not have: only its presence counts
                None => (0..db.alleles.len()).filter(|&a| crate::db::cn_group(&db.alleles[a].gene) == names[g]).for_each(|a| add(a, 0)),
            }
        }
        let k = crate::linkage::Known::new(names, &n, &copies);
        self.known = (!k.is_empty()).then_some(k);
    }

    fn g(&self, g: usize) -> &Ready<'_> {
        self.groups[g].as_ref().unwrap()
    }

    /// objective over the pairs of the given groups (the others do not change)
    fn total(&self, s: &State, gs: &[usize]) -> f64 {
        let mut t = 0.0;
        for (i, &g) in gs.iter().enumerate() {
            let r = self.g(g);
            for &p in r.g.pairs {
                // a pair of two of the groups counts once
                if i == 0 || self.first(p, gs) == g {
                    t += ((s.e[p].max(0.0) + self.floor) / self.floor).ln();
                }
            }
            t += self.prior(s, g) - s.haps[g].iter().map(|h| h.cost).sum::<f64>();
        }
        t
    }

    /// log probability of the alleles of a gene, from the known haplotypes and the other genes
    fn prior(&self, s: &State, g: usize) -> f64 {
        match &self.linked[g] {
            Some(p) => p.of(&s.haps[g].iter().map(|h| h.class).collect::<Vec<_>>()),
            None => s.haps[g].iter().map(|h| self.g(g).prior(h.class)).sum(),
        }
    }

    fn link(&mut self, s: &State) {
        if let Some(k) = &self.known {
            let call: Vec<Vec<usize>> = s.haps.iter().map(|v| v.iter().map(|h| h.class).collect()).collect();
            self.linked = k.priors(&call);
        }
    }

    fn first(&self, p: usize, gs: &[usize]) -> usize {
        *gs.iter().find(|&&g| self.g(g).g.pairs.binary_search(&p).is_ok()).unwrap()
    }

    fn set(&self, s: &mut State, at: At, h: Hap) -> std::sync::Arc<Hap> {
        let r = self.g(at.0);
        r.put(&mut s.e, &s.haps[at.0][at.1], -1.0);
        r.put(&mut s.e, &h, 1.0);
        std::mem::replace(&mut s.haps[at.0][at.1], std::sync::Arc::new(h))
    }

    /// best path for a copy with class c in the present state
    fn repath(&self, s: &State, at: At, c: usize) -> Hap {
        let r = self.g(at.0);
        let mut e = s.e.clone();
        r.put(&mut e, &s.haps[at.0][at.1], -1.0);
        r.path(c, &r.rest(&e, self.floor))
    }

    /// new paths for the copies in turn while the fit improves
    fn settle(&self, s: &mut State, which: &[At], gs: &[usize], mut best: f64) -> f64 {
        for _ in 0..3 {
            let was = best;
            for &at in which {
                let new = self.repath(s, at, s.haps[at.0][at.1].class);
                let keep = s.e.clone();
                let old = self.set(s, at, new);
                let t = self.total(s, gs);
                if t > best {
                    best = t;
                } else {
                    s.haps[at.0][at.1] = old;
                    s.e = keep;
                }
            }
            if best < was + 0.1 {
                break;
            }
        }
        best
    }

    /// classes on the paths found, for one copy or two at once (of one gene or two), best first
    fn combos(&self, s: &State, set: &[At]) -> Vec<(f64, Vec<usize>)> {
        let mut e = s.e.clone();
        for &(g, c) in set {
            self.g(g).put(&mut e, &s.haps[g][c], -1.0);
        }
        let (a, ha): (_, &Hap) = (self.g(set[0].0), &s.haps[set[0].0][set[0].1]);
        let ra = a.rest(&e, self.floor);
        let t1 = a.single(ha, &ra);
        let mut out: Vec<(f64, Vec<usize>)> = if set.len() == 1 {
            t1.into_iter().map(|(v, c)| (v, vec![c])).collect()
        } else {
            let (b, hb): (_, &Hap) = (self.g(set[1].0), &s.haps[set[1].0][set[1].1]);
            let rb = b.rest(&e, self.floor);
            let mut c1: Vec<usize> = t1.into_iter().map(|x| x.1).collect();
            let mut c2: Vec<usize> = b.single(hb, &rb).into_iter().map(|x| x.1).collect();
            if !c1.contains(&ha.class) { c1.push(ha.class) }
            if !c2.contains(&hb.class) { c2.push(hb.class) }
            if set[0].0 == set[1].0 {
                let more: Vec<usize> = c2.iter().copied().filter(|c| !c1.contains(c)).collect();
                c1.extend(more);
                c2 = c1.clone();
                let n = ra.len();
                let col = |h: &Hap, c: usize| -> Vec<f64> { let x = a.x(c); (0..n).map(|k| x[k] * h.q[k] / ra[k]).collect() };
                let (w1, w2): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (c1.iter().map(|&c| col(ha, c)).collect(), c2.iter().map(|&c| col(hb, c)).collect());
                let pr: Vec<(usize, usize)> = (0..c1.len()).flat_map(|i| (0..c2.len()).map(move |j| (i, j))).collect();
                pr.into_par_iter().map(|(i, j)| { let (x, y) = (&w1[i][..n], &w2[j][..n]); (a.prior(c1[i]) + a.prior(c2[j]) + crate::typing::sum_ln(n, |k| 1.0 + x[k] + y[k]), vec![c1[i], c2[j]]) }).collect()
            } else {
                // shared pairs together, the pairs of one gene only once per class
                let mut sh: Vec<(usize, usize)> = vec![];
                for (k, p) in a.g.pairs.iter().enumerate() {
                    if let Ok(l) = b.g.pairs.binary_search(p) {
                        sh.push((k, l));
                    }
                }
                let split = |r: &Ready, h: &Hap, rest: &[f64], c: usize, mine: &Vec<usize>| -> (f64, Vec<f64>) {
                    let x = r.x(c);
                    let mut own = r.prior(c) + crate::typing::sum_ln(rest.len(), |k| 1.0 + x[k] * h.q[k] / rest[k]);
                    let v: Vec<f64> = mine.iter().map(|&k| x[k] * h.q[k] / rest[k]).collect();
                    own -= crate::typing::sum_ln(v.len(), |i| 1.0 + v[i]);
                    (own, v)
                };
                let (ka, kb): (Vec<usize>, Vec<usize>) = sh.into_iter().unzip();
                let w1: Vec<(f64, Vec<f64>)> = c1.iter().map(|&c| split(a, ha, &ra, c, &ka)).collect();
                let w2: Vec<(f64, Vec<f64>)> = c2.iter().map(|&c| split(b, hb, &rb, c, &kb)).collect();
                let n = ka.len();
                let mut v = vec![];
                for (i, x) in w1.iter().enumerate() {
                    for (j, y) in w2.iter().enumerate() {
                        v.push((x.0 + y.0 + crate::typing::sum_ln(n, |k| 1.0 + x.1[k] + y.1[k]), vec![c1[i], c2[j]]));
                    }
                }
                v
            }
        };
        out.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        out
    }

    /// two copies of one gene from scratch, each with the introns of an own entry: pairs of alleles
    /// can swap a whole end (KIR3DL3*001+*007 against *003+*019), and from the paths of one pair no
    /// single step leads to those of the other. Best first, one per pair of classes
    fn fresh(&self, s: &State, set: &[At]) -> Vec<(f64, [usize; 2])> {
        let g = set[0].0;
        let r = self.g(g);
        let mut e = s.e.clone();
        for &(g, c) in set {
            r.put(&mut e, &s.haps[g][c], -1.0);
        }
        let rest = r.rest(&e, self.floor);
        let n = rest.len();
        let one: Vec<f64> = (0..r.g.cand.len()).into_par_iter().map(|j| { let (x, q) = (&r.g.exon[j], &r.g.intron[j]); r.g.prior[j] + crate::typing::sum_ln(n, |k| 1.0 + x[k] * q[k] / rest[k]) }).collect();
        // the best entry of a class with introns of its own
        let mut js: Vec<(f64, usize)> = r.of.iter().filter_map(|v| v.iter().filter(|&&j| r.g.db.alleles[r.g.cand[j]].genomic).map(|&j| (one[j], j)).fold(None, |a: Option<(f64, usize)>, b| if a.map_or(true, |a| b.0 > a.0) { Some(b) } else { a })).collect();
        js.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        js.truncate(CLASSES);
        let w: Vec<Vec<f64>> = js.iter().map(|&(_, j)| (0..n).map(|k| r.g.exon[j][k] * r.g.intron[j][k] / rest[k]).collect()).collect();
        let pr: Vec<(usize, usize)> = (0..js.len()).flat_map(|a| (a..js.len()).map(move |b| (a, b))).collect();
        let mut v: Vec<(f64, [usize; 2])> = pr.into_par_iter().map(|(a, b)| { let (x, y) = (&w[a][..n], &w[b][..n]); (r.g.prior[js[a].1] + r.g.prior[js[b].1] + crate::typing::sum_ln(n, |k| 1.0 + x[k] + y[k]), [js[a].1, js[b].1]) }).collect();
        v.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        v
    }

    /// the same for one copy each of two genes: KIR2DL5 and KIR3DP1 have the same first two exons and
    /// introns, and another allele there in both changes the whole path of both (HG01502: KIR2DL5A*001
    /// with KIR3DP1*009 fits 31 log-likelihood units better than 2DL5B*006 with 3DP1*004, which no path
    /// kept from one of the two led to). Only pairs with another coding sequence in both
    fn fresh_two(&self, s: &State, set: &[At], least: f64) -> Vec<(f64, [usize; 2])> {
        let mut e = s.e.clone();
        for &(g, c) in set {
            self.g(g).put(&mut e, &s.haps[g][c], -1.0);
        }
        let r = [self.g(set[0].0), self.g(set[1].0)];
        let now = [s.haps[set[0].0][set[0].1].class, s.haps[set[1].0][set[1].1].class];
        let rest = [r[0].rest(&e, self.floor), r[1].rest(&e, self.floor)];
        let shared: Vec<(usize, usize)> = r[0].g.pairs.iter().enumerate().filter_map(|(k, p)| r[1].g.pairs.binary_search(p).ok().map(|l| (k, l))).collect();
        // per class its best entry with introns of its own: what it gives without the shared pairs,
        // and what each of these gives
        let side = |i: usize| -> Vec<(f64, usize, Vec<f64>)> {
            let (r, rest) = (r[i], &rest[i]);
            let n = rest.len();
            let one = |j: usize| { let (x, q) = (&r.g.exon[j], &r.g.intron[j]); r.g.prior[j] + crate::typing::sum_ln(n, |k| 1.0 + x[k] * q[k] / rest[k]) };
            let mut js: Vec<(f64, usize)> = (0..r.of.len())
                .into_par_iter()
                .filter_map(|c| r.of[c].iter().filter(|&&j| r.g.db.alleles[r.g.cand[j]].genomic).map(|&j| (one(j), j)).fold(None, |a: Option<(f64, usize)>, b| if a.map_or(true, |a| b.0 > a.0) { Some(b) } else { a }))
                .collect();
            js.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
            // the called coding sequence is compared also where no entry with own introns has it
            let own = r.of[now[i]].iter().map(|&j| (one(j), j)).fold(None, |a: Option<(f64, usize)>, b| if a.map_or(true, |a| b.0 > a.0) { Some(b) } else { a });
            js.truncate(CLASSES);
            js.retain(|x| r.class[x.1] != now[i]);
            js.extend(own);
            js.into_iter()
                .map(|(v, j)| {
                    let w: Vec<f64> = shared.iter().map(|x| { let k = if i == 0 { x.0 } else { x.1 }; r.g.exon[j][k] * r.g.intron[j][k] / rest[k] }).collect();
                    (v - crate::typing::sum_ln(w.len(), |k| 1.0 + w[k]), j, w)
                })
                .collect()
        };
        let (a, b) = (side(0), side(1));
        let mut v: Vec<(f64, [usize; 2])> = a.par_iter().flat_map_iter(|x| b.iter().map(move |y| (x.0 + y.0 + crate::typing::sum_ln(x.2.len(), |k| 1.0 + x.2[k] + y.2[k]), [x.1, y.1]))).collect();
        let class = |j: &[usize; 2]| [r[0].class[j[0]], r[1].class[j[1]]];
        let own = v.iter().find(|x| class(&x.1) == now).map_or(f64::MIN, |x| x.0);
        v.retain(|x| { let c = class(&x.1); c[0] != now[0] && c[1] != now[1] && x.0 > own - least });
        v.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        if self.debug && !v.is_empty() {
            eprintln!("two {} {} : {} within {least}, best {:+.1}", r[0].name(now[0]), r[1].name(now[1]), v.len(), v[0].0 - own);
        }
        v
    }

    /// two copies of one gene with crossed paths: for every pair of classes the present two paths,
    /// each place either as they are or exchanged. Two alleles and their reciprocal recombinants
    /// have the same exons and introns in sum, and the way from one pair to the other is a
    /// crossover of both paths at once
    fn crossed(&self, s: &State, set: &[At]) -> Vec<(f64, Vec<Hap>)> {
        let g = set[0].0;
        let r = self.g(g);
        let mut e = s.e.clone();
        for &(g, c) in set {
            r.put(&mut e, &s.haps[g][c], -1.0);
        }
        let rest = r.rest(&e, self.floor);
        let (ha, hb): (&Hap, &Hap) = (&s.haps[g][set[0].1], &s.haps[g][set[1].1]);
        let n = rest.len();
        // classes by their exons alone, on the better of the two paths
        let mut cs: Vec<(f64, usize)> = (0..r.of.len()).into_par_iter().map(|c| { let x = r.x(c); (r.prior(c) + crate::typing::sum_ln(n, |k| 1.0 + x[k] * ha.q[k].max(hb.q[k]) / rest[k]), c) }).collect();
        cs.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        cs.truncate(CROSSED);
        let cs: Vec<usize> = cs.into_iter().map(|c| c.1).collect();
        let col = |h: &Hap| -> Vec<Vec<f64>> { cs.iter().map(|&c| { let x = r.x(c); r.ord.iter().map(|&k| x[k] * h.q[k] / rest[k]).collect() }).collect() };
        let (wa, wb) = (col(ha), col(hb));
        let sw = r.g.switch;
        // (b, a) is (a, b) with the exchange the other way round
        let pr: Vec<(usize, usize)> = (0..cs.len()).flat_map(|a| (a..cs.len()).map(move |b| (a, b))).collect();
        const STEP: usize = 16;
        let run = |a: usize, b: usize, keep: bool| -> (f64, Vec<[bool; 2]>) {
            let (xa, xb, ya, yb) = (&wa[a][..n], &wb[b][..n], &wb[a][..n], &wa[b][..n]);
            let (mut u, mut v) = (0.0f64, 0.0f64);
            let mut from = vec![];
            for i in (0..n).step_by(STEP) {
                if i > 0 {
                    let f = [v - 2.0 * sw > u, u - 2.0 * sw > v];
                    let (nu, nv) = (u.max(v - 2.0 * sw), v.max(u - 2.0 * sw));
                    u = nu;
                    v = nv;
                    if keep {
                        from.push(f);
                    }
                }
                let (mut p, mut q) = (1.0, 1.0);
                for k in i..(i + STEP).min(n) {
                    p *= 1.0 + xa[k] + xb[k];
                    q *= 1.0 + ya[k] + yb[k];
                }
                u += p.ln();
                v += q.ln();
            }
            if keep {
                from.push([u >= v, false]);
            }
            (r.prior(cs[a]) + r.prior(cs[b]) + u.max(v), from)
        };
        let mut v: Vec<(f64, (usize, usize))> = pr.into_par_iter().map(|(a, b)| (run(a, b, false).0, (a, b))).collect();
        v.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        v.truncate(4 * FRESH);
        v.into_iter()
            .map(|(x, (a, b))| {
                let mut from = run(a, b, true).1;
                let mut plain = from.pop().unwrap()[0];
                let (mut qa, mut qb) = (vec![0.0; n], vec![0.0; n]);
                let m = n.div_ceil(STEP);
                for t in (0..m).rev() {
                    for &k in &r.ord[t * STEP..((t + 1) * STEP).min(n)] {
                        (qa[k], qb[k]) = if plain { (ha.q[k], hb.q[k]) } else { (hb.q[k], ha.q[k]) };
                    }
                    if t > 0 && from[t - 1][if plain { 0 } else { 1 }] {
                        plain = !plain;
                    }
                }
                // the cost is that of the present paths until they are searched anew
                (x, vec![Hap { class: cs[a], q: qa, cost: ha.cost + sw }, Hap { class: cs[b], q: qb, cost: hb.cost + sw }])
            })
            .collect()
    }

    /// the state with these copies in the places of a set, and new paths for them
    fn with(&self, s: &State, set: &[At], hs: Vec<Hap>) -> (f64, State) {
        let mut t = s.clone();
        for (&at, h) in set.iter().zip(hs) {
            self.set(&mut t, at, h);
        }
        let gs = [set[0].0];
        let v = self.total(&t, &gs);
        let v = self.settle(&mut t, set, &gs, v);
        (v, t)
    }

    /// the state with these entries in the places of a set, and new paths for them
    fn from(&self, s: &State, set: &[At], js: &[usize]) -> (f64, State) {
        let mut t = s.clone();
        for (&at, &j) in set.iter().zip(js) {
            let h = self.g(at.0).start(j);
            self.set(&mut t, at, h);
        }
        let mut gs: Vec<usize> = set.iter().map(|x| x.0).collect();
        gs.dedup();
        let v = self.total(&t, &gs);
        let v = self.settle(&mut t, set, &gs, v);
        (v, t)
    }

    /// other classes for the copies of a set; true when the fit improved
    fn search(&self, s: &mut State, set: &[At]) -> bool {
        let mut gs: Vec<usize> = set.iter().map(|x| x.0).collect();
        gs.dedup();
        let best = self.total(s, &gs);
        let now: Vec<usize> = set.iter().map(|&(g, c)| s.haps[g][c].class).collect();
        let cs = self.combos(s, set);
        let own = cs.iter().find(|c| c.1 == now).map_or(f64::MIN, |c| c.0);
        // of two genes only both at once: one alone is searched within its gene
        let two = gs.len() > 1;
        let mut tries: Vec<(f64, State)> = cs
            .into_iter()
            .filter(|c| if two { c.1[0] != now[0] && c.1[1] != now[1] && c.0 > own - 80.0 } else { c.1 != now && c.0 > own - SETTLE * 2.0 })
            .take(if two { CROSS } else { COMBOS })
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|(_, cs)| {
                let mut t = s.clone();
                for (&at, &c) in set.iter().zip(&cs) {
                    if c != t.haps[at.0][at.1].class {
                        let h = self.repath(&t, at, c);
                        self.set(&mut t, at, h);
                    }
                }
                (self.total(&t, &gs), t)
            })
            .collect();
        tries.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        tries.truncate(3);
        tries.par_iter_mut().for_each(|(v, t)| {
            if *v > best - 30.0 {
                *v = self.settle(t, set, &gs, *v);
            }
        });
        if set.len() == 2 && !two && self.fresh {
            let v = self.fresh(s, set);
            tries.extend(v.into_iter().take(COMBOS / 2).collect::<Vec<_>>().into_par_iter().map(|(_, j)| self.from(s, set, &j)).collect::<Vec<_>>());
            let v = self.crossed(s, set);
            tries.extend(v.into_iter().filter(|(_, h)| [h[0].class, h[1].class] != now[..] && [h[1].class, h[0].class] != now[..]).take(COMBOS / 2).collect::<Vec<_>>().into_par_iter().map(|(_, h)| self.with(s, set, h)).collect::<Vec<_>>());
        }
        if two && self.fresh_two {
            let v = self.fresh_two(s, set, SETTLE);
            tries.extend(v.into_iter().take(COMBOS / 2).collect::<Vec<_>>().into_par_iter().map(|(_, j)| self.from(s, set, &j)).collect::<Vec<_>>());
        }
        let mut top = best + 1e-6;
        let mut found = false;
        for (v, t) in tries {
            if v > top {
                top = v;
                *s = t;
                found = true;
            }
        }
        found
    }

    /// two pairs of coding sequences with the same two bases at every place (the same two exons where
    /// their lengths differ: exon 2 of KIR3DP1 is there or not)
    fn phased(&self, g: usize, a: &[usize], b: &[usize]) -> bool {
        if a.len() != 2 || b.len() != 2 {
            return false;
        }
        let r = self.g(g);
        let ex = |c: usize| {
            let x = &r.g.db.alleles[r.g.cand[r.of[c][0]]];
            x.exons.iter().filter(|e| x.cds.contains(&x.seq[e.1..e.2])).map(|e| (e.0, &x.seq.as_bytes()[e.1..e.2])).collect::<std::collections::BTreeMap<_, _>>()
        };
        let [a0, a1, b0, b1] = [ex(a[0]), ex(a[1]), ex(b[0]), ex(b[1])];
        let nums: std::collections::BTreeSet<u32> = [&a0, &a1, &b0, &b1].iter().flat_map(|x| x.keys().copied()).collect();
        nums.iter().all(|n| {
            let [x0, x1, y0, y1] = [&a0, &a1, &b0, &b1].map(|x| x.get(n).copied().unwrap_or(&[]));
            (x0, x1) == (y0, y1) || (x1, x0) == (y0, y1) || ([x1, y0, y1].iter().all(|x| x.len() == x0.len()) && (0..x0.len()).all(|i| (x0[i], x1[i]) == (y0[i], y1[i]) || (x1[i], x0[i]) == (y0[i], y1[i])))
        })
    }

    /// no read has a stretch of the coding sequence of this class
    fn gone(&self, g: usize, c: usize) -> bool {
        self.absent.get(g).map_or(false, |v| v[self.g(g).of[c][0]])
    }

    /// other classes in place of the copies of a set that are not ruled out
    /// and a better state when one turns up on the way
    fn near(&self, s: &State, set: &[At]) -> (Vec<Vec<usize>>, Option<State>) {
        let mut gs: Vec<usize> = set.iter().map(|x| x.0).collect();
        gs.dedup();
        let best = self.total(s, &gs);
        // the same coding bases, joined differently in the two copies: what tells the two ways apart are
        // read pairs that reach from one difference to the next, and where none does only which
        // introns are known. One exchange that the panel does not have then counts as two switches
        // of a path, so these ask for `phase` more. Not so where the other two alleles are far rarer
        // among the known haplotypes (KIR2DL1*00101+*034 beside *00201+*00302)
        let now: Vec<usize> = set.iter().map(|&(g, c)| s.haps[g][c].class).collect();
        let cs = self.combos(s, set);
        let own = cs.iter().find(|c| c.1 == now).map_or(cs[0].0, |c| c.0);
        let wide = self.margin + if gs.len() == 1 { self.phase } else { 0.0 };
        let pr = |c: &[usize]| c.iter().map(|&c| self.g(gs[0]).prior(c)).sum::<f64>();
        let limit = |c: &[usize]| if wide > self.margin && self.phased(gs[0], &now, c) && pr(c) > pr(&now) - RARER { wide } else { self.margin };
        let mut same = now.clone();
        same.sort_unstable();
        let mut out: Vec<(f64, Vec<usize>, State)> = cs
            .into_iter()
            .filter(|c| c.0 > own - wide - SETTLE && c.1 != now && (gs.len() > 1 || { let mut k = c.1.clone(); k.sort_unstable(); k != same }))
            .take(400)
            .map(|c| c.1)
            .collect::<Vec<_>>()
            .into_par_iter()
            .filter_map(|cs| {
                let mut t = s.clone();
                for (&at, &c) in set.iter().zip(&cs) {
                    let h = Hap { class: c, ..Hap::clone(&t.haps[at.0][at.1]) };
                    self.set(&mut t, at, h);
                }
                let v = self.total(&t, &gs);
                let limit = limit(&cs);
                if v > best - limit {
                    return Some((v, cs, t));
                }
                for (&at, &c) in set.iter().zip(&cs) {
                    if c != s.haps[at.0][at.1].class {
                        let h = self.repath(&t, at, c);
                        self.set(&mut t, at, h);
                    }
                }
                let v = self.total(&t, &gs);
                (v > best - limit).then_some((v, cs, t))
            })
            .collect();
        if set.len() == 2 && gs.len() == 1 && self.fresh {
            let r = self.g(gs[0]);
            let key = |c: &[usize]| { let mut k = c.to_vec(); k.sort_unstable(); k };
            let known: Vec<Vec<usize>> = out.iter().map(|c| key(&c.1)).collect();
            let v: Vec<(f64, [usize; 2])> = self.fresh(s, set).into_iter().filter(|(_, j)| { let k = key(&[r.class[j[0]], r.class[j[1]]]); k != same && !known.contains(&k) }).take(FRESH).collect();
            let known: Vec<Vec<usize>> = known.into_iter().chain(v.iter().map(|(_, j)| key(&[r.class[j[0]], r.class[j[1]]]))).collect();
            let w: Vec<(f64, Vec<Hap>)> = self.crossed(s, set).into_iter().filter(|(_, h)| { let k = key(&[h[0].class, h[1].class]); k != same && !known.contains(&k) }).take(FRESH).collect();
            out.extend(w.into_par_iter().filter_map(|(_, h)| { let c = vec![h[0].class, h[1].class]; let (v, t) = self.with(s, set, h); (v > best - limit(&c)).then_some((v, c, t)) }).collect::<Vec<_>>());
            out.extend(v.into_par_iter().filter_map(|(_, j)| { let (v, t) = self.from(s, set, &j); let c = vec![r.class[j[0]], r.class[j[1]]]; (v > best - limit(&c)).then(|| (v, c, t)) }).collect::<Vec<_>>());
        }
        if gs.len() == 2 && self.fresh_two {
            let r = [self.g(gs[0]), self.g(gs[1])];
            let v: Vec<([usize; 2], Vec<usize>)> = self.fresh_two(s, set, self.margin + SETTLE).into_iter().map(|(_, j)| (j, vec![r[0].class[j[0]], r[1].class[j[1]]])).filter(|x| !out.iter().any(|o| o.1 == x.1)).take(FRESH).collect();
            out.extend(v.into_par_iter().filter_map(|(j, c)| { let (v, t) = self.from(s, set, &j); (v > best - self.margin).then_some((v, c, t)) }).collect::<Vec<_>>());
        }
        if std::env::var("KIR_NEAR_DEBUG").is_ok() {
            let parts = |t: &State| gs.iter().map(|&g| (self.prior(t, g), t.haps[g].iter().map(|h| h.cost).sum::<f64>())).fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
            let seen = |g: usize, c: usize| { let r = self.g(g); r.of[c].iter().filter_map(|&j| r.g.db.alleles[r.g.cand[j]].panel.as_ref()).map(|p| p.src.len()).sum::<usize>() };
            let p0 = parts(s);
            for (v, c, t) in &out {
                let p = parts(t);
                let nm = |c: &[usize]| set.iter().zip(c).map(|(x, &c)| format!("{}:{}:{}:{}", x.1, self.g(x.0).name(c), seen(x.0, c), self.gone(x.0, c) as u8)).collect::<Vec<_>>().join(",");
                eprintln!("NR\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{}", nm(&now), nm(c), v - best, (v - p.0 + p.1) - (best - p0.0 + p0.1), p.0 - p0.0, p0.1 - p.1, (gs.len() == 1 && self.phased(gs[0], &now, c)) as u8);
            }
            eprintln!("NRS\t{}", now.len());
        }
        let top = out.iter().map(|x| x.0).fold(f64::MIN, f64::max);
        let better = if top > best + 0.1 { out.iter().find(|x| x.0 == top).map(|x| x.2.clone()) } else { None };
        (out.into_iter().map(|x| x.1).collect(), better)
    }

    /// common coding sequences in place of the rare one of a copy, with the bases that set them apart
    /// on another copy of the gene: then the rare name stands for a new allele next to it (6 of 18
    /// certain but wrong statements). Pairs that tell the copies apart there speak against it
    fn moved(&self, s: &State, (g, i): At) -> Vec<usize> {
        let r = self.g(g);
        let h = &s.haps[g][i];
        let seen = |c: usize| r.of[c].iter().filter(|&&j| r.g.db.alleles[r.g.cand[j]].panel.is_some()).count();
        let rare = seen(h.class);
        let best = self.total(s, &[g]);
        let xh = r.x(h.class);
        let mut out = vec![];
        for c in 0..r.of.len() {
            let cds = |c: usize| r.g.db.alleles[r.g.cand[r.of[c][0]]].cds.as_bytes();
            let (a, b) = (cds(h.class), cds(c));
            if c == h.class || rare > 2 || seen(c) < RARE * rare.max(1) || a.len() != b.len() || a.iter().zip(b).filter(|(x, y)| x != y).count() > 2 {
                continue;
            }
            let xc = r.x(c);
            for (l, o) in s.haps[g].iter().enumerate() {
                // beside a copy of this very class it would be the same pair the other way round
                if l == i || o.class == c {
                    continue;
                }
                let xo = r.x(o.class);
                let mut t = s.e.clone();
                for (k, &p) in r.g.pairs.iter().enumerate() {
                    t[p] += (xc[k] - xh[k]) * h.q[k] + ((xo[k] * xh[k] / xc[k]).min(1.0) - xo[k]) * o.q[k];
                }
                let v = r.g.pairs.iter().map(|&p| ((t[p].max(0.0) + self.floor) / self.floor).ln()).sum::<f64>() + self.prior(s, g) - s.haps[g].iter().map(|h| h.cost).sum::<f64>() + r.prior(c) - r.prior(h.class);
                if v > best - self.moved {
                    out.push(c);
                    break;
                }
            }
        }
        out
    }

    /// from a start (candidates per group and copy): the candidate of every copy, and per copy one
    /// candidate of every coding sequence that is not ruled out in its place
    pub fn fit(&mut self, np: usize, start: &[Vec<usize>]) -> (Vec<Vec<usize>>, Vec<Vec<Vec<usize>>>) {
        let mut s = State { haps: vec![vec![]; start.len()], e: vec![0.0; np] };
        for (g, v) in start.iter().enumerate() {
            for &j in v {
                let h = self.g(g).start(j);
                self.g(g).put(&mut s.e, &h, 1.0);
                s.haps[g].push(std::sync::Arc::new(h));
            }
        }
        let used: Vec<usize> = (0..start.len()).filter(|&g| !start[g].is_empty()).collect();
        for &g in &used {
            let which: Vec<At> = (0..start[g].len()).map(|c| (g, c)).collect();
            let t = self.total(&s, &[g]);
            self.settle(&mut s, &which, &[g], t);
        }
        // sets of copies: within a gene, one or two; of two genes that share pairs, one each
        let within = |g: usize| -> Vec<Vec<At>> { let m = start[g].len(); if m == 1 { vec![vec![(g, 0)]] } else { (0..m).flat_map(|a| (a + 1..m).map(move |b| vec![(g, a), (g, b)])).collect() } };
        let mut across: Vec<Vec<At>> = vec![];
        if self.cross {
            for (i, &g) in used.iter().enumerate() {
                for &h in &used[i + 1..] {
                    let n = self.g(g).g.pairs.iter().filter(|p| self.g(h).g.pairs.binary_search(p).is_ok()).count();
                    if n >= SHARED {
                        across.extend((0..start[g].len()).flat_map(|a| (0..start[h].len()).map(move |b| vec![(g, a), (h, b)])));
                    }
                }
            }
        }
        let mut close: Vec<Vec<Vec<usize>>> = vec![];
        for again in 0..4 {
            // a set is searched again only when one of its genes changed since
            self.link(&s);
            let mut changed: Vec<usize> = vec![1; start.len()];
            for round in 1..=4 {
                let mut any = false;
                let sets: Vec<Vec<At>> = used.iter().flat_map(|&g| within(g)).chain(across.iter().cloned()).collect();
                let mut i = 0;
                while i < sets.len() {
                    // the next sets are searched at the same time, all from the present state; what comes
                    // behind the first that improves it is done again (same result as one by one)
                    let next: Vec<usize> = (i..sets.len()).filter(|&k| sets[k].iter().any(|x| changed[x.0] >= round)).take(AHEAD).collect();
                    let Some(&last) = next.last() else { break };
                    let new = next.par_iter().map(|&k| { let mut t = s.clone(); self.search(&mut t, &sets[k]).then_some((k, t)) }).collect::<Vec<_>>().into_iter().flatten().next();
                    i = last + 1;
                    if let Some((k, t)) = new {
                        s = t;
                        any = true;
                        for x in &sets[k] {
                            changed[x.0] = round + 1;
                        }
                        i = k + 1;
                    }
                }
                if !any {
                    break;
                }
            }
            close = start.iter().map(|v| vec![vec![]; v.len()]).collect();
            if self.margin <= 0.0 {
                break;
            }
            let common = |x: &str, y: &str| x.bytes().zip(y.bytes()).take_while(|(p, q)| p == q).count();
            let mut moved = false;
            let sets: Vec<Vec<At>> = used.iter().flat_map(|&g| within(g)).chain(across.iter().cloned()).collect();
            let mut ready: std::collections::VecDeque<(Vec<Vec<usize>>, Option<State>)> = Default::default();
            for (k, set) in sets.iter().enumerate() {
                let now: Vec<usize> = set.iter().map(|&(g, c)| s.haps[g][c].class).collect();
                if ready.is_empty() {
                    ready = sets[k..(k + AHEAD).min(sets.len())].par_iter().map(|x| self.near(&s, x)).collect::<Vec<_>>().into();
                }
                let (cs, better) = ready.pop_front().unwrap();
                if let (Some(t), true) = (better, again < 3) {
                    s = t;
                    moved = true;
                    ready.clear();
                    continue;
                }
                for mut c in cs {
                    if set.iter().zip(&c).any(|(&(g, _), &c)| self.gone(g, c) && !now.contains(&c)) {
                        continue;
                    }
                    if set.len() == 2 && set[0].0 == set[1].0 {
                        let nm = |c: usize| self.g(set[0].0).name(c);
                        if common(nm(c[0]), nm(now[1])) + common(nm(c[1]), nm(now[0])) > common(nm(c[0]), nm(now[0])) + common(nm(c[1]), nm(now[1])) {
                            c.swap(0, 1);
                        }
                    }
                    for (&(g, i), &c) in set.iter().zip(&c) {
                        let j = self.g(g).of[c][0];
                        if c != s.haps[g][i].class && !close[g][i].contains(&j) {
                            close[g][i].push(j);
                        }
                    }
                }
            }
            if !moved {
                break;
            }
        }
        if self.margin > 0.0 && self.moved > 0.0 {
            for &g in &used {
                for i in 0..start[g].len() {
                    for c in self.moved(&s, (g, i)).into_iter().filter(|&c| !self.gone(g, c)) {
                        let j = self.g(g).of[c][0];
                        if !close[g][i].contains(&j) {
                            close[g][i].push(j);
                        }
                    }
                }
            }
        }
        if self.debug {
            self.explain(&s, &used);
        }
        self.paths = s.haps.iter().map(|v| v.iter().map(|h| h.q.clone()).collect()).collect();
        // the entry of the class that fits best as a whole stands for the copy
        let entry = (0..start.len())
            .map(|g| {
                (0..start[g].len())
                    .map(|i| {
                        let r = self.g(g);
                        let h = &s.haps[g][i];
                        if r.class[start[g][i]] == h.class {
                            return start[g][i];
                        }
                        let mut e = s.e.clone();
                        r.put(&mut e, h, -1.0);
                        let rest = r.rest(&e, self.floor);
                        r.of[h.class].iter().map(|&j| (crate::typing::sum_ln(rest.len(), |k| 1.0 + r.g.exon[j][k] * r.g.intron[j][k] / rest[k]), j)).fold((f64::MIN, 0), |a, b| if b.0 > a.0 { b } else { a }).1
                    })
                    .collect()
            })
            .collect();
        (entry, close)
    }

    /// KIR_FORCE="A1,A2;B1": the fit with these alleles (5 digits) against the one found, and the
    /// pairs that decide between them
    fn explain(&self, s: &State, used: &[usize]) {
        for w in std::env::var("KIR_FORCE").unwrap_or_default().split(';') {
            let w: Vec<&str> = w.split(',').collect();
            let mut t = s.clone();
            let mut set: Vec<At> = vec![];
            for &g in used {
                let r = self.g(g);
                let cls: Vec<usize> = w.iter().filter_map(|x| (0..r.of.len()).find(|&c| r.of[c].iter().any(|&j| { let a = &r.g.db.alleles[r.g.cand[j]]; crate::kirdb::field(&a.name, 2) == *x && a.panel.as_ref().map_or(true, |p| p.dist == 0) }))).collect();
                if cls.len() == t.haps[g].len() {
                    for (i, c) in cls.into_iter().enumerate() {
                        let h = self.repath(&t, (g, i), c);
                        self.set(&mut t, (g, i), h);
                        set.push((g, i));
                    }
                }
            }
            if set.is_empty() {
                continue;
            }
            for &g in used {
                let at: Vec<At> = set.iter().copied().filter(|x| x.0 == g).collect();
                if at.len() == 2 {
                    let r = self.g(g);
                    let c: Vec<usize> = at.iter().map(|x| t.haps[g][x.1].class).collect();
                    for (n, (x, h)) in self.crossed(s, &at).into_iter().enumerate() {
                        if [h[0].class, h[1].class] == c[..] || [h[1].class, h[0].class] == c[..] {
                            let (v, u) = self.with(s, &at, h);
                            eprintln!("fresh crossed #{n} {x:.1} -> {v:.1} [{}] [{}]", u.haps[g][at[0].1].cost, u.haps[g][at[1].1].cost);
                        }
                    }
                    for (n, (x, j)) in self.fresh(s, &at).into_iter().enumerate() {
                        if [r.class[j[0]], r.class[j[1]]] == c[..] || [r.class[j[1]], r.class[j[0]]] == c[..] {
                            let (v, u) = self.from(s, &at, &j);
                            eprintln!("fresh #{n} {x:.1} -> {v:.1} [{}] [{}]", u.haps[g][at[0].1].cost, u.haps[g][at[1].1].cost);
                        }
                    }
                }
            }
            let mut gs: Vec<usize> = set.iter().map(|x| x.0).collect();
            gs.dedup();
            let v = self.total(&t, &gs);
            let v = self.settle(&mut t, &set, &gs, v);
            let nm = |s: &State| set.iter().map(|&(g, i)| format!("{}[{}]", self.g(g).name(s.haps[g][i].class), s.haps[g][i].cost)).collect::<Vec<_>>().join("+");
            eprintln!("truth {} {v:.1} against {} {:.1}", nm(&t), nm(s), self.total(s, &gs));
            let mut d: Vec<(f64, usize)> = (0..s.e.len()).map(|p| (((s.e[p].max(0.0) + self.floor) / (t.e[p].max(0.0) + self.floor)).ln(), p)).collect();
            d.sort_by(|a, b| b.0.abs().partial_cmp(&a.0.abs()).unwrap());
            for (d, p) in d.into_iter().take(30) {
                let f = |s: &State| set.iter().filter_map(|&(g, i)| { let r = self.g(g); let k = r.g.pairs.binary_search(&p).ok()?; let h = &s.haps[g][i]; Some(format!("{}@{:.0}:{:.1}/{:.1}", &r.name(h.class)[3..7], r.g.place[k], -r.x(h.class)[k].ln(), -h.q[k].ln())) }).collect::<Vec<_>>().join(" ");
                eprintln!("  {d:.1}\t{}\t{}", f(&t), f(s));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db::Allele;

    fn db(cds: &[&str]) -> Db {
        let al = |(i, c): (usize, &&str)| Allele { name: format!("KIR3DL3*{:03}", i + 1), gene: "KIR3DL3".into(), seq: String::new(), genomic: true, backbone: None, exons: vec![], filled: vec![], partial: false, cds: c.to_string(), alt: None, panel: None };
        Db { schema: String::new(), release: String::new(), genes: vec![], alleles: cds.iter().enumerate().map(al).collect(), cn_groups: vec!["KIR3DL3".into()], cn_kmers: vec![], flank_kmers: vec![], cn_shared: vec![], rev: 1 }
    }

    fn rnd(seed: u64) -> impl FnMut() -> usize {
        let mut x = seed;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 20) as usize
        }
    }

    /// the search over blocks of places finds the best path of the plain search over all backgrounds
    #[test]
    fn blocks_equal_plain_search() {
        let names: Vec<String> = (0..24).map(|i| format!("C{}", i / 2)).collect();
        let d = db(&names.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        let cand: Vec<usize> = (0..24).collect();
        let pairs: Vec<usize> = (0..150).collect();
        let mut r = rnd(77);
        for _ in 0..5 {
            // haplotype-like backgrounds: long pieces of four founders
            let founder: Vec<Vec<f64>> = (0..4).map(|_| (0..150).map(|_| (-((r() % 4) as f64)).exp()).collect()).collect();
            let intron: Vec<Vec<f64>> = (0..24).map(|_| { let mut f = r() % 4; (0..150).map(|k| { if r() % 40 == 0 { f = r() % 4 } founder[f][k] }).collect() }).collect();
            let g = Group { db: &d, cand: &cand, pairs: &pairs, exon: vec![vec![1.0; 150]; 24], intron: intron.clone(), place: (0..150).map(|k| k as f64).collect(), len: vec![1; 24], prior: vec![0.0; 24], switch: 2.0 };
            let q = Ready::new(g);
            let rest: Vec<f64> = (0..150).map(|_| 0.01 + (r() % 100) as f64 / 100.0).collect();
            let h = q.path(3, &rest);
            let got: f64 = h.q.iter().zip(&rest).map(|(a, b)| (1.0 + a / b).ln()).sum::<f64>() - h.cost;
            let mut s: Vec<f64> = (0..24).map(|b| if b / 2 == 3 { 0.0 } else { -2.0 }).collect();
            for k in 0..150 {
                if k > 0 {
                    let top = s.iter().cloned().fold(f64::MIN, f64::max) - 2.0;
                    s.iter_mut().for_each(|v| *v = v.max(top));
                }
                for b in 0..24 {
                    s[b] += (1.0 + intron[b][k] / rest[k]).ln();
                }
            }
            let want = s.iter().cloned().fold(f64::MIN, f64::max);
            assert!((got - want).abs() < 1e-6, "{got} {want}");
        }
    }

    /// two alleles and their reciprocal recombinants: reads that tell the start from the end only in
    /// the introns between lead from the wrong pair to the right one, which needs both copies at once
    #[test]
    fn crossed_pair_is_found() {
        // classes: A = x..x, B = y..y, C = x..y, D = y..x; 30 pairs in exon 1, 40 in the intron, 30 in the last exon
        let d = db(&["A", "B", "C", "D"]);
        let cand = [0, 1, 2, 3];
        let n = 200;
        let pairs: Vec<usize> = (0..n).collect();
        // the sample is A + B: pair k comes from A when even, from B when odd
        let ends = [(0, 0), (1, 1), (0, 1), (1, 0)];
        let bad = (-10.0f64).exp();
        let exon: Vec<Vec<f64>> = ends.iter().map(|e| (0..n).map(|k| { let from = k % 2; if k < 60 { if e.0 == from { 1.0 } else { bad } } else if k >= 140 { if e.1 == from { 1.0 } else { bad } } else { 1.0 } }).collect()).collect();
        // introns: every entry has those of its first half up to the middle, then of its second; the
        // pairs around the middle of A and B span it
        let intron: Vec<Vec<f64>> = ends.iter().map(|e| (0..n).map(|k| { let from = k % 2; if (60..140).contains(&k) { if (90..110).contains(&k) { if *e == (from, from) { 1.0 } else { (-5.0f64).exp() } } else if (if k < 100 { e.0 } else { e.1 }) == from { 1.0 } else { (-1.0f64).exp() } } else { 1.0 } }).collect()).collect();
        let g = Group { db: &d, cand: &cand, pairs: &pairs, exon, intron, place: (0..n).map(|k| k as f64).collect(), len: vec![1; 4], prior: vec![0.0; 4], switch: 12.0 };
        let mut m = Model { groups: vec![Some(Ready::new(g))], floor: 0.01, margin: 3.0, cross: true, fresh: true, fresh_two: true, moved: 0.0, phase: 0.0, absent: vec![], debug: false, known: None, linked: vec![None], paths: vec![] };
        let (now, _) = m.fit(n, &[vec![2, 3]]);
        let mut now = now[0].clone();
        now.sort_unstable();
        assert_eq!(now, vec![0, 1]);
    }

    /// two genes with the same start: which start belongs to which gene is only seen in the few pairs of
    /// one gene alone, and the right pair of entries is found from scratch
    #[test]
    fn two_genes_exchange_their_start() {
        // 160 shared pairs, half from each start; 20 pairs of the first gene alone, 20 of the second
        let n = 200;
        let bad = (-10.0f64).exp();
        let group = |own: std::ops::Range<usize>| {
            let pairs: Vec<usize> = (0..160).chain(own).collect();
            // entry 0 has start 0, entry 1 start 1; the pairs of one gene alone come from its entry 1
            let exon: Vec<Vec<f64>> = (0..2).map(|a| pairs.iter().map(|&k| if (if k < 160 { k % 2 } else { 1 }) == a { 1.0 } else { bad }).collect()).collect();
            (pairs, exon)
        };
        let ((p0, x0), (p1, x1)) = (group(160..180), group(180..200));
        // the second gene: its entry 1 has start 0
        let x1: Vec<Vec<f64>> = (0..2).map(|a| (0..180).map(|k| if k < 160 { x1[1 - a][k] } else { x1[a][k] }).collect()).collect();
        let g = |pairs: &'static [usize], exon: Vec<Vec<f64>>| Group { db: Box::leak(Box::new(db(&["A", "B"]))), cand: &[0, 1], pairs, exon, intron: vec![vec![1.0; 180]; 2], place: (0..180).map(|k| k as f64).collect(), len: vec![1; 2], prior: vec![0.0; 2], switch: 12.0 };
        let m = Model { groups: vec![Some(Ready::new(g(p0.leak(), x0))), Some(Ready::new(g(p1.leak(), x1)))], floor: 0.01, margin: 3.0, cross: true, fresh: true, fresh_two: true, moved: 0.0, phase: 0.0, absent: vec![], debug: false, known: None, linked: vec![None, None], paths: vec![] };
        let mut s = State { haps: vec![vec![], vec![]], e: vec![0.0; n] };
        for g in 0..2 {
            let h = m.g(g).start(0);
            m.g(g).put(&mut s.e, &h, 1.0);
            s.haps[g].push(std::sync::Arc::new(h));
        }
        let v = m.fresh_two(&s, &[(0, 0), (1, 0)], 0.0);
        assert_eq!(v.iter().map(|x| x.1).collect::<Vec<_>>(), vec![[1, 1]]);
    }

    /// the same two bases at every place, joined differently: only then the wider margin holds
    #[test]
    fn phased_pairs() {
        let mut d = db(&["ATGAAACCC", "ATGTAACGC", "ATGAAACGC", "ATGTAACCC", "ATGAAACCG"]);
        for a in d.alleles.iter_mut() {
            a.seq = a.cds.clone();
            a.exons = vec![(1, 0, 9)];
        }
        let g = Group { db: &d, cand: &[0, 1, 2, 3, 4], pairs: &[0], exon: vec![vec![1.0]; 5], intron: vec![vec![1.0]; 5], place: vec![0.0], len: vec![9; 5], prior: vec![0.0; 5], switch: 12.0 };
        let m = Model { groups: vec![Some(Ready::new(g))], floor: 0.01, margin: 3.0, cross: true, fresh: true, fresh_two: true, moved: 0.0, phase: 12.0, absent: vec![], debug: false, known: None, linked: vec![None], paths: vec![] };
        assert!(m.phased(0, &[0, 1], &[2, 3]) && m.phased(0, &[0, 1], &[3, 2]));
        assert!(!m.phased(0, &[0, 1], &[2, 4]) && !m.phased(0, &[0, 0], &[0, 1]) && !m.phased(0, &[0], &[1]));
    }
}
