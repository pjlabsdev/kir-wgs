//! What the other genes say about the alleles of one: known haplotypes carry certain alleles
//! together (KIR3DL2*001+*024 against *010+*013 fit the reads alike, but only one of the pairs goes
//! with the KIR3DL1 alleles next to them). The two haplotypes of a sample are read as mosaics of
//! the known ones, gene by gene; with everything but one gene fixed this gives the probability of
//! every set of alleles there.
use rayon::prelude::*;

/// an allele no known haplotype has there
const OTHER: f64 = 0.05;
/// a copy more or less than the known haplotypes have
const COPY: f64 = 0.01;
/// new pair of known haplotypes from one gene to the next, and where the two halves of the region
/// and the framework gene at the start recombine freely
const CHANGE: f64 = 0.15;
const LOOSE: f64 = 0.6;

const ORDER: [&str; 16] = ["KIR3DL3", "KIR2DS2", "KIR2DL2", "KIR2DL3", "KIR2DP1", "KIR2DL1", "KIR3DP1", "KIR2DL4", "KIR3DL1", "KIR3DS1", "KIR2DL5", "KIR2DS3", "KIR2DS5", "KIR2DS1", "KIR2DS4", "KIR3DL2"];

/// alleles (classes) of the known haplotypes per gene
pub struct Known {
    /// genes in their order on the chromosome, as group numbers, with the change before each
    order: Vec<(usize, f64)>,
    /// per group: different sets of classes, and which one every haplotype has
    sets: Vec<Vec<Vec<usize>>>,
    of: Vec<Vec<usize>>,
    /// per group: share of every class among the known copies
    share: Vec<Vec<f64>>,
    n: usize,
}

/// probability of the sets of alleles of one gene, given the other genes
pub struct Prior {
    /// (weight, alleles of both haplotypes together)
    pairs: Vec<(f64, Vec<usize>)>,
    share: Vec<f64>,
}

fn fits(call: &[usize], both: &[usize], share: &[f64]) -> f64 {
    let mut left = [false; 16];
    let n = both.len().min(16);
    let mut p = 1.0;
    for &c in call {
        match (0..n).find(|&i| !left[i] && both[i] == c) {
            Some(i) => left[i] = true,
            None => p *= OTHER * share[c],
        }
    }
    p * COPY.powi((call.len() as i32 - both.len() as i32).abs())
}

impl Prior {
    /// log probability of these alleles
    pub fn of(&self, call: &[usize]) -> f64 {
        self.pairs.iter().map(|(w, b)| w * fits(call, b, &self.share)).sum::<f64>().max(1e-300).ln()
    }
}

impl Known {
    /// names of the groups, number of classes of each, and (haplotype, group, class) of every known copy
    pub fn new(groups: &[String], classes: &[usize], copies: &[(String, usize, usize)]) -> Known {
        let mut names: Vec<&str> = copies.iter().map(|c| c.0.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        let ng = groups.len();
        let mut have = vec![vec![vec![]; names.len()]; ng];
        let mut share: Vec<Vec<f64>> = classes.iter().map(|&n| vec![0.5; n]).collect();
        for (h, g, c) in copies {
            have[*g][names.binary_search(&h.as_str()).unwrap()].push(*c);
            share[*g][*c] += 1.0;
        }
        for v in &mut share {
            let t: f64 = v.iter().sum();
            v.iter_mut().for_each(|x| *x /= t.max(1.0));
        }
        let mut sets = vec![];
        let mut of = vec![];
        for v in &mut have {
            v.iter_mut().for_each(|x| x.sort_unstable());
            let mut s = v.clone();
            s.sort_unstable();
            s.dedup();
            of.push(v.iter().map(|x| s.binary_search(x).unwrap()).collect());
            sets.push(s);
        }
        let order = ORDER.iter().filter_map(|n| groups.iter().position(|g| g == n).map(|g| (g, if matches!(*n, "KIR2DS2" | "KIR2DL4") { LOOSE } else { CHANGE }))).collect();
        Known { order, sets, of, share, n: names.len() }
    }

    pub fn is_empty(&self) -> bool {
        self.n < 20
    }

    /// per group the probabilities of its alleles, given the classes called in all others
    pub fn priors(&self, call: &[Vec<usize>]) -> Vec<Option<Prior>> {
        let n = self.n;
        // fit of the calls to every pair of haplotypes, per gene in order
        let fit: Vec<Vec<f64>> = self
            .order
            .par_iter()
            .map(|&(g, _)| {
                let s = &self.sets[g];
                let t: Vec<f64> = (0..s.len() * s.len()).map(|i| { let mut b = s[i / s.len()].clone(); b.extend(&s[i % s.len()]); fits(&call[g], &b, &self.share[g]) }).collect();
                let o = &self.of[g];
                (0..n * n).map(|i| t[o[i / n] * s.len() + o[i % n]]).collect()
            })
            .collect();
        // each haplotype changes on its own
        let step = |v: &[f64], ch: f64| -> Vec<f64> {
            let row: Vec<f64> = (0..n).map(|a| v[a * n..(a + 1) * n].iter().sum()).collect();
            let mut col = vec![0.0; n];
            for a in 0..n {
                for b in 0..n {
                    col[b] += v[a * n + b];
                }
            }
            let all: f64 = row.iter().sum();
            let (k, m) = (1.0 - ch, ch / n as f64);
            let mut o = vec![0.0; n * n];
            for a in 0..n {
                for b in 0..n {
                    o[a * n + b] = (k * k * v[a * n + b] + k * m * (row[a] + col[b]) + m * m * all) / all;
                }
            }
            o
        };
        let l = self.order.len();
        let mut before: Vec<Vec<f64>> = vec![vec![1.0 / (n * n) as f64; n * n]];
        for i in 1..l {
            let v: Vec<f64> = before[i - 1].iter().zip(&fit[i - 1]).map(|(a, b)| a * b).collect();
            before.push(step(&v, self.order[i].1));
        }
        let mut after = vec![1.0; n * n];
        let mut out: Vec<Option<Prior>> = call.iter().map(|_| None).collect();
        for i in (0..l).rev() {
            let g = self.order[i].0;
            let s = &self.sets[g];
            let m = s.len();
            let mut w = vec![0.0; m * m];
            let mut all = 0.0;
            for a in 0..n {
                for b in 0..n {
                    let v = before[i][a * n + b] * after[a * n + b];
                    let (x, y) = (self.of[g][a], self.of[g][b]);
                    w[x.min(y) * m + x.max(y)] += v;
                    all += v;
                }
            }
            let mut p: Vec<(f64, Vec<usize>)> = w.iter().enumerate().filter(|x| *x.1 > all * 1e-7).map(|(i, &v)| { let mut b = s[i / m].clone(); b.extend(&s[i % m]); (v / all, b) }).collect();
            p.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
            out[g] = Some(Prior { pairs: p, share: self.share[g].clone() });
            let v: Vec<f64> = after.iter().zip(&fit[i]).map(|(a, b)| a * b).collect();
            after = step(&v, self.order[i].1);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// KIR3DL2 alleles 0+1 and 2+3 are equally common, but on the known haplotypes 0 goes with the
    /// KIR3DL1 allele 0 and 1 with 1, while 2 and 3 go with others: beside KIR3DL1 0+1 the answer is 0+1
    #[test]
    fn neighbours_decide() {
        let groups: Vec<String> = ["KIR3DL1", "KIR3DL2"].iter().map(|s| s.to_string()).collect();
        let mut copies = vec![];
        for i in 0..40 {
            copies.push((format!("S{i}.h1"), 0, i % 4));
            copies.push((format!("S{i}.h1"), 1, i % 4));
        }
        let k = Known::new(&groups, &[4, 4], &copies);
        assert!(!k.is_empty());
        let p = k.priors(&[vec![0, 1], vec![2, 3]]);
        let l2 = p[1].as_ref().unwrap();
        assert!(l2.of(&[0, 1]) > l2.of(&[2, 3]) + 3.0, "{} {}", l2.of(&[0, 1]), l2.of(&[2, 3]));
        // the order of the copies does not count, and an unknown pair is unlikely, not impossible
        assert_eq!(l2.of(&[0, 1]), l2.of(&[1, 0]));
        assert!(l2.of(&[0, 0]).is_finite());
        // with a KIR3DL2 call of 2+3 fixed, KIR3DL1 is expected as 2+3
        let l1 = p[0].as_ref().unwrap();
        assert!(l1.of(&[2, 3]) > l1.of(&[0, 1]) + 3.0);
    }
}
