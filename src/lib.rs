//! Sparsest-cut / conductance certificates: a checkable bracket, not
//! just a number.
//!
//! For an undirected weighted graph, conductance of a set `S` is
//! `phi(S) = cut(S, complement) / min(vol(S), vol(complement))`, and
//! `phi(G) = min_S phi(S)`. Exact sparsest cut is NP-hard in general,
//! so this crate's product is a **certificate bracket**
//! `[lower, upper]` with `lower <= phi(G) <= upper`, where:
//!
//! * `upper` is the conductance of an explicit set (sweep cut of the
//!   Fiedler vector) — anyone can re-measure it;
//! * `lower = lambda_2 / 2` from Cheeger's inequality, with `lambda_2`
//!   the second eigenvalue of the normalized Laplacian, computed by an
//!   exact Jacobi eigensolver for small graphs;
//! * for `n <= 22`, brute-force exact `phi(G)` is available and the
//!   tests verify the bracket contains it on every fixture — the
//!   honest-constants check spectral methods usually skip.
//!
//! Distributed angle (cf. arXiv:2508.19898, eigenvalue estimation for
//! distributed sparsest cut): [`distributed_lambda2`] estimates
//! `lambda_2` by deflated power iteration where each iteration is one
//! round of neighbor exchanges (gossip), and reports the message count
//! — the communication cost is part of the receipt. The paper's
//! asymptotic guarantees are cited, not reproved; what is reproduced
//! is convergence of the estimator to the exact `lambda_2` on fixtures.
//!
//! Zero dependencies.
//!
//! ```
//! use sparsest_cut_cert::Graph;
//! // Two triangles joined by one bridge: conductance is small and the
//! // bracket must contain the exact value 1/7 (cut 1, volume 7).
//! let mut g = Graph::new(6);
//! for (a, b) in [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(2,3)] {
//!     g.add_edge(a, b, 1.0).unwrap();
//! }
//! let cert = g.certificate().unwrap();
//! assert!(cert.lower <= 1.0/7.0 && 1.0/7.0 <= cert.upper);
//! assert!((g.exact_conductance().unwrap() - 1.0/7.0).abs() < 1e-12);
//! ```

#![forbid(unsafe_code)]
// Matrix/index arithmetic reads clearest with explicit indices.
#![allow(clippy::needless_range_loop)]

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    Empty,
    BadVertex,
    BadWeight,
    /// A vertex has degree 0: normalized Laplacian undefined.
    IsolatedVertex(usize),
    /// Graph is disconnected: phi(G) = 0 exactly, lambda_2 = 0.
    Disconnected,
    /// Brute force refused above 22 vertices.
    TooLargeForExact(usize),
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Error {}

#[derive(Debug, Clone)]
pub struct Graph {
    n: usize,
    w: Vec<Vec<f64>>, // symmetric adjacency weights
}

impl Graph {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            w: vec![vec![0.0; n]; n],
        }
    }
    pub fn order(&self) -> usize {
        self.n
    }
    pub fn add_edge(&mut self, a: usize, b: usize, weight: f64) -> Result<(), Error> {
        if a >= self.n || b >= self.n || a == b {
            return Err(Error::BadVertex);
        }
        if !weight.is_finite() || weight <= 0.0 {
            return Err(Error::BadWeight);
        }
        self.w[a][b] += weight;
        self.w[b][a] += weight;
        Ok(())
    }
    pub fn degree(&self, v: usize) -> f64 {
        self.w[v].iter().sum()
    }
    pub fn volume(&self, set: &[bool]) -> f64 {
        (0..self.n)
            .filter(|&i| set[i])
            .map(|i| self.degree(i))
            .sum()
    }
    pub fn cut_weight(&self, set: &[bool]) -> f64 {
        let mut c = 0.0;
        for i in 0..self.n {
            if set[i] {
                for j in 0..self.n {
                    if !set[j] {
                        c += self.w[i][j];
                    }
                }
            }
        }
        c
    }
    /// Conductance of an explicit set; `None` for empty/full sets.
    pub fn conductance(&self, set: &[bool]) -> Option<f64> {
        let total = self.volume(&vec![true; self.n]);
        let vol = self.volume(set);
        let denom = vol.min(total - vol);
        if denom <= 0.0 {
            return None;
        }
        Some(self.cut_weight(set) / denom)
    }

    /// Exact `phi(G)` by enumeration (n <= 22). The ground truth the
    /// spectral bracket is audited against.
    pub fn exact_conductance(&self) -> Result<f64, Error> {
        if self.n < 2 {
            return Err(Error::Empty);
        }
        if self.n > 22 {
            return Err(Error::TooLargeForExact(self.n));
        }
        let mut best = f64::INFINITY;
        // Fix vertex 0 in S to halve the enumeration.
        for mask in 0..(1u64 << (self.n - 1)) {
            let mut set = vec![false; self.n];
            set[0] = true;
            for i in 1..self.n {
                set[i] = (mask >> (i - 1)) & 1 == 1;
            }
            if set.iter().all(|&x| x) {
                continue;
            }
            if let Some(phi) = self.conductance(&set) {
                best = best.min(phi);
            }
        }
        Ok(best)
    }

    fn normalized_laplacian(&self) -> Result<Vec<Vec<f64>>, Error> {
        let mut l = vec![vec![0.0; self.n]; self.n];
        for i in 0..self.n {
            let di = self.degree(i);
            if di <= 0.0 {
                return Err(Error::IsolatedVertex(i));
            }
            for j in 0..self.n {
                let dj = self.degree(j);
                l[i][j] = if i == j {
                    1.0
                } else {
                    -self.w[i][j] / (di * dj).sqrt()
                };
            }
        }
        Ok(l)
    }

    /// Eigenpairs of the normalized Laplacian, ascending, via cyclic
    /// Jacobi rotations (exact enough for certificates at small n;
    /// residuals are checkable from the returned vectors).
    pub fn laplacian_eigen(&self) -> Result<Vec<(f64, Vec<f64>)>, Error> {
        let mut a = self.normalized_laplacian()?;
        let n = self.n;
        let mut v = vec![vec![0.0; n]; n];
        for i in 0..n {
            v[i][i] = 1.0;
        }
        for _sweep in 0..100 {
            let off: f64 = (0..n)
                .flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j)))
                .map(|(i, j)| a[i][j] * a[i][j])
                .sum::<f64>()
                .sqrt();
            if off < 1e-13 {
                break;
            }
            for p in 0..n {
                for q in (p + 1)..n {
                    if a[p][q].abs() < 1e-15 {
                        continue;
                    }
                    // Stable Jacobi rotation annihilating a[p][q]
                    // (Numerical Recipes formulation).
                    let tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                    let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = t * c;
                    for k in 0..n {
                        let (akp, akq) = (a[k][p], a[k][q]);
                        a[k][p] = c * akp - s * akq;
                        a[k][q] = s * akp + c * akq;
                    }
                    for k in 0..n {
                        let (apk, aqk) = (a[p][k], a[q][k]);
                        a[p][k] = c * apk - s * aqk;
                        a[q][k] = s * apk + c * aqk;
                    }
                    for k in 0..n {
                        let (vkp, vkq) = (v[k][p], v[k][q]);
                        v[k][p] = c * vkp - s * vkq;
                        v[k][q] = s * vkp + c * vkq;
                    }
                }
            }
        }
        let mut pairs: Vec<(f64, Vec<f64>)> = (0..n)
            .map(|i| (a[i][i], (0..n).map(|k| v[k][i]).collect()))
            .collect();
        pairs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
        Ok(pairs)
    }

    /// The certificate bracket `[lambda_2/2, best sweep conductance]`
    /// plus the witness set achieving the upper end.
    pub fn certificate(&self) -> Result<Certificate, Error> {
        if self.n < 2 {
            return Err(Error::Empty);
        }
        let eigen = self.laplacian_eigen()?;
        let lambda2 = eigen[1].0;
        if lambda2 < 1e-10 {
            return Err(Error::Disconnected);
        }
        // Sweep cut: order by Fiedler coordinate / sqrt(degree)
        // (the standard embedding), try every prefix.
        let fiedler = &eigen[1].1;
        let mut order: Vec<usize> = (0..self.n).collect();
        order.sort_by(|&i, &j| {
            let xi = fiedler[i] / self.degree(i).sqrt();
            let xj = fiedler[j] / self.degree(j).sqrt();
            xi.partial_cmp(&xj).unwrap()
        });
        let mut set = vec![false; self.n];
        let mut best = (f64::INFINITY, set.clone());
        for &vtx in &order[..self.n - 1] {
            set[vtx] = true;
            if let Some(phi) = self.conductance(&set) {
                if phi < best.0 {
                    best = (phi, set.clone());
                }
            }
        }
        Ok(Certificate {
            lower: lambda2 / 2.0,
            upper: best.0,
            lambda2,
            witness: best.1,
        })
    }
}

/// A checkable bracket on `phi(G)`: `lower <= phi(G) <= upper`, and
/// `witness` is a set whose conductance equals `upper`.
#[derive(Debug, Clone, PartialEq)]
pub struct Certificate {
    pub lower: f64,
    pub upper: f64,
    pub lambda2: f64,
    pub witness: Vec<bool>,
}

impl Certificate {
    /// Multiplicative gap of the bracket; 1.0 would be exact.
    pub fn gap_ratio(&self) -> f64 {
        self.upper / self.lower
    }
    /// Re-measure the witness against the graph — the skeptic's check.
    pub fn verify_witness(&self, g: &Graph) -> bool {
        match g.conductance(&self.witness) {
            Some(phi) => (phi - self.upper).abs() < 1e-9 && self.lower <= self.upper,
            None => false,
        }
    }
}

/// Distributed estimate of `lambda_2`: deflated power iteration on
/// the lazy walk `M = I - L_norm/2` (eigenvalues `1 - lambda_i/2` in
/// `[0,1]` — the shift matters: unshifted iteration on bipartite
/// graphs converges to the `lambda_max = 2` mode instead), where each iteration
/// is one gossip round — every vertex sends its current value to each
/// neighbor. Returns `(estimate, rounds, messages)`; the message count
/// is the communication receipt. Deterministic start vector.
pub fn distributed_lambda2(g: &Graph, rounds: usize) -> Result<(f64, usize, u64), Error> {
    let n = g.order();
    if n < 2 {
        return Err(Error::Empty);
    }
    let l = g.normalized_laplacian()?;
    // Top eigenvector of M is sqrt(degree) direction (lambda_1 = 0);
    // deflate against it every round.
    let mut top: Vec<f64> = (0..n).map(|i| g.degree(i).sqrt()).collect();
    let norm = top.iter().map(|x| x * x).sum::<f64>().sqrt();
    top.iter_mut().for_each(|x| *x /= norm);
    let mut x: Vec<f64> = (0..n)
        .map(|i| ((i as f64 + 1.0) * 0.618_033_988_75).fract() - 0.5)
        .collect();
    let edges: u64 = (0..n)
        .map(|i| (0..n).filter(|&j| g.w[i][j] > 0.0).count() as u64)
        .sum();
    let mut messages = 0u64;
    let mut estimate = 0.0;
    for _ in 0..rounds {
        // Deflate, normalize.
        let dot: f64 = x.iter().zip(&top).map(|(a, b)| a * b).sum();
        for i in 0..n {
            x[i] -= dot * top[i];
        }
        let norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm < 1e-14 {
            break;
        }
        x.iter_mut().for_each(|v| *v /= norm);
        // One gossip round: y = M x = x - (L x)/2 (neighbor exchange).
        let mut y = x.clone();
        for i in 0..n {
            let mut lx = 0.0;
            for j in 0..n {
                lx += l[i][j] * x[j];
            }
            y[i] -= 0.5 * lx;
        }
        messages += edges;
        // Rayleigh quotient: lambda_2 = 2 * (1 - x^T M x).
        estimate = 2.0 * (1.0 - x.iter().zip(&y).map(|(a, b)| a * b).sum::<f64>());
        x = y;
    }
    Ok((estimate, rounds, messages))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn barbell() -> Graph {
        let mut g = Graph::new(6);
        for (a, b) in [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (2, 3)] {
            g.add_edge(a, b, 1.0).unwrap();
        }
        g
    }
    fn cycle(n: usize) -> Graph {
        let mut g = Graph::new(n);
        for i in 0..n {
            g.add_edge(i, (i + 1) % n, 1.0).unwrap();
        }
        g
    }
    fn complete(n: usize) -> Graph {
        let mut g = Graph::new(n);
        for i in 0..n {
            for j in (i + 1)..n {
                g.add_edge(i, j, 1.0).unwrap();
            }
        }
        g
    }
    fn grid(rows: usize, cols: usize) -> Graph {
        let mut g = Graph::new(rows * cols);
        for r in 0..rows {
            for c in 0..cols {
                if c + 1 < cols {
                    g.add_edge(r * cols + c, r * cols + c + 1, 1.0).unwrap();
                }
                if r + 1 < rows {
                    g.add_edge(r * cols + c, (r + 1) * cols + c, 1.0).unwrap();
                }
            }
        }
        g
    }

    #[test]
    fn bracket_contains_exact_on_fixtures() {
        for g in [
            barbell(),
            cycle(10),
            cycle(12),
            complete(8),
            grid(3, 4),
            grid(4, 4),
        ] {
            let cert = g.certificate().unwrap();
            let exact = g.exact_conductance().unwrap();
            assert!(cert.verify_witness(&g));
            assert!(
                cert.lower <= exact + 1e-9 && exact <= cert.upper + 1e-9,
                "bracket [{}, {}] misses exact {exact}",
                cert.lower,
                cert.upper
            );
            // Cheeger upper side: phi <= sqrt(2 lambda_2) must also hold
            // for the exact value (the other half of the inequality).
            assert!(exact <= (2.0 * cert.lambda2).sqrt() + 1e-9);
        }
    }

    #[test]
    fn known_values() {
        // Complete graph K_n: phi = ceil(n/2)/(n-1)... for K_8, S=4:
        // cut 16, vol 28 -> 4/7.
        let g = complete(8);
        assert!((g.exact_conductance().unwrap() - 4.0 / 7.0).abs() < 1e-12);
        // Cycle C_10: half-cycle cut 2, vol 10 -> 0.2.
        assert!((cycle(10).exact_conductance().unwrap() - 0.2).abs() < 1e-12);
        // lambda_2 of K_n normalized Laplacian = n/(n-1).
        let cert = g.certificate().unwrap();
        assert!((cert.lambda2 - 8.0 / 7.0).abs() < 1e-9);
    }

    #[test]
    fn distributed_estimate_converges_to_exact_lambda2() {
        for g in [barbell(), cycle(12), grid(3, 4)] {
            let exact = g.certificate().unwrap().lambda2;
            let (est, rounds, messages) = distributed_lambda2(&g, 300).unwrap();
            assert!(
                (est - exact).abs() < 0.02,
                "est {est} vs exact {exact} after {rounds} rounds"
            );
            assert!(messages > 0);
            // More rounds never hurt much on these fixtures.
            let (est50, _, _) = distributed_lambda2(&g, 50).unwrap();
            assert!((est - exact).abs() <= (est50 - exact).abs() + 0.01);
        }
    }

    #[test]
    fn errors_typed() {
        let mut g = Graph::new(3);
        g.add_edge(0, 1, 1.0).unwrap();
        assert_eq!(g.certificate(), Err(Error::IsolatedVertex(2)));
        let mut h = Graph::new(4);
        h.add_edge(0, 1, 1.0).unwrap();
        h.add_edge(2, 3, 1.0).unwrap();
        assert_eq!(h.certificate(), Err(Error::Disconnected));
        assert_eq!(h.exact_conductance().unwrap(), 0.0);
        assert_eq!(g.add_edge(0, 0, 1.0), Err(Error::BadVertex));
        assert_eq!(g.add_edge(0, 1, -1.0), Err(Error::BadWeight));
    }
}
