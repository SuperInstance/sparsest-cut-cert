# sparsest-cut-cert

**Sparsest-cut certificates, not just numbers** — a Cheeger bracket
`[λ₂/2, sweep-cut conductance]` with a witness set anyone can
re-measure, an exact brute-force audit for small graphs, and a
distributed gossip eigenvalue estimator that reports its message
count. Zero-dependency Rust.

## Why this exists (negative space)
Graph partitioning in Rust means float eigensolvers that emit a
number and ask for trust; at scouting time (2026-12-27) there was no
crate whose product is a *checkable bracket* on conductance. Spectral
methods are usually sold without their constants. Cheeger's
inequality has honest constants — `λ₂/2 ≤ φ(G) ≤ √(2λ₂)` — so the
certificate can be audited end-to-end, and for n≤22 against exact
enumeration. Distributed sparsest cut via eigenvalue estimation
(arXiv:2508.19898) is the research frontier this miniaturizes.

## Theory in one paragraph
Conductance `φ(S) = cut(S,S̄)/min(vol S, vol S̄)`; `φ(G)` is its
minimum. Exact sparsest cut is NP-hard, but the normalized
Laplacian's second eigenvalue brackets it (Cheeger), and sweeping
prefixes of the Fiedler-vector ordering produces a concrete set
whose conductance is the bracket's upper end. The distributed
estimator runs deflated power iteration on the lazy walk `I − L_norm/2`
(the shift matters: unshifted iteration on bipartite graphs converges
to the λ_max=2 mode — caught by the grid fixture) where each
iteration is one neighbor-exchange round — communication is counted,
because in a distributed setting the messages *are* the cost.

## Quick start
```rust
use sparsest_cut_cert::Graph;
let mut g = Graph::new(6);
for (a,b) in [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(2,3)] {
    g.add_edge(a, b, 1.0).unwrap();
}
let cert = g.certificate().unwrap();   // two triangles + bridge
assert!(cert.lower <= 1.0/7.0 && 1.0/7.0 <= cert.upper);
assert!(cert.verify_witness(&g));
```

## API guide
- `Graph::add_edge`, `conductance(&set)`, `cut_weight`, `volume`.
- `certificate()` → `Certificate { lower, upper, lambda2, witness }`,
  `gap_ratio()`, `verify_witness(&g)`.
- `exact_conductance()` — ground truth, n≤22.
- `distributed_lambda2(&g, rounds)` → `(estimate, rounds, messages)`.
- `laplacian_eigen()` — Jacobi eigenpairs, residuals checkable.

## Proving-ground numbers
Bracket contains exact φ on barbell, C₁₀, C₁₂, K₈ (φ=4/7 exactly),
3×4 and 4×4 grids; Cheeger upper side `φ ≤ √(2λ₂)` also verified.
λ₂(K₈)=8/7 recovered to 1e-9. Gossip estimator within 0.02 of exact
λ₂ after 300 rounds on fixtures, message count reported. Identical
output Thor (aarch64) ↔ ProArt (x86_64) via `examples/proving.rs`.

## Honest limitations
- Jacobi eigensolver is O(n³): certificates are for small/medium
  graphs and for auditing, not for million-vertex partitioning.
- The bracket can be loose (gap ratio is reported, not hidden) —
  that looseness is Cheeger's, and stating it is the point.
- arXiv:2508.19898's asymptotic distributed guarantees are **not**
  reproved; estimator convergence on fixtures is what's reproduced.

## Near-miss routing (when NOT to use this)
- Spectral gap of a Markov chain / mixing time → `certified-spectral-gap`,
  `mixing-certificates`, `hardcore-mixing`.
- Community detection at scale → a Louvain/Leiden implementation.
- Exact integer spectral invariants → `exact-int-linalg`.

## What goes with it
`certified-spectral-gap` (eigenvalue enclosures), `mixing-certificates`
(Doeblin/coupling), `obstruction-consensus` (sheaf disagreement),
`submodular-coordination` (choosing what to cut/claim under budget).

## Help improve
Wanted: Lanczos with residual certificates for larger n, local
push-based conductance (Andersen–Chung–Lang) with the same bracket
discipline, weighted-demand sparsest cut. Claims need numbers.

## References
Cheeger (1970); Chung, *Spectral Graph Theory*; Spielman–Teng local
clustering; arXiv:2508.19898 (distributed sparsest cut via eigenvalue
estimation — motivation). MIT, zero dependencies.
