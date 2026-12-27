# CONTRACT — sparsest-cut-cert

## Predicts
- `certificate()` returns `[lower, upper]` with
  `lower = lambda_2/2 <= phi(G) <= upper = phi(witness)` (Cheeger),
  witness set included and re-measurable via `verify_witness`.
- `exact_conductance()` (n <= 22) is the true phi(G) by enumeration;
  tests verify the bracket contains it on every fixture.
- `distributed_lambda2(g, rounds)` estimates lambda_2 by deflated
  gossip power iteration and reports rounds + message count.

## Input contract
Undirected weighted graph, positive finite weights, no isolated
vertices (typed error), connected for certificates (`Disconnected`
error; exact conductance of a disconnected graph is 0).

## NOT for
- Large-graph production partitioning (use METIS-style tools); the
  Jacobi eigensolver is O(n^3) and exact-audit is capped at n=22.
- Directed graphs, hypergraphs, balanced-cut variants with size
  constraints — conductance only, as defined in the README.
- Reproving distributed sparsest-cut asymptotics (arXiv:2508.19898
  cited; estimator convergence reproduced, bounds not claimed).

## Cost
Certificate O(n^3) Jacobi; exact O(2^n · n^2), n<=22; gossip
O(rounds · edges) messages. Zero dependencies, forbid(unsafe).
