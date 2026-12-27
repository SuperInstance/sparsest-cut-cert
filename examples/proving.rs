use sparsest_cut_cert::{distributed_lambda2, Graph};
fn main() {
    let mut g = Graph::new(6);
    for (a, b) in [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (2, 3)] {
        g.add_edge(a, b, 1.0).unwrap();
    }
    let cert = g.certificate().unwrap();
    println!(
        "lower={:.12} upper={:.12} lambda2={:.12} exact={:.12} gap={:.6}",
        cert.lower,
        cert.upper,
        cert.lambda2,
        g.exact_conductance().unwrap(),
        cert.gap_ratio()
    );
    let (est, rounds, msgs) = distributed_lambda2(&g, 300).unwrap();
    println!("distributed_est={est:.12} rounds={rounds} messages={msgs}");
}
