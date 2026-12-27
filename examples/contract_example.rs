// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use ternary_graph::{shortest_paths, Ternary, TernaryGraph};
    let mut g = TernaryGraph::new(4, false);
    g.add_edge(0, 1, Ternary::Positive);
    g.add_edge(1, 2, Ternary::Positive);
    assert_eq!(shortest_paths(&g, 0)[2], Some(2.0));
}
