# Changelog

## 0.3.0

All-pairs distances and modularity are now correct on signed graphs.

- `all_pairs_shortest_paths` dropped pairs that never pass a negative cycle, and let a positive self-loop replace the zero distance.
- `modularity` treats positive and negative edges separately, so one community scores 0. Values on graphs with negative edges change.
- `spectral_clustering` with `k = 2` splits by sign instead of forcing equal halves.
- `label_propagation` always returns.
- `ternary-types` comes from crates.io, so the crate can be published.
