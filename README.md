# phylocalc

State-compressed exact computation of phylogenetic diversity functionals on sparse abundance tables.

## Installation

Source installation needs a C++17 toolchain, such as Rtools on Windows, and the
R packages `ape`, `Matrix`, and `Rcpp`. The optional Bioconductor package
`phyloseq` enables phyloseq input and the simulator.

To install from GitHub with the `remotes` package, run this in R.

```r
remotes::install_github("Xu2Zhi1Lan2/phylocalc")
```

Run these commands from the parent of the package source directory.

```sh
R CMD build phylocalc
R CMD INSTALL phylocalc_0.1.0.tar.gz
R CMD check phylocalc_0.1.0.tar.gz
```

If you already have the source archive, you can also install it from R.

```r
install.packages("phylocalc_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Example

```r
library(phylocalc)

tree <- ape::read.tree(text = "((a:1,b:1):2,c:1);")
abundance <- matrix(c(3, 1, 0, 0, 5, 4), nrow = 3,
                    dimnames = list(c("a", "b", "c"), c("A", "B")))

pc <- pc_compile(abundance, tree)
pc_faith(pc)                             # root-inclusive Faith PD, A = 4 and B = 4
pc_qpd(pc, q = c(0, 0.5, 1, 2))          # phylogenetic Hill numbers
pc_unifrac(pc, alpha = c(0, 0.5, 1))     # generalized, unweighted and weighted distances
pc_aggregate(pc, "A")                    # compressed tree for one sample
pc_aggregate(pc, "A", "B")               # compressed tree for a sample pair
```

Taxon names are required and must match tree tip labels. Use `taxa_are_rows = FALSE`
for a sample-by-taxon matrix. Metric functions accept `n_threads` for OpenMP builds.

## Simulation

The simulator requires the optional `phyloseq` package.

```r
sim <- sim_phylo_dgp(n = 8, p = 30, mean_richness = 8, seed = 100)
pc_faith(pc_compile(sim$physeq))
```

The [DGP demo](inst/examples/dgp-demo.R) simulates a clade-level shift in
prevalence and abundance with a fixed seed. It summarizes richness, Faith PD,
and Hill diversity by group and computes a generalized UniFrac ordination.
Run it from a clone of the repository.

```sh
Rscript inst/examples/dgp-demo.R
```

## Verification

Package checks use synthetic data in `tests/package-metrics.R`.

## Structure

Two layers, matching the paper's framing.

1. **Aggregation.** `stream_vtree()` takes a sample's active tips in Euler order, or the merged tips of a pair. A single stack scan builds the virtual tree and aggregates descendant mass bottom up. Each virtual edge `u -> v` is emitted once, as soon as the subtree under `v` is complete, together with `L = d(v) - d(u)` and the state `M(v)`. The state is constant along the compressed path, so nothing is lost. The cost is O(k) given O(1) LCA. The state type is templated: `double` for one sample, `Pair` for two.
2. **Functionals.** A reducer is a small functor `(u, v, L, state)` that accumulates `sum L f(state)`. Faith, the fused qPD profile and the fused UU / WU / GUniFrac grid are all written as reducers. A new index only needs a new reducer; the aggregation layer is reused unchanged.

## Current limitations

- LCA uses a sparse-table RMQ over the preorder, which costs O(V log V) memory. That is fine up to about 1e6 tips. For larger trees it should be replaced by a block-decomposed RMQ or Schieber–Vishkin to get O(V) memory.
- The dense path (Algorithm 1) is in C++ (`pc_*_dense`, single-threaded, scalar). There is no adaptive dispatcher yet.
- The q and alpha grids use `exp(q log a)` per edge. The arithmetic-grid recurrence is not implemented yet.
