library(phylocalc)

expect_error <- function(expr, text) {
  error <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(error, "error"), grepl(text, conditionMessage(error), fixed = TRUE))
}

tree <- ape::read.tree(text = "((a:1,b:1):2,c:1);")
abundance <- matrix(c(3, 1, 0, 0, 5, 4), nrow = 3,
                    dimnames = list(c("a", "b", "c"), c("A", "B")))

# Taxon names must be checked on the taxon axis in either orientation.
expect_error(pc_compile(unname(abundance), tree), "taxon names are required")
expect_error(pc_compile(unname(t(abundance)), tree, taxa_are_rows = FALSE),
             "taxon names are required")
for (label in c(NA_character_, "", " ")) {
  bad <- abundance
  rownames(bad)[1] <- label
  expect_error(pc_compile(bad, tree), "taxon names are required")
}
bad <- abundance
rownames(bad)[1] <- "b"
expect_error(pc_compile(bad, tree), "taxon names must be unique")
rownames(bad)[1] <- "missing_tip"
expect_error(pc_compile(bad, tree), "taxa not found among tree tips: missing_tip")
bad <- abundance
bad[1, 1] <- NA_real_
expect_error(pc_compile(bad, tree), "abundances must be finite numbers")

pc <- pc_compile(abundance, tree)
faith <- pc_faith(pc)
qpd <- pc_qpd(pc, q = c(0, 0.5, 1, 2))
unifrac <- pc_unifrac(pc)
stopifnot(
  identical(faith, c(A = 4, B = 4)),
  identical(qpd[, "q_0"], faith),
  identical(dim(unifrac), c(2L, 2L, 5L)),
  all(unifrac["A", "A", ] == 0),
  identical(unifrac["A", "B", ], unifrac["B", "A", ]),
  isTRUE(all.equal(unname(unifrac["A", "B", "d_UW"]), 2 / 5)),
  isTRUE(all.equal(unname(unifrac["A", "B", "d_W"]), 43 / 92)),
  isTRUE(all.equal(unifrac[, , "d_1"], unifrac[, , "d_W"])),
  identical(unifrac, pc_unifrac(pc, n_threads = 2L))
)

reordered <- abundance[c("c", "a", "b"), ]
transposed <- pc_compile(t(reordered), tree, taxa_are_rows = FALSE)
as_sparse <- pc_compile(Matrix::Matrix(reordered, sparse = TRUE), tree)
subset <- pc_compile(abundance[c("a", "b"), , drop = FALSE], tree)
restored <- unserialize(serialize(pc, NULL))
stopifnot(
  identical(pc_faith(transposed), faith),
  identical(pc_faith(as_sparse), faith),
  identical(pc_faith(subset), c(A = 4, B = 3)),
  identical(pc_faith(restored), faith),
  any(grepl("compiled object: 2 samples", capture.output(print(pc)), fixed = TRUE))
)

single <- pc_aggregate(pc, "A")
pair <- pc_aggregate(pc, 1L, "B")
stopifnot(
  identical(sum(single$L), 4),
  identical(single$M[match(c("a", "b"), single$label)], c(0.75, 0.25)),
  anyNA(single$label),
  all(c("M1", "M2") %in% names(pair))
)

trifurcation <- ape::read.tree(text = "(a:1,b:2,c:3);")
rooted_at_internal_node <- suppressWarnings(pc_compile(abundance, trifurcation))
stopifnot(
  identical(pc_faith(rooted_at_internal_node), c(A = 3, B = 5)),
  isTRUE(all.equal(pc_unifrac(rooted_at_internal_node)["A", "B", "d_UW"], 2 / 3))
)

empty_abundance <- abundance
empty_abundance[, "A"] <- 0
empty <- suppressWarnings(pc_compile(empty_abundance, tree))
stopifnot(
  identical(pc_faith(empty), c(A = 0, B = 4)),
  all(is.nan(pc_qpd(empty, q = c(0.5, 1, 2))["A", ])),
  all(pc_unifrac(empty)["A", "B", ] == 1),
  nrow(pc_aggregate(empty, "A")) == 0L
)
expect_error(pc_qpd(pc, q = Inf), "q must contain finite")
expect_error(pc_unifrac(pc, alpha = NA_real_), "alpha must contain finite")
expect_error(pc_faith(pc, n_threads = 0), "n_threads must be a positive integer")

if (requireNamespace("phyloseq", quietly = TRUE)) {
  sim <- sim_phylo_dgp(n = 8, p = 30, mean_richness = 8, seed = 100)
  matrix_input <- methods::as(phyloseq::otu_table(sim$physeq), "matrix")
  stopifnot(inherits(sim$physeq, "phyloseq"), length(sim$truth$Z) == 8L,
            identical(pc_faith(pc_compile(sim$physeq)),
                      pc_faith(pc_compile(matrix_input, sim$truth$tree))))
}
