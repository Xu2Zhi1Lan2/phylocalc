#' @useDynLib phylocalc, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

#' Prepare a reference tree and abundance table
#'
#' Match taxa to tree tips and prepare the tree and sparse sample data for
#' repeated diversity calculations. The reference tree may contain additional
#' tips. They are kept in the tree and carry zero mass.
#'
#' @param x A matrix of finite, nonnegative abundances, or a phyloseq object.
#'   The taxon dimension must have unique, nonempty names matching tree tips.
#' @param tree An ape `phylo` object with edge lengths. Ignored for phyloseq input.
#' @param taxa_are_rows Logical. For matrix input, whether taxa are in rows.
#' @details If ape reports the tree as unrooted, such as for a basal
#'   multifurcation without a root edge, the function warns and retains the
#'   root implied by the edge matrix. A sample with zero total abundance
#'   generates a warning and contributes no branch mass.
#' @return A `pc_compiled` object for [pc_faith()], [pc_qpd()],
#'   [pc_unifrac()] and [pc_aggregate()].
#' @export
#' @examples
#' tree <- ape::read.tree(text = "((a:1,b:1):2,c:1);")
#' abundance <- matrix(c(3, 1, 0, 0, 5, 4), nrow = 3,
#'                     dimnames = list(c("a", "b", "c"), c("A", "B")))
#' pc <- pc_compile(abundance, tree)
#' pc_faith(pc)
#' pc_qpd(pc)
#' pc_unifrac(pc)[, , "d_W"]
#' pc_aggregate(pc, "A", "B")
pc_compile <- function(x, tree = NULL, taxa_are_rows = TRUE) {
  if (inherits(x, "phyloseq")) {
    tree <- phyloseq::phy_tree(x)
    X <- methods::as(phyloseq::otu_table(x), "matrix")
    if (!phyloseq::taxa_are_rows(x)) X <- t(X)
  } else {
    X <- as.matrix(x)
    if (!taxa_are_rows) X <- t(X)
  }
  taxa <- rownames(X)
  if (is.null(taxa) || anyNA(taxa) || any(!nzchar(trimws(taxa)))) {
    stop("taxon names are required on the taxon dimension of the abundance table",
         call. = FALSE)
  }
  if (anyDuplicated(taxa)) stop("taxon names must be unique", call. = FALSE)
  if (is.null(tree) || !inherits(tree, "phylo")) stop("a 'phylo' tree is required")
  if (!ape::is.rooted(tree))
    warning("ape::is.rooted() is FALSE (basal multifurcation, no root edge); ",
            "node Ntip+1 is used as the root. Root-dependent quantities (Faith PD incl. root, ",
            "qPD, UniFrac) are then defined with respect to that node.")
  if (is.null(tree$edge.length)) stop("the tree must have edge lengths")
  if ((!is.numeric(X) && !is.logical(X)) || any(!is.finite(X))) {
    stop("abundances must be finite numbers", call. = FALSE)
  }
  if (any(X < 0)) stop("negative abundances")
  if (is.null(colnames(X))) colnames(X) <- paste0("S", seq_len(ncol(X)))

  tip_id <- match(taxa, tree$tip.label)
  if (anyNA(tip_id)) stop("taxa not found among tree tips: ",
                          paste(utils::head(taxa[is.na(tip_id)]), collapse = ", "))
  ntip <- length(tree$tip.label)

  N <- colSums(X)
  if (any(!is.finite(N))) stop("sample totals must be finite", call. = FALSE)
  empty <- N == 0
  if (any(empty)) warning("samples with zero total abundance contribute no branch mass")

  ptr <- .pc_compile_tree(tree$edge, tree$edge.length, ntip)
  eo  <- .pc_tip_euler_order(ptr)                   # tip ids in Euler order
  rank_of_tip <- integer(ntip); rank_of_tip[eo] <- seq_len(ntip)

  # reorder rows ONCE by Euler rank; sparse CSC => each column is an Euler-sorted sample
  ord <- order(rank_of_tip[tip_id])
  Xr  <- sweep(X[ord, , drop = FALSE], 2, replace(N, empty, 1), "/")
  S   <- methods::as(Matrix::Matrix(Xr, sparse = TRUE), "CsparseMatrix")
  S   <- methods::as(S, "generalMatrix")
  ranks0 <- rank_of_tip[tip_id[ord]] - 1L            # 0-based Euler rank of each row
  structure(list(
    ptr = ptr, tree = tree,
    p = S@p, i = ranks0[S@i + 1L], x = S@x,
    samples = colnames(X), n = ncol(X), ntip = ntip, depth = N,
    richness = diff(S@p)
  ), class = "pc_compiled")
}

#' @exportS3Method print pc_compiled
print.pc_compiled <- function(x, ...) {
  cat(sprintf("phylocalc compiled object: %d samples, %d tree tips, nnz = %d (%.2f%%), richness median %g\n",
              x$n, x$ntip, length(x$x), 100 * length(x$x) / (x$n * x$ntip), stats::median(x$richness)))
  invisible(x)
}

.pc_ptr <- function(pc) {
  if (!.pc_ptr_valid(pc$ptr))   # e.g. after save()/load(): rebuild the backend
    pc$ptr <- .pc_compile_tree(pc$tree$edge, pc$tree$edge.length, pc$ntip)
  pc$ptr
}
.pc_sid <- function(pc, s) {
  if (is.character(s)) s <- match(s, pc$samples)
  if (is.na(s) || s < 1 || s > pc$n) stop("unknown sample")
  as.integer(s)
}

# ---------------------------------------------------------------------------
# Aggregation layer: the aggregated (virtual) tree
# ---------------------------------------------------------------------------
#' Extract the compressed tree for one or two samples
#'
#' A branch-additive index can be calculated by summing each compressed
#' edge length times a function of the descendant relative mass.
#'
#' @param pc An object from [pc_compile()].
#' @param s1,s2 Sample names or one-based indices. Omit `s2` for one sample.
#' @return A data frame with one row per compressed edge. Columns `parent`
#'   and `node` give ape node IDs, `L` gives the compressed length, and
#'   `label` gives the tip name or `NA` for internal nodes. Descendant
#'   relative mass is in `M` for a single sample and `M1`, `M2` for a pair.
#' @export
pc_aggregate <- function(pc, s1, s2 = NULL) {
  ptr <- .pc_ptr(pc)
  out <- if (is.null(s2)) .pc_aggregate_single(ptr, pc$p, pc$i, pc$x, .pc_sid(pc, s1))
         else .pc_aggregate_pair(ptr, pc$p, pc$i, pc$x, .pc_sid(pc, s1), .pc_sid(pc, s2))
  out$label <- pc$tree$tip.label[out$node]
  out
}

# Generic alpha-diversity functional from an R kernel f: sum_e L_e f(M_e).
# (Prototype path for new indices; the C++ reducers below are the fast path.)
pc_alpha_functional <- function(pc, f) {
  vapply(seq_len(pc$n), function(s) { a <- pc_aggregate(pc, s); sum(a$L * f(a$M)) }, 0.0)
}

# ---------------------------------------------------------------------------
# Functional layer: metrics
# ---------------------------------------------------------------------------
#' Calculate phylogenetic diversity and UniFrac distances
#'
#' Faith PD sums the branch lengths linking each sample's observed taxa to
#' the reference root. Phylogenetic Hill numbers use the abundance-weighted
#' mean root-to-tip distance and the natural-log convention at order one.
#' UniFrac computes generalized, unweighted and normalized weighted distances
#' between samples.
#'
#' @param pc An object from [pc_compile()].
#' @param n_threads A positive integer number of threads. Builds without
#'   OpenMP run in a single thread.
#' @param q A nonempty numeric vector of finite, nonnegative Hill orders.
#' @param alpha A nonempty numeric vector of finite generalized UniFrac powers.
#' @details For a sample with no branch mass, Faith PD and Hill order zero
#'   return zero and positive Hill orders return `NaN`. Each UniFrac
#'   distance is zero when its normalizing branch sum is zero.
#' @return `pc_faith()` returns a named vector by sample. `pc_qpd()` returns
#'   a matrix with samples in rows and Hill orders in columns.
#'   `pc_unifrac()` returns a symmetric array of dimension
#'   `n x n x (length(alpha) + 2)`, with slices named `d_<alpha>`,
#'   `d_UW` (unweighted), and `d_W` (normalized weighted).
#' @seealso [pc_compile()] for a worked example.
#' @name pc_diversity
#' @export
pc_faith <- function(pc, n_threads = 1L) {
  n_threads <- .pc_threads(n_threads)
  stats::setNames(.pc_faith(.pc_ptr(pc), pc$p, pc$i, pc$x, n_threads), pc$samples)
}

#' @rdname pc_diversity
#' @export
pc_qpd <- function(pc, q = c(0, 1, 2), n_threads = 1L) {
  if (!is.numeric(q) || !length(q) || any(!is.finite(q) | q < 0)) {
    stop("q must contain finite, nonnegative numbers", call. = FALSE)
  }
  n_threads <- .pc_threads(n_threads)
  out <- .pc_qpd(.pc_ptr(pc), pc$p, pc$i, pc$x, as.numeric(q), n_threads)
  dimnames(out) <- list(pc$samples, paste0("q_", q))
  out
}

#' @rdname pc_diversity
#' @export
pc_unifrac <- function(pc, alpha = c(0, 0.5, 1), n_threads = 1L) {
  if (!is.numeric(alpha) || !length(alpha) || any(!is.finite(alpha))) {
    stop("alpha must contain finite numbers", call. = FALSE)
  }
  n_threads <- .pc_threads(n_threads)
  out <- .pc_unifrac(.pc_ptr(pc), pc$p, pc$i, pc$x, as.numeric(alpha), n_threads)
  dimnames(out) <- list(pc$samples, pc$samples, c(paste0("d_", alpha), "d_UW", "d_W"))
  out
}

.pc_threads <- function(n_threads) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L ||
      !is.finite(n_threads) || n_threads < 1 || n_threads > .Machine$integer.max ||
      n_threads != trunc(n_threads)) {
    stop("n_threads must be a positive integer", call. = FALSE)
  }
  as.integer(n_threads)
}

# ---------------------------------------------------------------------------
# Dense full-tree path (same reducers, aggregation over every reference node).
# Fallback for dense tables; also the like-for-like baseline for benchmarking.
# ---------------------------------------------------------------------------
pc_faith_dense <- function(pc)
  stats::setNames(.pc_faith_dense(.pc_ptr(pc), pc$p, pc$i, pc$x), pc$samples)
pc_qpd_dense <- function(pc, q = c(0, 1, 2)) {
  out <- .pc_qpd_dense(.pc_ptr(pc), pc$p, pc$i, pc$x, as.numeric(q))
  dimnames(out) <- list(pc$samples, paste0("q_", q)); out
}
pc_unifrac_dense <- function(pc, alpha = c(0, 0.5, 1)) {
  out <- .pc_unifrac_dense(.pc_ptr(pc), pc$p, pc$i, pc$x, as.numeric(alpha))
  dimnames(out) <- list(pc$samples, pc$samples, c(paste0("d_", alpha), "d_UW", "d_W")); out
}
