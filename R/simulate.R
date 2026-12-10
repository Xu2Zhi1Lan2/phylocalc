# simulate.R -- data-generating process for sparse, tree-structured, zero-inflated
# microbiome tables.
#
# Hierarchy (sample i = 1..n, taxon j = 1..p):
#   tree          T ~ ape::rtree(p)                       (rooted, binary, U(0,1) branch lengths)
#   group         Z_i ~ Bernoulli(0.5)
#   prevalence    delta_ij | Z_i ~ Bernoulli(pi_j(Z_i)),
#                   logit pi_j(z) = mu + sigma_prev * u_j + beta_prev * z * 1{j in C},  u_j ~ N(0,1)
#   depth         N_i ~ round(LogNormal(log(depth), depth_sdlog)), at least min_depth
#   abundance     x_{i,S_i} | S_i, Z_i ~ DirMult(N_i, gamma * a_{S_i}(Z_i) / sum a_{S_i}(Z_i)),
#                   S_i = {j : delta_ij = 1},  x_ij = 0 for j not in S_i,
#                   log a_j(z) = sigma_abund * v_j + beta_abund * z * 1{j in C},  v_j ~ N(0,1)
#
# C is one clade of the tree (an internal node with about clade_frac * p descendant tips), so
# the group effect is phylogenetically structured. mu is calibrated so that the expected number
# of present taxa in group 0 equals mean_richness. Zeros are of two kinds: structural
# (delta_ij = 0) and sampling zeros (present, but DM count 0), so observed richness <= |S_i|.
# DM overdispersion theta = 1 / (1 + gamma), gamma = total Dirichlet precision:
#   Var(x_j) = N mu_j (1 - mu_j) (1 + (N - 1) theta),  theta -> 0 recovers the multinomial.
# Default theta = 0.02 (gamma = 49) is within the range usually reported for 16S data and gives
# observed / present richness of roughly 0.7 at sigma_abund = 1 (smaller theta = fewer sampling zeros).

# Dirichlet-multinomial draw; log-space gamma sampling so tiny shapes do not underflow.
rdirmult1 <- function(N, a) {
  k <- length(a)
  if (k == 1L) return(N)
  lg <- log(stats::rgamma(k, shape = a + 1)) + log(stats::runif(k)) / a   # G(a) = G(a+1) U^{1/a}
  g <- exp(lg - max(lg))
  as.vector(stats::rmultinom(1L, N, g / sum(g)))
}

# internal node whose clade size is closest to the target
pick_clade <- function(tree, target_size, rng_pick = TRUE) {
  ntip <- ape::Ntip(tree)
  sz <- ape::node.depth(tree, method = 1)              # descendant tip counts, all nodes
  internal <- (ntip + 2L):(ntip + tree$Nnode)          # exclude the root
  d <- abs(sz[internal] - target_size)
  cand <- internal[d <= max(min(d), 0.25 * target_size)]
  node <- if (rng_pick && length(cand) > 1L) sample(cand, 1L) else internal[which.min(d)]
  list(node = node, tips = match(ape::extract.clade(tree, node)$tip.label, tree$tip.label))
}

#' Simulate abundances on a phylogenetic tree
#'
#' Generate a zero-inflated abundance table with a clade-specific group
#' effect on prevalence and abundance and Dirichlet-multinomial sampling.
#' Requires the optional phyloseq package.
#'
#' @param n,p Numbers of samples and taxa (tree tips).
#' @param mean_richness Expected number of present taxa in group zero before sampling.
#' @param sigma_prev Standard deviation of taxon-level logit prevalence.
#' @param sigma_abund Standard deviation of taxon-level log baseline abundance.
#' @param theta Dirichlet-multinomial overdispersion between zero and one.
#' @param clade_frac Target size of the effect clade as a fraction of the tree tips.
#' @param beta_prev Log-odds shift in prevalence for clade taxa in group one.
#' @param beta_abund Log fold change in baseline abundance for clade taxa in group one.
#' @param depth,depth_sdlog,min_depth Median, log-scale standard deviation, and
#'   lower bound for library sizes.
#' @param tree An optional reference tree. By default a rooted tree is simulated
#'   with `ape::rtree(p)`.
#' @param seed Optional seed passed to [set.seed()].
#' @return A list with `physeq`, the simulated phyloseq object, and `truth`,
#'   a list containing the true parameters, sample groups, and taxon presence.
#' @export
#' @examples
#' if (requireNamespace("phyloseq", quietly = TRUE)) {
#'   sim <- sim_phylo_dgp(n = 8, p = 30, mean_richness = 8, seed = 100)
#'   pc_faith(pc_compile(sim$physeq))
#' }
sim_phylo_dgp <- function(n = 50, p = 1000, mean_richness = 100,
                          sigma_prev = 1, sigma_abund = 1, theta = 0.02,
                          clade_frac = 0.1, beta_prev = 0, beta_abund = 0,
                          depth = 1e4, depth_sdlog = 0.5, min_depth = 500,
                          tree = NULL, seed = NULL) {
  if (!requireNamespace("phyloseq", quietly = TRUE)) {
    stop("sim_phylo_dgp() requires the optional phyloseq package", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  stopifnot(mean_richness >= 1, mean_richness < p, theta > 0, theta < 1)
  gamma <- (1 - theta) / theta
  if (is.null(tree)) tree <- ape::rtree(p, rooted = TRUE)
  p <- ape::Ntip(tree)

  # taxon-level parameters
  u <- stats::rnorm(p); v <- stats::rnorm(p)
  clade <- pick_clade(tree, clade_frac * p)
  inC <- seq_len(p) %in% clade$tips
  target <- mean_richness / p
  mu <- stats::uniroot(function(m) mean(stats::plogis(m + sigma_prev * u)) - target,
                       c(-50, 50), tol = 1e-10)$root
  pi0 <- stats::plogis(mu + sigma_prev * u)
  pi1 <- stats::plogis(mu + sigma_prev * u + beta_prev * inC)
  la0 <- sigma_abund * v
  la1 <- la0 + beta_abund * inC

  # sample-level draws
  Z <- stats::rbinom(n, 1, 0.5)
  N <- pmax(min_depth, round(stats::rlnorm(n, log(depth), depth_sdlog)))
  X <- matrix(0, p, n, dimnames = list(tree$tip.label, paste0("S", seq_len(n))))
  present_rich <- integer(n)
  pres_i <- vector("list", n)
  for (i in seq_len(n)) {
    pz <- if (Z[i] == 1) pi1 else pi0
    S <- which(stats::runif(p) < pz)
    if (!length(S)) S <- sample.int(p, 1L, prob = pz)  # guard: a sample needs >= 1 present taxon
    la <- (if (Z[i] == 1) la1 else la0)[S]
    a <- exp(la - max(la)); a <- gamma * a / sum(a)
    X[S, i] <- rdirmult1(N[i], a)
    present_rich[i] <- length(S); pres_i[[i]] <- S
  }
  sd <- data.frame(group = factor(Z, levels = 0:1), depth = N,
                   present_richness = present_rich, observed_richness = colSums(X > 0),
                   row.names = colnames(X))
  ps <- phyloseq::phyloseq(phyloseq::otu_table(X, taxa_are_rows = TRUE),
                           phyloseq::sample_data(sd), tree)
  truth <- list(tree = tree, Z = Z, N = N, mu = mu, pi0 = pi0, pi1 = pi1,
                log_a0 = la0, log_a1 = la1, theta = theta, gamma = gamma,
                clade_node = clade$node, clade_tips = clade$tips,
                presence = Matrix::sparseMatrix(i = unlist(pres_i), j = rep(seq_len(n), lengths(pres_i)),
                                                x = TRUE, dims = c(p, n)),
                call = match.call())
  list(physeq = ps, truth = truth)
}
