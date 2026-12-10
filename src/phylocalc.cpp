// phylocalc.cpp -- state-compressed exact computation of phylogenetic
// diversity functionals on sparse (zero-inflated) abundance data.
//
// Design (two layers):
//   (1) Aggregation layer  -- metric-agnostic. Given the Euler-ordered active
//       tips of one sample (or the merged active tips of a pair), a single
//       stack scan builds the virtual tree AND aggregates descendant mass
//       bottom-up. Each virtual edge (u -> v) is emitted exactly once, at the
//       moment the subtree below v is complete, together with its compressed
//       length L = d(v) - d(u) and its (constant) descendant state M(v).
//   (2) Functional layer   -- metric-specific "reducers" consume the stream
//       of (L, M(v)) and accumulate sum_e ell_e f(state_e) exactly (state
//       compression: the state is constant along each virtual edge).
//
// Adding a new branch-additive index = writing a new reducer (a few lines);
// the aggregation layer is reused unchanged.

// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// ---------------------------------------------------------------------------
// Compiled tree backend (built once per reference phylogeny)
// ---------------------------------------------------------------------------
struct CompiledTree {
  int n_node = 0, n_tip = 0, root = -1;   // 0-based node ids (ape id - 1)
  std::vector<int>    parent;             // -1 for root
  std::vector<int>    depth;              // number of edges from root, h(v)
  std::vector<double> rdist;              // root distance d(v)
  std::vector<double> plen;               // length of the edge above v
  std::vector<int>    tin;                // preorder (DFS entry) index
  std::vector<int>    order;              // order[t] = node with tin t
  std::vector<int>    tip_by_rank;        // tips sorted by tin
  std::vector<int>    rank_of_tip;        // inverse (indexed by tip id)
  // sparse table for RMQ over preorder (min depth); O(V log V) ints
  std::vector<std::vector<int>> sp;
  std::vector<int> lg2;

  inline int argmin_depth(int a, int b) const {
    return depth[a] <= depth[b] ? a : b;
  }
  // LCA via the preorder-RMQ identity: for tin[u] < tin[v],
  //   lca(u, v) = parent( argmin_{t in (tin[u], tin[v]]} depth(order[t]) ).
  inline int lca(int u, int v) const {
    if (u == v) return u;
    int a = tin[u], b = tin[v];
    if (a > b) std::swap(a, b);
    ++a;                                   // half-open on the left
    int k = lg2[b - a + 1];
    int w = argmin_depth(sp[k][a], sp[k][b - (1 << k) + 1]);
    return parent[w];
  }
};

// Build from an ape-style edge matrix (1-based, tips 1..n_tip).
// [[Rcpp::export(.pc_compile_tree)]]
SEXP pc_compile_tree(IntegerMatrix edge, NumericVector edge_length, int n_tip) {
  const int m = edge.nrow();
  int n_node = 0;
  for (int e = 0; e < m; ++e) n_node = std::max(n_node, std::max(edge(e, 0), edge(e, 1)));

  CompiledTree* T = new CompiledTree();
  T->n_node = n_node; T->n_tip = n_tip;
  T->parent.assign(n_node, -1);
  std::vector<double> plen(n_node, 0.0);
  std::vector<int> n_child(n_node, 0);
  for (int e = 0; e < m; ++e) {
    int u = edge(e, 0) - 1, v = edge(e, 1) - 1;
    if (T->parent[v] != -1) { delete T; stop("node with two parents: not a tree"); }
    T->parent[v] = u; plen[v] = edge_length[e]; ++n_child[u];
  }
  for (int v = 0; v < n_node; ++v) if (T->parent[v] == -1) {
    if (T->root != -1) { delete T; stop("more than one root"); }
    T->root = v;
  }
  for (int v = 0; v < n_tip; ++v)
    if (n_child[v] != 0) { delete T; stop("tip ids must be 1..Ntip (ape convention)"); }

  // child CSR
  std::vector<int> coff(n_node + 1, 0), cidx(m);
  for (int v = 0; v < n_node; ++v) coff[v + 1] = coff[v] + n_child[v];
  std::vector<int> fill(coff.begin(), coff.end() - 1);
  for (int e = 0; e < m; ++e) { int u = edge(e, 0) - 1; cidx[fill[u]++] = edge(e, 1) - 1; }

  // iterative preorder DFS
  T->depth.assign(n_node, 0); T->rdist.assign(n_node, 0.0);
  T->tin.assign(n_node, -1); T->order.assign(n_node, -1);
  std::vector<int> st; st.reserve(n_node); st.push_back(T->root);
  int t = 0;
  while (!st.empty()) {
    int v = st.back(); st.pop_back();
    T->tin[v] = t; T->order[t] = v; ++t;
    for (int c = coff[v + 1] - 1; c >= coff[v]; --c) {   // reversed => left-to-right
      int w = cidx[c];
      T->depth[w] = T->depth[v] + 1;
      T->rdist[w] = T->rdist[v] + plen[w];
      st.push_back(w);
    }
  }
  if (t != n_node) { delete T; stop("tree is disconnected"); }
  T->plen = plen;

  // tips in Euler (preorder) order
  T->tip_by_rank.resize(n_tip); T->rank_of_tip.assign(n_tip, -1);
  { int r = 0; for (int tt = 0; tt < n_node; ++tt) { int v = T->order[tt]; if (v < n_tip) { T->tip_by_rank[r] = v; T->rank_of_tip[v] = r; ++r; } } }

  // sparse table over preorder
  T->lg2.assign(n_node + 1, 0);
  for (int i = 2; i <= n_node; ++i) T->lg2[i] = T->lg2[i / 2] + 1;
  int K = T->lg2[n_node] + 1;
  T->sp.assign(K, std::vector<int>());
  T->sp[0] = T->order;
  for (int k = 1; k < K; ++k) {
    int len = n_node - (1 << k) + 1;
    T->sp[k].resize(std::max(len, 0));
    for (int i = 0; i < len; ++i)
      T->sp[k][i] = T->argmin_depth(T->sp[k - 1][i], T->sp[k - 1][i + (1 << (k - 1))]);
  }

  XPtr<CompiledTree> ptr(T, true);
  ptr.attr("class") = "pc_tree_ptr";
  return ptr;
}

// [[Rcpp::export(.pc_ptr_valid)]]
bool pc_ptr_valid(SEXP xp) { return R_ExternalPtrAddr(xp) != nullptr; }

// 1-based tip ids in Euler order (used in R to permute the taxa once)
// [[Rcpp::export(.pc_tip_euler_order)]]
IntegerVector pc_tip_euler_order(SEXP xp) {
  XPtr<CompiledTree> T(xp);
  IntegerVector out(T->n_tip);
  for (int r = 0; r < T->n_tip; ++r) out[r] = T->tip_by_rank[r] + 1;
  return out;
}

// [[Rcpp::export(.pc_lca)]]
IntegerVector pc_lca(SEXP xp, IntegerVector u, IntegerVector v) {
  XPtr<CompiledTree> T(xp);
  IntegerVector out(u.size());
  for (int i = 0; i < u.size(); ++i) out[i] = T->lca(u[i] - 1, v[i] - 1) + 1;
  return out;
}

// ---------------------------------------------------------------------------
// Aggregation layer: streaming virtual-tree construction + bottom-up mass
// ---------------------------------------------------------------------------
struct Pair { double a = 0.0, b = 0.0; };
inline void add_to(double& x, const double& y) { x += y; }
inline void add_to(Pair& x, const Pair& y) { x.a += y.a; x.b += y.b; }
template <class S> inline S zero_state() { return S(); }
template <> inline double zero_state<double>() { return 0.0; }

template <class S>
struct Scratch {
  std::vector<int> node; std::vector<S> mass;          // the stack
  std::vector<int> tips; std::vector<S> vals;          // merged pair input
};

// Marked tips must be distinct and sorted by Euler (preorder) rank.
// Calls red(u, v, L, M(v)) once per virtual edge u -> v, in an order in which
// every edge is emitted after all edges below it (a postorder of the virtual
// tree). Cost: O(k) given O(1) LCA. Root is always included.
template <class S, class Reducer>
inline void stream_vtree(const CompiledTree& T, const int* tips, const S* vals,
                         int k, Reducer& red, Scratch<S>& sc) {
  auto& H = sc.node; auto& M = sc.mass;
  H.clear(); M.clear();
  H.push_back(T.root); M.push_back(zero_state<S>());
  auto emit_top = [&](int u) {         // finalize edge u -> H.back()
    int v = H.back();
    red(u, v, T.rdist[v] - T.rdist[u], M.back());
  };
  for (int a = 0; a < k; ++a) {
    const int v = tips[a];
    const int w = T.lca(v, H.back());
    while (H.size() >= 2 && T.depth[H[H.size() - 2]] >= T.depth[w]) {
      emit_top(H[H.size() - 2]);
      S top = M.back(); H.pop_back(); M.pop_back();
      add_to(M.back(), top);
    }
    if (H.back() != w) {               // w strictly between H[-2] and H[-1]
      emit_top(w);
      S top = M.back(); H.pop_back(); M.pop_back();
      H.push_back(w); M.push_back(top);
    }
    H.push_back(v); M.push_back(vals[a]);
  }
  while (H.size() > 1) {
    emit_top(H[H.size() - 2]);
    S top = M.back(); H.pop_back(); M.pop_back();
    add_to(M.back(), top);
  }
}

// Sparse sample store: CSC of (taxa in Euler rank) x samples, i.e. each
// column is a sample's active tips already sorted by Euler rank.
struct SparseCols {
  const int* p; const int* i; const double* x; int n;
};
inline SparseCols as_cols(const IntegerVector& p, const IntegerVector& i, const NumericVector& x) {
  return SparseCols{ p.begin(), i.begin(), x.begin(), (int)p.size() - 1 };
}

// map ranks -> node ids for one sample
inline void load_single(const CompiledTree& T, const SparseCols& X, int s, Scratch<double>& sc) {
  sc.tips.clear(); sc.vals.clear();
  for (int q = X.p[s]; q < X.p[s + 1]; ++q) {
    if (X.x[q] <= 0) continue;
    sc.tips.push_back(T.tip_by_rank[X.i[q]]); sc.vals.push_back(X.x[q]);
  }
}
// O(k_i + k_j) merge of two Euler-sorted columns
inline void load_pair(const CompiledTree& T, const SparseCols& X, int s1, int s2, Scratch<Pair>& sc) {
  sc.tips.clear(); sc.vals.clear();
  int a = X.p[s1], ae = X.p[s1 + 1], b = X.p[s2], be = X.p[s2 + 1];
  while (a < ae || b < be) {
    Pair m; int r;
    if (b >= be || (a < ae && X.i[a] < X.i[b])) { r = X.i[a]; m.a = X.x[a]; ++a; }
    else if (a >= ae || X.i[b] < X.i[a])       { r = X.i[b]; m.b = X.x[b]; ++b; }
    else { r = X.i[a]; m.a = X.x[a]; m.b = X.x[b]; ++a; ++b; }
    if (m.a <= 0 && m.b <= 0) continue;
    sc.tips.push_back(T.tip_by_rank[r]); sc.vals.push_back(m);
  }
}

// Export of the aggregated (virtual) tree itself, for prototyping new indices
// in R: one row per virtual edge with its compressed length and state.
// [[Rcpp::export(.pc_aggregate_single)]]
DataFrame pc_aggregate_single(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x, int s) {
  XPtr<CompiledTree> T(xp); SparseCols X = as_cols(p, i, x);
  Scratch<double> sc; load_single(*T, X, s - 1, sc);
  std::vector<int> U, V; std::vector<double> L, Mv;
  auto rec = [&](int u, int v, double len, const double& m) { U.push_back(u + 1); V.push_back(v + 1); L.push_back(len); Mv.push_back(m); };
  stream_vtree(*T, sc.tips.data(), sc.vals.data(), (int)sc.tips.size(), rec, sc);
  return DataFrame::create(_["parent"] = U, _["node"] = V, _["L"] = L, _["M"] = Mv);
}

// [[Rcpp::export(.pc_aggregate_pair)]]
DataFrame pc_aggregate_pair(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x, int s1, int s2) {
  XPtr<CompiledTree> T(xp); SparseCols X = as_cols(p, i, x);
  Scratch<Pair> sc; load_pair(*T, X, s1 - 1, s2 - 1, sc);
  std::vector<int> U, V; std::vector<double> L, Ma, Mb;
  auto rec = [&](int u, int v, double len, const Pair& m) { U.push_back(u + 1); V.push_back(v + 1); L.push_back(len); Ma.push_back(m.a); Mb.push_back(m.b); };
  stream_vtree(*T, sc.tips.data(), sc.vals.data(), (int)sc.tips.size(), rec, sc);
  return DataFrame::create(_["parent"] = U, _["node"] = V, _["L"] = L, _["M1"] = Ma, _["M2"] = Mb);
}

// ---------------------------------------------------------------------------
// Functional layer: metric reducers
// ---------------------------------------------------------------------------

// Faith PD: sum_e ell_e 1{C_e > 0}
struct FaithReducer {
  double pd = 0.0;
  inline void operator()(int, int, double L, const double& m) { if (m > 0) pd += L; }
};

// [[Rcpp::export(.pc_faith)]]
NumericVector pc_faith(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x, int n_threads = 1) {
  XPtr<CompiledTree> Tp(xp); const CompiledTree& T = *Tp; SparseCols X = as_cols(p, i, x);
  std::vector<double> out(X.n, 0.0);
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads)
#endif
  {
    Scratch<double> sc;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int s = 0; s < X.n; ++s) {
      load_single(T, X, s, sc);
      FaithReducer r;
      stream_vtree(T, sc.tips.data(), sc.vals.data(), (int)sc.tips.size(), r, sc);
      out[s] = r.pd;
    }
  }
  return wrap(out);
}

// Phylogenetic Hill numbers (Chao, Chiu & Jost 2010), fused over a q grid.
//   tau = sum L a ;  S(q) = sum L a^q ;  H = sum L a log a
//   qPD = (tau^{-q} S(q))^{1/(1-q)},  1PD = tau exp(-H / tau)
struct QpdReducer {
  const std::vector<double>& q; std::vector<double> S; double tau = 0.0, H = 0.0;
  explicit QpdReducer(const std::vector<double>& qq) : q(qq), S(qq.size(), 0.0) {}
  inline void operator()(int, int, double L, const double& a) {
    if (!(a > 0)) return;
    tau += L * a;
    const double la = std::log(a);
    H += L * a * la;
    for (size_t r = 0; r < q.size(); ++r) S[r] += L * std::exp(q[r] * la);   // a^q
  }
};

// [[Rcpp::export(.pc_qpd)]]
NumericMatrix pc_qpd(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x,
                     NumericVector qgrid, int n_threads = 1) {
  XPtr<CompiledTree> Tp(xp); const CompiledTree& T = *Tp; SparseCols X = as_cols(p, i, x);
  std::vector<double> q(qgrid.begin(), qgrid.end());
  const int K = (int)q.size();
  NumericMatrix out(X.n, K);
  double* o = out.begin();
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads)
#endif
  {
    Scratch<double> sc;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int s = 0; s < X.n; ++s) {
      load_single(T, X, s, sc);
      QpdReducer r(q);
      stream_vtree(T, sc.tips.data(), sc.vals.data(), (int)sc.tips.size(), r, sc);
      for (int k = 0; k < K; ++k) {
        double val;
        if (q[k] == 1.0) val = r.tau * std::exp(-r.H / r.tau);
        else             val = std::pow(std::pow(r.tau, -q[k]) * r.S[k], 1.0 / (1.0 - q[k]));
        o[s + (size_t)k * X.n] = val;
      }
    }
  }
  return out;
}

// UniFrac family on the pair virtual tree, fused:
//   unweighted (UU), normalized weighted (WU), generalized D_alpha grid.
struct UniFracReducer {
  const std::vector<double>& alpha;
  double NU = 0, DU = 0, NW = 0, DW = 0;
  std::vector<double> NG, DG;
  explicit UniFracReducer(const std::vector<double>& al) : alpha(al), NG(al.size(), 0.0), DG(al.size(), 0.0) {}
  inline void operator()(int, int, double L, const Pair& m) {
    const bool ui = m.a > 0, uj = m.b > 0;
    if (!(ui || uj)) return;
    if (ui != uj) NU += L;
    DU += L;
    const double s = m.a + m.b, d = std::fabs(m.a - m.b);
    NW += L * d; DW += L * s;
    const double ls = std::log(s), ratio = d / s;
    for (size_t g = 0; g < alpha.size(); ++g) {
      const double w = L * std::exp(alpha[g] * ls);     // L s^alpha
      NG[g] += w * ratio; DG[g] += w;
    }
  }
};

// Returns an n x n x (G + 2) array: [, , 1:G] = D_alpha, [, , G+1] = UU, [, , G+2] = WU
// [[Rcpp::export(.pc_unifrac)]]
NumericVector pc_unifrac(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x,
                         NumericVector alpha_grid, int n_threads = 1) {
  XPtr<CompiledTree> Tp(xp); const CompiledTree& T = *Tp; SparseCols X = as_cols(p, i, x);
  std::vector<double> al(alpha_grid.begin(), alpha_grid.end());
  const int G = (int)al.size(), n = X.n, D = G + 2;
  NumericVector out((size_t)n * n * D, 0.0);
  out.attr("dim") = IntegerVector::create(n, n, D);
  double* o = out.begin();
  const size_t nn = (size_t)n * n;
  // pair cost ~ k_i + k_j varies => dynamic scheduling over rows
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads)
#endif
  {
    Scratch<Pair> sc;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int i1 = 0; i1 < n - 1; ++i1) for (int j1 = i1 + 1; j1 < n; ++j1) {
      load_pair(T, X, i1, j1, sc);
      UniFracReducer r(al);
      stream_vtree(T, sc.tips.data(), sc.vals.data(), (int)sc.tips.size(), r, sc);
      auto put = [&](int slice, double v) {
        o[i1 + (size_t)j1 * n + slice * nn] = v; o[j1 + (size_t)i1 * n + slice * nn] = v;
      };
      for (int g = 0; g < G; ++g) put(g, r.DG[g] > 0 ? r.NG[g] / r.DG[g] : 0.0);
      put(G,     r.DU > 0 ? r.NU / r.DU : 0.0);
      put(G + 1, r.DW > 0 ? r.NW / r.DW : 0.0);
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Dense full-tree path (Algorithm 1 of the draft): same reducers, but the
// aggregation visits every node of the reference tree. Used as the fallback
// for dense data and as the like-for-like baseline isolating the effect of
// state compression (identical language, compiler, reducers).
// ---------------------------------------------------------------------------
// fills node mass (size n_node) for sample s; reverse preorder = children first
inline void dense_mass(const CompiledTree& T, const SparseCols& X, int s, std::vector<double>& M) {
  std::fill(M.begin(), M.end(), 0.0);
  for (int q = X.p[s]; q < X.p[s + 1]; ++q) M[T.tip_by_rank[X.i[q]]] = X.x[q];
  for (int t = T.n_node - 1; t >= 1; --t) { int v = T.order[t]; M[T.parent[v]] += M[v]; }
}
template <class Reducer>
inline void dense_reduce_single(const CompiledTree& T, const std::vector<double>& M, Reducer& red) {
  for (int t = 1; t < T.n_node; ++t) { int v = T.order[t]; red(T.parent[v], v, T.plen[v], M[v]); }
}

// [[Rcpp::export(.pc_faith_dense)]]
NumericVector pc_faith_dense(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x) {
  XPtr<CompiledTree> Tp(xp); const CompiledTree& T = *Tp; SparseCols X = as_cols(p, i, x);
  std::vector<double> out(X.n), M(T.n_node);
  for (int s = 0; s < X.n; ++s) { dense_mass(T, X, s, M); FaithReducer r; dense_reduce_single(T, M, r); out[s] = r.pd; }
  return wrap(out);
}

// [[Rcpp::export(.pc_qpd_dense)]]
NumericMatrix pc_qpd_dense(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x, NumericVector qgrid) {
  XPtr<CompiledTree> Tp(xp); const CompiledTree& T = *Tp; SparseCols X = as_cols(p, i, x);
  std::vector<double> q(qgrid.begin(), qgrid.end()); const int K = (int)q.size();
  NumericMatrix out(X.n, K); std::vector<double> M(T.n_node);
  for (int s = 0; s < X.n; ++s) {
    dense_mass(T, X, s, M); QpdReducer r(q); dense_reduce_single(T, M, r);
    for (int k = 0; k < K; ++k)
      out(s, k) = (q[k] == 1.0) ? r.tau * std::exp(-r.H / r.tau)
                                : std::pow(std::pow(r.tau, -q[k]) * r.S[k], 1.0 / (1.0 - q[k]));
  }
  return out;
}

// branch states for all samples are materialized once (n x n_node), then each
// pair is reduced over all branches -- the conventional exact pipeline.
// [[Rcpp::export(.pc_unifrac_dense)]]
NumericVector pc_unifrac_dense(SEXP xp, IntegerVector p, IntegerVector i, NumericVector x, NumericVector alpha_grid) {
  XPtr<CompiledTree> Tp(xp); const CompiledTree& T = *Tp; SparseCols X = as_cols(p, i, x);
  std::vector<double> al(alpha_grid.begin(), alpha_grid.end());
  const int G = (int)al.size(), n = X.n, D = G + 2, V = T.n_node;
  std::vector<double> P((size_t)n * V), M(V);
  for (int s = 0; s < n; ++s) { dense_mass(T, X, s, M); std::copy(M.begin(), M.end(), P.begin() + (size_t)s * V); }
  NumericVector out((size_t)n * n * D, 0.0);
  out.attr("dim") = IntegerVector::create(n, n, D);
  double* o = out.begin(); const size_t nn = (size_t)n * n;
  for (int a = 0; a < n - 1; ++a) for (int b = a + 1; b < n; ++b) {
    const double* Pa = &P[(size_t)a * V]; const double* Pb = &P[(size_t)b * V];
    UniFracReducer r(al);
    for (int t = 1; t < V; ++t) { int v = T.order[t]; Pair m; m.a = Pa[v]; m.b = Pb[v]; r(T.parent[v], v, T.plen[v], m); }
    auto put = [&](int slice, double val) { o[a + (size_t)b * n + slice * nn] = val; o[b + (size_t)a * n + slice * nn] = val; };
    for (int g = 0; g < G; ++g) put(g, r.DG[g] > 0 ? r.NG[g] / r.DG[g] : 0.0);
    put(G, r.DU > 0 ? r.NU / r.DU : 0.0);
    put(G + 1, r.DW > 0 ? r.NW / r.DW : 0.0);
  }
  return out;
}
