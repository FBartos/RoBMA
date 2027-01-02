// R C-API entrypoints for selection likelihood, batch replay, cache, and projection.
#include "selection_event.h"
#include "projection.h"
#include "rm_selection_batch.h"
#include "selection_repeat.h"

#include <exception>
#include <thread>
#include <cstdio>

using namespace rm::sel;

#undef ISNAN
#undef R_FINITE
#define R_NO_REMAP
#include <R_ext/Error.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

// Materialize and validate all R inputs on the calling thread. Worker
// jobs only see read-only double arrays and independent output slots.
namespace {
struct Evaluation {
  Args args;
  int n, bins;
  Evaluation(SEXP par, R_xlen_t size) {
    if(TYPEOF(par)!=VECSXP || (XLENGTH(par)!=9 && XLENGTH(par)!=12))
      throw std::invalid_argument("Invalid selection parameter set");
    Index lengths;
    for(int k=0;k<XLENGTH(par);++k) {
      SEXP part=VECTOR_ELT(par,k);
      if(TYPEOF(part)!=REALSXP || XLENGTH(part)>100000000)
        throw std::invalid_argument("Invalid selection parameter");
      args.push_back(REAL(part));
      lengths.push_back(XLENGTH(part));
    }
    if (!SelectionArgs::check_lengths(lengths) || size != lengths[arg_idx(SelectionArg::kMean)] ||
        !SelectionArgs::check_values(args, lengths)) {
      throw std::invalid_argument("Invalid selection inputs");
    }
    n=int(size);
    bins=int(lengths[4]);
  }
  // See `.selection_joint()` for the model and derivation.
  double operator()(const double *y,bool normalizer) const {
    const SelectionArgs sa = SelectionArgs::from_args(args);
    Event event(n, bins, sa);
    if (normalizer) return event.normalizer_cov(sa.mean, sa.cov);
    return event.logpdf(y, sa);
  }
};

// See `.selection_joint()` for the model and derivation.
void evaluate_rows(const std::vector<Evaluation>& rows, const double* y, bool normalizer,
                   int threads, double* output) {
  const int count=int(rows.size());
  threads=std::min(threads,count);
  if(threads<=1) {
    for(int i=0;i<count;++i) output[i]=rows[i](y,normalizer);
    return;
  }
  std::vector<std::exception_ptr> errors(count);
  auto work=[&](int start) {
    for(int i=start;i<count;i+=threads) {
      try { output[i]=rows[i](y,normalizer); }
      catch(...) {errors[i]=std::current_exception();break;}
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(threads-1);
  try {
    for(int k=1;k<threads;++k) pool.emplace_back(work,k);
    work(0);
  } catch(...) {
    for(auto& thread:pool) thread.join();
    throw;
  }
  for(auto& thread:pool) thread.join();
  for(auto& error:errors) if(error) std::rethrow_exception(error);
}
}

// See `.selection_joint()` for the model and derivation.
extern "C" SEXP rm_selection_batch(SEXP y, SEXP batch, SEXP normalizer, SEXP threads) {
  if(TYPEOF(y)!=REALSXP || !XLENGTH(y) || TYPEOF(batch)!=VECSXP || XLENGTH(batch)>1000000 ||
     TYPEOF(normalizer)!=LGLSXP || XLENGTH(normalizer)!=1 || LOGICAL(normalizer)[0]==NA_LOGICAL ||
     TYPEOF(threads)!=INTSXP || XLENGTH(threads)!=1 || INTEGER(threads)[0]<1)
    Rf_error("Invalid selection arguments");
  SEXP result=PROTECT(Rf_allocVector(REALSXP,XLENGTH(batch)));
  char problem[512]={};
  try {
    std::vector<Evaluation> rows;
    rows.reserve(XLENGTH(batch));
    for(int i=0;i<XLENGTH(batch);++i) rows.emplace_back(VECTOR_ELT(batch,i),XLENGTH(y));
    evaluate_rows(rows,REAL(y),LOGICAL(normalizer)[0],INTEGER(threads)[0],REAL(result));
  } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  UNPROTECT(1);
  if(problem[0]) Rf_error("%s",problem);
  return result;
}

// See `.selection_joint()` for the model and derivation.
extern "C" SEXP rm_selection(SEXP y, SEXP par, SEXP normalizer) {
  if(TYPEOF(y)!=REALSXP || !XLENGTH(y) || TYPEOF(normalizer)!=LGLSXP ||
     XLENGTH(normalizer)!=1 || LOGICAL(normalizer)[0]==NA_LOGICAL)
    Rf_error("Invalid selection arguments");
  char problem[512]={};
  double result=0;
  try {
    Evaluation row(par,XLENGTH(y));
    result=row(REAL(y),LOGICAL(normalizer)[0]);
  } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  if(problem[0]) Rf_error("%s",problem);
  return Rf_ScalarReal(result);
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Gaussian deviation from supplied noise
//'
//' Native transformation for an unselected Gaussian block, including singular covariance.
//'
//' @section Model and estimand of a Gaussian innovation:
//' For \eqn{Z\sim N(0,I)} and positive semidefinite covariance \eqn{M},
//' return the deviation with law \eqn{N(0,M)} coupled to the given noise.
//'
//' @section Derivation:
//' 1. `Gaussian` constructs a lower triangular factor \eqn{LL^\top=M}.
//'    `transform()` returns \eqn{LZ}, a centered Gaussian with covariance
//'    \eqn{L\,\mathrm{Cov}(Z)L^\top=M}.
//'
//' @section What must not change:
//' Preserve zero conditional variances and the ordering of coordinates.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-maths-reconstruction.R`.
//'
//' @param covariance Gaussian block in column-major order.
//' @param noise Standard normal coordinates.
//' @return One centered deviation vector.
//' @noRd
extern "C" SEXP rm_project(SEXP covariance, SEXP noise) {
  if(TYPEOF(covariance)!=REALSXP || TYPEOF(noise)!=REALSXP || !XLENGTH(noise) ||
     XLENGTH(noise)>40000 || XLENGTH(covariance)!=XLENGTH(noise)*XLENGTH(noise))
    Rf_error("Invalid Gaussian projection dimensions");
  SEXP result=PROTECT(Rf_allocVector(REALSXP,XLENGTH(noise)));
  char problem[512]={};
  try {
    Vec v=Gaussian(int(XLENGTH(noise)),REAL(covariance),true).transform(REAL(noise));
    std::copy(v.begin(),v.end(),REAL(result));
  } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  UNPROTECT(1);
  if(problem[0]) Rf_error("%s",problem);
  return result;
}


extern "C" SEXP rm_selection_cache(SEXP budget, SEXP clear) {
  if(TYPEOF(budget)!=REALSXP || XLENGTH(budget)!=1 || !std::isfinite(REAL(budget)[0]) ||
     REAL(budget)[0]<-1 || REAL(budget)[0]>9007199254740991. ||
     XLENGTH(clear)!=1 || (TYPEOF(clear)!=INTSXP && TYPEOF(clear)!=LGLSXP))
    Rf_error("Invalid selection cache settings");
  const int mask=TYPEOF(clear)==INTSXP ? INTEGER(clear)[0] :
    (LOGICAL(clear)[0]==NA_LOGICAL ? -1 : (LOGICAL(clear)[0] ? 3 : 0));
  if(mask<0 || mask>3) Rf_error("Invalid selection cache component");
  SEXP out=PROTECT(Rf_allocVector(REALSXP,27));
  normalizer_cache().configure(REAL(budget)[0],mask,REAL(out));
  UNPROTECT(1);
  return out;
}

extern "C" SEXP rm_selection_snapshot(SEXP state) {
  if(state!=R_NilValue && TYPEOF(state)!=RAWSXP) Rf_error("Invalid cache representation");
  SEXP result=R_NilValue;
  char problem[512]={};
  if(state==R_NilValue) {
    std::size_t size=normalizer_cache().snapshot();
    result=PROTECT(Rf_allocVector(RAWSXP,size));
    try {
      if(normalizer_cache().snapshot(RAW(result),size)!=size) throw std::runtime_error("Cache changed during capture");
    } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
    UNPROTECT(1);
  } else {
    try {normalizer_cache().restore(RAW(state),XLENGTH(state));}
    catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  }
  if(problem[0]) Rf_error("%s",problem);
  return result;
}

// See `reconstruct_retained_block_batch()` for the model and derivation.
extern "C" SEXP rm_reconstruct_retained(SEXP k_sexp, SEXP kernels_sexp, SEXP weights_sexp,
                                        SEXP scales_sexp, SEXP innov_sexp) {
  if (TYPEOF(k_sexp) != INTSXP || XLENGTH(k_sexp) != 1 || INTEGER(k_sexp)[0] < 1 ||
      TYPEOF(kernels_sexp) != VECSXP ||
      !Rf_isMatrix(weights_sexp) || TYPEOF(weights_sexp) != REALSXP ||
      !Rf_isMatrix(scales_sexp) || TYPEOF(scales_sexp) != REALSXP ||
      !Rf_isMatrix(innov_sexp) || TYPEOF(innov_sexp) != REALSXP) {
    Rf_error("Invalid retained block reconstruction arguments.");
  }
  const int k = INTEGER(k_sexp)[0];
  const R_xlen_t n = Rf_nrows(weights_sexp);
  const R_xlen_t M = XLENGTH(kernels_sexp);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), k));
  char problem[512] = {};
  try {
    std::vector<const double*> kernels;
    kernels.reserve(static_cast<std::size_t>(M));
    for (R_xlen_t m = 0; m < M; ++m) {
      SEXP km = VECTOR_ELT(kernels_sexp, m);
      if (!Rf_isMatrix(km) || TYPEOF(km) != REALSXP || Rf_nrows(km) != k || Rf_ncols(km) != k) {
        throw std::invalid_argument("Invalid retained block kernel matrix.");
      }
      kernels.push_back(REAL(km));
    }
    bt_matrix_view_v1 wv{REAL(weights_sexp), n, Rf_ncols(weights_sexp), n};
    bt_matrix_view_v1 sv{REAL(scales_sexp), Rf_nrows(scales_sexp), Rf_ncols(scales_sexp), Rf_nrows(scales_sexp)};
    bt_matrix_view_v1 iv{REAL(innov_sexp), Rf_nrows(innov_sexp), Rf_ncols(innov_sexp), Rf_nrows(innov_sexp)};
    bt_matrix_mut_v1 ov{REAL(out), n, k, n};
    bt::MatConst wm(wv), sm(sv), im(iv);
    bt::MatMut om(ov);
    rm::reconstruct_retained_block_batch(k, kernels, wm, sm, im, om);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return out;
}

// See `reconstruct_sampling_block_batch()` for the model and derivation.
extern "C" SEXP rm_reconstruct_sampling(SEXP V_sexp, SEXP y_sexp, SEXP G_kernels_sexp,
                                        SEXP G_weights_sexp, SEXP G_roots_sexp, SEXP G_root_idx_sexp,
                                        SEXP loc_sexp, SEXP eps1_sexp, SEXP eps2_sexp,
                                        SEXP observed_sexp) {
  if (!Rf_isMatrix(V_sexp) || TYPEOF(V_sexp) != REALSXP ||
      TYPEOF(y_sexp) != REALSXP || TYPEOF(G_kernels_sexp) != VECSXP ||
      !Rf_isMatrix(G_weights_sexp) || TYPEOF(G_weights_sexp) != REALSXP ||
      TYPEOF(G_roots_sexp) != VECSXP || TYPEOF(G_root_idx_sexp) != INTSXP ||
      !Rf_isMatrix(loc_sexp) || TYPEOF(loc_sexp) != REALSXP ||
      !Rf_isMatrix(eps1_sexp) || TYPEOF(eps1_sexp) != REALSXP ||
      !Rf_isMatrix(eps2_sexp) || TYPEOF(eps2_sexp) != REALSXP ||
      TYPEOF(observed_sexp) != LGLSXP || XLENGTH(observed_sexp) != 1 ||
      LOGICAL(observed_sexp)[0] == NA_LOGICAL) {
    Rf_error("Invalid sampling error reconstruction arguments.");
  }
  const int m = Rf_nrows(V_sexp);
  const R_xlen_t n = Rf_nrows(loc_sexp);
  SEXP e_mat = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), m));
  SEXP cand_mat = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), m));
  SEXP res = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, Rf_mkChar("e"));
  SET_STRING_ELT(names, 1, Rf_mkChar("candidate"));
  SET_VECTOR_ELT(res, 0, e_mat);
  SET_VECTOR_ELT(res, 1, cand_mat);
  Rf_setAttrib(res, R_NamesSymbol, names);
  char problem[512] = {};
  try {
    const R_xlen_t C = XLENGTH(G_kernels_sexp);
    std::vector<const double*> kernels;
    kernels.reserve(static_cast<std::size_t>(C));
    for (R_xlen_t c = 0; c < C; ++c) {
      SEXP kc = VECTOR_ELT(G_kernels_sexp, c);
      if (!Rf_isMatrix(kc) || TYPEOF(kc) != REALSXP || Rf_nrows(kc) != m || Rf_ncols(kc) != m) {
        throw std::invalid_argument("Invalid integrated covariance kernel matrix.");
      }
      kernels.push_back(REAL(kc));
    }
    const R_xlen_t R = XLENGTH(G_roots_sexp);
    std::vector<bt::MatConst> roots;
    roots.reserve(static_cast<std::size_t>(R));
    for (R_xlen_t r = 0; r < R; ++r) {
      SEXP rr = VECTOR_ELT(G_roots_sexp, r);
      if (!Rf_isMatrix(rr) || TYPEOF(rr) != REALSXP || Rf_nrows(rr) != n || Rf_ncols(rr) != m) {
        throw std::invalid_argument("Invalid integrated root scale matrix.");
      }
      bt_matrix_view_v1 rv{REAL(rr), n, m, n};
      roots.emplace_back(rv);
    }
    std::vector<int> ridx(static_cast<std::size_t>(XLENGTH(G_root_idx_sexp)));
    const int* rptr = INTEGER(G_root_idx_sexp);
    for (R_xlen_t c = 0; c < XLENGTH(G_root_idx_sexp); ++c) {
      if (rptr[c] < 0 || rptr[c] >= R) throw std::invalid_argument("Root index out of range.");
      ridx[static_cast<std::size_t>(c)] = rptr[c];
    }
    bt_matrix_view_v1 vv{REAL(V_sexp), m, Rf_ncols(V_sexp), m};
    bt_matrix_view_v1 wv{REAL(G_weights_sexp), Rf_nrows(G_weights_sexp), Rf_ncols(G_weights_sexp), Rf_nrows(G_weights_sexp)};
    bt_matrix_view_v1 lv{REAL(loc_sexp), n, Rf_ncols(loc_sexp), n};
    bt_matrix_view_v1 e1v{REAL(eps1_sexp), Rf_nrows(eps1_sexp), Rf_ncols(eps1_sexp), Rf_nrows(eps1_sexp)};
    bt_matrix_view_v1 e2v{REAL(eps2_sexp), Rf_nrows(eps2_sexp), Rf_ncols(eps2_sexp), Rf_nrows(eps2_sexp)};
    bt_matrix_mut_v1 eov{REAL(e_mat), n, m, n};
    bt_matrix_mut_v1 cov{REAL(cand_mat), n, m, n};
    bt::MatConst Vm(vv), wm(wv), lm(lv), e1m(e1v), e2m(e2v);
    bt::MatMut eom(eov), com(cov);
    rm::reconstruct_sampling_block_batch(
        m, Vm, std::span<const double>(REAL(y_sexp), static_cast<std::size_t>(XLENGTH(y_sexp))),
        kernels, wm, roots, ridx, lm, e1m, e2m, LOGICAL(observed_sexp)[0] == TRUE, eom, com);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  }
  UNPROTECT(4);
  if (problem[0]) Rf_error("%s", problem);
  return res;
}

// See `.selection_joint()` for the model and derivation.
extern "C" SEXP rm_selection_eval_block(SEXP spec, SEXP normalizer_sexp, SEXP threads_sexp) {
  if (TYPEOF(spec) != VECSXP ||
      TYPEOF(normalizer_sexp) != LGLSXP || XLENGTH(normalizer_sexp) != 1 ||
      LOGICAL(normalizer_sexp)[0] == NA_LOGICAL ||
      TYPEOF(threads_sexp) != INTSXP || XLENGTH(threads_sexp) != 1 || INTEGER(threads_sexp)[0] < 1) {
    Rf_error("Invalid batched selection block arguments.");
  }
  auto field = [&](const char* name) -> SEXP {
    SEXP names = Rf_getAttrib(spec, R_NamesSymbol);
    if (TYPEOF(names) != STRSXP) return R_NilValue;
    for (R_xlen_t i = 0; i < XLENGTH(spec); ++i) {
      if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(spec, i);
    }
    return R_NilValue;
  };
  SEXP y_s = field("y");
  SEXP se_s = field("se");
  SEXP cuts_s = field("cuts");
  SEXP refl_s = field("reflected");
  SEXP bin_s = field("bin");
  SEXP pub_s = field("pub_groups");
  SEXP best_s = field("best");
  SEXP ranks_s = field("ranks");
  SEXP opt_s = field("opt_base");
  SEXP branch_s = field("branch");
  SEXP omega_s = field("omega");
  SEXP loc_s = field("loc");
  SEXP fixed_s = field("fixed");
  SEXP ker_s = field("kernels");
  SEXP w_s = field("weights");
  SEXP roots_s = field("roots");
  SEXP ridx_s = field("root_index");
  SEXP known_s = field("known");
  SEXP gker_s = field("g_kernels");
  SEXP gw_s = field("g_weights");
  SEXP groots_s = field("g_roots");
  SEXP gridx_s = field("g_root_index");
  SEXP eps_s = field("eps");

  if (TYPEOF(y_s) != REALSXP || XLENGTH(y_s) < 1 ||
      TYPEOF(se_s) != REALSXP || XLENGTH(se_s) != XLENGTH(y_s) ||
      TYPEOF(cuts_s) != REALSXP || TYPEOF(refl_s) != REALSXP ||
      TYPEOF(bin_s) != REALSXP || XLENGTH(bin_s) != XLENGTH(y_s) ||
      TYPEOF(best_s) != LGLSXP || !Rf_isMatrix(ranks_s) || TYPEOF(ranks_s) != REALSXP ||
      TYPEOF(opt_s) != REALSXP || XLENGTH(opt_s) != 7 ||
      TYPEOF(branch_s) != INTSXP || !Rf_isMatrix(omega_s) || TYPEOF(omega_s) != REALSXP ||
      !Rf_isMatrix(loc_s) || TYPEOF(loc_s) != REALSXP ||
      !Rf_isMatrix(fixed_s) || TYPEOF(fixed_s) != REALSXP ||
      TYPEOF(ker_s) != VECSXP || !Rf_isMatrix(w_s) || TYPEOF(w_s) != REALSXP ||
      TYPEOF(roots_s) != VECSXP || TYPEOF(ridx_s) != INTSXP) {
    Rf_error("Incomplete batched selection block specification.");
  }

  const int m = static_cast<int>(XLENGTH(y_s));
  const int bins = static_cast<int>(XLENGTH(cuts_s)) + 1;
  const int n_rows = static_cast<int>(XLENGTH(branch_s));
  const int n_branches = static_cast<int>(XLENGTH(best_s));
  const bool normalizer = LOGICAL(normalizer_sexp)[0] == TRUE;
  if (pub_s != R_NilValue) {
    if (TYPEOF(pub_s) != REALSXP || XLENGTH(pub_s) != m) {
      Rf_error("Invalid publication group specification in batched selection block.");
    }
    const double* pub_ptr = REAL(pub_s);
    for (int i = 0; i < m; ++i) {
      if (!std::isfinite(pub_ptr[i]) || pub_ptr[i] < 1.0 || pub_ptr[i] != std::floor(pub_ptr[i])) {
        Rf_error("Invalid publication group identifier in batched selection block.");
      }
    }
  }
  const bool has_pub = (pub_s != R_NilValue);
  const bool conditioned = (!normalizer && known_s != R_NilValue);
  const bool refl_by_branch = Rf_isMatrix(refl_s) && TYPEOF(refl_s) == REALSXP &&
                              Rf_nrows(refl_s) == n_branches && Rf_ncols(refl_s) == (bins - 1);
  const bool refl_vec = !Rf_isMatrix(refl_s) && TYPEOF(refl_s) == REALSXP && XLENGTH(refl_s) == (bins - 1);
  if (!refl_by_branch && !refl_vec) {
    Rf_error("Mismatched reflected cutoff specification in batched selection block.");
  }

  if (Rf_nrows(ranks_s) != n_branches || Rf_ncols(ranks_s) != bins ||
      Rf_nrows(omega_s) != n_rows || Rf_ncols(omega_s) != bins ||
      Rf_nrows(loc_s) != n_rows || Rf_ncols(loc_s) != m ||
      Rf_nrows(fixed_s) != m || Rf_ncols(fixed_s) != m ||
      Rf_nrows(w_s) != n_rows || Rf_ncols(w_s) != XLENGTH(ker_s) ||
      XLENGTH(ridx_s) != XLENGTH(ker_s)) {
    Rf_error("Mismatched dimensions in batched selection block.");
  }

  SEXP result = PROTECT(Rf_allocVector(REALSXP, n_rows));
  if (n_rows == 0) {
    UNPROTECT(1);
    return result;
  }

  char problem[512] = {};
  try {
    struct CovSpec {
      const double* fixed = nullptr;
      std::vector<const double*> kernels;
      const double* weights = nullptr;
      int n_cols = 0;
      std::vector<const double*> roots;
      std::vector<int> root_index;
      // See `.selection_frame()` for the model and derivation.
      void assemble(int row, int n_rows_tot, int dim, double* out) const {
        const std::size_t dim_sz = static_cast<std::size_t>(dim);
        const std::size_t n_rows_sz = static_cast<std::size_t>(n_rows_tot);
        const std::size_t row_sz = static_cast<std::size_t>(row);
        if (dim < 0 || (dim_sz > 0 && dim_sz > std::numeric_limits<std::size_t>::max() / dim_sz)) {
          throw std::overflow_error("Selection covariance dimension overflows buffer size.");
        }
        const std::size_t dim2 = dim_sz * dim_sz;
        if (fixed) {
          std::copy_n(fixed, dim2, out);
        } else {
          std::fill_n(out, dim2, 0.0);
        }
        for (int col = 0; col < n_cols; ++col) {
          const double w = weights[static_cast<std::size_t>(col) * n_rows_sz + row_sz];
          if (w == 0.0) continue;
          const double* root = roots[static_cast<std::size_t>(root_index[static_cast<std::size_t>(col)])];
          const double* ker = kernels[static_cast<std::size_t>(col)];
          for (std::size_t c = 0; c < dim_sz; ++c) {
            const double sdc = root[c * n_rows_sz + row_sz];
            const std::size_t col_off = c * dim_sz;
            for (std::size_t r = 0; r < dim_sz; ++r) {
              const double sdr = root[r * n_rows_sz + row_sz];
              out[col_off + r] += w * sdr * sdc * ker[col_off + r];
            }
          }
        }
      }
    };

    auto build_cov = [&](SEXP fx, SEXP ks, SEXP ws, SEXP rs, SEXP ris) -> CovSpec {
      CovSpec cs;
      cs.fixed = fx ? REAL(fx) : nullptr;
      cs.n_cols = static_cast<int>(XLENGTH(ks));
      if (!Rf_isMatrix(ws) || TYPEOF(ws) != REALSXP ||
          Rf_nrows(ws) != n_rows || Rf_ncols(ws) != cs.n_cols ||
          TYPEOF(ris) != INTSXP || XLENGTH(ris) != cs.n_cols) {
        throw std::invalid_argument("Mismatched selection covariance weights or root indices.");
      }
      cs.weights = REAL(ws);
      cs.kernels.reserve(static_cast<std::size_t>(cs.n_cols));
      for (int c = 0; c < cs.n_cols; ++c) {
        SEXP kc = VECTOR_ELT(ks, c);
        if (!Rf_isMatrix(kc) || TYPEOF(kc) != REALSXP || Rf_nrows(kc) != m || Rf_ncols(kc) != m) {
          throw std::invalid_argument("Invalid selection covariance kernel.");
        }
        cs.kernels.push_back(REAL(kc));
      }
      const int n_r = static_cast<int>(XLENGTH(rs));
      cs.roots.reserve(static_cast<std::size_t>(n_r));
      for (int r = 0; r < n_r; ++r) {
        SEXP rr = VECTOR_ELT(rs, r);
        if (!Rf_isMatrix(rr) || TYPEOF(rr) != REALSXP || Rf_nrows(rr) != n_rows || Rf_ncols(rr) != m) {
          throw std::invalid_argument("Invalid selection root scale matrix.");
        }
        cs.roots.push_back(REAL(rr));
      }
      cs.root_index.resize(static_cast<std::size_t>(cs.n_cols));
      const int* rip = INTEGER(ris);
      for (int c = 0; c < cs.n_cols; ++c) {
        if (rip[c] < 0 || rip[c] >= n_r) throw std::invalid_argument("Root index out of range.");
        cs.root_index[static_cast<std::size_t>(c)] = rip[c];
      }
      return cs;
    };

    CovSpec cov_spec = build_cov(fixed_s, ker_s, w_s, roots_s, ridx_s);
    CovSpec g_spec;
    const double* known_ptr = nullptr;
    const double* eps_ptr = nullptr;
    if (conditioned) {
      if (!Rf_isMatrix(known_s) || TYPEOF(known_s) != REALSXP || Rf_nrows(known_s) != m || Rf_ncols(known_s) != m ||
          TYPEOF(gker_s) != VECSXP || !Rf_isMatrix(gw_s) || TYPEOF(gw_s) != REALSXP ||
          TYPEOF(groots_s) != VECSXP || TYPEOF(gridx_s) != INTSXP ||
          !Rf_isMatrix(eps_s) || TYPEOF(eps_s) != REALSXP ||
          Rf_nrows(eps_s) != n_rows || Rf_ncols(eps_s) != 2 * m) {
        throw std::invalid_argument("Invalid conditioned sampling block specification.");
      }
      known_ptr = REAL(known_s);
      eps_ptr = REAL(eps_s);
      g_spec = build_cov(nullptr, gker_s, gw_s, groots_s, gridx_s);
    }

    const double* y_ptr = REAL(y_s);
    const double* se_ptr = REAL(se_s);
    const double* cuts_ptr = REAL(cuts_s);
    const double* refl_ptr = REAL(refl_s);
    const double* bin_ptr = REAL(bin_s);
    const double* pub_ptr = has_pub ? REAL(pub_s) : nullptr;
    const int* best_ptr = LOGICAL(best_s);
    const double* ranks_ptr = REAL(ranks_s);
    const double* opt_base_ptr = REAL(opt_s);
    const int* branch_ptr = INTEGER(branch_s);
    const double* omega_ptr = REAL(omega_s);
    const double* loc_ptr = REAL(loc_s);
    double* out_ptr = REAL(result);

    for (int i = 0; i < n_rows; ++i) {
      if (branch_ptr[i] < 1 || branch_ptr[i] > n_branches) {
        throw std::invalid_argument("Branch index out of range in selection batch.");
      }
    }

    // See `.selection_joint()` for the model and derivation.
    auto eval_one = [&](int i, Vec& loc_row, Vec& cov_buf, Vec& omega_row, Vec& rank_row,
                        Vec& opt_buf, Vec& refl_row, Vec& g_buf, Vec& eps_row,
                        Args& args, Index& lengths) -> double {
      const int br = branch_ptr[i] - 1;
      for (int j = 0; j < m; ++j) loc_row[static_cast<std::size_t>(j)] = loc_ptr[static_cast<std::size_t>(j) * n_rows + i];
      cov_spec.assemble(i, n_rows, m, cov_buf.data());
      for (int b = 0; b < bins; ++b) {
        omega_row[static_cast<std::size_t>(b)] = omega_ptr[static_cast<std::size_t>(b) * n_rows + i];
        rank_row[static_cast<std::size_t>(b)] = ranks_ptr[static_cast<std::size_t>(b) * n_branches + br];
      }
      const double* row_refl_ptr = refl_ptr;
      if (refl_by_branch) {
        for (int c = 0; c < bins - 1; ++c) {
          refl_row[static_cast<std::size_t>(c)] = refl_ptr[static_cast<std::size_t>(c) * n_branches + br];
        }
        row_refl_ptr = refl_row.data();
      }
      const bool is_best = best_ptr[br] == TRUE;
      const int opt_len = (is_best && has_pub) ? (7 + m) : 7;
      opt_buf.resize(static_cast<std::size_t>(opt_len));
      std::copy_n(opt_base_ptr, 7, opt_buf.data());
      opt_buf[1] = is_best ? (has_pub ? 2.0 : 1.0) : 0.0;
      if (is_best && has_pub) std::copy_n(pub_ptr, m, opt_buf.data() + 7);

      args.clear();
      lengths.clear();
      args.push_back(loc_row.data()); lengths.push_back(static_cast<unsigned long>(m));
      args.push_back(cov_buf.data()); lengths.push_back(static_cast<unsigned long>(m) * static_cast<unsigned long>(m));
      args.push_back(se_ptr); lengths.push_back(static_cast<unsigned long>(m));
      args.push_back(cuts_ptr); lengths.push_back(static_cast<unsigned long>(bins - 1));
      args.push_back(omega_row.data()); lengths.push_back(static_cast<unsigned long>(bins));
      args.push_back(rank_row.data()); lengths.push_back(static_cast<unsigned long>(bins));
      args.push_back(bin_ptr); lengths.push_back(static_cast<unsigned long>(m));
      args.push_back(opt_buf.data()); lengths.push_back(static_cast<unsigned long>(opt_len));
      args.push_back(row_refl_ptr); lengths.push_back(static_cast<unsigned long>(bins - 1));
      if (conditioned) {
        g_spec.assemble(i, n_rows, m, g_buf.data());
        for (int j = 0; j < 2 * m; ++j) {
          eps_row[static_cast<std::size_t>(j)] = eps_ptr[static_cast<std::size_t>(j) * n_rows + i];
        }
        args.push_back(known_ptr); lengths.push_back(static_cast<unsigned long>(m) * static_cast<unsigned long>(m));
        args.push_back(g_buf.data()); lengths.push_back(static_cast<unsigned long>(m) * static_cast<unsigned long>(m));
        args.push_back(eps_row.data()); lengths.push_back(static_cast<unsigned long>(2 * m));
      }
      if (!SelectionArgs::check_lengths(lengths) || !SelectionArgs::check_values(args, lengths)) {
        throw std::invalid_argument("Invalid selection inputs");
      }
      const SelectionArgs sa = SelectionArgs::from_args(args);
      Event event(m, bins, sa);
      if (normalizer) return event.normalizer_cov(sa.mean, sa.cov);
      return event.logpdf(y_ptr, sa);
    };

    const std::size_t mm = static_cast<std::size_t>(m) * static_cast<std::size_t>(m);
    const int req_threads = INTEGER(threads_sexp)[0];
    const int threads = (n_rows < 32) ? 1 : std::min(req_threads, std::max(1, n_rows / 16));
    if (threads <= 1) {
      Vec loc_row(static_cast<std::size_t>(m)), cov_buf(mm), omega_row(static_cast<std::size_t>(bins)),
          rank_row(static_cast<std::size_t>(bins)), opt_buf(static_cast<std::size_t>(7 + m)),
          refl_row(static_cast<std::size_t>(std::max(0, bins - 1))),
          g_buf(conditioned ? mm : 0), eps_row(conditioned ? static_cast<std::size_t>(2 * m) : 0);
      Args args;
      Index lengths;
      args.reserve(conditioned ? 12 : 9);
      lengths.reserve(conditioned ? 12 : 9);
      for (int i = 0; i < n_rows; ++i) {
        out_ptr[i] = eval_one(i, loc_row, cov_buf, omega_row, rank_row, opt_buf, refl_row, g_buf, eps_row, args, lengths);
      }
    } else {
      std::vector<std::exception_ptr> errors(static_cast<std::size_t>(threads));
      auto work = [&](int tid) {
        try {
          Vec loc_row(static_cast<std::size_t>(m)), cov_buf(mm), omega_row(static_cast<std::size_t>(bins)),
              rank_row(static_cast<std::size_t>(bins)), opt_buf(static_cast<std::size_t>(7 + m)),
              refl_row(static_cast<std::size_t>(std::max(0, bins - 1))),
              g_buf(conditioned ? mm : 0), eps_row(conditioned ? static_cast<std::size_t>(2 * m) : 0);
          Args args;
          Index lengths;
          args.reserve(conditioned ? 12 : 9);
          lengths.reserve(conditioned ? 12 : 9);
          // Contiguous row chunks keep repeated covariance rows on the same
          // thread, maximizing thread_local SelectedCovEntry cache hits.
          const int begin = static_cast<int>((static_cast<std::int64_t>(tid) * n_rows) / threads);
          const int end   = static_cast<int>((static_cast<std::int64_t>(tid + 1) * n_rows) / threads);
          for (int i = begin; i < end; ++i) {
            out_ptr[i] = eval_one(i, loc_row, cov_buf, omega_row, rank_row, opt_buf, refl_row, g_buf, eps_row, args, lengths);
          }
        } catch (...) {
          errors[static_cast<std::size_t>(tid)] = std::current_exception();
        }
      };
      std::vector<std::thread> pool;
      pool.reserve(static_cast<std::size_t>(threads - 1));
      try {
        for (int k = 1; k < threads; ++k) pool.emplace_back(work, k);
        work(0);
      } catch (...) {
        for (auto& t : pool) t.join();
        throw;
      }
      for (auto& t : pool) t.join();
      for (auto& err : errors) if (err) std::rethrow_exception(err);
    }
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return result;
}



// A null return asks R for the general conditional projection. A native
// integration failure is still a failure, with the original diagnostic.
// See `Projection::run()` for the model and derivation.
extern "C" SEXP rm_projection(SEXP par, SEXP H, SEXP z, SEXP side) {
  if (TYPEOF(par) != VECSXP || XLENGTH(par) != 9 || TYPEOF(H) != REALSXP ||
      TYPEOF(z) != REALSXP || TYPEOF(side) != INTSXP || !XLENGTH(z) ||
      XLENGTH(z) != XLENGTH(side) || XLENGTH(z) > 100000000) {
    Rf_error("Invalid selection projection inputs");
  }
  SEXP result = PROTECT(Rf_allocVector(REALSXP, XLENGTH(z)));
  bool complete = false;
  char problem[512] = {};
  try {
    Args p;
    Index lengths;
    for (int k = 0; k < 9; ++k) {
      SEXP part = VECTOR_ELT(par, k);
      if (TYPEOF(part) != REALSXP || XLENGTH(part) > 100000000) {
        throw std::invalid_argument("Invalid projection parameter");
      }
      p.push_back(REAL(part));
      lengths.push_back(XLENGTH(part));
    }
    if (!SelectionArgs::check_lengths(lengths) ||
        !SelectionArgs::check_values(p, lengths) ||
        XLENGTH(H) != XLENGTH(VECTOR_ELT(par, static_cast<R_xlen_t>(arg_idx(SelectionArg::kCov)))) ||
        lengths[arg_idx(SelectionArg::kMean)] * double(XLENGTH(z)) > 100000000.) {
      throw std::invalid_argument("Invalid dimensions for the selection projection");
    }
    const SelectionArgs sa = SelectionArgs::from_args(p);
    Event event{static_cast<int>(lengths[arg_idx(SelectionArg::kMean)]),
                static_cast<int>(lengths[arg_idx(SelectionArg::kWeights)]), sa};
    Projection task(event, sa.mean, REAL(z), int(XLENGTH(z)), INTEGER(side));
    complete = task.setup(REAL(H), sa.cov) && task.run(REAL(result));
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return complete ? result : R_NilValue;
}

// See `Projection::run()` for the model and derivation.
extern "C" SEXP rm_projection_batch(SEXP tasks_s, SEXP z_s, SEXP side_s, SEXP threads_s) {
  if (TYPEOF(tasks_s) != VECSXP || TYPEOF(z_s) != REALSXP || TYPEOF(side_s) != INTSXP ||
      !XLENGTH(z_s) || XLENGTH(z_s) != XLENGTH(side_s) || XLENGTH(z_s) > 100000000 ||
      TYPEOF(threads_s) != INTSXP || XLENGTH(threads_s) != 1 || INTEGER(threads_s)[0] < 1) {
    Rf_error("Invalid selection projection batch inputs");
  }
  const int n_tasks = static_cast<int>(XLENGTH(tasks_s));
  const int nz = static_cast<int>(XLENGTH(z_s));
  const double* z_ptr = REAL(z_s);
  const int* side_ptr = INTEGER(side_s);
  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, nz, n_tasks));
  double* out_ptr = REAL(out_s);
  if (n_tasks == 0) {
    UNPROTECT(1);
    return out_s;
  }

  struct ProjItem {
    Args p;
    Index lengths;
    const double* H = nullptr;
    int m = 0, bins = 0;
  };
  char problem[512] = {};
  try {
    std::vector<ProjItem> items(static_cast<std::size_t>(n_tasks));
    for (int t = 0; t < n_tasks; ++t) {
      SEXP item = VECTOR_ELT(tasks_s, t);
      if (TYPEOF(item) != VECSXP || XLENGTH(item) != 2) {
        throw std::invalid_argument("Invalid projection batch task");
      }
      SEXP par = VECTOR_ELT(item, 0);
      SEXP H_s = VECTOR_ELT(item, 1);
      if (TYPEOF(par) != VECSXP || XLENGTH(par) != 9 || TYPEOF(H_s) != REALSXP) {
        throw std::invalid_argument("Invalid projection batch task inputs");
      }
      ProjItem& pi = items[static_cast<std::size_t>(t)];
      pi.p.reserve(9);
      pi.lengths.reserve(9);
      for (int k = 0; k < 9; ++k) {
        SEXP part = VECTOR_ELT(par, k);
        if (TYPEOF(part) != REALSXP || XLENGTH(part) > 100000000) {
          throw std::invalid_argument("Invalid projection parameter");
        }
        pi.p.push_back(REAL(part));
        pi.lengths.push_back(XLENGTH(part));
      }
      if (!SelectionArgs::check_lengths(pi.lengths) ||
          !SelectionArgs::check_values(pi.p, pi.lengths) ||
          XLENGTH(H_s) != XLENGTH(VECTOR_ELT(par, static_cast<R_xlen_t>(arg_idx(SelectionArg::kCov)))) ||
          pi.lengths[arg_idx(SelectionArg::kMean)] * double(nz) > 100000000.) {
        throw std::invalid_argument("Invalid dimensions for the selection projection");
      }
      pi.H = REAL(H_s);
      pi.m = static_cast<int>(pi.lengths[arg_idx(SelectionArg::kMean)]);
      pi.bins = static_cast<int>(pi.lengths[arg_idx(SelectionArg::kWeights)]);
    }

    auto run_one = [&](int t) {
      const ProjItem& pi = items[static_cast<std::size_t>(t)];
      const SelectionArgs sa = SelectionArgs::from_args(pi.p);
      Event event{pi.m, pi.bins, sa};
      Projection task(event, sa.mean, z_ptr, nz, side_ptr);
      double* dst = out_ptr + static_cast<std::size_t>(t) * static_cast<std::size_t>(nz);
      const bool ok = task.setup(pi.H, sa.cov) && task.run(dst);
      if (!ok) {
        std::fill(dst, dst + nz, NA_REAL);
      }
    };

    const int threads = std::min(INTEGER(threads_s)[0], n_tasks);
    if (threads <= 1) {
      for (int t = 0; t < n_tasks; ++t) run_one(t);
    } else {
      std::vector<std::exception_ptr> errors(static_cast<std::size_t>(threads));
      auto work = [&](int start) {
        try {
          for (int t = start; t < n_tasks; t += threads) run_one(t);
        } catch (...) {
          errors[static_cast<std::size_t>(start)] = std::current_exception();
        }
      };
      std::vector<std::thread> pool;
      pool.reserve(static_cast<std::size_t>(threads - 1));
      try {
        for (int k = 1; k < threads; ++k) pool.emplace_back(work, k);
        work(0);
      } catch (...) {
        for (auto& th : pool) th.join();
        throw;
      }
      for (auto& th : pool) th.join();
      for (auto& err : errors) if (err) std::rethrow_exception(err);
    }
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return out_s;
}

// Log densities of `selected_repetition()` for matrices of signed means, SDs and variances of the outcome. `omega` has the bin weights of each draw
// and `region` the bin of each estimate, or zero for an exempt one.
extern "C" SEXP rm_selected_repetitions(SEXP y, SEXP mean, SEXP sd, SEXP variance, SEXP se, SEXP cutoff, SEXP omega, SEXP region) {
  const int n = Rf_nrows(mean), k = Rf_ncols(mean), bins = Rf_ncols(omega);
  if (!Rf_isReal(y) || !Rf_isReal(mean) || !Rf_isReal(sd) || !Rf_isReal(variance) || !Rf_isReal(se) || !Rf_isReal(cutoff) || !Rf_isReal(omega) ||
      !Rf_isInteger(region) || Rf_nrows(sd) != n || Rf_ncols(sd) != k || Rf_nrows(omega) != n || Rf_length(cutoff) != bins - 1 ||
      Rf_length(y) != k || Rf_nrows(variance) != n || Rf_ncols(variance) != k || Rf_length(se) != k || Rf_length(region) != k) {
    Rf_error("Invalid selected repetition input.");
  }
  for (int j = 0; j < k; ++j) if (INTEGER(region)[j] < 0 || INTEGER(region)[j] > bins) Rf_error("Invalid selected repetition input.");
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, k));
  {
    std::vector<double> weight(bins);
    rm::sel::ActiveCuts ac;
    for (int i = 0; i < n; ++i) {
      for (int b = 0; b < bins; ++b) weight[b] = REAL(omega)[i + static_cast<R_xlen_t>(n) * b];
      ac.build(REAL(cutoff), weight.data(), bins);
      for (int j = 0; j < k; ++j) {
        const R_xlen_t at = i + static_cast<R_xlen_t>(n) * j;
        const int bin = INTEGER(region)[j];
        const double u = REAL(sd)[at];
        REAL(out)[at] = rm::selected_repetition(REAL(y)[j], REAL(mean)[at], u * u, REAL(variance)[at], REAL(se)[j], bin ? weight[bin - 1] : 1., ac, bin > 0);
      }
    }
  }
  UNPROTECT(1);
  return out;
}
