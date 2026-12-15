// Included by selection.cpp. The retained context is drawn from its prior
// once per quadrature node. All displayed outcomes and grid points use
// that context's complete publication normalizer. Conditional independence
// given a Gaussian factor then gives a weighted sum of scalar normal curves.
namespace {
struct ProjectionRule {
  int n;
  const double (*table)[2];
};

struct Projection {
  const Event& event;
  const double *mean, *grid;
  int n, count;
  Vec load, residual;
  std::vector<int> bin;
  std::vector<Vec> roots;
  bool factor = false;

  Projection(const Event& e, const double* m, const double* z, int size, const int* side)
    : event(e), mean(m), grid(z), n(e.n), count(size), load(n), residual(n), bin(count) {
    for (int j=0; j<count; ++j) {
      double score = event.sign * grid[j];
      while (bin[j]+1 < event.bins &&
             (score < event.cuts[bin[j]] ||
              (score == event.cuts[bin[j]] &&
               (side[j] != 0 ? (event.sign * side[j] < 0) : (event.reflected[bin[j]] != 0.))))) ++bin[j];
    }
  }

  bool setup(const double* H, const double* I) {
    if (event.publication) return false;
    Gaussian h(n,H,true);
    for (int j=0; j<n; ++j) if (h.L[j*n+j] > 0) {
      if (roots.size() == 2) return false;
      roots.emplace_back(n);
      for (int i=j; i<n; ++i) roots.back()[i] = h.L[i*n+j];
    }
    // Even an exempt display coordinate can be correlated with an
    // eligible sibling. Resolve the factor on the entire block.
    Event full = event;
    Vec active(n,1.);
    full.region = active.data();
    if (!full.factor(I,load,residual)) return false;
    for (int j=0; j<n; ++j) {
      if (!(residual[j] > 0.)) return false;
      if (load[j] != 0.) factor = true;
    }
    return true;
  }

  // At a fixed factor node, integrate the best rank among all siblings
  // except the displayed row. A zero-weight bin for that row may still
  // be published if a sibling wins.
  void best_weights(const Vec& probabilities, int axis, Vec& values) const {
    int empty = event.levels + 1;
    Vec current(empty+1), next(empty+1);
    current[empty]=1.;
    for (int j=0; j<n; ++j) if (j != axis && event.region[j]) {
      std::fill(next.begin(),next.end(),0.);
      for (int b=0; b<event.bins; ++b) for (int k=1; k<=empty; ++k)
        next[std::min(k,int(event.rank[b]))] += current[k] * probabilities[j*event.bins+b];
      current.swap(next);
    }
    for (int b=0; b<event.bins; ++b) {
      int query = event.region[axis] ? int(event.rank[b]) : empty;
      double sum = 0.;
      for (int k=1; k<=empty; ++k) {
        int winner = std::min(k,query);
        sum += current[k] * (winner==empty ? 1. : event.W[winner]);
      }
      values[b] = sum;
    }
  }

  // Keep the conditional normal density and the publication probability
  // on the same latent node. Ratio formation uses log weights, including
  // the factor quadrature mass and the retained-context mass.
  bool accumulate(const Vec& center, double log_mass, const ProjectionRule& rule,
                  Vec& result, double& discrepancy) const {
    int k = event.bins;
    Vec location(n), portions(n), prob(k), siblings(k), multiplier(k);
    Vec probabilities(event.best ? n*k : 0);
    const double normalizer = event.factor_integral(center.data(),load,residual);
    if (!std::isfinite(normalizer)) return false;
    double integrated = 0.;
    const int steps = factor ? rule.n : 1;
    for (int q=0; q<steps; ++q) {
      double z = factor ? rule.table[q][0] : 0.;
      double w = factor ? std::log(rule.table[q][1]) : 0.;
      double product = 0.;
      int zeros = 0;
      for (int i=0; i<n; ++i) {
        location[i] = center[i] + event.sign*load[i]*z;
        if (!event.region[i]) continue;
        event.probabilities(i,event.sign*location[i],residual[i],prob);
        if (event.best) {
          std::copy(prob.begin(),prob.end(),probabilities.begin()+i*k);
        } else {
          double p = std::inner_product(prob.begin(),prob.end(),event.weights,0.);
          if (p==0.) ++zeros;
          else product += std::log(p);
          portions[i] = std::log(p);
        }
      }
      double node = event.best ? event.conditional(center.data(),load,residual,z) :
        (zeros ? -infinity : product);
      integrated += std::exp(w+node-normalizer);
      for (int i=0; i<n; ++i) {
        if (event.best) best_weights(probabilities,i,siblings);
        else if (zeros > int(portions[i] == -infinity)) continue;
        double shift = w+log_mass-normalizer + std::log(event.se[i]/residual[i]);
        if (!event.best) shift += product - (zeros ? 0. : portions[i]);
        for (int b=0; b<k; ++b) {
          double value = event.best ? siblings[b] : (event.region[i] ? event.weights[b] : 1.);
          if (value==0.) multiplier[b]=0.;
          else {
            multiplier[b]=std::exp(shift+std::log(value));
            if (!std::isfinite(multiplier[b])) return false;
          }
        }
        for (int j=0; j<count; ++j) {
          double wj = multiplier[bin[j]];
          if (wj>0.) result[i*count+j] += wj * phi((event.se[i]*grid[j]-location[i])/residual[i]);
        }
      }
    }
    discrepancy += std::exp(log_mass)*std::abs(integrated-1.);
    return std::isfinite(discrepancy);
  }

  bool run(double* out) const {
    const double tolerance = std::min(event.opt[5], 1.e-5);
    Vec last;
    double budget = event.opt[3]*event.opt[4];
    double width = infinity;
    for (int i=0; i<n; ++i) {
      double variance = load[i]*load[i];
      for (const Vec& root: roots) variance += root[i]*root[i];
      if (variance>0.) width=std::min(width,residual[i]/std::sqrt(variance));
    }
    Vec center(n);
    for (auto rule: {ProjectionRule{9,gh9},ProjectionRule{15,gh15},ProjectionRule{25,gh25},
                     ProjectionRule{41,gh41},ProjectionRule{67,gh67},ProjectionRule{105,gh105}}) {
      const int nx = roots.empty() ? 1 : rule.n;
      const int ny = roots.size()<2 ? 1 : rule.n;
      if (roots.size()==2 && (budget -= nx*ny) < 0.) return false;
      Vec current(n*count);
      double discrepancy = 0.;
      for (int ix=0; ix<nx; ++ix) for (int iy=0; iy<ny; ++iy) {
        double mass = 0.;
        if (nx>1) mass += std::log(rule.table[ix][1]);
        if (ny>1) mass += std::log(rule.table[iy][1]);
        for (int i=0; i<n; ++i) {
          center[i]=mean[i];
          if (nx>1) center[i]+=roots[0][i]*rule.table[ix][0];
          if (ny>1) center[i]+=roots[1][i]*rule.table[iy][0];
        }
        if (!accumulate(center,mass,rule,current,discrepancy)) return false;
      }
      // The exact factor integral bounds normalization error separately
      // from pointwise changes in the displayed curve. Require resolution
      // of the narrowest Gaussian and compare peaks for each axis.
      bool resolved = discrepancy <= tolerance && (!factor && roots.empty());
      if (!last.empty() && discrepancy <= tolerance && width >= .8*pi/std::sqrt(rule.n+.5)) {
        resolved=true;
        for (int i=0; i<n; ++i) {
          double peak=0., error=0.;
          for (int j=0; j<count; ++j) {
            double value=current[i*count+j];
            peak=std::max(peak,value);
            error=std::max(error,std::abs(value-last[i*count+j]));
          }
          if (error>tolerance*peak) resolved=false;
        }
      }
      if (resolved) {
        for (int j=0; j<count; ++j) {
          out[j]=0.;
          for (int i=0; i<n; ++i) out[j]+=current[i*count+j];
          if (!std::isfinite(out[j])) return false;
        }
        return true;
      }
      last.swap(current);
    }
    return false;
  }
};
}

// A null return asks R for the general conditional projection. A native
// integration failure is still a failure, with the original diagnostic.
extern "C" SEXP rm_projection(SEXP par, SEXP H, SEXP z, SEXP side) {
  if(TYPEOF(par)!=VECSXP || XLENGTH(par)!=9 || TYPEOF(H)!=REALSXP ||
     TYPEOF(z)!=REALSXP || TYPEOF(side)!=INTSXP || !XLENGTH(z) ||
     XLENGTH(z)!=XLENGTH(side) || XLENGTH(z)>100000000)
    Rf_error("Invalid selection projection inputs");
  SEXP result = PROTECT(Rf_allocVector(REALSXP,XLENGTH(z)));
  bool complete=false;
  char problem[512]={};
  try {
    Args p;
    Index lengths;
    for (int k=0; k<9; ++k) {
      SEXP part=VECTOR_ELT(par,k);
      if (TYPEOF(part)!=REALSXP || XLENGTH(part)>100000000)
        throw std::invalid_argument("Invalid projection parameter");
      p.push_back(REAL(part));
      lengths.push_back(XLENGTH(part));
    }
    Selected check;
    if (!check.checkParameterLength(lengths) || !check.checkParameterValue(p,lengths) ||
        XLENGTH(H)!=XLENGTH(VECTOR_ELT(par,1)) || lengths[0]*double(XLENGTH(z))>100000000.)
      throw std::invalid_argument("Invalid dimensions for the selection projection");
    Event event{static_cast<int>(lengths[0]), static_cast<int>(lengths[4]), p};
    Projection task(event,p[0],REAL(z),int(XLENGTH(z)),INTEGER(side));
    complete=task.setup(REAL(H),p[1]) && task.run(REAL(result));
  } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  UNPROTECT(1);
  if(problem[0]) Rf_error("%s",problem);
  return complete ? result : R_NilValue;
}
