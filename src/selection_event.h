#ifndef ROBMA_SELECTION_EVENT_H
#define ROBMA_SELECTION_EVENT_H

#include "selection_cache.h"
#include "selection_paths.h"
#include "selection_types.h"
#include "hermite.h"
#include "surrogate.h"
#include <memory>

namespace rm::sel {

struct Event {
  int n, bins, sign, levels;
  const double *se, *cuts, *weights, *rank, *region, *opt, *reflected;
  Vec W;
  bool best;
  const double *publication;
  const int *forced_bin;
  double opt_val(SelectionOpt o) const { return opt[opt_idx(o)]; }
  PublicationMode pub_mode() const { return static_cast<PublicationMode>(static_cast<int>(opt_val(SelectionOpt::kMode))); }

  Event(int k, int m, const SelectionArgs& a) : n(k), bins(m),
    sign(static_cast<int>(a.opt[opt_idx(SelectionOpt::kSign)])),
    levels(0), se(a.se), cuts(a.cuts), weights(a.weights), rank(a.rank), region(a.region),
    opt(a.opt), reflected(a.reflected),
    W(m + 1, 0),
    best(pub_mode() == PublicationMode::kBestSingle || pub_mode() == PublicationMode::kBestGrouped),
    publication(pub_mode() == PublicationMode::kBestGrouped ? opt + opt_idx(SelectionOpt::kPubGroupsOffset) : nullptr),
    forced_bin(nullptr) {
    for (int j=0;j<bins;++j) {
      if (!(rank[j]>=1 && rank[j]<=bins && rank[j]==std::floor(rank[j])) ||
          !std::isfinite(weights[j]) || weights[j]<0)
        throw std::domain_error("Invalid publication weights or ranks");
      levels=std::max(levels,int(rank[j]));
      W[int(rank[j])]=weights[j];
    }
    for (int j=0;j<bins-1;++j) {
      if (reflected[j]!=0. && reflected[j]!=1.)
        throw std::domain_error("Invalid selection endpoint reflection flag");
    }
    if (sign!=1 && sign!=-1) throw std::domain_error("Invalid outcome orientation");
    for(int i=0;i<n;++i) {
      if (!(se[i]>0) || !(region[i]>=0 && region[i]<=bins && region[i]==std::floor(region[i])))
        throw std::domain_error("Invalid publication interval");
    }
    if (!(opt_val(SelectionOpt::kInitPoints)>=1 && opt_val(SelectionOpt::kMaxPoints)>=opt_val(SelectionOpt::kInitPoints) && opt_val(SelectionOpt::kMaxPoints)<=1e7 && opt_val(SelectionOpt::kScrambles)>=2 && opt_val(SelectionOpt::kScrambles)<=1024 &&
          opt_val(SelectionOpt::kRelTol)>0 && opt_val(SelectionOpt::kSeed)>=0 && opt_val(SelectionOpt::kSeed)<=2147483647.))
      throw std::domain_error("Invalid selection integration controls");
  }
  Event(int k, int m, const Args& p) : Event(k, m, SelectionArgs::from_args(p)) {}
  // Correlated retained errors can connect independent publication
  // events. Each group contributes one winner and one normalizer.
  // See `Event::observed()` for the model and derivation.
  template<class F> double publications(F calculate) const {
    Vec mask(n);
    double out=0;
    for(int i=0;i<n;++i) {
      if(std::find(publication,publication+i,publication[i])!=publication+i) continue;
      for(int j=0;j<n;++j) mask[j]=publication[i]==publication[j]?region[j]:0.;
      Event single=*this;
      single.publication=nullptr;
      single.region=mask.data();
      out+=calculate(single);
    }
    return out;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Observed publication weight
  //'
  //' Supplies the numerator to `Event::evaluate()` and `Event::logpdf()`.
  //'
  //' @section Model and estimand of the publication event:
  //' For a Gaussian candidate vector, let \eqn{b_i} index the interval of the signed
  //' outcome at sampling-SE cutoffs from `.bias_plan()`. Bin \eqn{b} has relative
  //' weight \eqn{w_b} and rank \eqn{r_b} in increasing local p-value order.
  //' With eligible rows \eqn{E} and publications \eqn{G}, the alternatives are
  //' \deqn{H_{\rm product}(y)=\prod_{i\in E} w_{b_i},\qquad H_{\rm best}(y)=\prod_{g\in G} W_{\min_{i\in g\cap E}r_{b_i}},\qquad W_{r_b}=w_b.}
  //' An empty event contributes one. The target is \eqn{\log H(y)}.
  //'
  //' @section Derivation:
  //' 1. Skip zero `region` entries. Convert each other entry to a zero-based bin.
  //' 2. Sum log weights for product. For best, start `winner` above all ranks,
  //'    take successive minima and look up `W` once. `publications` masks
  //'    other groups in turn and adds their separate log contributions.
  //'
  //' @section What must not change:
  //' The smallest p-value wins even when another bin has greater weight. Keep exempt rows in the Gaussian density.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-selection-grouped.R`
  //' * `tests/testthat/test-maths-m2.R`
  //'
  //' @return Log relative weight, possibly negative infinity.
  //' @name Event::observed
  //' @noRd
  double observed() const {
    if(publication) return publications([](const Event& e){return e.observed();});
    double out=0;
    int winner=levels+1;
    for(int i=0;i<n;++i) if(region[i]) {
      int j=int(region[i])-1;
      winner=std::min(winner,int(rank[j]));
      if (!best) out+=std::log(weights[j]);
    }
    return best && winner<=levels ? std::log(W[winner]) : out;
  }
  // See `Event::conditional_ac()` for the model and derivation.
  void probabilities(int i,double mu,double sd,Vec& v) const {
    if (sd==0.) {
      int b=0;
      if (forced_bin && forced_bin[i]>=0) {
        b=forced_bin[i];
      } else {
        while (b<bins-1 && (reflected[b]!=0. ? mu<=cuts[b]*se[i] : mu<cuts[b]*se[i])) ++b;
      }
      std::fill(v.begin(),v.end(),0.);
      v[b]=1;
      return;
    }
    double hi=infinity;
    for (int j=0;j<bins;++j) {
      const double lo=j==bins-1 ? -infinity : (cuts[j]*se[i]-mu)/sd;
      v[j]=mass(lo,hi);
      hi=lo;
    }
  }
  // Integrate independent residuals conditional on a common factor.
  // For best, update the mass of each possible winning rank directly.
  double conditional_ac(const double* mu, const double* loading, const double* sd,
                        double z, const ActiveCuts* ac) const;
  // See `Event::conditional_ac()` for the model and derivation.
  double conditional(const double* mu, const Vec& loading, const Vec& sd, double z) const {
    if (!best) {
      ActiveCuts ac;
      ac.build(cuts, weights, bins);
      return conditional_ac(mu, loading.data(), sd.data(), z, &ac);
    }
    return conditional_ac(mu, loading.data(), sd.data(), z, nullptr);
  }
  bool full_factor(const double *cov, double* load, double* sd) const;
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Gaussian density with one common factor
  //'
  //' Used by `Event::logpdf()` for a diagonal covariance plus one outer product.
  //'
  //' @section Model and estimand of the one-factor Gaussian density:
  //' Given independent standard normals \eqn{Z,\epsilon_1,\ldots,\epsilon_n},
  //' let \eqn{Y_i=\mu_i+l_i Z+d_i\epsilon_i}, with \eqn{d_i>0}. Before selection,
  //' the target is the log of the joint density
  //' \deqn{\int\varphi(z)\prod_i d_i^{-1}\varphi((y_i-\mu_i-l_i z)/d_i)\,dz.}
  //'
  //' @section Derivation:
  //' 1. With \eqn{r_i=y_i-\mu_i}, collect `s_ll` and `s_lr` to form
  //'    \deqn{D=1+\sum_i l_i^2/d_i^2,\qquad c=\frac{\sum_i l_i r_i/d_i^2}{D}.}
  //' 2. Complete the square in the exponent. The cross term vanishes at `c`.
  //'    \deqn{z^2+\sum_i(r_i-l_i z)^2/d_i^2=D(z-c)^2+c^2+\sum_i(r_i-l_i c)^2/d_i^2.}
  //' 3. The last two terms are `quad`. Integrating the first exponential gives
  //'    \eqn{\sqrt{2\pi/D}}, hence `logdet` and the result
  //'    \deqn{-\tfrac12[n\log(2\pi)+2\sum_i\log d_i+\log D+\mathrm{quad}].}
  //'
  //' @section What must not change:
  //' Include the factor prior penalty and all rows, even those exempt from publication bias.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `maths/checks/selection-identities.wl`
  //' * `tests/testthat/test-maths-m2.R`
  //'
  //' @param y Observed vector.
  //' @param mu Mean vector.
  //' @param load Factor loadings.
  //' @param sd Residual standard deviations.
  //' @return Joint Gaussian log density.
  //' @name Event::r1_logpdf
  //' @noRd
  double r1_logpdf(const double* y, const double* mu, const double* load, const double* sd) const {
    double logdet = 0.0, s_ll = 0.0, s_lr = 0.0;
    for (int i = 0; i < n; ++i) {
      const double sdi = sd[i];
      const double inv_v = 1.0 / (sdi * sdi);
      logdet += 2.0 * std::log(sdi);
      s_ll += load[i] * load[i] * inv_v;
      s_lr += load[i] * (y[i] - mu[i]) * inv_v;
    }
    const double denom = 1.0 + s_ll;
    logdet += std::log(denom);
    const double c = s_lr / denom;
    double quad = c * c;
    for (int i = 0; i < n; ++i) {
      const double diff = (y[i] - mu[i]) - c * load[i];
      const double sdi = sd[i];
      quad += (diff * diff) / (sdi * sdi);
    }
    static const double log2pi = std::log(2.0 * pi);
    return -0.5 * (static_cast<double>(n) * log2pi + logdet + quad);
  }
  bool factor(const double *cov, Vec& load, Vec& sd) const;
  // Composite Gauss-Legendre on the real normal axis. Integrate in log
  // space, with explicit transition knots and a bound on omitted mass.
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Split integration over one standard normal
  //'
  //' Fallback for `Event::factor_integral_ptr()` and `Event::nested()`.
  //'
  //' @section Model and estimand of the latent normal integral:
  //' For a nonnegative conditional weight \eqn{h(z)\le B} and
  //' \eqn{Z\sim N(0,1)}, compute
  //' \deqn{\log E[h(Z)]=\log\int_{\mathbb R} h(z)\exp(-z^2/2)\,dz/\sqrt{2\pi}.}
  //'
  //' @section Derivation:
  //' 1. Outside `limit` \eqn{L}, the omitted integral is at most
  //'    \eqn{2B\Phi(-L)\le B\exp(-L^2/2)}. Start at 12 or enlarge it using
  //'    `low`, a log lower bound, and the log tolerance.
  //' 2. Split at `knots` and even integers. Subdivide each piece into `div` parts.
  //'    For midpoint \eqn{m} and half-width \eqn{a}, put \eqn{z=m+a x}.
  //'    The eight Legendre nodes on each part contribute
  //'    \deqn{\sum_{x\in\{\pm x_1,\ldots,\pm x_4\}} a\,w_{|x|}\,\varphi(m+a x)\,h(m+a x).}
  //'    Here `w` pairs each positive node with its reflection. `logadd` factors
  //'    out the larger exponential to accumulate the log sum.
  //' 3. Double `div` and compare successive log sums. Require a small tail
  //'    relative to the estimate or below the inner absolute threshold.
  //'    Two negligible estimates and a negligible tail also suffice for an inner
  //'    integral. Enlarge the domain on retry. Fail if unresolved.
  //'
  //' @section What must not change:
  //' Keep the Jacobian `half`. Successive agreement measures convergence and does not bound interior error.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-maths-m2.R`
  //' * `tests/testthat/test-selection-grouped.R`
  //'
  //' @param log_weight Log conditional weight.
  //' @param knots Candidate transition points.
  //' @param log_bound Log upper bound.
  //' @param low Log lower bound or negative infinity.
  //' @param absolute Log absolute threshold for negligible contributions.
  //' @return Log integral on the accepted rule.
  //' @name Event::normal_integral
  //' @noRd
  template<class Function> double normal_integral(Function log_weight,Vec knots,
                                                   double log_bound, double low, double absolute=-infinity) const {
    const double x[]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    const double w[]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    const double tolerance=std::min(opt_val(SelectionOpt::kRelTol)*.2,1.e-7);
    double limit=12.;
    if(std::isfinite(low)) limit=std::max(limit,std::sqrt(2.*(log_bound-low-std::log(tolerance))));
    int used=0;
    for(int pass=0;pass<4;++pass) {
      Vec split{-limit,limit};
      for(double t:knots) if(t>-limit && t<limit) split.push_back(t);
      for(double t=0;t<limit;t+=2) {split.push_back(t);split.push_back(-t);}
      std::sort(split.begin(),split.end());
      split.erase(std::unique(split.begin(),split.end()),split.end());
      double previous=-infinity;
      for(int div=1; div<=1024; div*=2) {
        double val=-infinity;
        for(std::size_t k=1;k<split.size();++k) {
          double half=(split[k]-split[k-1])/(2*div);
          for(int part=0;part<div;++part) {
            double mid=split[k-1]+half*(1+2*part);
            for(int q=0;q<4;++q) for(double side:{-1.,1.}) {
              double z=mid+side*x[q]*half;
              val=logadd(val,std::log(half*w[q])-.5*(z*z+std::log(2*pi))+log_weight(z));
            }
            used+=8;
          }
        }
        // For an inner probability, its entire remaining contribution
        // can be immaterial to the bounded outer integral.
        if(div>1 && std::isfinite(absolute) && std::max(val,previous)<absolute &&
           log_bound-.5*limit*limit<absolute) return val;
        if(!std::isfinite(val) && div>=2) break;
        if(div>1 && std::abs(previous-val)<=tolerance) {
          if(log_bound-.5*limit*limit<=std::max(absolute,val+std::log(tolerance))) return val;
          break;
        }
        previous=val;
        if(used>=opt_val(SelectionOpt::kMaxPoints)*opt_val(SelectionOpt::kScrambles)) throw std::runtime_error("Selection quadrature budget exhausted");
      }
      limit*=2.;
    }
    throw std::runtime_error("Selection factor integral did not resolve within the requested budget");
  }
  // See `Event::normal_integral()` for the model and derivation.
  static double logadd(double x,double y) {
    if(x==-infinity) return y;
    if(y==-infinity) return x;
    return std::max(x,y)+std::log1p(std::exp(-std::abs(y-x)));
  }
  // See `Event::factor_integral_ptr()` for the model and derivation.
  static void transition(Vec& knots,double center,double width) {
    if(width>.6) return;
    for(double multiple:{-8.,-3.,0.,3.,8.}) knots.push_back(center+multiple*width);
  }
  double factor_integral_ptr(const double *mu, const double* load, const double* sd, double absolute=-infinity) const;
  // See `Event::factor_integral_ptr()` for the model and derivation.
  double factor_integral(const double *mu,const Vec& load,const Vec& sd,double absolute=-infinity) const {
    return factor_integral_ptr(mu, load.data(), sd.data(), absolute);
  }
  // Draw from the tilted one-row law. Each successive normalizing mass
  // is the conditional importance weight. The last row is integrated.
  double sequence(const double *mu,const Gaussian& g,const Vec& uniforms,int at_least) const;
  double draw(int i,double mean,double sd,double uniform,const Vec& mass_by_bin,double total) const;
  // Shifted versions of the same law for a product of weights, and the
  // importance weight of one path from each of them.
  std::vector<Vec> shifts(const double *mu,const Gaussian& g) const;
  double mixture(const double *mu,const Gaussian& g,const std::vector<Vec>& centers,const Vec& uniforms) const;
  double dense(const double *mu,const Gaussian& g) const;
  bool batch(const double* mu,const Gaussian& g,const std::vector<Vec>& centers,paths::Problem& problem) const;
  struct Rule {int n;const double (*p)[2];};
  inline static constexpr Rule schedule[]={
    {9,gh9},{15,gh15},{25,gh25},{41,gh41},{67,gh67},{105,gh105}
  };

  // Coarse work is a property of the event, never of previous calls.
  // Choose the highest affordable rung up to the configured cap.
  const Rule* proposal_rule(int max_rules,int dimension,bool uniforms=false) const;

  // A covariance with a common factor and disjoint exchangeable children
  // has an exact one-dimensional integral at each internal node. Verify
  // every entry of the supplied matrix before using this representation.
  double nested(const double* mu, const double* cov, bool scaled,int max_rules=0) const;
  std::string cache_key(const double* mu,const double* cov,const rm::Grid* grid) const;

  // Integration of the same conditional Gaussian construction as the full
  // evaluator: a tensor rule, or a small fixed Halton set where the block is
  // too large for one. The endpoint correction removes the error of either.
  double proposal_dense(const double* mu,const double* cov,int max_rules) const;

  std::string_view write_cache_key_r1(char* stack_buf, std::size_t stack_cap, std::string& heap_buf,
                                      const double* mu, const double* load, const double* sd,
                                      const rm::Grid* grid) const;
  double proposal_factor_integral(const double* mu, const double* load, const double* sd, int max_rules) const;
  double proposal_integral(const double* mu,const double* cov,int max_rules) const;

  // See `Event::proposal()` for the model and derivation.
  static double grid_point(double x,double step,double origin=0.,bool upward=false) {
    if(!(step>0.) || !std::isfinite(step)) return x;
    double index=(x-origin)/step;
    if(!std::isfinite(index)) return x;
    double value=origin+step*(upward ? std::ceil(index) : std::round(index));
    // A nonrepresentable grid coordinate retains its original value.
    return std::isfinite(value) && (!upward || value>=x) ? value : x;
  }

  double proposal_r1(const double* mu, const double* load, const double* sd, rm::Surrogate& request) const;

  double normalizer_r1(const double* mu, const double* load, const double* sd) const;

  double proposal(const double* mu,const double* cov,const Gaussian& g,rm::Surrogate& request) const;

  double normalizer_dense(const double *mu,const double *cov,const Gaussian& g) const;
  double normalizer_cov(const double *mu,const double *cov) const;
  double normalizer(const double *mu,const double *cov,const Gaussian& g) const;
  // Condition on the complete realized sampling error while integrating
  // the other candidate sources. Draw from the joint Gaussian conditional
  // using independent prior innovations and a residual correction.
  Vec sampling_error(const double *y, const SelectionArgs& a, const Gaussian& total) const;
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Selected Gaussian likelihood with retained sampling errors
  //'
  //' Shared by `Event::logpdf()` and `Event::proposal_logpdf()` for the augmented observation node.
  //'
  //' @section Model and estimand of the selected vector likelihood:
  //' Condition on parameters and retained random effects in \eqn{m}. Before
  //' selection \eqn{Y=m+e+u}, where independent \eqn{e\sim N(0,V)} and
  //' \eqn{u\sim N(0,K)} represent sampling error and integrated random effects.
  //' Write \eqn{S=V+K} and use the relative weight \eqn{H} of `Event::observed()`.
  //' \deqn{Z(a,C)=E_{X\sim N(a,C)}[H(X)].}
  //' Integrating sampling variation gives density \eqn{\varphi_S(y-m)H(y)/Z(m,S)}.
  //' Conditioning on it instead leaves its Gaussian law outside the normalizer.
  //' The joint measure of outcome and error is then
  //' \deqn{P_V(de)\,P_K(dy-m-e)\,H(y)/Z(m+e,K),}
  //' where \eqn{P_C} denotes centered Gaussian measure, possibly singular.
  //' The node returns a log factor at the supplied auxiliary normals.
  //'
  //' @section Derivation:
  //' 1. Factor the unselected joint law into \eqn{\varphi_S(y-m)} and the
  //'    conditional law of \eqn{e\mid y}. `Event::sampling_error()` generates
  //'    that law from `a.innov`. Its standard normal density is already in
  //'    the graph. Taking an expectation over these normals reproduces the
  //'    conditional integral without a further determinant.
  //' 2. Use `g.logpdf` for the first factor and `location` for \eqn{m+e}.
  //'    The resulting factor on the log scale is
  //'    \deqn{\log\varphi_S(y-m)+\log H(y)-\log Z(m+e,K).}
  //' 3. If \eqn{K_{ii}=0}, the candidate equals the observed value, so reuse its
  //'    exact `forced_bin`. When all rows are fixed, positive weights cancel.
  //'    Otherwise `normalize` integrates only `a.inner_cov`. With sampling
  //'    integrated it uses `a.cov` and `a.mean` directly.
  //'
  //' @section What must not change:
  //' The Gaussian density always uses the total covariance. Keep the denominator inside the expectation over retained errors. Zero acceptance on a set of positive probability is invalid.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-maths-m2.R`
  //' * `tests/testthat/test-selection-cache.R`
  //' * `tests/testthat/test-selection-grouped.R`
  //'
  //' @param y Observed outcomes.
  //' @param a Gaussian parameters and optional auxiliary normals.
  //' @param normalize Full or proposal log normalizer.
  //' @return Log likelihood factor for the supplied graph coordinates.
  //' @name Event::evaluate
  //' @noRd
  template<class Normalize>
  double evaluate(const double *y, const SelectionArgs& a, Normalize normalize) const {
    Gaussian g(n, a.cov);
    if (!a.conditioned) return g.logpdf(y, a.mean) + observed() - normalize(*this, a.mean, a.cov, g);
    Vec location = sampling_error(y, a, g);
    std::vector<int> det_bins(n, -1);
    bool random = false;
    for (int i = 0; i < n; ++i) {
      if (a.inner_cov[i * n + i] == 0.) {
        location[i] = y[i];
        if (region[i] > 0.) det_bins[i] = int(region[i]) - 1;
      } else {
        location[i] += a.mean[i];
        random = true;
      }
    }
    double ll = g.logpdf(y, a.mean);
    if (!random) return ll;
    Event det_event = *this;
    det_event.forced_bin = det_bins.data();
    return ll + observed() - normalize(det_event, location.data(), a.inner_cov, Gaussian(n, a.inner_cov, true));
  }
  struct NestedPlan {
    bool valid = false;
    bool scaled = false;
    double common = 0.0, parent = 0.0, min_width = 0.0;
    Vec unit, sd, inv_sd, se_u, extra;
    std::vector<int> owner;
    std::vector<std::vector<int>> groups;
  };
  struct SelectedCovEntry {
    int n = 0;
    std::uint64_t sig = 0;
    Vec cov;
    Vec se_cached;
    bool is_r1 = false;
    Vec r1_load, r1_sd;
    NestedPlan nested;
    std::unique_ptr<Gaussian> g;
  };
  static bool detect_nested_plan(const double* cov, const double* se, int n, bool scaled, NestedPlan& out);
  std::string_view write_cache_key_nested(char* stack_buf, std::size_t stack_cap, std::string& heap_buf,
                                          const double* mu, const NestedPlan& plan,
                                          const double* sd_override, const rm::Grid* grid) const;
  double eval_nested_plan(const double* mu, const double* cov, const NestedPlan& plan,
                          const double* sd_override, double min_width_override, int max_rules) const;
  double normalizer_nested(const double* mu, const double* cov, const NestedPlan& plan) const;
  double proposal_nested(const double* mu, const double* cov, const NestedPlan& plan, rm::Surrogate& request) const;
  static std::uint64_t cov_sig(int n, const double* cov, const double* se) {
    std::uint64_t h = 1469598103934665603ULL;
    auto mix = [&](std::uint64_t x) { h ^= x; h *= 1099511628211ULL; };
    mix(static_cast<std::uint64_t>(n));
    const std::size_t nn = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
    for (std::size_t i = 0; i < nn; ++i) {
      std::uint64_t b = 0;
      std::memcpy(&b, cov + i, sizeof(b));
      mix(b);
    }
    for (int i = 0; i < n; ++i) {
      std::uint64_t b = 0;
      std::memcpy(&b, se + i, sizeof(b));
      mix(b);
    }
    return h;
  }
  const SelectedCovEntry& cached_cov(const double* cov) const;
  double logpdf(const double *y, const SelectionArgs& a) const;
  // See `Event::logpdf()` for the model and derivation.
  double logpdf(const double *y, const Args& p) const {
    return logpdf(y, SelectionArgs::from_args(p));
  }
  double proposal_logpdf(const double *y, const SelectionArgs& a, rm::Surrogate& request) const;
  // See `Event::proposal_logpdf()` for the model and derivation.
  double proposal_logpdf(const double *y, const Args& p, rm::Surrogate& request) const {
    return proposal_logpdf(y, SelectionArgs::from_args(p), request);
  }
};

} // namespace rm::sel

#endif // ROBMA_SELECTION_EVENT_H
