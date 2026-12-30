// Out-of-line selection normalizer integrals, surrogate proposals, and cache singleton.
#include "selection_event.h"
#include "selection_paths.h"
#include "thread_cache.h"
#include <array>

namespace rm::sel {

NormalizerCache& normalizer_cache() {
  static NormalizerCache instance;
  return instance;
}

double Event::conditional_ac(const double* mu, const double* loading, const double* sd,
                        double z, const ActiveCuts* ac) const {
    double prob_s[16], cur_s[18], nxt_s[18];
    Vec prob_h, cur_h, nxt_h;
    double* prob = (bins <= 16) ? prob_s : (prob_h.resize(bins), prob_h.data());
    const int n_st = levels + 2;
    double* current = best ? ((n_st <= 18) ? cur_s : (cur_h.resize(n_st), cur_h.data())) : nullptr;
    double* next = best ? ((n_st <= 18) ? nxt_s : (nxt_h.resize(n_st), nxt_h.data())) : nullptr;
    if (best) {
      std::fill(current, current + n_st, 0.);
      current[levels + 1] = 1.;
    }
    double product = 0.;
    int elig_count = 0, last_elig = -1;
    for (int i = 0; i < n; ++i) if (region[i]) {
      ++elig_count;
      last_elig = i;
      const double center = sign * mu[i] + loading[i] * z;
      const double sdi = sd[i];
      if (!best && sdi > 0. && ac) {
        const double p_row = eval_active_row(center, se[i], sdi, *ac);
        product += (p_row > 1e-300) ? std::log(p_row) : log_eval_active_row(center, se[i], sdi, *ac);
        continue;
      }
      if (sdi == 0.) {
        int b = 0;
        if (forced_bin && forced_bin[i] >= 0) {
          b = forced_bin[i];
        } else {
          while (b < bins - 1 && (reflected[b] != 0. ? center <= cuts[b] * se[i] : center < cuts[b] * se[i])) ++b;
        }
        std::fill(prob, prob + bins, 0.);
        prob[b] = 1.;
      } else {
        const double inv_sd = 1.0 / sdi;
        const int C = bins - 1;
        const double z0 = (cuts[0] * se[i] - center) * inv_sd;
        double sf_prev, cdf_prev;
        if (z0 > 0.0) { sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2); cdf_prev = 1.0 - sf_prev; }
        else { cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2); sf_prev = 1.0 - cdf_prev; }
        prob[0] = sf_prev;
        for (int c = 1; c < C; ++c) {
          const double zc = (cuts[c] * se[i] - center) * inv_sd;
          double sf_c, cdf_c;
          if (zc > 0.0) { sf_c = 0.5 * std::erfc(zc * kInvSqrt2); cdf_c = 1.0 - sf_c; }
          else { cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2); sf_c = 1.0 - cdf_c; }
          const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
          prob[c] = p > 0.0 ? p : 0.0;
          sf_prev = sf_c;
          cdf_prev = cdf_c;
        }
        prob[C] = cdf_prev;
      }
      if (!best) {
        double acc = 0.;
        for (int j = 0; j < bins; ++j) acc += prob[j] * weights[j];
        product += std::log(acc);
      } else {
        std::fill(next, next + n_st, 0.);
        for (int j = 0; j < bins; ++j) {
          const int rj = int(rank[j]);
          const double pj = prob[j];
          for (int h = 1; h <= levels + 1; ++h) {
            next[std::min(h, rj)] += pj * current[h];
          }
        }
        std::swap(current, next);
      }
    }
    if (!best) return product;
    double out = current[levels + 1];
    for (int i = 1; i <= levels; ++i) out += current[i] * W[i];
    if (out > 1e-300) return std::log(out);
    if (elig_count == 1 && sd[last_elig] > 0.) {
      double w_eff_s[17];
      Vec w_eff_h;
      double* w_eff = (bins <= 17) ? w_eff_s : (w_eff_h.resize(static_cast<std::size_t>(bins)), w_eff_h.data());
      for (int j = 0; j < bins; ++j) w_eff[j] = W[int(rank[j])];
      ActiveCuts ac_best;
      ac_best.build(cuts, w_eff, bins);
      const double center = sign * mu[last_elig] + loading[last_elig] * z;
      return log_eval_active_row(center, se[last_elig], sd[last_elig], ac_best);
    }
    return std::log(out);
  }


bool Event::full_factor(const double *cov, double* load, double* sd) const {
    std::fill_n(load, n, 0.0);
    for (int i = 0; i < n; ++i) {
      const double diag = cov[i * n + i];
      if (!(diag > 0.0) || !std::isfinite(diag)) return false;
      sd[i] = std::sqrt(diag);
    }
    const double eps = 64.0 * std::numeric_limits<double>::epsilon();
    int first = -1, second = -1, third = -1;
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < i; ++j) {
        const double cij = cov[i * n + j], cji = cov[j * n + i];
        if (!std::isfinite(cij) || !std::isfinite(cji) ||
            std::abs(cij - cji) > eps * sd[i] * sd[j]) return false;
        if (first < 0 && cij != 0.0) { first = j; second = i; }
      }
    }
    if (first < 0) return true;
    for (int i = 0; i < n; ++i) {
      if (i != first && i != second && cov[i * n + first] != 0.0 && cov[i * n + second] != 0.0) {
        third = i;
        break;
      }
    }
    if (third < 0) {
      const double r = cov[first * n + second] / (sd[first] * sd[second]);
      load[first] = sd[first] * std::sqrt(std::abs(r));
    } else {
      const double v = cov[first * n + second] * cov[first * n + third] / cov[second * n + third];
      if (!(v > 0.0) || !std::isfinite(v)) return false;
      load[first] = std::sqrt(v);
    }
    if (!(load[first] > 0.0) || !std::isfinite(load[first])) return false;
    for (int i = 0; i < n; ++i) if (i != first) load[i] = cov[i * n + first] / load[first];
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < i; ++j) {
        if (std::abs(cov[i * n + j] - load[i] * load[j]) > eps * sd[i] * sd[j]) return false;
      }
    }
    for (int i = 0; i < n; ++i) {
      const double diag = cov[i * n + i];
      const double diff = diag - load[i] * load[i];
      if (!(diff > eps * diag)) return false;
      sd[i] = std::sqrt(diff);
    }
    return true;
  }


bool Event::factor(const double *cov, Vec& load, Vec& sd) const {
    for(int i=0;i<n;++i) sd[i]=std::sqrt(cov[i*n+i]);
    int first=-1,second=-1,third=-1;
    for(int i=0;i<n;++i) if(region[i]) for(int j=0;j<i;++j) if(region[j] && cov[i*n+j]!=0.) {
      first=j; second=i; break;
    }
    if(first<0) return true;
    for(int i=0;i<n;++i) if (region[i] && i!=first && i!=second &&
        cov[i*n+first]!=0 && cov[i*n+second]!=0) {third=i;break;}
    if (third<0) {
      double r=cov[first*n+second]/(sd[first]*sd[second]);
      load[first]=sd[first]*std::sqrt(std::abs(r));
    } else {
      double v=cov[first*n+second]*cov[first*n+third]/cov[second*n+third];
      if (!(v>0)) return false;
      load[first]=std::sqrt(v);
    }
    if (!(load[first]>0)) return false;
    for(int i=0;i<n;++i) if(region[i] && i!=first) load[i]=cov[i*n+first]/load[first];
    const double eps=64*std::numeric_limits<double>::epsilon();
    for(int i=0;i<n;++i) if(region[i]) for(int j=0;j<i;++j) if(region[j] &&
        std::abs(cov[i*n+j]-load[i]*load[j])>eps*sd[i]*sd[j]) return false;
    for(int i=0;i<n;++i) {
      double diff=cov[i*n+i]-load[i]*load[i];
      if (diff<0 && -diff>eps*cov[i*n+i]) return false;
      sd[i]=diff>0?std::sqrt(diff):0;
    }
    return true;
  }


  struct FactorPrecomp {
    int m = 0, K = 0;
    bool all_pos_sd = true;
    double slope_s[64], cut_s[256];
    Vec slope_h, cut_h;
    double* slope = slope_s;
    double* cut_z = cut_s;
    void build(int n, const double* region, int sign, const double* mu,
               const double* se, const double* load, const double* sd, const ActiveCuts& ac) {
      K = ac.n_cuts;
      m = 0;
      all_pos_sd = true;
      for (int i = 0; i < n; ++i) {
        if (!region[i]) continue;
        if (!(sd[i] > 0.0)) { all_pos_sd = false; return; }
        ++m;
      }
      if (K == 0 || m == 0) return;
      if (m > 64) { slope_h.resize(static_cast<std::size_t>(m)); slope = slope_h.data(); }
      else slope = slope_s;
      const std::size_t mk = static_cast<std::size_t>(m) * static_cast<std::size_t>(K);
      if (mk > 256) { cut_h.resize(mk); cut_z = cut_h.data(); }
      else cut_z = cut_s;
      int r = 0;
      for (int i = 0; i < n; ++i) {
        if (!region[i]) continue;
        const double inv_sd = 1.0 / sd[i];
        slope[r] = load[i] * inv_sd;
        if (K == 1) {
          cut_z[r] = (sign * mu[i] - ac.cuts[0] * se[i]) * inv_sd;
        } else {
          double* row = cut_z + static_cast<std::size_t>(r) * static_cast<std::size_t>(K);
          const double smu = sign * mu[i];
          for (int c = 0; c < K; ++c) row[c] = (ac.cuts[c] * se[i] - smu) * inv_sd;
        }
        ++r;
      }
    }
    double eval_rule(const double (*pts)[2], int qn, const ActiveCuts& ac) const {
      if (m == 0) return 0.0;
      if (K == 0) return static_cast<double>(m) * std::log(ac.w[0]);
      const bool w0_ge = (K == 1 && ac.w[0] >= ac.w[1]);
      const double dw = (K == 1) ? (w0_ge ? (ac.w[0] - ac.w[1]) : (ac.w[1] - ac.w[0])) : 0.0;
      const double wlo = (K == 1) ? (w0_ge ? ac.w[1] : ac.w[0]) : 0.0;
      auto eval_row_at = [&](int r, double z) -> double {
        if (K == 1) {
          const double zc = cut_z[r] + slope[r] * z;
          return wlo + dw * cdf(w0_ge ? zc : -zc);
        }
        const double* cz = cut_z + static_cast<std::size_t>(r) * static_cast<std::size_t>(K);
        const double sz = slope[r] * z;
        const double z0 = cz[0] - sz;
        double sf_prev, cdf_prev;
        if (z0 > 0.0) { sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2); cdf_prev = 1.0 - sf_prev; }
        else { cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2); sf_prev = 1.0 - cdf_prev; }
        double val = ac.w[0] * sf_prev;
        for (int c = 1; c < K; ++c) {
          const double zc = cz[c] - sz;
          double sf_c, cdf_c;
          if (zc > 0.0) { sf_c = 0.5 * std::erfc(zc * kInvSqrt2); cdf_c = 1.0 - sf_c; }
          else { cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2); sf_c = 1.0 - cdf_c; }
          const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
          if (p > 0.0) val += ac.w[c] * p;
          sf_prev = sf_c;
          cdf_prev = cdf_c;
        }
        val += ac.w[K] * cdf_prev;
        return val;
      };
      double lin_sum = 0.0;
      bool ok = true;
      for (int k = 0; k < qn; ++k) {
        const double z = pts[k][0];
        double prod = 1.0;
        for (int r = 0; r < m; ++r) {
          prod *= eval_row_at(r, z);
          if (prod < 1e-250 || prod > 1e250) { ok = false; break; }
        }
        if (!ok) break;
        lin_sum += pts[k][1] * prod;
      }
      if (ok && lin_sum > 0.0 && std::isfinite(lin_sum)) return std::log(lin_sum);
      auto eval_row_log_at = [&](int r, double z) -> double {
        const double sz = slope[r] * z;
        if (K == 1) {
          const double z0 = -(cut_z[r] + sz);
          const double l0 = (ac.w[0] > 0.0) ? (std::log(ac.w[0]) + pnorm5(-z0, 0.0, 1.0, 1, 1)) : -infinity;
          const double l1 = (ac.w[1] > 0.0) ? (std::log(ac.w[1]) + pnorm5(z0, 0.0, 1.0, 1, 1)) : -infinity;
          return Event::logadd(l0, l1);
        }
        const double* cz = cut_z + static_cast<std::size_t>(r) * static_cast<std::size_t>(K);
        double lt_s[17];
        Vec lt_h;
        double* lt = (K + 1 <= 17) ? lt_s : (lt_h.resize(static_cast<std::size_t>(K + 1)), lt_h.data());
        double max_lt = -infinity;
        for (int b = 0; b <= K; ++b) {
          if (!(ac.w[b] > 0.0)) { lt[b] = -infinity; continue; }
          double lp;
          if (b == 0) lp = pnorm5(-(cz[0] - sz), 0.0, 1.0, 1, 1);
          else if (b == K) lp = pnorm5(cz[K - 1] - sz, 0.0, 1.0, 1, 1);
          else lp = log_phi_interval(cz[b] - sz, cz[b - 1] - sz);
          lt[b] = std::log(ac.w[b]) + lp;
          if (lt[b] > max_lt) max_lt = lt[b];
        }
        if (!std::isfinite(max_lt)) return -infinity;
        double s_exp = 0.0;
        for (int b = 0; b <= K; ++b) if (std::isfinite(lt[b])) s_exp += std::exp(lt[b] - max_lt);
        return max_lt + std::log(s_exp);
      };
      double val = -infinity;
      for (int k = 0; k < qn; ++k) {
        const double z = pts[k][0];
        double log_p = 0.0;
        for (int r = 0; r < m; ++r) {
          const double p_r = eval_row_at(r, z);
          log_p += (p_r > 1e-300) ? std::log(p_r) : eval_row_log_at(r, z);
        }
        val = Event::logadd(val, std::log(pts[k][1]) + log_p);
      }
      return val;
    }
  };

double Event::factor_integral_ptr(const double *mu, const double* load, const double* sd, double absolute) const {
    bool all_zero = true;
    for (int i = 0; i < n; ++i) if (load[i] != 0.0) { all_zero = false; break; }
    ActiveCuts ac;
    if (!best) ac.build(cuts, weights, bins);
    if (all_zero) return conditional_ac(mu, load, sd, 0.0, best ? nullptr : &ac);
    if (!best && ac.n_cuts == 0) {
      int count = int(std::count_if(region, region + n, [](double v){ return v != 0; }));
      return count * std::log(ac.w[0]);
    }
    Vec knots;
    const double* kcuts = best ? cuts : ac.cuts;
    const int n_kcuts = best ? (bins - 1) : ac.n_cuts;
    for (int i = 0; i < n; ++i) if (region[i] && load[i] != 0.) {
      for (int j = 0; j < n_kcuts; ++j)
        transition(knots, (kcuts[j] * se[i] - sign * mu[i]) / load[i], std::abs(sd[i] / load[i]));
    }
    int count = best ? 1 : int(std::count_if(region, region + n, [](double v){ return v != 0; }));
    double bound = count * std::log(*std::max_element(weights, weights + bins));
    double low = count * std::log(*std::min_element(weights, weights + bins));
    // A broad transition is smooth on the Hermite mesh. Certify the
    // omitted tail relative to the estimated event mass, and use the
    // split integral below for narrow, zero-weight or unresolved cases.
    if (n <= 32 && knots.empty() && std::isfinite(low) && absolute == -infinity) {
      FactorPrecomp fp;
      bool use_fast = false;
      if (!best) {
        fp.build(n, region, sign, mu, se, load, sd, ac);
        use_fast = fp.all_pos_sd;
      }
      double previous = -infinity;
      int spent = 0;
      const double tol = std::min(1.e-9, opt_val(SelectionOpt::kRelTol) * 0.01);
      const double log_tol = std::log(tol);
      for (const auto& rule : schedule) {
        spent += rule.n;
        if (spent > opt_val(SelectionOpt::kMaxPoints) * opt_val(SelectionOpt::kScrambles)) break;
        double value = -infinity;
        if (use_fast) {
          value = fp.eval_rule(rule.p, rule.n, ac);
        } else {
          for (int k = 0; k < rule.n; ++k) {
            value = logadd(value, std::log(rule.p[k][1]) +
                           conditional_ac(mu, load, sd, rule.p[k][0], best ? nullptr : &ac));
          }
        }
        const double tail = bound + std::log(2.0 * cdf(-std::abs(rule.p[0][0])));
        if (rule.n >= 25 && tail < value + log_tol && std::abs(previous - value) <= tol) return value;
        previous = value;
      }
    }
    return normal_integral([&](double z){ return conditional_ac(mu, load, sd, z, best ? nullptr : &ac); },
                           knots, bound, low, absolute);
  }


// Closer shifts of the innovations, in SDs, sample nearly the same paths.
constexpr double kShiftDistance=1.5;

// Draw a value from the bins in proportion to their masses times weights.
double Event::draw(int i,double mean,double sd,double uniform,const Vec& mass_by_bin,double total) const {
    double u=uniform*total;
    int j=0;
    for(;j<bins && u>=mass_by_bin[j];++j) u-=mass_by_bin[j];
    if(j==bins || mass_by_bin[j]==0) throw std::runtime_error("Unresolved selection quantile");
    const double lo=j==bins-1?-infinity:(cuts[j]*se[i]-mean)/sd;
    const double hi=j==0?infinity:(cuts[j-1]*se[i]-mean)/sd;
    // The bins run from high to low values. Going down within a bin as well
    // makes z continuous in u, so that quasi-random points converge faster.
    const double f=1.-u/mass_by_bin[j];
    bool lower=lo<0;
    double p=lower ? cdf(lo)+mass(lo,hi)*f : cdf(-hi)+mass(lo,hi)*(1.-f);
    if (!(p>0 && p<1)) throw std::runtime_error("Selection quantile is outside numeric range");
    return qnorm(p,0.,1.,lower,0);
  }


double Event::sequence(const double *mu,const Gaussian& g,const Vec& uniforms,int at_least) const {
    Vec z(n), probs(bins);
    double product=0.;
    for(int i=0;i<n;++i) {
      const double* row=g.L.data()+i*n;
      double m=sign*mu[i]+std::inner_product(z.begin(),z.begin()+i,row,0.);
      if (!region[i]) {
        if(i<n-1) z[i]=qnorm(uniforms[i],0.,1.,1,0);
        continue;
      }
      probabilities(i,m,row[i],probs);
      double total=0;
      for(int j=0;j<bins;++j) {
        probs[j]*=best ? double(rank[j]>=at_least) : weights[j];
        total+=probs[j];
      }
      if(total==0) return -infinity;
      product+=std::log(total);
      if(i<n-1 && row[i]!=0.) z[i]=draw(i,m,row[i],uniforms[i],probs,total);
    }
    return product;
  }


// Each step of sequence() ignores the later rows. When the rows depend on
// each other, it can almost never reach the paths that dominate, such as all
// estimates being significant. For every bin, find the innovations closest to
// zero that put all rows into it. The result only directs the sampling, so
// that its accuracy does not matter.
std::vector<Vec> Event::shifts(const double *mu,const Gaussian& g) const {
    std::vector<Vec> out(1,Vec(n,0.));
    const double typical=sequence(mu,g,Vec(n-1,.5),0);
    for(int j=0;j<bins;++j) {
      if(weights[j]==0.) continue;
      Vec z(n,0.),multiplier(n,0.);
      double log_weight=0;
      for(int i=0;i<n;++i) if(region[i]) log_weight+=std::log(weights[j]);
      for(int sweep=0;sweep<200;++sweep) {
        double change=0;
        for(int i=0;i<n;++i) if(region[i]) {
          const double* row=g.L.data()+i*n;
          const double variance=std::inner_product(row,row+i+1,row,0.);
          if(variance==0.) continue;
          const double others=sign*mu[i]+std::inner_product(row,row+i+1,z.begin(),0.)-multiplier[i]*variance;
          const double lo=j==bins-1?-infinity:cuts[j]*se[i], hi=j==0?infinity:cuts[j-1]*se[i];
          const double step=(std::min(std::max(others,lo),hi)-others)/variance-multiplier[i];
          multiplier[i]+=step;
          for(int k=0;k<=i;++k) z[k]+=row[k]*step;
          change=std::max(change,std::abs(step)*std::sqrt(variance));
        }
        if(change<1.e-3) break;
      }
      const double distance=std::sqrt(std::inner_product(z.begin(),z.end(),z.begin(),0.));
      if(!std::isfinite(distance)) continue;
      // The tail beyond the closest point bounds the mass of this event.
      if(log_weight+pnorm(-distance,0.,1.,1,1)<typical-9.) continue;
      bool distinct=true;
      for(const Vec& other:out) {
        double square=0;
        for(int i=0;i<n;++i) square+=(z[i]-other[i])*(z[i]-other[i]);
        distinct=distinct && square>kShiftDistance*kShiftDistance;
      }
      if(distinct) out.push_back(z);
    }
    return out;
  }


// Importance sampling from sequence() and its shifted versions. The weight of
// a path uses its density under the whole mixture. It is therefore bounded by
// the best component and stays continuous in the uniforms.
double Event::mixture(const double *mu,const Gaussian& g,const std::vector<Vec>& centers,const Vec& uniforms) const {
    const int components=int(centers.size());
    Vec z(n), probs(bins), own(bins), density(components);
    double value=-infinity;
    for(int s=0;s<components;++s) {
      std::fill(density.begin(),density.end(),0.);
      double product=0.;
      for(int i=0;i<n && product>-infinity;++i) {
        const double* row=g.L.data()+i*n;
        const double m=sign*mu[i]+std::inner_product(z.begin(),z.begin()+i,row,0.);
        const bool drawn=i<n-1 && (!region[i] || row[i]!=0.);
        if(region[i]) {
          double own_total=0;
          for(int c=0;c<(drawn ? components : 1);++c) {
            probabilities(i,drawn ? m+row[i]*centers[c][i] : m,row[i],probs);
            double total=0;
            for(int j=0;j<bins;++j) total+=probs[j]*=weights[j];
            if(!drawn) product+=std::log(total);
            else density[c]-=total>0. ? std::log(total) : infinity;
            if(drawn && c==s) { own=probs; own_total=total; }
          }
          if(drawn && own_total==0.) product=-infinity;
          if(drawn && own_total>0.) z[i]=centers[s][i]+draw(i,m+row[i]*centers[s][i],row[i],uniforms[i],own,own_total);
        } else if(drawn) z[i]=centers[s][i]+qnorm(uniforms[i],0.,1.,1,0);
        if(drawn) for(int c=0;c<components;++c) density[c]+=centers[c][i]*(z[i]-.5*centers[c][i]);
        else z[i]=0.;
      }
      if(product==-infinity) continue;
      double total=-infinity;
      for(double x:density) total=logadd(total,x);
      value=logadd(value,product-total);
    }
    return value;
  }


// Inputs for many paths at a time. A row without variance of its own needs the
// general code.
bool Event::batch(const double* mu,const Gaussian& g,const std::vector<Vec>& centers,paths::Problem& problem) const {
  for(int i=0;i<n;++i) if(region[i] && !(g.L[i*n+i]>0.)) return false;
  problem.n=n;
  problem.lower=g.L.data();
  problem.region=region;
  for(int i=0;i<n;++i) problem.mean.push_back(sign*mu[i]);
  for(int j=0;j<bins;++j) if(j==bins-1 || weights[j]!=weights[j+1]) problem.weights.push_back(weights[j]);
  problem.cuts=int(problem.weights.size())-1;
  for(int i=0;i<n;++i) for(int j=0;j<bins-1;++j) if(weights[j]!=weights[j+1]) problem.cut.push_back(cuts[j]*se[i]);
  for(const Vec& center:centers) problem.centers.push_back(center.data());
  return true;
}

// Points index*kPaths+1, ... of the Halton sequence by dimension. The first
// blocks are kept, because every integral uses them.
static const double* halton_block(const std::vector<int>& primes,int index) {
  constexpr int kept=64;
  auto& blocks=thread_cache<std::array<Vec,kept+1>>();
  Vec& block=blocks[std::min(index,kept)];
  const std::size_t size=primes.size()*paths::kPaths;
  if(index>=kept || block.size()<size) {
    block.resize(size);
    for(std::size_t i=0;i<primes.size();++i) for(int k=0;k<paths::kPaths;++k) {
      block[i*paths::kPaths+k]=radical(index*paths::kPaths+k+1,primes[i]);
    }
  }
  return block.data();
}

// Folding makes the integrand periodic in the shifted points, 0 <= t < 2.
static double fold(double t) {
  t-=t>=1.;
  t=1.-std::abs(2.*t-1.);
  return t<=0. || t>=1. ? .5 : t;
}

double Event::dense(const double *mu,const Gaussian& g) const {
    const auto primes=bases(n-1);
    int rep=int(opt_val(SelectionOpt::kScrambles)), count=0;
    Vec acc(rep,-infinity),u(n-1);
    double prev=-infinity;
    const std::vector<Vec> centers=best ? std::vector<Vec>(1) : shifts(mu,g);
    paths::Problem problem;
    paths::Workspace workspace;
    bool batched=!best && batch(mu,g,centers,problem);
    Vec block(batched ? std::size_t(n-1)*paths::kPaths : 0);
    for(int end=int(opt_val(SelectionOpt::kInitPoints));;end=std::min(end*2,int(opt_val(SelectionOpt::kMaxPoints)))) {
      while(count<end) {
        constexpr int size=paths::kPaths;
        // The number of points need not be a multiple of the paths
        const bool many=batched && count%size==0 && count+size<=end;
        const double* base=many ? halton_block(primes,count/size) : nullptr;
        for(int r=0;r<rep;++r) {
          double sum=-1.;
          if(many) {
            for(int i=0;i<n-1;++i) {
              const double by=shift(std::uint64_t(opt_val(SelectionOpt::kSeed))+std::uint64_t(r)*n+i);
              for(int k=0;k<size;++k) block[i*size+k]=fold(by+base[i*size+k]);
            }
            sum=paths::sum(problem,block.data(),workspace);
            // e.g. an underflow, which the next paths will have too
            if(!(sum>0.)) batched=false;
          }
          if(sum>0.) { acc[r]=logadd(acc[r],std::log(sum)); continue; }
          for(int k=0;k<(many ? size : 1);++k) {
            for(int i=0;i<n-1;++i) {
              u[i]=many ? block[i*size+k] :
                fold(shift(std::uint64_t(opt_val(SelectionOpt::kSeed))+std::uint64_t(r)*n+i)+radical(count+k+1,primes[i]));
            }
            double val;
            if(!best) val=centers.size()>1 ? mixture(mu,g,centers,u) : sequence(mu,g,u,0);
            else {
              // W(min rank) = W(1) + sum_j [W(j)-W(j-1)] I(min rank >= j).
              val=W[1];
              for(int j=2;j<=levels;++j) val+=(W[j]-W[j-1])*std::exp(sequence(mu,g,u,j));
              if(val<0) throw std::runtime_error("Unresolved dense best-event probability");
              val=std::log(val);
            }
            acc[r]=logadd(acc[r],val);
          }
        }
        count+=many ? size : 1;
      }
      const double shift=*std::max_element(acc.begin(),acc.end());
      if(std::isfinite(shift)) {
        double mean=0, ss=0;
        for(double sum:acc) mean+=std::exp(sum-shift)/rep;
        for(double sum:acc) ss+=std::pow(std::exp(sum-shift)-mean,2);
        double se_est=std::sqrt(ss/(rep*double(rep-1)));
        double log_mean=shift+std::log(mean/end);
        if(2.36*se_est<=opt_val(SelectionOpt::kRelTol)*mean &&
           (std::isfinite(prev) ? std::abs(std::expm1(prev-log_mean))<=opt_val(SelectionOpt::kRelTol) : end==int(opt_val(SelectionOpt::kMaxPoints)))) {
          return log_mean;
        }
        prev=log_mean;
      }
      if(end==int(opt_val(SelectionOpt::kMaxPoints))) break;
    }
    throw std::runtime_error("Dense selection normalizer did not meet the integration tolerance. Increase 'max_points_per_scramble' of 'selection_control'");
  }


const Event::Rule* Event::proposal_rule(int max_rules,int dimension,bool uniforms) const {
    const Rule* selected=nullptr;
    for(const Rule& rule:schedule) {
      if(max_rules--<=0) break;
      double cost=1.;
      for(int k=0;k<dimension;++k) {
        cost*=rule.n;
        if(cost>(uniforms?opt_val(SelectionOpt::kInitPoints):opt_val(SelectionOpt::kMaxPoints))*opt_val(SelectionOpt::kScrambles)) return selected;
      }
      // The dense transform needs strictly interior probabilities.
      if(uniforms && !(cdf(rule.p[0][0])<1. && cdf(rule.p[rule.n-1][0])>0.)) break;
      selected=&rule;
    }
    return selected;
  }


double Event::nested(const double* mu, const double* cov, bool scaled,int max_rules) const {
    Vec unit(n,1.);
    if(scaled) std::copy(se,se+n,unit.begin());
    if(n<3) return std::numeric_limits<double>::quiet_NaN();
    auto entry=[&](int i,int j){return cov[i*n+j]/(unit[i]*unit[j]);};
    double common=infinity;
    for(int i=1;i<n;++i) for(int j=0;j<i;++j) common=std::min(common,entry(i,j));
    if(common<0 || !std::isfinite(common)) return std::numeric_limits<double>::quiet_NaN();
    auto close=[](double a,double b) {
      return std::abs(a-b)<=64*std::numeric_limits<double>::epsilon()*std::max(std::abs(a),std::abs(b));
    };
    std::vector<std::vector<int>> groups;
    std::vector<int> owner(n,-1);
    Vec extra;
    for(int i=0;i<n;++i) if(owner[i]<0) {
      int id=int(groups.size());
      groups.emplace_back(1,i);
      owner[i]=id;
      double level=common;
      for(int j=i+1;j<n;++j) if(!close(entry(i,j),common)) {
        if(owner[j]>=0) return std::numeric_limits<double>::quiet_NaN();
        level=entry(i,j);
        groups.back().push_back(j);
        owner[j]=id;
      }
      extra.push_back(level-common);
    }
    Vec mean(n), sd(n);
    double min_width=infinity;
    for(int i=0;i<n;++i) {
      for(int j=0;j<i;++j) {
        double prediction=common+(owner[i]==owner[j] ? extra[owner[i]] : 0);
        if(!close(prediction,entry(i,j))) return std::numeric_limits<double>::quiet_NaN();
      }
      double v=entry(i,i)-common-extra[owner[i]];
      if(!(v>0)) return std::numeric_limits<double>::quiet_NaN();
      min_width=std::min(min_width,std::sqrt(v/(common+extra[owner[i]])));
      sd[i]=std::sqrt(v);
      mean[i]=sign*mu[i]/unit[i];
    }
    if(groups.size()==1 || groups.size()==std::size_t(n)) return std::numeric_limits<double>::quiet_NaN();
    double parent=std::sqrt(common);
    for(double &v:extra) v=std::sqrt(v);
    std::vector<std::vector<int>> grp_act(groups.size());
    int n_act = 0;
    for (std::size_t j = 0; j < groups.size(); ++j) {
      for (int t : groups[j]) if (region[t]) { grp_act[j].push_back(t); ++n_act; }
    }
    if (n_act == 0) return 0.0;
    Vec inv_sd(n, 0.0), se_u(n, 1.0);
    for (int i = 0; i < n; ++i) {
      inv_sd[i] = 1.0 / sd[i];
      se_u[i] = scaled ? 1.0 : se[i];
    }
    auto integrate_ac = [&](const double (*rule)[2], int m, const ActiveCuts& ac) {
      const int K = ac.n_cuts;
      if (K == 0) return std::pow(ac.w[0], n_act);
      const bool w0_ge = (K == 1 && ac.w[0] >= ac.w[1]);
      const double wlo = (K == 1) ? (w0_ge ? ac.w[1] : ac.w[0]) : 0.0;
      const double dw = (K == 1) ? (w0_ge ? (ac.w[0] - ac.w[1]) : (ac.w[1] - ac.w[0])) : 0.0;
      Vec z_base;
      if (K == 1) {
        z_base.resize(n);
        for (int i = 0; i < n; ++i) if (region[i]) z_base[i] = (mean[i] - ac.cuts[0] * se_u[i]) * inv_sd[i];
      } else {
        z_base.resize(static_cast<std::size_t>(n) * static_cast<std::size_t>(K));
        for (int i = 0; i < n; ++i) if (region[i]) {
          double* row = z_base.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(K);
          for (int c = 0; c < K; ++c) row[c] = (ac.cuts[c] * se_u[i] - mean[i]) * inv_sd[i];
        }
      }
      double total = 0.0;
      for (int i = 0; i < m; ++i) {
        const double p_shift = parent * rule[i][0];
        double product = 1.0;
        for (std::size_t j = 0; j < groups.size(); ++j) {
          const auto& rows_j = grp_act[j];
          if (rows_j.empty()) continue;
          double part = 0.0;
          const int count = (extra[j] == 0.0) ? 1 : m;
          const double ej = extra[j];
          for (int k = 0; k < count; ++k) {
            const double shift = p_shift + (count == 1 ? 0.0 : ej * rule[k][0]);
            double branch = 1.0;
            if (K == 1) {
              for (int t : rows_j) {
                const double z = z_base[t] + shift * inv_sd[t];
                branch *= wlo + dw * cdf(w0_ge ? z : -z);
              }
            } else {
              for (int t : rows_j) {
                const double* cz = z_base.data() + static_cast<std::size_t>(t) * static_cast<std::size_t>(K);
                const double sz = shift * inv_sd[t];
                const double z0 = cz[0] - sz;
                double sf_prev, cdf_prev;
                if (z0 > 0.0) { sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2); cdf_prev = 1.0 - sf_prev; }
                else { cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2); sf_prev = 1.0 - cdf_prev; }
                double val = ac.w[0] * sf_prev;
                for (int c = 1; c < K; ++c) {
                  const double zc = cz[c] - sz;
                  double sf_c, cdf_c;
                  if (zc > 0.0) { sf_c = 0.5 * std::erfc(zc * kInvSqrt2); cdf_c = 1.0 - sf_c; }
                  else { cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2); sf_c = 1.0 - cdf_c; }
                  const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
                  if (p > 0.0) val += ac.w[c] * p;
                  sf_prev = sf_c;
                  cdf_prev = cdf_c;
                }
                val += ac.w[K] * cdf_prev;
                branch *= val;
              }
            }
            part += branch * (count == 1 ? 1.0 : rule[k][1]);
          }
          product *= part;
        }
        total += product * rule[i][1];
      }
      return total;
    };
    ActiveCuts ac_main;
    std::vector<ActiveCuts> ac_best;
    if (!best) {
      ac_main.build(cuts, weights, bins);
      if (ac_main.n_cuts == 0) return static_cast<double>(n_act) * std::log(ac_main.w[0]);
    } else {
      ac_best.resize(static_cast<std::size_t>(levels + 1));
      Vec w_thr(static_cast<std::size_t>(bins));
      for (int thr = 2; thr <= levels; ++thr) {
        for (int l = 0; l < bins; ++l) w_thr[l] = double(rank[l] >= thr);
        ac_best[thr].build(cuts, w_thr.data(), bins);
      }
    }
    auto eval_nested_rule = [&](const double (*rule)[2], int m) {
      if (!best) return integrate_ac(rule, m, ac_main);
      double val = W[1];
      for (int j = 2; j <= levels; ++j) {
        const double dw = W[j] - W[j - 1];
        if (dw != 0.0) val += dw * integrate_ac(rule, m, ac_best[j]);
      }
      return val;
    };
    if(max_rules>0) {
      const Rule* rule = nullptr;
      int rem = max_rules;
      for (const Rule& r : schedule) {
        if (rem-- <= 0) break;
        if (static_cast<double>(r.n) * static_cast<double>(r.n) > opt_val(SelectionOpt::kMaxPoints) * opt_val(SelectionOpt::kScrambles)) break;
        rule = &r;
        const double gap = pi / std::sqrt(r.n + 0.5);
        if (min_width >= 0.8 * gap) break;
      }
      if(!rule) return 0.;
      double value = eval_nested_rule(rule->p, rule->n);
      return value>0 && std::isfinite(value) ? std::log(value) : 0.;
    }
    double previous=0;
    int cost=0;
    for(auto rule:schedule) {
      cost+=rule.n*rule.n;
      if(common==0. || cost>opt_val(SelectionOpt::kMaxPoints)*opt_val(SelectionOpt::kScrambles) || min_width<.32) break;
      double val = eval_nested_rule(rule.p, rule.n);
      // Two coarse grids can agree while missing the same transition.
      // Demand resolution in standard-normal coordinates before comparing.
      double gap=pi/std::sqrt(rule.n+.5);
      double far=std::abs(rule.p[0][0]);
      double upper=std::max(1.,*std::max_element(weights,weights+bins));
      double tail=(best?1:n)*std::log(upper)+std::log(2.*(groups.size()+1)*cdf(-far));
      if(min_width>=.8*gap && val>(best?1.e-7:0.) && tail<std::log(val*opt_val(SelectionOpt::kRelTol)*.2) &&
         std::abs(previous-val)<=(opt_val(SelectionOpt::kRelTol)*.2)*val) return std::log(val);
      previous=val;
    }
    // Given the parent, children are independent. Compute the mass of
    // each winning rank directly. Subtracting a near-unit miss probability
    // loses even the leading digits for strong one-sided selection.
    Vec knots;
    const double upper=std::log(*std::max_element(weights,weights+bins));
    double lower=std::log(*std::min_element(weights,weights+bins));
    for(int i=0;i<n;++i) if(region[i]) {
      if(parent>0) for(int b=0;b<bins-1;++b) {
        transition(knots,(cuts[b]*se[i]/unit[i]-mean[i])/parent,
                   std::hypot(sd[i],extra[owner[i]])/parent);
      }
      if(best && W[1]>0) {
        // Any single row in rank one guarantees that winning rank.
        Vec prob(bins);
        probabilities(i,sign*mu[i],std::sqrt(cov[i*n+i]),prob);
        for(int b=0;b<bins;++b) if(rank[b]==1) lower=std::max(lower,std::log(W[1]*prob[b]));
      }
    }
    const double absolute=lower-upper+std::log(std::min(1.e-9,opt_val(SelectionOpt::kRelTol)*.01)/(n*double(levels)));
    auto outer=[&](double z) {
      double product=0;
      Vec state(levels+2,-infinity);
      state[levels+1]=0;
      for(std::size_t j=0;j<groups.size();++j) {
        Vec center(n),load(n),noise(n),mask(n);
        bool active=false;
        for(int i:groups[j]) if(region[i]) {
          active=true;
          mask[i]=region[i];
          center[i]=mu[i]+sign*parent*z*unit[i];
          load[i]=extra[j]*unit[i];
          noise[i]=sd[i]*unit[i];
        }
        if(!active) continue;
        Event sub=*this;
        sub.region=mask.data();
        if(!best) {
          product+=sub.factor_integral(center.data(),load,noise);
          continue;
        }
        Vec next(levels+2,-infinity),indicator(bins);
        for(int l=1;l<=levels;++l) {
          for(int b=0;b<bins;++b) indicator[b]=double(rank[b]==l);
          if(std::none_of(indicator.begin(),indicator.end(),[](double x){return x>0;})) continue;
          sub.weights=indicator.data();
          std::fill(sub.W.begin(),sub.W.end(),0.);
          sub.W[l]=1.;
          double lp=sub.factor_integral(center.data(),load,noise,absolute);
          for(int h=1;h<=levels+1;++h) {
            int target=std::min(l,h);
            next[target]=logadd(next[target],state[h]+lp);
          }
        }
        state.swap(next);
      }
      if(!best) return product;
      double result=-infinity;
      for(int l=1;l<=levels;++l) result=logadd(result,std::log(W[l])+state[l]);
      return result;
    };
    if(parent==0.) return outer(0.);
    int count=best?1:int(std::count_if(region,region+n,[](double v){return v!=0;}));
    return normal_integral(outer,knots,count*upper,count*lower);
  }


// Points of the proposal rule for blocks too large for a tensor rule. One
// shifted Halton set per dimension keeps the proposal a fixed function.
constexpr int kProposalPoints=64;

std::string Event::cache_key(const double* mu,const double* cov,const rm::Grid* grid) const {
    std::string key(1,grid?'C':'E');
    auto append=[&](const double* values,std::size_t count) {
      key.append(reinterpret_cast<const char*>(values),sizeof(double)*count);
    };
    double dimensions[]={double(n),double(bins),double(best)};
    append(dimensions,3); append(mu,n); append(cov,std::size_t(n)*n); append(se,n); append(region,n);
    append(cuts,bins-1); append(reflected,bins-1); append(weights,bins); append(rank,bins); append(opt,7);
    if(grid) {
      // The number of points separates values that a fit saved with another rule.
      double controls[]={grid->mean,grid->variance,grid->log_weight,double(grid->max_rules),double(kProposalPoints)};
      append(controls,5);
    } else append(&kShiftDistance,1); // likewise for the rule of dense()
    return key;
  }


const Vec& proposal_points(int dimension) {
    auto& tables = thread_cache<std::vector<Vec>>();
    if(int(tables.size())<=dimension) tables.resize(dimension+1);
    Vec& points=tables[dimension];
    if(points.empty()) {
      const auto primes=bases(dimension);
      points.reserve(std::size_t(kProposalPoints)*dimension);
      for(int k=1;k<=kProposalPoints;++k) for(int i=0;i<dimension;++i) {
        const double t=shift(std::uint64_t(i))+radical(k,primes[i]);
        const double u=t-std::floor(t);
        points.push_back(u==0. ? .5 : u);
      }
    }
    return points;
  }


double Event::proposal_dense(const double* mu,const double* cov,int max_rules) const {
    const Rule* rule=proposal_rule(max_rules,n-1,true);
    const Gaussian g(n,cov,true);
    Vec u(n-1);
    if(!rule) {
      double sum=-infinity;
      const Vec& points=proposal_points(n-1);
      paths::Problem problem;
      const std::vector<Vec> centers(1,Vec(n,0.));
      if(!best && batch(mu,g,centers,problem)) {
        static_assert(kProposalPoints==paths::kPaths);
        Vec block(points.size());
        for(int k=0;k<kProposalPoints;++k) for(int i=0;i<n-1;++i) block[i*kProposalPoints+k]=points[k*(n-1)+i];
        paths::Workspace workspace;
        const double value=paths::sum(problem,block.data(),workspace);
        if(value>0.) return std::log(value/kProposalPoints);
      }
      for(auto point=points.begin();point!=points.end();point+=n-1) {
        std::copy(point,point+(n-1),u.begin());
        double term;
        if(best) {
          double value=W[1];
          for(int j=2;j<=levels;++j) value+=(W[j]-W[j-1])*std::exp(sequence(mu,g,u,j));
          if(value<0) return 0.;
          term=std::log(value);
        } else term=sequence(mu,g,u,0);
        sum=logadd(sum,term);
      }
      return sum-std::log(double(kProposalPoints));
    }
    std::size_t points=1;
    for(int k=1;k<n;++k) points*=rule->n;
    double sum=-infinity;
    for(std::size_t index=0;index<points;++index) {
      auto code=index;
      double term=0.;
      for(double& x:u) {
        auto node=rule->p[code%rule->n];
        x=cdf(node[0]);
        term+=std::log(node[1]);
        code/=rule->n;
      }
      if(best) {
        double value=W[1];
        for(int j=2;j<=levels;++j) value+=(W[j]-W[j-1])*std::exp(sequence(mu,g,u,j));
        if(value<0) return 0.;
        term+=std::log(value);
      } else term+=sequence(mu,g,u,0);
      sum=logadd(sum,term);
    }
    return sum;
  }


std::string_view Event::write_cache_key_r1(char* stack_buf, std::size_t stack_cap, std::string& heap_buf,
                                      const double* mu, const double* load, const double* sd,
                                      const rm::Grid* grid) const {
    const std::size_t n_doubles = 4 + 5 * std::size_t(n) + 4 * std::size_t(bins) - 2 + 7 + (grid ? 4 : 0);
    const std::size_t total = 1 + n_doubles * sizeof(double);
    char* dst;
    if (total <= stack_cap) {
      dst = stack_buf;
    } else {
      heap_buf.resize(total);
      dst = heap_buf.data();
    }
    char* p = dst;
    *p++ = grid ? 'C' : 'E';
    auto append = [&](const double* values, std::size_t count) {
      const std::size_t bytes = sizeof(double) * count;
      std::memcpy(p, values, bytes);
      p += bytes;
    };
    double dimensions[] = {double(n), double(bins), double(best), 1.0};
    append(dimensions, 4); append(mu, n); append(load, n); append(sd, n); append(se, n); append(region, n);
    append(cuts, bins - 1); append(reflected, bins - 1); append(weights, bins); append(rank, bins); append(opt, 7);
    if (grid) {
      double controls[] = {grid->mean, grid->variance, grid->log_weight, double(grid->max_rules)};
      append(controls, 4);
    }
    return std::string_view(dst, total);
  }


double Event::proposal_factor_integral(const double* mu, const double* load, const double* sd, int max_rules) const {
    bool all_zero = true;
    for (int i = 0; i < n; ++i) if (load[i] != 0.0) { all_zero = false; break; }
    ActiveCuts ac;
    if (!best) ac.build(cuts, weights, bins);
    if (all_zero) return conditional_ac(mu, load, sd, 0.0, best ? nullptr : &ac);
    if (!best && ac.n_cuts == 0) {
      int count = int(std::count_if(region, region + n, [](double v){ return v != 0; }));
      return count * std::log(ac.w[0]);
    }
    const int eff_rules = max_rules > 1 ? max_rules - 1 : max_rules;
    const auto* rule = proposal_rule(eff_rules, 1);
    if (!rule) return 0.0;
    if (!best) {
      FactorPrecomp fp;
      fp.build(n, region, sign, mu, se, load, sd, ac);
      if (fp.all_pos_sd) return fp.eval_rule(rule->p, rule->n, ac);
    }
    double sum = -infinity;
    for (int i = 0; i < rule->n; ++i) {
      const auto node = rule->p[i];
      sum = logadd(sum, std::log(node[1]) + conditional_ac(mu, load, sd, node[0], best ? nullptr : &ac));
    }
    return sum;
  }


double Event::proposal_integral(const double* mu,const double* cov,int max_rules) const {
    Vec load(n),sd(n);
    if(factor(cov,load,sd)) {
      return proposal_factor_integral(mu, load.data(), sd.data(), max_rules);
    }
    double result=nested(mu,cov,true,max_rules);
    if(std::isnan(result)) result=nested(mu,cov,false,max_rules);
    if(std::isnan(result)) result=proposal_dense(mu,cov,max_rules);
    return result;
  }


double Event::proposal_r1(const double* mu, const double* load, const double* sd, rm::Surrogate& request) const {
    if (publication) return publications([&](const Event& e){ return e.proposal_r1(mu, load, sd, request); });
    const auto& grid = request.grid;
    if (n == 1 || grid.max_rules < 3 ||
        std::all_of(weights, weights + bins, [](double w){ return w == 1.; })) {
      return normalizer_r1(mu, load, sd);
    }
    if (std::all_of(region, region + n, [](double r){ return r == 0.; })) return 0.0;
    request.used = true;
    const double unit = *std::max_element(se, se + n);
    double center_s[64], sd_s[64], w_s[17];
    Vec center_h, sd_h, w_h;
    double* center = (n <= 64) ? center_s : (center_h.resize(n), center_h.data());
    double* sd_snap = (n <= 64) ? sd_s : (sd_h.resize(n), sd_h.data());
    double* w = (bins <= 17) ? w_s : (w_h.resize(bins), w_h.data());
    for (int i = 0; i < n; ++i) {
      center[i] = grid_point(mu[i], grid.mean * unit);
      const double diag_orig = sd[i] * sd[i] + load[i] * load[i];
      const double diag_snap = grid_point(diag_orig, grid.variance * unit * unit, se[i] * se[i], true);
      const double diff = diag_snap - load[i] * load[i];
      sd_snap[i] = diff > 0.0 ? std::sqrt(diff) : sd[i];
    }
    Event anchor = *this;
    for (int j = 0; j < bins; ++j) {
      w[j] = weights[j];
      if (w[j] > 0. && grid.log_weight > 0.) {
        double value = std::exp(grid_point(std::log(w[j]), grid.log_weight));
        if (value > 0. && std::isfinite(value)) w[j] = value;
      }
      anchor.W[int(rank[j])] = w[j];
    }
    anchor.weights = w;
    char key_s[2048];
    std::string key_h;
    std::string_view key_sv;
    bool use_cache = false;
    if (normalizer_cache().enabled()) {
      key_sv = anchor.write_cache_key_r1(key_s, sizeof(key_s), key_h, center, load, sd_snap, &grid);
      double cached;
      if (normalizer_cache().lookup(key_sv, cached)) return cached;
      use_cache = true;
    }
    double result = 0.0;
    try {
      result = anchor.proposal_factor_integral(center, load, sd_snap, grid.max_rules);
      if (!std::isfinite(result)) result = 0.0;
    } catch (const std::domain_error&) { result = 0.0; }
      catch (const std::runtime_error&) { result = 0.0; }
    if (use_cache) normalizer_cache().remember(key_sv, result);
    return result;
  }


double Event::normalizer_r1(const double* mu, const double* load, const double* sd) const {
    if (publication) return publications([&](const Event& e){ return e.normalizer_r1(mu, load, sd); });
    if (std::all_of(region, region + n, [](double i){ return i == 0; })) return 0.0;
    if (std::all_of(weights, weights + bins, [](double w){ return w == 1.; })) return 0.0;
    char key_s[2048];
    std::string key_h;
    std::string_view key_sv;
    bool use_cache = false;
    if (n > 1 && normalizer_cache().enabled()) {
      key_sv = write_cache_key_r1(key_s, sizeof(key_s), key_h, mu, load, sd, nullptr);
      double cached;
      if (normalizer_cache().lookup(key_sv, cached)) return cached;
      use_cache = true;
    }
    const double result = factor_integral_ptr(mu, load, sd);
    if (!std::isfinite(result)) throw std::runtime_error("Invalid publication probability");
    if (use_cache) normalizer_cache().remember(key_sv, result);
    return result;
  }


// Proposal only. Weight each row once and match the first two moments
// of the remaining signed outcomes, keeping all their covariances.
static double projected_log_mass(const Event& e, const double* mu, const double* cov) {
  const int n=e.n;
  ActiveCuts ac;
  ac.build(e.cuts,e.weights,e.bins);
  Vec m(mu,mu+n), v(cov,cov+std::size_t(n)*n);
  for(double& x:m) x*=e.sign;
  double log_mass=0.;
  for(int i=0;i<n;++i) {
    if(!e.region[i]) continue;
    const double var=v[i*n+i];
    if(!(var>0.)) return NAN;
    const double sd=std::sqrt(var);
    const double mass=eval_active_row(m[i],e.se[i],sd,ac);
    if(!(mass>0.) || !std::isfinite(mass)) return NAN;
    log_mass+=std::log(mass);
    if(i+1==n) break;
    // The first and centered second weighted moments of a standard
    // normal are sums of steps times phi(z) and z*phi(z), respectively.
    double a=0., b=0.;
    for(int k=0;k<ac.n_cuts;++k) {
      const double z=(ac.cuts[k]*e.se[i]-m[i])/sd;
      const double term=(ac.w[k]-ac.w[k+1])*phi(z);
      a+=term;
      b+=z*term;
    }
    const double shift=a/(mass*sd);
    const double change=b/(mass*var)-shift*shift;
    if(!std::isfinite(shift) || !std::isfinite(change)) return NAN;
    for(int j=i+1;j<n;++j) {
      const double c=v[j*n+i];
      m[j]+=c*shift;
      for(int k=i+1;k<=j;++k) v[j*n+k]+=c*v[k*n+i]*change;
    }
  }
  return log_mass;
}

double Event::proposal(const double* mu,const double* cov,const Gaussian& g,rm::Surrogate& request) const {
    if(publication) return publications([&](const Event& e){return e.proposal(mu,cov,g,request);});
    const auto& grid=request.grid;
    if(n==1 || grid.max_rules<3 ||
       std::all_of(weights,weights+bins,[](double w){return w==1.;})) return normalizer(mu,cov,g);
    bool random=false;
    for(int i=0;i<n;++i) if(region[i] && cov[i*n+i]>0.) random=true;
    if(!random) return normalizer(mu,cov,g);
    request.used=true;
    const double unit=*std::max_element(se,se+n);
    Vec center(mu,mu+n), variance(cov,cov+std::size_t(n)*n), w(weights,weights+bins);
    for(int i=0;i<n;++i) {
      auto& diagonal=variance[i*n+i];
      if(diagonal==0.) continue;
      center[i]=grid_point(mu[i],grid.mean*unit);
      // The perturbation is diagonal and nonnegative. Every
      // off-diagonal covariance and deterministic coordinate survives.
      diagonal=grid_point(diagonal,grid.variance*unit*unit,se[i]*se[i],true);
    }
    Event anchor=*this;
    for(int j=0;j<bins;++j) if(w[j]>0. && grid.log_weight>0.) {
      double value=std::exp(grid_point(std::log(w[j]),grid.log_weight));
      if(value>0. && std::isfinite(value)) w[j]=value;
      anchor.W[int(rank[j])]=w[j];
    }
    anchor.weights=w.data();
    // Only the dense, non-tensor proposal is replaced. Its projected
    // mass is cheaper to recompute than to cache. Keep caching the exact
    // normalizers and the original proposal on a failed projection.
    if(request.exchange && !best && n>=5 && n<=8 && !proposal_rule(grid.max_rules,n-1,true)) {
      const double projected=projected_log_mass(anchor,center.data(),variance.data());
      if(std::isfinite(projected)) return projected;
    }
    std::string key;
    if(normalizer_cache().enabled()) {
      key=anchor.cache_key(center.data(),variance.data(),&grid);
      double cached;
      if(normalizer_cache().lookup(key,cached)) return cached;
    }
    // A failed numerical rule has a unit normalizer. This finite
    // surrogate changes neither the Gaussian factor nor observed bins.
    double result=0.;
    try {
      result=anchor.proposal_integral(center.data(),variance.data(),grid.max_rules);
      if(!std::isfinite(result)) result=0.;
    } catch(const std::domain_error&) { result=0.; }
      catch(const std::runtime_error&) { result=0.; }
    if(!key.empty()) normalizer_cache().remember(key,result);
    return result;
  }


double Event::normalizer_dense(const double *mu,const double *cov,const Gaussian& g) const {
    if(publication) return publications([&](const Event& e){return e.normalizer_dense(mu,cov,g);});
    if (std::all_of(region,region+n,[](double i){return i==0;})) return 0.;
    if (std::all_of(weights,weights+bins,[](double w){return w==1.;})) return 0.;
    std::string key;
    if(n>1 && normalizer_cache().enabled()) {
      key=cache_key(mu,cov,nullptr);
      double cached;
      if(normalizer_cache().lookup(key,cached)) return cached;
    }
    Vec load(n),sd(n);
    double result;
    if(factor(cov,load,sd)) result=factor_integral(mu,load,sd);
    else {
      result=nested(mu,cov,true);
      if(std::isnan(result)) result=nested(mu,cov,false);
      if(std::isnan(result)) result=dense(mu,g);
    }
    if(!std::isfinite(result)) throw std::runtime_error("Invalid publication probability");
    if(!key.empty()) normalizer_cache().remember(key,result);
    return result;
  }


double Event::normalizer_cov(const double *mu,const double *cov) const {
    try {
      const auto& ce = cached_cov(cov);
      if (ce.is_r1) {
        return normalizer_r1(mu, ce.r1_load.data(), ce.r1_sd.data());
      }
      if (ce.nested.valid) {
        return normalizer_nested(mu, cov, ce.nested);
      }
      if (ce.g) {
        return normalizer_dense(mu, cov, *ce.g);
      }
    } catch (const std::domain_error&) {
      // Fall through to singular-safe Gaussian for rank-deficient covariances.
    }
    Gaussian g(n, cov, true);
    return normalizer_dense(mu, cov, g);
  }


double Event::normalizer(const double *mu,const double *cov,const Gaussian& g) const {
    double load_s[64], sd_s[64];
    Vec load_h, sd_h;
    double* load_p = (n <= 64) ? load_s : (load_h.resize(n), load_h.data());
    double* sd_p = (n <= 64) ? sd_s : (sd_h.resize(n), sd_h.data());
    if (full_factor(cov, load_p, sd_p)) {
      return normalizer_r1(mu, load_p, sd_p);
    }
    return normalizer_dense(mu, cov, g);
  }


Vec Event::sampling_error(const double *y, const SelectionArgs& a, const Gaussian& total) const {
    Vec e = Gaussian(n, a.known_v, true).transform(a.innov);
    Vec u = Gaussian(n, a.inner_cov, true).transform(a.innov + n);
    Vec delta(n);
    for (int i = 0; i < n; ++i) delta[i] = y[i] - a.mean[i] - e[i] - u[i];
    delta = total.solve(delta);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) e[i] += a.known_v[i + n * j] * delta[j];
    return e;
  }


bool Event::detect_nested_plan(const double* cov, const double* se, int n, bool scaled, NestedPlan& out) {
  out.valid = false;
  if (n < 3) return false;
  Vec unit(n, 1.0);
  if (scaled) std::copy(se, se + n, unit.begin());
  auto entry = [&](int i, int j) { return cov[i * n + j] / (unit[i] * unit[j]); };
  double common = infinity;
  for (int i = 1; i < n; ++i)
    for (int j = 0; j < i; ++j)
      common = std::min(common, entry(i, j));
  if (common < 0.0 || !std::isfinite(common)) return false;
  auto close = [](double a, double b) {
    return std::abs(a - b) <= 64.0 * std::numeric_limits<double>::epsilon() *
                                  std::max(std::abs(a), std::abs(b));
  };
  std::vector<std::vector<int>> groups;
  std::vector<int> owner(n, -1);
  Vec extra;
  for (int i = 0; i < n; ++i) if (owner[i] < 0) {
    int id = static_cast<int>(groups.size());
    groups.emplace_back(1, i);
    owner[i] = id;
    double level = common;
    for (int j = i + 1; j < n; ++j) if (!close(entry(i, j), common)) {
      if (owner[j] >= 0) return false;
      level = entry(i, j);
      groups.back().push_back(j);
      owner[j] = id;
    }
    if (!(level >= common)) return false;
    extra.push_back(level - common);
  }
  if (groups.size() == 1 || groups.size() == static_cast<std::size_t>(n)) return false;
  Vec sd(n), inv_sd(n), se_u(n);
  double min_width = infinity;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < i; ++j) {
      double pred = common + (owner[i] == owner[j] ? extra[owner[i]] : 0.0);
      if (!close(pred, entry(i, j))) return false;
    }
    double v = entry(i, i) - common - extra[owner[i]];
    if (!(v > 0.0) || !std::isfinite(v)) return false;
    min_width = std::min(min_width, std::sqrt(v / (common + extra[owner[i]])));
    sd[i] = std::sqrt(v);
    inv_sd[i] = 1.0 / sd[i];
    se_u[i] = scaled ? 1.0 : se[i];
  }
  out.valid = true;
  out.scaled = scaled;
  out.common = common;
  out.parent = std::sqrt(common);
  out.min_width = min_width;
  out.unit = std::move(unit);
  out.sd = std::move(sd);
  out.inv_sd = std::move(inv_sd);
  out.se_u = std::move(se_u);
  out.extra.resize(extra.size());
  for (std::size_t g = 0; g < extra.size(); ++g) out.extra[g] = std::sqrt(extra[g]);
  out.owner = std::move(owner);
  out.groups = std::move(groups);
  return true;
}

std::string_view Event::write_cache_key_nested(char* stack_buf, std::size_t stack_cap, std::string& heap_buf,
                                               const double* mu, const NestedPlan& plan,
                                               const double* sd_override, const rm::Grid* grid) const {
  const std::size_t G = plan.groups.size();
  const std::size_t n_doubles = 7 + 5 * std::size_t(n) + G + 4 * std::size_t(bins) - 2 + 7 + (grid ? 4 : 0);
  const std::size_t total = 1 + n_doubles * sizeof(double);
  char* dst;
  if (total <= stack_cap) {
    dst = stack_buf;
  } else {
    heap_buf.resize(total);
    dst = heap_buf.data();
  }
  char* p = dst;
  *p++ = grid ? 'C' : 'E';
  auto append = [&](const double* values, std::size_t count) {
    const std::size_t bytes = sizeof(double) * count;
    std::memcpy(p, values, bytes);
    p += bytes;
  };
  double hdr[] = {double(n), double(bins), double(best), 2.0, double(plan.scaled), plan.common, double(G)};
  append(hdr, 7);
  for (int i = 0; i < n; ++i) {
    double ow = double(plan.owner[i]);
    append(&ow, 1);
  }
  append(plan.extra.data(), G);
  append(sd_override ? sd_override : plan.sd.data(), n);
  append(mu, n);
  append(se, n);
  append(region, n);
  append(cuts, bins - 1);
  append(reflected, bins - 1);
  append(weights, bins);
  append(rank, bins);
  append(opt, 7);
  if (grid) {
    double controls[] = {grid->mean, grid->variance, grid->log_weight, double(grid->max_rules)};
    append(controls, 4);
  }
  return std::string_view(dst, total);
}

double Event::eval_nested_plan(const double* mu, const double* cov, const NestedPlan& plan,
                               const double* sd_override, double min_width_override, int max_rules) const {
  double inv_sd_s[64];
  Vec inv_sd_h;
  const double* inv_sd_use = plan.inv_sd.data();
  if (sd_override) {
    double* dst = (n <= 64) ? inv_sd_s : (inv_sd_h.resize(n), inv_sd_h.data());
    for (int i = 0; i < n; ++i) dst[i] = 1.0 / sd_override[i];
    inv_sd_use = dst;
  }
  const double min_width = sd_override ? min_width_override : plan.min_width;
  const std::size_t G = plan.groups.size();
  int n_act = 0;
  for (int i = 0; i < n; ++i) if (region[i]) ++n_act;
  if (n_act == 0) return 0.0;

  ActiveCuts ac_main;
  std::vector<ActiveCuts> ac_best;
  if (!best) {
    ac_main.build(cuts, weights, bins);
    if (ac_main.n_cuts == 0) return static_cast<double>(n_act) * std::log(ac_main.w[0]);
  } else {
    ac_best.resize(static_cast<std::size_t>(levels + 1));
    Vec w_thr(static_cast<std::size_t>(bins));
    for (int thr = 2; thr <= levels; ++thr) {
      for (int l = 0; l < bins; ++l) w_thr[l] = double(rank[l] >= thr);
      ac_best[thr].build(cuts, w_thr.data(), bins);
    }
  }

  double mean_s[64];
  Vec mean_h;
  double* mean = (n <= 64) ? mean_s : (mean_h.resize(n), mean_h.data());
  for (int i = 0; i < n; ++i) mean[i] = sign * mu[i] / plan.unit[i];

  double z_base_s[256];
  Vec z_base_h;
  auto integrate_ac = [&](const double (*rule)[2], int m, const ActiveCuts& ac) -> double {
    const int K = ac.n_cuts;
    if (K == 0) return std::pow(ac.w[0], n_act);
    const bool w0_ge = (K == 1 && ac.w[0] >= ac.w[1]);
    const double wlo = (K == 1) ? (w0_ge ? ac.w[1] : ac.w[0]) : 0.0;
    const double dw = (K == 1) ? (w0_ge ? (ac.w[0] - ac.w[1]) : (ac.w[1] - ac.w[0])) : 0.0;
    const std::size_t zb_len = static_cast<std::size_t>(n) * static_cast<std::size_t>(K);
    double* z_base = (zb_len <= 256) ? z_base_s : (z_base_h.resize(zb_len), z_base_h.data());
    if (K == 1) {
      const double sgn_k = w0_ge ? -kInvSqrt2 : kInvSqrt2;
      for (int i = 0; i < n; ++i) {
        if (region[i]) z_base[i] = sgn_k * (mean[i] - ac.cuts[0] * plan.se_u[i]) * inv_sd_use[i];
      }
      const double half_dw = 0.5 * dw;
      double total = 0.0;
      for (int i = 0; i < m; ++i) {
        const double p_shift = plan.parent * rule[i][0];
        double product = 1.0;
        for (std::size_t g = 0; g < G; ++g) {
          const auto& rows_g = plan.groups[g];
          double part = 0.0;
          const double eg = plan.extra[g];
          const int count = (eg == 0.0) ? 1 : m;
          for (int k = 0; k < count; ++k) {
            const double shift = sgn_k * (p_shift + (count == 1 ? 0.0 : eg * rule[k][0]));
            double branch = 1.0;
            for (int t : rows_g) {
              if (!region[t]) continue;
              branch *= wlo + half_dw * std::erfc(z_base[t] + shift * inv_sd_use[t]);
            }
            part += branch * (count == 1 ? 1.0 : rule[k][1]);
          }
          product *= part;
        }
        total += product * rule[i][1];
      }
      return total;
    }
    for (int i = 0; i < n; ++i) if (region[i]) {
      double* row = z_base + static_cast<std::size_t>(i) * static_cast<std::size_t>(K);
      for (int c = 0; c < K; ++c) row[c] = (ac.cuts[c] * plan.se_u[i] - mean[i]) * inv_sd_use[i];
    }
    double total = 0.0;
    for (int i = 0; i < m; ++i) {
      const double p_shift = plan.parent * rule[i][0];
      double product = 1.0;
      for (std::size_t g = 0; g < G; ++g) {
        const auto& rows_g = plan.groups[g];
        double part = 0.0;
        const double eg = plan.extra[g];
        const int count = (eg == 0.0) ? 1 : m;
        for (int k = 0; k < count; ++k) {
          const double shift = p_shift + (count == 1 ? 0.0 : eg * rule[k][0]);
          double branch = 1.0;
          for (int t : rows_g) {
            if (!region[t]) continue;
            const double* cz = z_base + static_cast<std::size_t>(t) * static_cast<std::size_t>(K);
            const double sz = shift * inv_sd_use[t];
            const double z0 = cz[0] - sz;
            double sf_prev, cdf_prev;
            if (z0 > 0.0) { sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2); cdf_prev = 1.0 - sf_prev; }
            else { cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2); sf_prev = 1.0 - cdf_prev; }
            double val = ac.w[0] * sf_prev;
            for (int c = 1; c < K; ++c) {
              const double zc = cz[c] - sz;
              double sf_c, cdf_c;
              if (zc > 0.0) { sf_c = 0.5 * std::erfc(zc * kInvSqrt2); cdf_c = 1.0 - sf_c; }
              else { cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2); sf_c = 1.0 - cdf_c; }
              const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
              if (p > 0.0) val += ac.w[c] * p;
              sf_prev = sf_c;
              cdf_prev = cdf_c;
            }
            val += ac.w[K] * cdf_prev;
            branch *= val;
          }
          part += branch * (count == 1 ? 1.0 : rule[k][1]);
        }
        product *= part;
      }
      total += product * rule[i][1];
    }
    return total;
  };

  auto eval_nested_rule = [&](const double (*rule)[2], int m) {
    if (!best) return integrate_ac(rule, m, ac_main);
    double val = W[1];
    for (int j = 2; j <= levels; ++j) {
      const double dw = W[j] - W[j - 1];
      if (dw != 0.0) val += dw * integrate_ac(rule, m, ac_best[j]);
    }
    return val;
  };

  const double budget_lim = opt_val(SelectionOpt::kMaxPoints) * opt_val(SelectionOpt::kScrambles);
  if (max_rules > 0) {
    const Rule* rule = nullptr;
    int rem = max_rules;
    for (const Rule& r : schedule) {
      if (rem-- <= 0) break;
      if (static_cast<double>(r.n) * static_cast<double>(r.n) > budget_lim) break;
      rule = &r;
      const double gap = pi / std::sqrt(r.n + 0.5);
      if (min_width >= 0.8 * gap) break;
    }
    if (!rule) return 0.0;
    double value = eval_nested_rule(rule->p, rule->n);
    return value > 0.0 && std::isfinite(value) ? std::log(value) : 0.0;
  }

  double previous = 0.0;
  int cost = 0;
  const double upper = std::max(1.0, *std::max_element(weights, weights + bins));
  const double rel_tol = opt_val(SelectionOpt::kRelTol) * 0.2;
  for (const auto& rule : schedule) {
    cost += rule.n * rule.n;
    if (plan.common == 0.0 || cost > budget_lim || min_width < 0.32) break;
    const double val = eval_nested_rule(rule.p, rule.n);
    const double gap = pi / std::sqrt(rule.n + 0.5);
    const double far = std::abs(rule.p[0][0]);
    const double tail = (best ? 1 : n) * std::log(upper) + std::log(2.0 * (G + 1) * cdf(-far));
    if (min_width >= 0.8 * gap && val > (best ? 1.e-7 : 0.0) &&
        tail < std::log(val * rel_tol) &&
        std::abs(previous - val) <= rel_tol * val) {
      return std::log(val);
    }
    previous = val;
  }
  return nested(mu, cov, plan.scaled, 0);
}

double Event::normalizer_nested(const double* mu, const double* cov, const NestedPlan& plan) const {
  if (publication) return publications([&](const Event& e){ return e.normalizer_nested(mu, cov, plan); });
  if (std::all_of(region, region + n, [](double i){ return i == 0.0; })) return 0.0;
  if (std::all_of(weights, weights + bins, [](double w){ return w == 1.0; })) return 0.0;
  char key_s[2048];
  std::string key_h;
  std::string_view key_sv;
  bool use_cache = false;
  if (n > 1 && normalizer_cache().enabled()) {
    key_sv = write_cache_key_nested(key_s, sizeof(key_s), key_h, mu, plan, nullptr, nullptr);
    double cached;
    if (normalizer_cache().lookup(key_sv, cached)) return cached;
    use_cache = true;
  }
  const double result = eval_nested_plan(mu, cov, plan, nullptr, plan.min_width, 0);
  if (!std::isfinite(result)) throw std::runtime_error("Invalid publication probability");
  if (use_cache) normalizer_cache().remember(key_sv, result);
  return result;
}

double Event::proposal_nested(const double* mu, const double* cov, const NestedPlan& plan, rm::Surrogate& request) const {
  if (publication) return publications([&](const Event& e){ return e.proposal_nested(mu, cov, plan, request); });
  const auto& grid = request.grid;
  if (n == 1 || grid.max_rules < 3 ||
      std::all_of(weights, weights + bins, [](double w){ return w == 1.0; })) {
    return normalizer_nested(mu, cov, plan);
  }
  if (std::all_of(region, region + n, [](double r){ return r == 0.0; })) return 0.0;
  request.used = true;
  const double unit_max = *std::max_element(se, se + n);
  double center_s[64], sd_s[64], w_s[17];
  Vec center_h, sd_h, w_h;
  double* center = (n <= 64) ? center_s : (center_h.resize(n), center_h.data());
  double* sd_snap = (n <= 64) ? sd_s : (sd_h.resize(n), sd_h.data());
  double* w = (bins <= 17) ? w_s : (w_h.resize(bins), w_h.data());
  bool sd_changed = false;
  double min_w_snap = infinity;
  for (int i = 0; i < n; ++i) {
    center[i] = grid_point(mu[i], grid.mean * unit_max);
    const double diag_orig = cov[i * n + i];
    const double diag_snap = grid_point(diag_orig, grid.variance * unit_max * unit_max, se[i] * se[i], true);
    if (diag_snap != diag_orig) {
      sd_changed = true;
      const double u2 = plan.unit[i] * plan.unit[i];
      const double v_snap = plan.sd[i] * plan.sd[i] + (diag_snap - diag_orig) / u2;
      sd_snap[i] = (v_snap > 0.0) ? std::sqrt(v_snap) : plan.sd[i];
      const double e_g = plan.extra[plan.owner[i]];
      min_w_snap = std::min(min_w_snap, sd_snap[i] / std::sqrt(plan.common + e_g * e_g));
    } else {
      sd_snap[i] = plan.sd[i];
      const double e_g = plan.extra[plan.owner[i]];
      min_w_snap = std::min(min_w_snap, plan.sd[i] / std::sqrt(plan.common + e_g * e_g));
    }
  }
  Event anchor = *this;
  for (int j = 0; j < bins; ++j) {
    w[j] = weights[j];
    if (w[j] > 0.0 && grid.log_weight > 0.0) {
      double value = std::exp(grid_point(std::log(w[j]), grid.log_weight));
      if (value > 0.0 && std::isfinite(value)) w[j] = value;
    }
    anchor.W[int(rank[j])] = w[j];
  }
  anchor.weights = w;
  char key_s[2048];
  std::string key_h;
  std::string_view key_sv;
  bool use_cache = false;
  if (normalizer_cache().enabled()) {
    key_sv = anchor.write_cache_key_nested(key_s, sizeof(key_s), key_h, center, plan,
                                           sd_changed ? sd_snap : nullptr, &grid);
    double cached;
    if (normalizer_cache().lookup(key_sv, cached)) return cached;
    use_cache = true;
  }
  double result = 0.0;
  try {
    result = anchor.eval_nested_plan(center, cov, plan,
                                     sd_changed ? sd_snap : nullptr,
                                     sd_changed ? min_w_snap : plan.min_width,
                                     grid.max_rules);
    if (!std::isfinite(result)) result = 0.0;
  } catch (const std::domain_error&) { result = 0.0; }
    catch (const std::runtime_error&) { result = 0.0; }
  if (use_cache) normalizer_cache().remember(key_sv, result);
  return result;
}


const Event::SelectedCovEntry& Event::cached_cov(const double* cov) const {
    auto& slots = thread_cache<std::array<SelectedCovEntry, 32>>();
    const std::uint64_t sig = cov_sig(n, cov, se);
    SelectedCovEntry& e = slots[sig & 31u];
    const std::size_t nn = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
    if (e.n == n && e.sig == sig && e.cov.size() == nn &&
        e.se_cached.size() == static_cast<std::size_t>(n) &&
        std::memcmp(e.cov.data(), cov, nn * sizeof(double)) == 0 &&
        std::memcmp(e.se_cached.data(), se, static_cast<std::size_t>(n) * sizeof(double)) == 0) {
      return e;
    }
    e.n = 0;
    e.cov.assign(cov, cov + nn);
    e.se_cached.assign(se, se + n);
    e.r1_load.resize(static_cast<std::size_t>(n));
    e.r1_sd.resize(static_cast<std::size_t>(n));
    e.is_r1 = full_factor(cov, e.r1_load.data(), e.r1_sd.data());
    e.nested.valid = false;
    if (!e.is_r1) {
      e.g = std::make_unique<Gaussian>(n, cov);
      if (!detect_nested_plan(cov, se, n, true, e.nested)) {
        detect_nested_plan(cov, se, n, false, e.nested);
      }
    } else {
      e.g.reset();
    }
    e.sig = sig;
    e.n = n;
    return e;
  }


double Event::logpdf(const double *y, const SelectionArgs& a) const {
    if (!a.conditioned) {
      const auto& ce = cached_cov(a.cov);
      if (ce.is_r1) {
        return r1_logpdf(y, a.mean, ce.r1_load.data(), ce.r1_sd.data()) + observed() -
               normalizer_r1(a.mean, ce.r1_load.data(), ce.r1_sd.data());
      }
      if (ce.nested.valid) {
        return ce.g->logpdf(y, a.mean) + observed() - normalizer_nested(a.mean, a.cov, ce.nested);
      }
      return ce.g->logpdf(y, a.mean) + observed() - normalizer_dense(a.mean, a.cov, *ce.g);
    }
    return evaluate(y, a, [&](const Event& ev, const double* m, const double* v, const Gaussian& g) {
      return ev.normalizer(m, v, g);
    });
  }


double Event::proposal_logpdf(const double *y, const SelectionArgs& a, rm::Surrogate& request) const {
    if (!a.conditioned) {
      const auto& ce = cached_cov(a.cov);
      if (ce.is_r1) {
        return r1_logpdf(y, a.mean, ce.r1_load.data(), ce.r1_sd.data()) + observed() -
               proposal_r1(a.mean, ce.r1_load.data(), ce.r1_sd.data(), request);
      }
      if (ce.nested.valid) {
        return ce.g->logpdf(y, a.mean) + observed() - proposal_nested(a.mean, a.cov, ce.nested, request);
      }
      return ce.g->logpdf(y, a.mean) + observed() - proposal(a.mean, a.cov, *ce.g, request);
    }
    return evaluate(y, a, [&](const Event& ev, const double* m, const double* v, const Gaussian& g) {
      return ev.proposal(m, v, g, request);
    });
  }


} // namespace rm::sel
