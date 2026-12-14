// The same conditional Gaussian measure drives the JAGS distribution
// and posterior replay. All cutoffs refer to the original sampling SEs.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <function/VectorFunction.h>
#include <distribution/VectorDist.h>
#include <module/Module.h>
#include <JRmath.h>

#include "hermite.h"
#include <list>
#include <unordered_map>
#include <mutex>
#include <string>

namespace {
// Process-local, exact memoization. Keys own the complete statistical
// inputs. A hit never borrows a different quadrature budget or seed.
class NormalizerCache {
  using Order = std::list<std::string>;
  struct Value { double result; Order::iterator key; };
  Order order;
  std::unordered_map<std::string,Value> values;
  std::mutex guard;
  std::size_t limit=0, bytes=0, peak=0;
  double hits=0, misses=0, evictions=0, failures=0;
  static std::size_t charge(const std::string& key) {
    return 2*(key.size()+1+sizeof(std::string))+sizeof(Value)+10*sizeof(void*);
  }
  void clear() {
    order.clear();
    decltype(values)().swap(values);
    bytes=peak=0; hits=misses=evictions=failures=0;
  }
public:
  void configure(double size,bool reset,double *report=nullptr) {
    std::lock_guard<std::mutex> lock(guard);
    if(size>=0 && double(limit)!=size) {limit=std::size_t(size); reset=true;}
    if(reset) clear();
    if(report) {
      report[0]=double(limit);report[1]=double(bytes);report[2]=double(peak);
      report[3]=double(values.size());report[4]=hits;report[5]=misses;
      report[6]=evictions;report[7]=0;report[8]=failures;
    }
  }
  bool enabled() {
    std::lock_guard<std::mutex> lock(guard);
    return limit>0;
  }
  bool lookup(const std::string& key,double& result) {
    std::lock_guard<std::mutex> lock(guard);
    auto found=values.find(key);
    if(found==values.end()){++misses; return false;}
    ++hits;
    order.splice(order.begin(),order,found->second.key);
    result=found->second.result;
    return true;
  }
  void remember(const std::string& key,double result) {
    std::lock_guard<std::mutex> lock(guard);
    if(charge(key)>limit || values.find(key)!=values.end()) return;
    while(!order.empty() && charge(key)>limit-bytes) {
      bytes-=charge(order.back());
      values.erase(order.back()); order.pop_back(); ++evictions;
    }
    try {
      order.push_front(key);
      try { values.emplace(key,Value{result,order.begin()}); }
      catch(...) {order.pop_front();throw;}
      bytes+=charge(key);
      peak=std::max(peak,bytes);
    } catch(const std::bad_alloc&) {++failures;}
  }
};
NormalizerCache cache;
}


namespace {
using Vec = std::vector<double>;
using Index = std::vector<unsigned long>;
using Args = std::vector<const double *>;
constexpr double pi = 3.14159265358979323846;
constexpr double infinity = std::numeric_limits<double>::infinity();

double cdf(double x) { return .5 * std::erfc(-x / std::sqrt(2.)); }
double mass(double lo, double hi) {
  return lo > 0 ? cdf(-lo) - cdf(-hi) : cdf(hi) - cdf(lo);
}
double phi(double x) { return std::exp(-.5*x*x) / std::sqrt(2*pi); }

struct Gaussian {
  int n;
  Vec L;
  explicit Gaussian(int d, const double *v, bool singular=false) : n(d), L(n*n) {
    for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
      double z=v[i+n*j];
      for (int k=0; k<j; ++k) z -= L[i*n+k]*L[j*n+k];
      if (j==i) {
        double tol=64*n*std::numeric_limits<double>::epsilon()*v[i*n+i];
        if(singular && std::abs(z)<=tol) L[i*n+i]=0.;
        else if (!(z>0)) throw std::domain_error("Singular Gaussian sampling block");
        else L[i*n+i]=std::sqrt(z);
      } else if (L[j*n+j]>0) L[i*n+j]=z/L[j*n+j];
      else if(std::abs(z)>64*n*std::numeric_limits<double>::epsilon()*std::sqrt(v[i*n+i]*v[j*n+j]))
        throw std::domain_error("Inconsistent zero conditional variance");
    }
  }
  Vec transform(const double *z) const {
    Vec out(n);
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j) out[i]+=L[i*n+j]*z[j];
    return out;
  }
  Vec solve(Vec x) const {
    for(int i=0;i<n;++i) {
      for(int j=0;j<i;++j) x[i]-=L[i*n+j]*x[j];
      x[i]/=L[i*n+i];
    }
    for(int i=n-1;i>=0;--i) {
      for(int j=n-1;j>i;--j) x[i]-=L[j*n+i]*x[j];
      x[i]/=L[i*n+i];
    }
    return x;
  }
  double logpdf(const double *y, const double *mu) const {
    Vec z(n);
    double out=-.5*n*std::log(2*pi);
    for (int i=0; i<n; ++i) {
      double v=y[i]-mu[i];
      for (int j=0;j<i;++j) v-=L[i*n+j]*z[j];
      z[i]=v/L[i*n+i];
      out-=std::log(L[i*n+i])+.5*z[i]*z[i];
    }
    return out;
  }
};

// Independent random shifts per replicate. Reusing the identical design
// for every parameter proposal makes the fitted density deterministic.
double shift(std::uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x^(x>>30))*0xbf58476d1ce4e5b9ULL;
  x = (x^(x>>27))*0x94d049bb133111ebULL;
  return (double((x^(x>>31))>>12)+.5)/4503599627370496.;
}
double radical(int k,int base) {
  double s=0, b=1.;
  while (k>0) { b/=base; s+=b*(k%base); k/=base; }
  return s;
}
std::vector<int> bases(int n) {
  std::vector<int> p;
  for (int q=2; int(p.size())<n; ++q) {
    bool prime=true;
    for (int h:p) {
      if (h>q/h) break;
      if (!(q%h)) { prime=false; break; }
    }
    if (prime) p.push_back(q);
  }
  return p;
}

struct Event {
  int n, bins, sign, levels;
  const double *se, *cuts, *weights, *rank, *region, *opt;
  Vec W;
  bool best;
  const double *publication;
  Event(int k, int m, const Args& p) : n(k),bins(m),sign(int(p[7][0])),
    levels(0),se(p[2]),cuts(p[3]),weights(p[4]),rank(p[5]),region(p[6]),opt(p[7]),
    W(m+1, 0), best(opt[1]==1 || opt[1]==2), publication(best && p.size() && opt[1]==2 ? opt+7 : nullptr) {
    for (int j=0;j<bins;++j) {
      if (!(rank[j]>=1 && rank[j]<=bins && rank[j]==std::floor(rank[j])) ||
          !std::isfinite(weights[j]) || weights[j]<0)
        throw std::domain_error("Invalid publication weights or ranks");
      levels=std::max(levels,int(rank[j]));
      W[int(rank[j])]=weights[j];
    }
    if (sign!=1 && sign!=-1) throw std::domain_error("Invalid outcome orientation");
    for(int i=0;i<n;++i) {
      if (!(se[i]>0) || !(region[i]>=0 && region[i]<=bins && region[i]==std::floor(region[i])))
        throw std::domain_error("Invalid publication interval");
    }
    if (!(opt[2]>=1 && opt[3]>=opt[2] && opt[3]<=1e7 && opt[4]>=2 && opt[4]<=1024 &&
          opt[5]>0 && opt[6]>=0 && opt[6]<=2147483647.))
      throw std::domain_error("Invalid selection integration controls");
  }
  // Correlated retained errors can connect independent publication
  // events. Each group contributes one winner and one normalizer.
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
  void probabilities(int i,double mu,double sd,Vec& v) const {
    if (sd==0.) {
      int b=0;
      while (b<bins-1 && mu<cuts[b]*se[i]) ++b;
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
  double conditional(const double* mu, const Vec& loading,const Vec& sd,double z) const {
    Vec prob(bins), current(levels+2), next(levels+2);
    current[levels+1]=1;
    double product=0;
    for (int i=0;i<n;++i) if(region[i]) {
      probabilities(i, sign*mu[i]+loading[i]*z,sd[i],prob);
      if(!best) product += std::log(std::inner_product(prob.begin(),prob.end(),weights,0.));
      else {
        std::fill(next.begin(),next.end(),0.);
        for(int j=0;j<bins;++j) for(int h=1;h<=levels+1;++h)
          next[std::min(h,int(rank[j]))]+=prob[j]*current[h];
        current.swap(next);
      }
    }
    if (!best) return product;
    double out=current[levels+1];
    for(int i=1;i<=levels;++i) out+=current[i]*W[i];
    return std::log(out);
  }
  bool factor(const double *cov, Vec& load, Vec& sd) const {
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
  // Composite Gauss-Legendre on the real normal axis. Integrate in log
  // space, with explicit transition knots and a bound on omitted mass.
  template<class Function> double normal_integral(Function log_weight,Vec knots,
                                                   double log_bound, double low) const {
    const double x[]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    const double w[]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    const double tolerance=std::min(opt[5]*.2,1.e-7);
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
        if(!std::isfinite(val) && div>=2) break;
        if(div>1 && std::abs(previous-val)<=tolerance) {
          if(log_bound-.5*limit*limit<=val+std::log(tolerance)) return val;
          break;
        }
        previous=val;
        if(used>=opt[3]*opt[4]) throw std::runtime_error("Selection quadrature budget exhausted");
      }
      limit*=2.;
    }
    throw std::runtime_error("Selection factor integral did not resolve within the requested budget");
  }
  static double logadd(double x,double y) {
    if(x==-infinity) return y;
    if(y==-infinity) return x;
    return std::max(x,y)+std::log1p(std::exp(-std::abs(y-x)));
  }
  static void transition(Vec& knots,double center,double width) {
    if(width>.6) return;
    for(double multiple:{-8.,-3.,0.,3.,8.}) knots.push_back(center+multiple*width);
  }
  double factor_integral(const double *mu,const Vec& load,const Vec& sd) const {
    if (std::all_of(load.begin(),load.end(),[](double x){return x==0.;}))
      return conditional(mu,load,sd,0.);
    Vec knots;
    for(int i=0;i<n;++i) if(region[i] && load[i]!=0.) {
      for(int j=0;j<bins-1;++j)
        transition(knots,(cuts[j]*se[i]-sign*mu[i])/load[i],std::abs(sd[i]/load[i]));
    }
    int count=best?1:int(std::count_if(region,region+n,[](double v){return v!=0;}));
    double bound=count*std::log(*std::max_element(weights,weights+bins));
    double low=count*std::log(*std::min_element(weights,weights+bins));
    return normal_integral([&](double z){return conditional(mu,load,sd,z);},knots,bound,low);
  }
  // Draw from the tilted one-row law. Each successive normalizing mass
  // is the conditional importance weight. The last row is integrated.
  double sequence(const double *mu,const Gaussian& g,const Vec& uniforms,int at_least) const {
    Vec z(n), probs(bins);
    double product=1.;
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
      if(total==0) return 0.;
      product*=total;
      if(i==n-1) break;
      if(row[i]==0.) continue;
      double u=uniforms[i]*total;
      int j=0;
      for(;j<bins && u>=probs[j];++j) u-=probs[j];
      if(j==bins || probs[j]==0) throw std::runtime_error("Unresolved selection quantile");
      const double lo=j==bins-1?-infinity:(cuts[j]*se[i]-m)/row[i];
      const double hi=j==0?infinity:(cuts[j-1]*se[i]-m)/row[i];
      double f=u/probs[j];
      bool lower=lo<0;
      double p=lower ? cdf(lo)+mass(lo,hi)*f : cdf(-hi)+mass(lo,hi)*(1.-f);
      if (!(p>0 && p<1)) throw std::runtime_error("Selection quantile is outside numeric range");
      z[i]=qnorm(p,0.,1.,lower,0);
    }
    return product;
  }
  double dense(const double *mu,const Gaussian& g) const {
    const auto primes=bases(n-1);
    int rep=int(opt[4]), count=0;
    Vec acc(rep),u(n-1);
    double prev=0;
    for(int end=int(opt[2]);;end=std::min(end*2,int(opt[3]))) {
      for(int r=0;r<rep;++r) for(int k=count;k<end;++k) {
        for(int i=0;i<n-1;++i) {
          double t=shift(std::uint64_t(opt[6])+std::uint64_t(r)*n+i)+radical(k+1,primes[i]);
          u[i]=t-std::floor(t);
          if(u[i]==0) u[i]=.5;
        }
        double val;
        if(!best) val=sequence(mu,g,u,0);
        else {
          // W(min rank) = W(1) + sum_j [W(j)-W(j-1)] I(min rank >= j).
          val=W[1];
          for(int j=2;j<=levels;++j) val+=(W[j]-W[j-1])*sequence(mu,g,u,j);
        }
        acc[r]+=val;
      }
      count=end;
      double mean=std::accumulate(acc.begin(),acc.end(),0.)/(rep*double(end));
      double ss=0;
      for(double sum:acc) ss+=std::pow(sum/end-mean,2);
      double se_est=std::sqrt(ss/(rep*double(rep-1)));
      if(mean>0 && 2.36*se_est<=opt[5]*mean &&
         (prev>0 ? std::abs(prev-mean)<=opt[5]*mean : end==int(opt[3]))) return mean;
      if(end==int(opt[3])) break;
      prev=mean;
    }
    throw std::runtime_error("Dense selection normalizer did not meet the integration tolerance");
  }
  // A covariance with a common factor and disjoint exchangeable children
  // has an exact one-dimensional integral at each internal node. Verify
  // every entry of the supplied matrix before using this representation.
  double nested(const double* mu, const double* cov, bool scaled) const {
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
      // Below this ratio a fixed-node rule can miss a jump in every
      // refinement. Keep such blocks on the general integration route.
      if(v<.04*(common+extra[owner[i]])) min_width=0;
      min_width=std::min(min_width,std::sqrt(v/(common+extra[owner[i]])));
      sd[i]=std::sqrt(v);
      mean[i]=sign*mu[i]/unit[i];
    }
    if(groups.size()==1 || groups.size()==std::size_t(n)) return std::numeric_limits<double>::quiet_NaN();
    // Disconnected subgroups within a single publication have independent
    // Gaussian errors. Factor their conditional probabilities, preserving
    // the publication rule across the groups.
    if(common==0.) {
      auto subset_product=[&](int threshold) {
        double product=1.;
        for(auto const& child:groups) {
          Vec child_region(n), child_weights(bins);
          for(int i:child) child_region[i]=region[i];
          if(std::none_of(child.begin(),child.end(),[&](int i){return region[i]!=0;})) continue;
          for(int b=0;b<bins;++b) child_weights[b]=best?double(rank[b]>=threshold):weights[b];
          Event sub=*this;
          sub.region=child_region.data();
          sub.weights=child_weights.data();
          sub.best=false;
          Vec l(n), noise(n);
          if(!sub.factor(cov,l,noise)) return std::numeric_limits<double>::quiet_NaN();
          product*=std::exp(sub.factor_integral(mu,l,noise));
        }
        return product;
      };
      if(!best) return std::log(subset_product(0));
      double value=W[1];
      for(int j=2;j<=levels;++j) {
        double p=subset_product(j);
        if(p<0) return std::numeric_limits<double>::quiet_NaN();
        value+=(W[j]-W[j-1])*p;
      }
      return std::log(value);
    }
    double parent=std::sqrt(common);
    for(double &v:extra) v=std::sqrt(v);
    auto integrate=[&](const double (*rule)[2],int m,int threshold) {
      double total=0;
      for(int i=0;i<m;++i) {
        double product=1.;
        for(std::size_t j=0;j<groups.size();++j) {
          double part=0;
          int count=extra[j]==0 ? 1 : m;
          for(int k=0;k<count;++k) {
            double shift=parent*rule[i][0]+extra[j]*rule[k][0];
            double branch=1.;
            for(int t:groups[j]) if(region[t]) {
              double center=mean[t]+shift;
              double value=0;
              if(!best && bins==2) {
                double z=(center-cuts[0]*se[t]/unit[t])/sd[t];
                value=weights[0]>=weights[1] ?
                    weights[1]+(weights[0]-weights[1])*cdf(z) :
                    weights[0]+(weights[1]-weights[0])*cdf(-z);
              } else {
                double hi=infinity;
                for(int l=0;l<bins;++l) {
                  double lo=l==bins-1 ? -infinity : (cuts[l]*se[t]/unit[t]-center)/sd[t];
                  value += (best ? double(rank[l]>=threshold) : weights[l])*mass(lo,hi);
                  hi=lo;
                }
              }
              branch*=value;
            }
            part+=branch*(count==1?1.:rule[k][1]);
          }
          product*=part;
        }
        total+=product*rule[i][1];
      }
      return total;
    };
    struct Rule {int n;const double (*p)[2];};
    double previous=0;
    int cost=0;
    for(auto rule:{Rule{9,gh9},Rule{15,gh15},Rule{25,gh25},Rule{41,gh41},Rule{67,gh67},Rule{105,gh105}}) {
      cost+=rule.n*rule.n;
      if(cost>opt[3]*opt[4] || min_width<.32) break;
      double val;
      if(!best) val=integrate(rule.p,rule.n,0);
      else {
        val=W[1];
        for(int j=2;j<=levels;++j) val+=(W[j]-W[j-1])*integrate(rule.p,rule.n,j);
      }
      // Two coarse grids can agree while missing the same transition.
      // Demand resolution in standard-normal coordinates before comparing.
      double gap=pi/std::sqrt(rule.n+.5);
      double far=std::abs(rule.p[0][0]);
      double upper=std::max(1.,*std::max_element(weights,weights+bins));
      double tail=(best?1:n)*std::log(upper)+std::log(2.*(groups.size()+1)*cdf(-far));
      if(min_width>=.8*gap && val>0 && tail<std::log(val*opt[5]*.2) &&
         std::abs(previous-val)<=std::min(opt[5]*.2,1.e-6)*val) return std::log(val);
      previous=val;
    }
    // Independent child integrals given the parent. Use this route
    // when the Hermite mesh cannot resolve an edge or a tail mode.
    auto refine=[&](int threshold) {
      double log_hi=best ? 0. : std::log(*std::max_element(weights,weights+bins));
      double log_lo=best ? -infinity : std::log(*std::min_element(weights,weights+bins));
      Vec knots;
      for(int i=0;i<n;++i) if(region[i]) for(int b=0;b<bins-1;++b) {
        transition(knots,(cuts[b]*se[i]/unit[i]-mean[i])/parent,
                   std::hypot(sd[i],extra[owner[i]])/parent);
      }
      auto outer=[&](double z) {
        double product=0;
        for(std::size_t j=0;j<groups.size();++j) {
          Vec inner_knots;
          int count=0;
          for(int i:groups[j]) if(region[i]) {
            ++count;
            if(extra[j]>0) for(int b=0;b<bins-1;++b) {
              transition(inner_knots,(cuts[b]*se[i]/unit[i]-mean[i]-parent*z)/extra[j],sd[i]/extra[j]);
            }
          }
          if(!count) continue;
          auto child=[&](double x) {
            double ans=0;
            for(int i:groups[j]) if(region[i]) {
              const double m=mean[i]+parent*z+extra[j]*x;
              double hi=infinity, weight=0;
              for(int b=0;b<bins;++b) {
                double lo=b==bins-1 ? -infinity : (cuts[b]*se[i]/unit[i]-m)/sd[i];
                weight+=(best?double(rank[b]>=threshold):weights[b])*mass(lo,hi);
                hi=lo;
              }
              ans+=std::log(weight);
            }
            return ans;
          };
          product+=extra[j]==0?child(0.):normal_integral(child,inner_knots,count*log_hi,count*log_lo);
        }
        return product;
      };
      return normal_integral(outer,knots,n*log_hi,n*log_lo);
    };
    if (!best) return refine(0);
    double p=W[1];
    for(int j=2;j<=levels;++j) p+=(W[j]-W[j-1])*std::exp(refine(j));
    return std::log(p);
  }
  double normalizer(const double *mu,const double *cov,const Gaussian& g) const {
    if(publication) return publications([&](const Event& e){return e.normalizer(mu,cov,g);});
    if (std::all_of(region,region+n,[](double i){return i==0;})) return 0.;
    if (std::all_of(weights,weights+bins,[](double w){return w==1.;})) return 0.;
    std::string key;
    if(n>1 && cache.enabled()) {
      // No rounded coordinates. Include every effective event input, even
      // threshold orientation, seed, tolerance and the exempt-row mask.
      auto append=[&](const double* values,std::size_t count) {
        key.append(reinterpret_cast<const char*>(values),sizeof(double)*count);
      };
      double dimensions[]={double(n),double(bins),double(best)};
      append(dimensions,3); append(mu,n); append(cov,n*n); append(se,n); append(region,n);
      append(cuts,bins-1); append(weights,bins); append(rank,bins); append(opt,7);
      double cached;
      if(cache.lookup(key,cached)) return cached;
    }
    Vec load(n),sd(n);
    double result;
    if(factor(cov,load,sd)) result=factor_integral(mu,load,sd);
    else {
      result=nested(mu,cov,true);
      if(std::isnan(result)) result=nested(mu,cov,false);
      if(std::isnan(result)) result=std::log(dense(mu,g));
    }
    if(!std::isfinite(result)) throw std::runtime_error("Invalid publication probability");
    if(!key.empty()) cache.remember(key,result);
    return result;
  }
  // Condition on the complete realized sampling error while integrating
  // the other candidate sources. Draw from the joint Gaussian conditional
  // using independent prior innovations and a residual correction.
  Vec sampling_error(const double *y,const Args& p,const Gaussian& total) const {
    Vec e=Gaussian(n,p[8],true).transform(p[10]);
    Vec u=Gaussian(n,p[9],true).transform(p[10]+n);
    Vec delta(n);
    for(int i=0;i<n;++i) delta[i]=y[i]-p[0][i]-e[i]-u[i];
    delta=total.solve(delta);
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) e[i]+=p[8][i+n*j]*delta[j];
    return e;
  }
  double logpdf(const double *y, const Args& p) const {
    Gaussian g(n,p[1]);
    if(p.size()==8) return g.logpdf(y,p[0])+observed()-normalizer(p[0],p[1],g);
    Vec location=sampling_error(y,p,g);
    bool random=false;
    for(int i=0;i<n;++i) {
      if(p[9][i*n+i]==0.) location[i]=y[i];
      else {location[i]+=p[0][i];random=true;}
    }
    double ll=g.logpdf(y,p[0]);
    if(!random) return ll;
    return ll+observed()-normalizer(location.data(),p[9],Gaussian(n,p[9],true));
  }
};

class Selected final: public jags::VectorDist {
public:
  explicit Selected(bool conditioned=false): VectorDist(conditioned?"drmconditioned":"drmselected",conditioned?11:8) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    bool shape=len.size()==8 || (len.size()==11 && len[8]==len[1] && len[9]==len[1] && len[10]==2*len[0]);
    return shape && len[0]>0 && len[1]==len[0]*len[0] && len[2]==len[0] &&
      len[4]>=2 && len[3]+1==len[4] && len[5]==len[4] && len[6]==len[0] && (len[7]==7 || len[7]==8 || len[7]==7+len[0] || len[7]==8+len[0]);
  }
  bool checkParameterValue(const Args& p,const Index& len) const override {
    unsigned long width=7+(p[7][1]>=2 ? len[0] : 0);
    if(len[7]!=width && len[7]!=width+1) return false;
    if(len[7]>width && (p[7][width]<0 || p[7][width]>9007199254740991.)) return false;
    for(std::size_t k=0;k<len.size();++k) for(unsigned long i=0;i<len[k];++i)
      if(!std::isfinite(p[k][i])) return false;
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  double logDensity(const double *x,jags::PDFType,const Args& p,const Index& len) const override {
    unsigned long width=7+(p[7][1]>=2 ? len[0] : 0);
    if(len[7]>width) cache.configure(p[7][width],false);
    return Event(int(len[0]),int(len[4]),p).logpdf(x,p);
  }
  void randomSample(double*,const Args&,const Index&,jags::RNG*) const override {
    throw std::logic_error("drmselected requires observed outcomes");
  }
  void support(double* lo,double* hi,const Args&,const Index& len) const override {
    std::fill(lo,lo+len[0],-infinity);
    std::fill(hi,hi+len[0],infinity);
  }
};

class Project final: public jags::VectorFunction {
public:
  Project(): VectorFunction("rmproject",2) {}
  bool checkParameterLength(const Index& len) const override {
    return len.size()==2 && len[1]>0 && len[0]==len[1]*len[1];
  }
  unsigned long length(const Index& len,const Args&) const override { return len[1]; }
  void evaluate(double *value,const Args& arg,const Index& len) const override {
    Vec out=Gaussian(int(len[1]),arg[0],true).transform(arg[1]);
    std::copy(out.begin(),out.end(),value);
  }
};

class Module final: public jags::Module {
public:
  Module(): jags::Module("RoBMA") { insert(new Selected); insert(new Selected(true)); insert(new Project); }
  ~Module() override {
    for(auto f:functions()) delete f;
    for(auto d:distributions()) delete d;
  }
};
Module module;
} // namespace

#undef ISNAN
#undef R_FINITE
#define R_NO_REMAP
#include <R_ext/Error.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern "C" SEXP rm_selection(SEXP y, SEXP par, SEXP normalizer) {
  if(TYPEOF(y)!=REALSXP || !XLENGTH(y) || TYPEOF(par)!=VECSXP || (XLENGTH(par)!=8 && XLENGTH(par)!=11) ||
     TYPEOF(normalizer)!=LGLSXP || XLENGTH(normalizer)!=1)
    Rf_error("Invalid selection arguments");
  double value=0;
  char problem[512]={};
  try {
    Args p;
    Index lengths;
    for(int k=0;k<XLENGTH(par);++k) {
      SEXP part=VECTOR_ELT(par,k);
      if(TYPEOF(part)!=REALSXP || XLENGTH(part)>100000000)
        throw std::invalid_argument("Invalid selection parameter");
      p.push_back(REAL(part));
      lengths.push_back(XLENGTH(part));
    }
    Selected check;
    if(!check.checkParameterLength(lengths) || XLENGTH(y)!=lengths[0] ||
       !check.checkParameterValue(p,lengths)) throw std::invalid_argument("Invalid selection inputs");
    Event event(int(lengths[0]),int(lengths[4]),p);
    if(LOGICAL(normalizer)[0]) value=event.normalizer(p[0],p[1],Gaussian(int(lengths[0]),p[1],true));
    else value=event.logpdf(REAL(y),p);
  } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  if(problem[0]) Rf_error("%s",problem);
  return Rf_ScalarReal(value);
}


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
     TYPEOF(clear)!=LGLSXP || XLENGTH(clear)!=1 || LOGICAL(clear)[0]==NA_LOGICAL)
    Rf_error("Invalid selection cache settings");
  SEXP out=PROTECT(Rf_allocVector(REALSXP,9));
  cache.configure(REAL(budget)[0],LOGICAL(clear)[0],REAL(out));
  UNPROTECT(1);
  return out;
}

#include "projection.h"
