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

#include <BayesTools_cpp20.hpp>
#include "hermite.h"
#include "surrogate.h"
#include "rm_selection_batch.h"
#include <list>
#include <thread>
#include <exception>
#include <unordered_map>
#include <mutex>
#include <cstring>
#include <string>

namespace {
// Exact and rounded normalizers share an eviction order and one budget.
// The first key byte identifies the namespace. No caller can request a
// rounded value through the exact likelihood, including after restore.
class NormalizerCache {
  using Order = std::list<std::string>;
  struct Value { double result; Order::iterator key; };
  struct Counts {
    std::size_t bytes=0, peak=0, entries=0;
    double hits=0, misses=0, evictions=0, failures=0;
    void report(double *out) const {
      out[1]=double(bytes); out[2]=double(peak); out[3]=double(entries);
      out[4]=hits; out[5]=misses; out[6]=evictions; out[7]=0; out[8]=failures;
    }
  };
  Counts counts[2];
  Order order;
  std::unordered_map<std::string,Value> values;
  std::mutex guard;
  std::size_t limit=0, peak=0;
  static int component(const std::string& key) {return key.front()=='C' ? 1 : 0;}
  std::size_t bytes() const {return counts[0].bytes+counts[1].bytes;}
  static std::size_t charge(const std::string& key) {
    return 2*(key.size()+1+sizeof(std::string))+sizeof(Value)+10*sizeof(void*);
  }
  void clear(int mask) {
    if(mask==3) {
      order.clear();
      decltype(values)().swap(values);
    } else {
      for(auto i=order.begin();i!=order.end();) {
        if(mask & (1<<component(*i))) {
          values.erase(*i);
          i=order.erase(i);
        } else ++i;
      }
    }
    for(int j=0;j<2;++j) if(mask & (1<<j)) counts[j]=Counts{};
    peak=std::max(counts[0].peak,counts[1].peak);
  }
public:
  void configure(double size,int mask,double *report) {
    std::lock_guard<std::mutex> lock(guard);
    if(size>=0 && double(limit)!=size) {limit=std::size_t(size); mask=3;}
    if(mask) clear(mask);
    counts[0].report(report+9);
    counts[1].report(report+18);
    for(int j=1;j<9;++j) report[j]=report[9+j]+report[18+j];
    report[0]=report[9]=report[18]=double(limit);
    report[2]=double(peak);
  }
  // Serialize least recent entries first. No language-runtime calls are
  // made with the cache locked. Keys and results have value semantics.
  std::size_t snapshot(unsigned char* dest=nullptr, std::size_t capacity=0) {
    std::lock_guard<std::mutex> lock(guard);
    std::size_t pos=0;
    for(auto i=order.rbegin();i!=order.rend();++i) {
      std::uint64_t size=i->size();
      std::size_t next=pos+sizeof(size)+size+sizeof(double);
      if(dest) {
        if(next>capacity) throw std::runtime_error("Cache changed during capture");
        std::memcpy(dest+pos,&size,sizeof(size));
        std::memcpy(dest+pos+sizeof(size),i->data(),size);
        std::memcpy(dest+next-sizeof(double),&values.at(*i).result,sizeof(double));
      }
      pos=next;
    }
    return pos;
  }
  void restore(const unsigned char* src,std::size_t length) {
    while(length>0) {
      std::uint64_t size;
      double result;
      if(length<sizeof(size)+sizeof(result)) throw std::runtime_error("Incomplete cache record");
      std::memcpy(&size,src,sizeof(size));
      length-=sizeof(size)+sizeof(result);
      if(!size || size>length) throw std::runtime_error("Invalid cache record");
      src+=sizeof(size);
      std::memcpy(&result,src+size,sizeof(result));
      if(!std::isfinite(result)) throw std::runtime_error("Invalid cached normalizer");
      std::string key(reinterpret_cast<const char*>(src),size);
      // Earlier exact-only snapshots contain just the packed doubles.
      if(size % sizeof(double)==0) key.insert(key.begin(),'E');
      else if(size % sizeof(double)!=1 || (key.front()!='E' && key.front()!='C'))
        throw std::runtime_error("Unknown cache component");
      remember(key,result);
      src+=size+sizeof(result);
      length-=size;
    }
  }
  bool enabled() {
    std::lock_guard<std::mutex> lock(guard);
    return limit>0;
  }
  bool lookup(const std::string& key,double& result) {
    std::lock_guard<std::mutex> lock(guard);
    auto& tally=counts[component(key)];
    auto found=values.find(key);
    if(found==values.end()){++tally.misses; return false;}
    ++tally.hits;
    order.splice(order.begin(),order,found->second.key);
    result=found->second.result;
    return true;
  }
  void remember(const std::string& key,double result) {
    std::lock_guard<std::mutex> lock(guard);
    const std::size_t cost=charge(key);
    if(cost>limit || values.find(key)!=values.end()) return;
    while(!order.empty() && cost>limit-bytes()) {
      auto& victim=counts[component(order.back())];
      victim.bytes-=charge(order.back());
      --victim.entries; ++victim.evictions;
      values.erase(order.back()); order.pop_back();
    }
    auto& tally=counts[component(key)];
    try {
      order.push_front(key);
      try { values.emplace(key,Value{result,order.begin()}); }
      catch(...) {order.pop_front();throw;}
      ++tally.entries;
      tally.bytes+=cost;
      tally.peak=std::max(tally.peak,tally.bytes);
      peak=std::max(peak,bytes());
    } catch(const std::bad_alloc&) {++tally.failures;}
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
  const double *se, *cuts, *weights, *rank, *region, *opt, *reflected;
  Vec W;
  bool best;
  const double *publication;
  const int *forced_bin;
  Event(int k, int m, const Args& p) : n(k),bins(m),sign(int(p[7][0])),
    levels(0),se(p[2]),cuts(p[3]),weights(p[4]),rank(p[5]),region(p[6]),opt(p[7]),
    reflected(p[8]),
    W(m+1, 0), best(opt[1]==1 || opt[1]==2), publication(best && p.size() && opt[1]==2 ? opt+7 : nullptr),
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
                                                   double log_bound, double low, double absolute=-infinity) const {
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
  double factor_integral(const double *mu,const Vec& load,const Vec& sd,double absolute=-infinity) const {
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
    // A broad transition is smooth on the Hermite mesh. Certify the
    // omitted tail relative to the estimated event mass, and use the
    // split integral below for narrow, zero-weight or unresolved cases.
    if(n<=32 && knots.empty() && std::isfinite(low) && absolute==-infinity) {
      double previous=-infinity;
      int spent=0;
      for(const auto& rule:schedule) {
        spent+=rule.n;
        if(spent>opt[3]*opt[4]) break;
        double value=-infinity;
        for(int k=0;k<rule.n;++k) {
          value=logadd(value,std::log(rule.p[k][1])+conditional(mu,load,sd,rule.p[k][0]));
        }
        const double tail=bound+std::log(2*cdf(-std::abs(rule.p[0][0])));
        const double tol=std::min(1.e-9,opt[5]*.01);
        if(rule.n>=25 && tail<value+std::log(tol) && std::abs(previous-value)<=tol) return value;
        previous=value;
      }
    }
    return normal_integral([&](double z){return conditional(mu,load,sd,z);},knots,bound,low,absolute);
  }
  // Draw from the tilted one-row law. Each successive normalizing mass
  // is the conditional importance weight. The last row is integrated.
  double sequence(const double *mu,const Gaussian& g,const Vec& uniforms,int at_least) const {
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
    Vec acc(rep,-infinity),u(n-1);
    double prev=-infinity;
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
          for(int j=2;j<=levels;++j) val+=(W[j]-W[j-1])*std::exp(sequence(mu,g,u,j));
          if(val<0) throw std::runtime_error("Unresolved dense best-event probability");
          val=std::log(val);
        }
        acc[r]=logadd(acc[r],val);
      }
      count=end;
      const double shift=*std::max_element(acc.begin(),acc.end());
      if(std::isfinite(shift)) {
        double mean=0, ss=0;
        for(double sum:acc) mean+=std::exp(sum-shift)/rep;
        for(double sum:acc) ss+=std::pow(std::exp(sum-shift)-mean,2);
        double se_est=std::sqrt(ss/(rep*double(rep-1)));
        double log_mean=shift+std::log(mean/end);
        if(2.36*se_est<=opt[5]*mean &&
           (std::isfinite(prev) ? std::abs(std::expm1(prev-log_mean))<=opt[5] : end==int(opt[3]))) {
          return log_mean;
        }
        prev=log_mean;
      }
      if(end==int(opt[3])) break;
    }
    throw std::runtime_error("Dense selection normalizer did not meet the integration tolerance");
  }
  struct Rule {int n;const double (*p)[2];};
  inline static constexpr Rule schedule[]={
    {9,gh9},{15,gh15},{25,gh25},{41,gh41},{67,gh67},{105,gh105}
  };

  // Coarse work is a property of the event, never of previous calls.
  // Choose the highest affordable rung up to the configured cap.
  const Rule* proposal_rule(int max_rules,int dimension,bool uniforms=false) const {
    const Rule* selected=nullptr;
    for(const Rule& rule:schedule) {
      if(max_rules--<=0) break;
      double cost=1.;
      for(int k=0;k<dimension;++k) {
        cost*=rule.n;
        if(cost>(uniforms?opt[2]:opt[3])*opt[4]) return selected;
      }
      // The dense transform needs strictly interior probabilities.
      if(uniforms && !(cdf(rule.p[0][0])<1. && cdf(rule.p[rule.n-1][0])>0.)) break;
      selected=&rule;
    }
    return selected;
  }

  // A covariance with a common factor and disjoint exchangeable children
  // has an exact one-dimensional integral at each internal node. Verify
  // every entry of the supplied matrix before using this representation.
  double nested(const double* mu, const double* cov, bool scaled,int max_rules=0) const {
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
    if(max_rules>0) {
      const auto* rule=proposal_rule(max_rules,2);
      if(!rule) return 0.;
      double value;
      if(best) {
        value=W[1];
        for(int j=2;j<=levels;++j) value+=(W[j]-W[j-1])*integrate(rule->p,rule->n,j);
      } else value=integrate(rule->p,rule->n,0);
      return value>0 && std::isfinite(value) ? std::log(value) : 0.;
    }
    double previous=0;
    int cost=0;
    for(auto rule:schedule) {
      cost+=rule.n*rule.n;
      if(common==0. || cost>opt[3]*opt[4] || min_width<.32) break;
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
      if(min_width>=.8*gap && val>(best?1.e-7:0.) && tail<std::log(val*opt[5]*.2) &&
         std::abs(previous-val)<=std::min(opt[5]*.2,1.e-6)*val) return std::log(val);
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
    const double absolute=lower-upper+std::log(std::min(1.e-9,opt[5]*.01)/(n*double(levels)));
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
  std::string cache_key(const double* mu,const double* cov,const rm::Grid* grid) const {
    std::string key(1,grid?'C':'E');
    auto append=[&](const double* values,std::size_t count) {
      key.append(reinterpret_cast<const char*>(values),sizeof(double)*count);
    };
    double dimensions[]={double(n),double(bins),double(best)};
    append(dimensions,3); append(mu,n); append(cov,std::size_t(n)*n); append(se,n); append(region,n);
    append(cuts,bins-1); append(reflected,bins-1); append(weights,bins); append(rank,bins); append(opt,7);
    if(grid) {
      double controls[]={grid->mean,grid->variance,grid->log_weight,double(grid->max_rules)};
      append(controls,4);
    }
    return key;
  }

  // Tensor integration of the same conditional Gaussian construction
  // as the full evaluator. No quasi-random fallback is used in proposals.
  double proposal_dense(const double* mu,const double* cov,int max_rules) const {
    const Rule* rule=proposal_rule(max_rules,n-1,true);
    if(!rule) return 0.;
    const Gaussian g(n,cov,true);
    Vec u(n-1);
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

  double proposal_integral(const double* mu,const double* cov,int max_rules) const {
    Vec load(n),sd(n);
    if(factor(cov,load,sd)) {
      if(std::all_of(load.begin(),load.end(),[](double x){return x==0.;}))
        return conditional(mu,load,sd,0.);
      const auto* rule=proposal_rule(max_rules,1);
      if(!rule) return 0.;
      double sum=-infinity;
      for(int i=0;i<rule->n;++i) {
        const auto node=rule->p[i];
        sum=logadd(sum,std::log(node[1])+conditional(mu,load,sd,node[0]));
      }
      return sum;
    }
    double result=nested(mu,cov,true,max_rules);
    if(std::isnan(result)) result=nested(mu,cov,false,max_rules);
    if(std::isnan(result)) result=proposal_dense(mu,cov,max_rules);
    return result;
  }

  static double grid_point(double x,double step,double origin=0.,bool upward=false) {
    if(!(step>0.) || !std::isfinite(step)) return x;
    double index=(x-origin)/step;
    if(!std::isfinite(index)) return x;
    double value=origin+step*(upward ? std::ceil(index) : std::round(index));
    // A nonrepresentable grid coordinate retains its original value.
    return std::isfinite(value) && (!upward || value>=x) ? value : x;
  }

  double proposal(const double* mu,const double* cov,const Gaussian& g,rm::Surrogate& request) const {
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
    std::string key;
    if(cache.enabled()) {
      key=anchor.cache_key(center.data(),variance.data(),&grid);
      double cached;
      if(cache.lookup(key,cached)) return cached;
    }
    // A failed numerical rule has a unit normalizer. This finite
    // surrogate changes neither the Gaussian factor nor observed bins.
    double result=0.;
    try {
      result=anchor.proposal_integral(center.data(),variance.data(),grid.max_rules);
      if(!std::isfinite(result)) result=0.;
    } catch(const std::domain_error&) { result=0.; }
      catch(const std::runtime_error&) { result=0.; }
    if(!key.empty()) cache.remember(key,result);
    return result;
  }

  double normalizer(const double *mu,const double *cov,const Gaussian& g) const {
    if(publication) return publications([&](const Event& e){return e.normalizer(mu,cov,g);});
    if (std::all_of(region,region+n,[](double i){return i==0;})) return 0.;
    if (std::all_of(weights,weights+bins,[](double w){return w==1.;})) return 0.;
    std::string key;
    if(n>1 && cache.enabled()) {
      key=cache_key(mu,cov,nullptr);
      double cached;
      if(cache.lookup(key,cached)) return cached;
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
    if(!key.empty()) cache.remember(key,result);
    return result;
  }
  // Condition on the complete realized sampling error while integrating
  // the other candidate sources. Draw from the joint Gaussian conditional
  // using independent prior innovations and a residual correction.
  Vec sampling_error(const double *y,const Args& p,const Gaussian& total) const {
    Vec e=Gaussian(n,p[9],true).transform(p[11]);
    Vec u=Gaussian(n,p[10],true).transform(p[11]+n);
    Vec delta(n);
    for(int i=0;i<n;++i) delta[i]=y[i]-p[0][i]-e[i]-u[i];
    delta=total.solve(delta);
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) e[i]+=p[9][i+n*j]*delta[j];
    return e;
  }
  template<class Normalize>
  double evaluate(const double *y,const Args& p,Normalize normalize) const {
    Gaussian g(n,p[1]);
    if(p.size()==9) return g.logpdf(y,p[0])+observed()-normalize(*this,p[0],p[1],g);
    Vec location=sampling_error(y,p,g);
    std::vector<int> det_bins(n,-1);
    bool random=false;
    for(int i=0;i<n;++i) {
      if(p[10][i*n+i]==0.) {
        location[i]=y[i];
        if(region[i]>0.) det_bins[i]=int(region[i])-1;
      } else {location[i]+=p[0][i];random=true;}
    }
    double ll=g.logpdf(y,p[0]);
    if(!random) return ll;
    Event det_event=*this;
    det_event.forced_bin=det_bins.data();
    return ll+observed()-normalize(det_event,location.data(),p[10],Gaussian(n,p[10],true));
  }
  double logpdf(const double *y,const Args& p) const {
    return evaluate(y,p,[&](const Event& ev,const double* m,const double* v,const Gaussian& g) {
      return ev.normalizer(m,v,g);
    });
  }
};

class Selected final: public jags::VectorDist {
public:
  explicit Selected(bool conditioned=false): VectorDist(conditioned?"drmconditioned":"drmselected",conditioned?12:9) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    bool shape=len.size()==9 || (len.size()==12 && len[9]==len[1] && len[10]==len[1] && len[11]==2*len[0]);
    return shape && len[0]>0 && len[1]==len[0]*len[0] && len[2]==len[0] &&
      len[4]>=2 && len[3]+1==len[4] && len[5]==len[4] && len[6]==len[0] &&
      (len[7]==7 || len[7]==7+len[0]) && len[8]==len[3];
  }
  bool checkParameterValue(const Args& p,const Index& len) const override {
    unsigned long width=7+(p[7][1]>=2 ? len[0] : 0);
    if(len[7]!=width) return false;
    for(std::size_t k=0;k<len.size();++k) for(unsigned long i=0;i<len[k];++i)
      if(!std::isfinite(p[k][i])) return false;
    for(unsigned long i=0;i<len[8];++i)
      if(p[8][i]!=0. && p[8][i]!=1.) return false;
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  double logDensity(const double *x,jags::PDFType,const Args& p,const Index& len) const override {
    const Event event{static_cast<int>(len[0]), static_cast<int>(len[4]), p};
    return event.logpdf(x,p);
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
    unload();
    for(auto f:functions()) delete f;
    for(auto d:distributions()) delete d;
  }
};
Module module;
} // namespace

extern "C" bt_status_t rm_eval_selection_proposal(
    void* /*user_data*/,
    const double* value,
    int64_t value_len,
    const double* const* parents,
    const int64_t* parent_lens,
    int32_t n_parents,
    bt_proposal_grid_v1* grid,
    double* out_log_density,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!value || value_len <= 0 || !parents || !parent_lens || !grid || !out_log_density ||
        (n_parents != 9 && n_parents != 12)) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid selection proposal hook arguments.");
    }
    if (grid->struct_size < sizeof(bt_proposal_grid_v1)) {
      throw bt::Error(BT_ERR_ABI_MISMATCH, "Incompatible BayesTools proposal grid ABI.");
    }
    Args p;
    Index len;
    p.reserve(static_cast<std::size_t>(n_parents));
    len.reserve(static_cast<std::size_t>(n_parents));
    for (int32_t k = 0; k < n_parents; ++k) {
      if (!parents[k] || parent_lens[k] <= 0) {
        throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid selection proposal parent vector.");
      }
      p.push_back(parents[k]);
      len.push_back(static_cast<unsigned long>(parent_lens[k]));
    }
    Selected check(n_parents == 12);
    if (!check.checkParameterLength(len) || static_cast<unsigned long>(value_len) != len[0]) {
      throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Selection proposal hook parameter length mismatch.");
    }
    if (!check.checkParameterValue(p, len)) {
      *out_log_density = -infinity;
      return;
    }
    const Event event{static_cast<int>(len[0]), static_cast<int>(len[4]), p};
    rm::Surrogate request{{grid->mean_step, grid->var_step, grid->log_weight_step, grid->max_rules}};
    const double result = event.evaluate(value, p, [&](const Event& ev, const double* m, const double* v, const Gaussian& g) {
      return ev.proposal(m, v, g, request);
    });
    if (request.used) grid->used_surrogate = 1;
    *out_log_density = result;
  });
}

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
    Selected check;
    if(!check.checkParameterLength(lengths) || size!=lengths[0] ||
       !check.checkParameterValue(args,lengths)) throw std::invalid_argument("Invalid selection inputs");
    n=int(size);
    bins=int(lengths[4]);
  }
  double operator()(const double *y,bool normalizer) const {
    Event event(n,bins,args);
    if(normalizer) return event.normalizer(args[0],args[1],Gaussian(n,args[1],true));
    return event.logpdf(y,args);
  }
};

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
  cache.configure(REAL(budget)[0],mask,REAL(out));
  UNPROTECT(1);
  return out;
}

extern "C" SEXP rm_selection_snapshot(SEXP state) {
  if(state!=R_NilValue && TYPEOF(state)!=RAWSXP) Rf_error("Invalid cache representation");
  SEXP result=R_NilValue;
  char problem[512]={};
  if(state==R_NilValue) {
    std::size_t size=cache.snapshot();
    result=PROTECT(Rf_allocVector(RAWSXP,size));
    try {
      if(cache.snapshot(RAW(result),size)!=size) throw std::runtime_error("Cache changed during capture");
    } catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
    UNPROTECT(1);
  } else {
    try {cache.restore(RAW(state),XLENGTH(state));}
    catch(const std::exception& e) {std::snprintf(problem,sizeof(problem),"%s",e.what());}
  }
  if(problem[0]) Rf_error("%s",problem);
  return result;
}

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
  const bool has_pub = (pub_s != R_NilValue && TYPEOF(pub_s) == REALSXP && XLENGTH(pub_s) == m);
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

    auto eval_one = [&](int i, Vec& loc_row, Vec& cov_buf, Vec& omega_row, Vec& rank_row,
                        Vec& opt_buf, Vec& refl_row, Vec& g_buf, Vec& eps_row) -> double {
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

      Args args;
      Index lengths;
      args.reserve(conditioned ? 12 : 9);
      lengths.reserve(conditioned ? 12 : 9);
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
      Selected check;
      if (!check.checkParameterLength(lengths) || !check.checkParameterValue(args, lengths)) {
        throw std::invalid_argument("Invalid selection inputs");
      }
      Event event(m, bins, args);
      if (normalizer) return event.normalizer(args[0], args[1], Gaussian(m, args[1], true));
      return event.logpdf(y_ptr, args);
    };

    const std::size_t mm = static_cast<std::size_t>(m) * static_cast<std::size_t>(m);
    const int threads = std::min(INTEGER(threads_sexp)[0], n_rows);
    if (threads <= 1) {
      Vec loc_row(static_cast<std::size_t>(m)), cov_buf(mm), omega_row(static_cast<std::size_t>(bins)),
          rank_row(static_cast<std::size_t>(bins)), opt_buf(static_cast<std::size_t>(7 + m)),
          refl_row(static_cast<std::size_t>(std::max(0, bins - 1))),
          g_buf(conditioned ? mm : 0), eps_row(conditioned ? static_cast<std::size_t>(2 * m) : 0);
      for (int i = 0; i < n_rows; ++i) {
        out_ptr[i] = eval_one(i, loc_row, cov_buf, omega_row, rank_row, opt_buf, refl_row, g_buf, eps_row);
      }
    } else {
      std::vector<std::exception_ptr> errors(static_cast<std::size_t>(threads));
      auto work = [&](int start) {
        try {
          Vec loc_row(static_cast<std::size_t>(m)), cov_buf(mm), omega_row(static_cast<std::size_t>(bins)),
              rank_row(static_cast<std::size_t>(bins)), opt_buf(static_cast<std::size_t>(7 + m)),
              refl_row(static_cast<std::size_t>(std::max(0, bins - 1))),
              g_buf(conditioned ? mm : 0), eps_row(conditioned ? static_cast<std::size_t>(2 * m) : 0);
          for (int i = start; i < n_rows; i += threads) {
            out_ptr[i] = eval_one(i, loc_row, cov_buf, omega_row, rank_row, opt_buf, refl_row, g_buf, eps_row);
          }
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

#include "projection.h"
