#ifndef ROBMA_SELECTION_CACHE_H
#define ROBMA_SELECTION_CACHE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <list>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>

namespace rm::sel {

// Exact and rounded normalizers share an eviction order and one budget.
// The first key byte identifies the namespace. No caller can request a
// rounded value through the exact likelihood, including after restore.
class NormalizerCache {
  struct Entry { std::string key; double result; };
  using Order = std::list<Entry>;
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
  std::unordered_map<std::string_view,Order::iterator> values;
  std::mutex guard;
  std::size_t limit=0, peak=0;
  static int component(std::string_view key) {return key.front()=='C' ? 1 : 0;}
  std::size_t bytes() const {return counts[0].bytes+counts[1].bytes;}
  static std::size_t charge(std::string_view key) {
    return key.size()+1+sizeof(Entry)+sizeof(std::pair<const std::string_view,Order::iterator>)+8*sizeof(void*);
  }
  void clear(int mask) {
    if(mask==3) {
      values.clear();
      order.clear();
      decltype(values)().swap(values);
    } else {
      for(auto i=order.begin();i!=order.end();) {
        if(mask & (1<<component(i->key))) {
          values.erase(std::string_view(i->key));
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
      std::uint64_t size=i->key.size();
      std::size_t next=pos+sizeof(size)+size+sizeof(double);
      if(dest) {
        if(next>capacity) throw std::runtime_error("Cache changed during capture");
        std::memcpy(dest+pos,&size,sizeof(size));
        std::memcpy(dest+pos+sizeof(size),i->key.data(),size);
        std::memcpy(dest+next-sizeof(double),&i->result,sizeof(double));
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
  bool lookup(std::string_view key,double& result) {
    std::lock_guard<std::mutex> lock(guard);
    auto& tally=counts[component(key)];
    auto found=values.find(key);
    if(found==values.end()){++tally.misses; return false;}
    ++tally.hits;
    order.splice(order.begin(),order,found->second);
    result=found->second->result;
    return true;
  }
  void remember(std::string_view key,double result) {
    std::lock_guard<std::mutex> lock(guard);
    const std::size_t cost=charge(key);
    if(cost>limit || values.find(key)!=values.end()) return;
    while(!order.empty() && cost>limit-bytes()) {
      auto& back=order.back();
      auto& victim=counts[component(back.key)];
      victim.bytes-=charge(back.key);
      --victim.entries; ++victim.evictions;
      values.erase(std::string_view(back.key));
      order.pop_back();
    }
    auto& tally=counts[component(key)];
    try {
      order.push_front(Entry{std::string(key),result});
      try { values.emplace(std::string_view(order.front().key),order.begin()); }
      catch(...) {order.pop_front();throw;}
      ++tally.entries;
      tally.bytes+=cost;
      tally.peak=std::max(tally.peak,tally.bytes);
      peak=std::max(peak,bytes());
    } catch(const std::bad_alloc&) {++tally.failures;}
  }
};

NormalizerCache& normalizer_cache();

} // namespace rm::sel

#endif // ROBMA_SELECTION_CACHE_H
