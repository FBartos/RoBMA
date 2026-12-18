#ifndef ROBMA_SELECTION_CACHE_H
#define ROBMA_SELECTION_CACHE_H

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <list>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>

namespace rm::sel {

// Exact and rounded normalizers share an eviction policy and one byte budget,
// sharded across 32 hash buckets so multi-threaded post-fit batches do not
// contend on a single global mutex.
// The first key byte identifies the namespace. No caller can request a
// rounded value through the exact likelihood, including after restore.
class NormalizerCache {
  static constexpr std::size_t kShards = 32;
  struct Entry { std::string key; double result; };
  using Order = std::list<Entry>;
  struct Counts {
    std::size_t bytes = 0, peak = 0, entries = 0;
    double hits = 0, misses = 0, evictions = 0, failures = 0;
    void report(double *out) const {
      out[1] = double(bytes); out[2] = double(peak); out[3] = double(entries);
      out[4] = hits; out[5] = misses; out[6] = evictions; out[7] = 0; out[8] = failures;
    }
  };
  struct Shard {
    std::mutex guard;
    Counts counts[2];
    Order order;
    std::unordered_map<std::string_view, Order::iterator> values;
  };
  std::array<Shard, kShards> shards;
  std::atomic<std::size_t> limit{0};
  std::atomic<std::size_t> total_bytes{0};
  std::atomic<std::size_t> peak_total{0};
  std::atomic<std::size_t> comp_bytes[2]{{0}, {0}};
  std::atomic<std::size_t> comp_peak[2]{{0}, {0}};

  static int component(std::string_view key) { return key.front() == 'C' ? 1 : 0; }
  static std::size_t shard_index(std::string_view key) {
    const std::size_t h = std::hash<std::string_view>{}(key);
    return (h ^ (h >> 17) ^ (h >> 33)) & (kShards - 1);
  }
  static std::size_t charge(std::string_view key) {
    return key.size() + 1 + sizeof(Entry) +
           sizeof(std::pair<const std::string_view, Order::iterator>) + 8 * sizeof(void*);
  }
  static void update_max(std::atomic<std::size_t>& dst, std::size_t v) {
    std::size_t cur = dst.load(std::memory_order_relaxed);
    while (v > cur && !dst.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {}
  }
  void clear_shard_locked(Shard& s, int mask) {
    if (mask == 3) {
      s.values.clear();
      s.order.clear();
      decltype(s.values)().swap(s.values);
    } else {
      for (auto i = s.order.begin(); i != s.order.end();) {
        if (mask & (1 << component(i->key))) {
          s.values.erase(std::string_view(i->key));
          i = s.order.erase(i);
        } else {
          ++i;
        }
      }
    }
    for (int j = 0; j < 2; ++j) if (mask & (1 << j)) s.counts[j] = Counts{};
  }
  void evict_back_locked(Shard& s) {
    auto& back = s.order.back();
    const int comp = component(back.key);
    const std::size_t vc = charge(back.key);
    auto& victim = s.counts[comp];
    victim.bytes -= vc;
    --victim.entries;
    ++victim.evictions;
    s.values.erase(std::string_view(back.key));
    s.order.pop_back();
    comp_bytes[comp].fetch_sub(vc, std::memory_order_relaxed);
    total_bytes.fetch_sub(vc, std::memory_order_relaxed);
  }
public:
  void configure(double size, int mask, double *report) {
    std::array<std::unique_lock<std::mutex>, kShards> locks;
    for (std::size_t i = 0; i < kShards; ++i) locks[i] = std::unique_lock<std::mutex>(shards[i].guard);
    std::size_t cur_lim = limit.load(std::memory_order_relaxed);
    if (size >= 0 && double(cur_lim) != size) {
      cur_lim = std::size_t(size);
      limit.store(cur_lim, std::memory_order_relaxed);
      mask = 3;
    }
    if (mask) {
      for (std::size_t i = 0; i < kShards; ++i) clear_shard_locked(shards[i], mask);
      std::size_t rem[2] = {0, 0};
      for (std::size_t i = 0; i < kShards; ++i) {
        rem[0] += shards[i].counts[0].bytes;
        rem[1] += shards[i].counts[1].bytes;
      }
      for (int j = 0; j < 2; ++j) {
        if (mask & (1 << j)) {
          comp_bytes[j].store(0, std::memory_order_relaxed);
          comp_peak[j].store(0, std::memory_order_relaxed);
        } else {
          comp_bytes[j].store(rem[j], std::memory_order_relaxed);
        }
      }
      total_bytes.store(rem[0] + rem[1], std::memory_order_relaxed);
      peak_total.store(std::max(comp_peak[0].load(std::memory_order_relaxed),
                                comp_peak[1].load(std::memory_order_relaxed)),
                       std::memory_order_relaxed);
    }
    Counts agg[2];
    for (std::size_t i = 0; i < kShards; ++i) {
      for (int j = 0; j < 2; ++j) {
        agg[j].bytes += shards[i].counts[j].bytes;
        agg[j].entries += shards[i].counts[j].entries;
        agg[j].hits += shards[i].counts[j].hits;
        agg[j].misses += shards[i].counts[j].misses;
        agg[j].evictions += shards[i].counts[j].evictions;
        agg[j].failures += shards[i].counts[j].failures;
      }
    }
    agg[0].peak = comp_peak[0].load(std::memory_order_relaxed);
    agg[1].peak = comp_peak[1].load(std::memory_order_relaxed);
    agg[0].report(report + 9);
    agg[1].report(report + 18);
    for (int j = 1; j < 9; ++j) report[j] = report[9 + j] + report[18 + j];
    report[0] = report[9] = report[18] = double(cur_lim);
    report[2] = double(peak_total.load(std::memory_order_relaxed));
  }
  // Serialize least recent entries first per shard. No language-runtime calls
  // are made with any shard locked. Keys and results have value semantics.
  std::size_t snapshot(unsigned char* dest = nullptr, std::size_t capacity = 0) {
    std::array<std::unique_lock<std::mutex>, kShards> locks;
    for (std::size_t i = 0; i < kShards; ++i) locks[i] = std::unique_lock<std::mutex>(shards[i].guard);
    std::size_t pos = 0;
    for (std::size_t si = 0; si < kShards; ++si) {
      for (auto i = shards[si].order.rbegin(); i != shards[si].order.rend(); ++i) {
        std::uint64_t size = i->key.size();
        std::size_t next = pos + sizeof(size) + size + sizeof(double);
        if (dest) {
          if (next > capacity) throw std::runtime_error("Cache changed during capture");
          std::memcpy(dest + pos, &size, sizeof(size));
          std::memcpy(dest + pos + sizeof(size), i->key.data(), size);
          std::memcpy(dest + next - sizeof(double), &i->result, sizeof(double));
        }
        pos = next;
      }
    }
    return pos;
  }
  void restore(const unsigned char* src, std::size_t length) {
    while (length > 0) {
      std::uint64_t size;
      double result;
      if (length < sizeof(size) + sizeof(result)) throw std::runtime_error("Incomplete cache record");
      std::memcpy(&size, src, sizeof(size));
      length -= sizeof(size) + sizeof(result);
      if (!size || size > length) throw std::runtime_error("Invalid cache record");
      src += sizeof(size);
      std::memcpy(&result, src + size, sizeof(double));
      if (!std::isfinite(result)) throw std::runtime_error("Invalid cached normalizer");
      std::string key(reinterpret_cast<const char*>(src), size);
      // Earlier exact-only snapshots contain just the packed doubles.
      if (size % sizeof(double) == 0) key.insert(key.begin(), 'E');
      else if (size % sizeof(double) != 1 || (key.front() != 'E' && key.front() != 'C'))
        throw std::runtime_error("Unknown cache component");
      remember(key, result);
      src += size + sizeof(result);
      length -= size;
    }
  }
  bool enabled() const {
    return limit.load(std::memory_order_relaxed) > 0;
  }
  bool lookup(std::string_view key, double& result) {
    Shard& s = shards[shard_index(key)];
    std::lock_guard<std::mutex> lock(s.guard);
    auto& tally = s.counts[component(key)];
    auto found = s.values.find(key);
    if (found == s.values.end()) { ++tally.misses; return false; }
    ++tally.hits;
    s.order.splice(s.order.begin(), s.order, found->second);
    result = found->second->result;
    return true;
  }
  void remember(std::string_view key, double result) {
    const std::size_t lim = limit.load(std::memory_order_relaxed);
    const std::size_t cost = charge(key);
    if (lim == 0 || cost > lim) return;
    const std::size_t idx = shard_index(key);
    Shard& s = shards[idx];
    auto try_reserve = [&](std::size_t cap) -> bool {
      std::size_t cur = total_bytes.load(std::memory_order_relaxed);
      while (cur + cost <= cap) {
        if (total_bytes.compare_exchange_weak(cur, cur + cost, std::memory_order_relaxed)) {
          return true;
        }
      }
      return false;
    };
    std::unique_lock<std::mutex> lock(s.guard);
    if (s.values.find(key) != s.values.end()) return;
    std::size_t cur_lim = limit.load(std::memory_order_relaxed);
    if (cur_lim == 0 || cost > cur_lim) return;
    bool reserved = try_reserve(cur_lim);
    while (!reserved && !s.order.empty()) {
      evict_back_locked(s);
      cur_lim = limit.load(std::memory_order_relaxed);
      if (cur_lim == 0 || cost > cur_lim) return;
      reserved = try_reserve(cur_lim);
    }
    if (!reserved) {
      // Evict from other shards while unlocked, then re-lock our destination shard
      // and perform the atomic reservation ONLY while holding s.guard so concurrent
      // configure() clears (which lock every shard) cannot observe an uncommitted
      // reservation or reset total_bytes underneath it.
      lock.unlock();
      for (std::size_t step = 1; step < kShards; ++step) {
        cur_lim = limit.load(std::memory_order_relaxed);
        if (cur_lim == 0 || cost > cur_lim) return;
        if (total_bytes.load(std::memory_order_relaxed) + cost <= cur_lim) break;
        Shard& other = shards[(idx + step) & (kShards - 1)];
        std::lock_guard<std::mutex> olock(other.guard);
        while (!other.order.empty()) {
          cur_lim = limit.load(std::memory_order_relaxed);
          if (cur_lim == 0 || cost > cur_lim) return;
          if (total_bytes.load(std::memory_order_relaxed) + cost <= cur_lim) break;
          evict_back_locked(other);
        }
      }
      lock.lock();
      cur_lim = limit.load(std::memory_order_relaxed);
      if (s.values.find(key) != s.values.end() || cur_lim == 0 || cost > cur_lim) {
        return;
      }
      reserved = try_reserve(cur_lim);
      while (!reserved && !s.order.empty()) {
        evict_back_locked(s);
        cur_lim = limit.load(std::memory_order_relaxed);
        if (cur_lim == 0 || cost > cur_lim) return;
        reserved = try_reserve(cur_lim);
      }
      if (!reserved) return;
    }
    const int comp = component(key);
    auto& tally = s.counts[comp];
    try {
      s.order.push_front(Entry{std::string(key), result});
      try { s.values.emplace(std::string_view(s.order.front().key), s.order.begin()); }
      catch (...) { s.order.pop_front(); throw; }
      ++tally.entries;
      tally.bytes += cost;
      const std::size_t new_comp = comp_bytes[comp].fetch_add(cost, std::memory_order_relaxed) + cost;
      const std::size_t new_tot = total_bytes.load(std::memory_order_relaxed);
      update_max(comp_peak[comp], new_comp);
      update_max(peak_total, new_tot);
    } catch (const std::bad_alloc&) {
      total_bytes.fetch_sub(cost, std::memory_order_relaxed);
      ++tally.failures;
    }
  }
};

NormalizerCache& normalizer_cache();

} // namespace rm::sel

#endif // ROBMA_SELECTION_CACHE_H
