#pragma once

#include "cube_gpu_dims.hpp"

#include "gpu_budget.hpp"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <cstdio>
#include <cstdlib>
#include <tuple>
#include <vector>

namespace cube_gpu {

enum class SubtileState : uint8_t {
  PENDING = 0,
  CLAIMED_GPU = 1,
  CLAIMED_CPU = 2,
  GPU_DV_READY = 3,
  DONE = 4
};

enum class SubtileExecOwner : uint8_t {
  NONE = 0,
  GPU = 1,
  CPU_STEAL = 2
};

class SubtileWorkPool {
 public:
  void init(const GpuMemoryPlan& plan, const int* ires_by_loc,
            const int* subtile_owner, const int* rhoc_raw,
            const int* ratio_sf) {
    const cube_gpu::Layout& L = cube_gpu::gpu_layout();
    ns3_ = static_cast<int>(L.ns3);
    nnt3_ = static_cast<int>(L.nnt3);
    nns_ = L.nns;
    ntt_ = static_cast<int>(L.ntt);
    ncb_ = static_cast<int>(L.ncb);
    nte_ = static_cast<int>(L.nte);
    nt_ = static_cast<int>(L.nt);
    nnt_ = L.nnt;
    state.reset(new std::atomic<uint8_t>[static_cast<size_t>(ns3_)]);
    owner.reset(new std::atomic<uint8_t>[static_cast<size_t>(ns3_)]);
    gpu_claim_mask.assign(ns3_, 0); ires.assign(ns3_, 0);
    batch_of_loc.assign(ns3_, 0); tile_of_loc.assign(ns3_, 0);
    owner_fortran_0based.assign(ns3_, 0);
    sub_phys_particles.assign(ns3_, 0); sub_pp_particles.assign(ns3_, 0);
    sub_work_weight.assign(ns3_, 0.0); subtile_tier.assign(ns3_, 0);
    start_ms.assign(ns3_, 0.0);
    end_ms.assign(ns3_, 0.0);
    steal_enabled = (read_env_int("CUBE_STEAL_SUBTILES", 1, 0) != 0);
    steal_min_remain = read_env_int("CUBE_STEAL_MIN_REMAIN", 32, 0);
    steal_max_lev = std::min(5, read_env_int("CUBE_STEAL_MAX_LEV", 3, 2));
    gpu_throttle_ms = read_env_int("CUBE_GPU_THROTTLE_MS", 0, 0);

    for (int loc = 0; loc < ns3_; ++loc) {
      state[loc].store(static_cast<uint8_t>(SubtileState::PENDING),
                       std::memory_order_relaxed);
      owner[loc].store(static_cast<uint8_t>(SubtileExecOwner::NONE),
                       std::memory_order_relaxed);
      gpu_claim_mask[loc] = 0;
      ires[loc] = ires_by_loc[loc];
      const int it_owner = subtile_owner[loc];
      owner_fortran_0based[loc] = it_owner;
      const int t = loc / (nns_ * nns_ * nns_);
      tile_of_loc[loc] = t;
      batch_of_loc[loc] = -1;
      start_ms[loc] = 0.0;
      end_ms[loc] = 0.0;

      const int s_in_t = loc % (nns_ * nns_ * nns_);
      const int sx = s_in_t % nns_;
      const int sy = (s_in_t / nns_) % nns_;
      const int sz = s_in_t / (nns_ * nns_);
      const int tx = t % nnt_;
      const int ty = (t / nnt_) % nnt_;
      const int tz = t / (nnt_ * nnt_);

      const int k_lo = ncb_ + sz * ntt_;
      const int k_hi = ncb_ + (sz + 1) * ntt_ - 1;
      const int j_lo = ncb_ + sy * ntt_;
      const int j_hi = ncb_ + (sy + 1) * ntt_ - 1;
      const int i_lo = ncb_ + sx * ntt_;
      const int i_hi = ncb_ + (sx + 1) * ntt_ - 1;

      size_t phys_cnt = 0;
      size_t pp_cnt = 0;
      for (int k = k_lo - 1; k <= k_hi + 1; ++k) {
        const bool az = (k >= k_lo && k <= k_hi);
        for (int j = j_lo - 1; j <= j_hi + 1; ++j) {
          const bool ayz = az && (j >= j_lo && j <= j_hi);
          const size_t rbase = cube_gpu::rhoc_offset(L, 0, j, k, tx, ty, tz);
          const int* rptr = rhoc_raw + rbase;
          for (int i = i_lo - 1; i <= i_hi + 1; ++i) {
            const size_t c = static_cast<size_t>(rptr[i]);
            pp_cnt += c;
            if (ayz && i >= i_lo && i <= i_hi) phys_cnt += c;
          }
        }
      }
      sub_phys_particles[loc] = phys_cnt;
      sub_pp_particles[loc] = pp_cnt;
      const double rcp_norm =
          static_cast<double>(ratio_sf[ires[loc] - 1]) / 2.0;
      sub_work_weight[loc] = rcp_norm;
      subtile_tier[loc] = 4;
    }

    std::vector<size_t> lev2_pp;
    lev2_pp.reserve(ns3_);
    for (int loc = 0; loc < ns3_; ++loc) {
      if (ires[loc] == 2) lev2_pp.push_back(sub_pp_particles[loc]);
    }
    size_t q50_lev2 = 0;
    size_t q80_lev2 = 0;
    if (!lev2_pp.empty()) {
      const size_t q50_idx = std::min<size_t>(
          lev2_pp.size() - 1,
          (lev2_pp.size() * static_cast<size_t>(50)) / static_cast<size_t>(100));
      std::nth_element(lev2_pp.begin(), lev2_pp.begin() + q50_idx, lev2_pp.end());
      q50_lev2 = lev2_pp[q50_idx];
      const size_t q80_idx = std::min<size_t>(
          lev2_pp.size() - 1,
          (lev2_pp.size() * static_cast<size_t>(80)) / static_cast<size_t>(100));
      std::nth_element(lev2_pp.begin(), lev2_pp.begin() + q80_idx, lev2_pp.end());
      q80_lev2 = lev2_pp[q80_idx];
    }

    const int num_batches = static_cast<int>(plan.batches.size());
    batch_total_weight.assign(num_batches, 0.0);
    std::vector<uint8_t> batch_emptyable(num_batches, 1);

    struct BatchSortKey {
      int batch_id;
      int max_lev;
      int cnt_lev5;
      int cnt_lev4;
      int cnt_lev3;
      size_t max_sub_pp;
      size_t total_pp;
    };
    std::vector<BatchSortKey> bkeys(num_batches);

    for (int b = 0; b < num_batches; ++b) {
      const BatchPlan& bp = plan.batches[b];
      BatchSortKey bk{};
      bk.batch_id = b;
      bk.max_lev = 2;
      double w_sum = 0.0;
      for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
        const int base = t * (nns_ * nns_ * nns_);
        for (int s = 0; s < nns_ * nns_ * nns_; ++s) {
          const int loc = base + s;
          batch_of_loc[loc] = b;
          const int lev = ires[loc];
          if (lev > steal_max_lev) batch_emptyable[b] = 0;
          bk.max_lev = std::max(bk.max_lev, lev);
          if (lev == 5) ++bk.cnt_lev5;
          else if (lev == 4) ++bk.cnt_lev4;
          else if (lev == 3) ++bk.cnt_lev3;
          bk.max_sub_pp = std::max(bk.max_sub_pp, sub_pp_particles[loc]);
          bk.total_pp += sub_pp_particles[loc];
          w_sum += sub_work_weight[loc];
        }
      }
      batch_total_weight[b] = w_sum;
      bkeys[b] = bk;
    }

    // GPU queue head priority: densest batches (lev=5, lev=4, lev=3) first.
    // Tie-break by batch_id ascending so uniform lev=2 preserves 0..B-1 order.
    std::sort(bkeys.begin(), bkeys.end(),
              [](const BatchSortKey& a, const BatchSortKey& b) {
                if (a.max_lev != b.max_lev) return a.max_lev > b.max_lev;
                if (a.cnt_lev5 != b.cnt_lev5) return a.cnt_lev5 > b.cnt_lev5;
                if (a.cnt_lev4 != b.cnt_lev4) return a.cnt_lev4 > b.cnt_lev4;
                if (a.cnt_lev3 != b.cnt_lev3) return a.cnt_lev3 > b.cnt_lev3;
                if (a.max_lev > 2 && a.max_sub_pp != b.max_sub_pp)
                  return a.max_sub_pp > b.max_sub_pp;
                return a.batch_id < b.batch_id;
              });

    gpu_batch_order.resize(num_batches);
    std::vector<int> batch_rev_rank(num_batches, 0);
    for (int i = 0; i < num_batches; ++i) {
      gpu_batch_order[i] = bkeys[i].batch_id;
      batch_rev_rank[bkeys[i].batch_id] = num_batches - 1 - i;
    }

    // Assign cost tier for each stealable subtile:
    //   Tier 0: inside emptyable batch (max_lev <= steal_max_lev)
    //   Tier 1: ultra-fast lev=2 (sub_pp_particles <= q50_lev2)
    //   Tier 2: medium lev=2 (q50_lev2 < sub_pp_particles <= q80_lev2)
    //   Tier 3: heavy lev=2 (sub_pp_particles > q80_lev2)
    //   Tier 4: lev >= 3 (<= steal_max_lev)
    // Within each tier, reverse GPU batch order (sparsest batch first), then
    // (ires asc, sub_pp_particles asc, loc asc).
    cpu_steal_order.clear();
    cpu_steal_order.reserve(ns3_);
    for (int loc = 0; loc < ns3_; ++loc) {
      if (ires[loc] > steal_max_lev) continue;
      const int b = batch_of_loc[loc];
      uint8_t tier = 4;
      if (batch_emptyable[b]) {
        tier = 0;
      } else if (ires[loc] == 2) {
        if (sub_pp_particles[loc] <= q50_lev2) tier = 1;
        else if (sub_pp_particles[loc] <= q80_lev2) tier = 2;
        else tier = 3;
      } else {
        tier = 4;
      }
      subtile_tier[loc] = tier;
      cpu_steal_order.push_back(loc);
    }
    std::sort(cpu_steal_order.begin(), cpu_steal_order.end(), [&](int la, int lb) {
      if (subtile_tier[la] != subtile_tier[lb])
        return subtile_tier[la] < subtile_tier[lb];
      const int ba = batch_of_loc[la];
      const int bb = batch_of_loc[lb];
      if (batch_rev_rank[ba] != batch_rev_rank[bb])
        return batch_rev_rank[ba] < batch_rev_rank[bb];
      if (ires[la] != ires[lb]) return ires[la] < ires[lb];
      if (sub_pp_particles[la] != sub_pp_particles[lb])
        return sub_pp_particles[la] < sub_pp_particles[lb];
      return la < lb;
    });

    gpu_batches_remaining.store(num_batches, std::memory_order_relaxed);
    gpu_worker_finished.store(false, std::memory_order_relaxed);
    cpu_cursor.store(0, std::memory_order_relaxed);
    pending_stealable.store(static_cast<int>(cpu_steal_order.size()),
                            std::memory_order_relaxed);
    cpu_stolen_phys_particles.store(0, std::memory_order_relaxed);
    cpu_pm3_f2.store(0.0f, std::memory_order_relaxed);
    cpu_pp_f2.store(0.0f, std::memory_order_relaxed);
  }

  int batch_pending_count(const BatchPlan& bp) const {
    int cnt = 0;
    for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
      const int base = t * (nns_ * nns_ * nns_);
      for (int s = 0; s < nns_ * nns_ * nns_; ++s) {
        if (state[base + s].load(std::memory_order_acquire) ==
            static_cast<uint8_t>(SubtileState::PENDING)) {
          ++cnt;
        }
      }
    }
    return cnt;
  }

  void claim_gpu_batch(int b, const BatchPlan& bp, double now_ms,
                       int& out_claimed_cnt, double& out_work_frac,
                       uint8_t* tile_has_gpu_work) {
    out_claimed_cnt = 0;
    double claimed_weight = 0.0;
    for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
      int t_claimed = 0;
      const int base = t * (nns_ * nns_ * nns_);
      for (int s = 0; s < nns_ * nns_ * nns_; ++s) {
        const int loc = base + s;
        uint8_t exp = static_cast<uint8_t>(SubtileState::PENDING);
        if (state[loc].compare_exchange_strong(
                exp, static_cast<uint8_t>(SubtileState::CLAIMED_GPU),
                std::memory_order_acq_rel)) {
          gpu_claim_mask[loc] = 1;
          owner[loc].store(static_cast<uint8_t>(SubtileExecOwner::GPU),
                           std::memory_order_relaxed);
          start_ms[loc] = now_ms;
          ++t_claimed;
          ++out_claimed_cnt;
          claimed_weight += sub_work_weight[loc];
          if (ires[loc] <= steal_max_lev) {
            pending_stealable.fetch_sub(1, std::memory_order_relaxed);
          }
        } else {
          gpu_claim_mask[loc] = 0;
        }
      }
      tile_has_gpu_work[t] = (t_claimed > 0) ? 1 : 0;
    }
    if (out_claimed_cnt == 0) {
      out_work_frac = 0.0;
    } else {
      const double denom = batch_total_weight[b];
      out_work_frac = (denom > 0.0) ? (claimed_weight / denom) : 1.0;
    }
  }

  void mark_gpu_batch_dv_ready(const BatchPlan& bp, double now_ms) {
    for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
      const int base = t * (nns_ * nns_ * nns_);
      for (int s = 0; s < nns_ * nns_ * nns_; ++s) {
        const int loc = base + s;
        if (gpu_claim_mask[loc]) {
          end_ms[loc] = now_ms;
          state[loc].store(static_cast<uint8_t>(SubtileState::GPU_DV_READY),
                           std::memory_order_release);
        }
      }
    }
  }

  void mark_gpu_tile_done(int t) {
    const int base = t * (nns_ * nns_ * nns_);
    for (int s = 0; s < nns_ * nns_ * nns_; ++s) {
      const int loc = base + s;
      if (owner[loc].load(std::memory_order_acquire) ==
          static_cast<uint8_t>(SubtileExecOwner::GPU)) {
        state[loc].store(static_cast<uint8_t>(SubtileState::DONE),
                         std::memory_order_release);
      }
    }
  }

  int should_steal() const {
    if (!steal_enabled) return 0;
    return (pending_stealable.load(std::memory_order_acquire) >=
            steal_min_remain)
               ? 1
               : 0;
  }

  int claim_cpu_subtile(double now_ms, int& out_it_fortran,
                        int& out_itile_fortran) {
    if (!steal_enabled) return 0;
    const size_t n = cpu_steal_order.size();
    while (true) {
      if (gpu_worker_finished.load(std::memory_order_acquire)) return 0;
      const size_t idx = cpu_cursor.fetch_add(1, std::memory_order_relaxed);
      if (idx >= n) return 0;
      const int loc = cpu_steal_order[idx];
      const uint8_t tier = subtile_tier[loc];
      const int rem_b = gpu_batches_remaining.load(std::memory_order_acquire);
      if (tier >= 4 && rem_b < 2) return 0;
      if (tier >= 2 && rem_b < 1) return 0;
      if (state[loc].load(std::memory_order_acquire) !=
          static_cast<uint8_t>(SubtileState::PENDING)) {
        continue;
      }
      uint8_t exp = static_cast<uint8_t>(SubtileState::PENDING);
      if (state[loc].compare_exchange_strong(
              exp, static_cast<uint8_t>(SubtileState::CLAIMED_CPU),
              std::memory_order_acq_rel)) {
        pending_stealable.fetch_sub(1, std::memory_order_relaxed);
        owner[loc].store(static_cast<uint8_t>(SubtileExecOwner::CPU_STEAL),
                         std::memory_order_relaxed);
        start_ms[loc] = now_ms;
        out_it_fortran = loc + 1;
        out_itile_fortran = owner_fortran_0based[loc] + 1;
        return 1;
      }
    }
  }

  void report_cpu_steal(int sub_idx, float f2max_pm3_sub, float f2max_pp_sub,
                        double now_ms) {
    if (static_cast<unsigned>(sub_idx) >= static_cast<unsigned>(ns3_)) {
      std::fprintf(stderr, "report_cpu_steal: invalid sub_idx=%d\n", sub_idx);
      std::abort();
    }
    if (owner[sub_idx].load(std::memory_order_acquire) !=
        static_cast<uint8_t>(SubtileExecOwner::CPU_STEAL)) {
      std::fprintf(stderr, "report_cpu_steal: sub_idx=%d not owned by CPU\n",
                   sub_idx);
      std::abort();
    }
    end_ms[sub_idx] = now_ms;
    atomic_max_float(cpu_pm3_f2, f2max_pm3_sub);
    atomic_max_float(cpu_pp_f2, f2max_pp_sub);
    cpu_stolen_phys_particles.fetch_add(sub_phys_particles[sub_idx],
                                        std::memory_order_relaxed);
    state[sub_idx].store(static_cast<uint8_t>(SubtileState::DONE),
                         std::memory_order_release);
  }

  bool steal_enabled = true;
  int steal_min_remain = 32;
  int steal_max_lev = 3;
  int gpu_throttle_ms = 0;

  // 运行时维度（init 时从 Layout 取得；线程创建前完成）
  int ns3_ = 0, nnt3_ = 0, nns_ = 0, ntt_ = 0, ncb_ = 0, nte_ = 0, nt_ = 0, nnt_ = 0;

  std::unique_ptr<std::atomic<uint8_t>[]> state;
  std::unique_ptr<std::atomic<uint8_t>[]> owner;
  std::vector<uint8_t> gpu_claim_mask;
  std::vector<int> ires;
  std::vector<int> batch_of_loc;
  std::vector<int> tile_of_loc;
  std::vector<int> owner_fortran_0based;
  std::vector<size_t> sub_phys_particles;
  std::vector<size_t> sub_pp_particles;
  std::vector<double> sub_work_weight;
  std::vector<uint8_t> subtile_tier;
  std::vector<double> start_ms;
  std::vector<double> end_ms;

  std::vector<int> gpu_batch_order;
  std::vector<double> batch_total_weight;
  std::vector<int> cpu_steal_order;

  std::atomic<int> gpu_batches_remaining{0};
  std::atomic<bool> gpu_worker_finished{false};
  std::atomic<size_t> cpu_cursor{0};
  std::atomic<int> pending_stealable{0};
  std::atomic<uint64_t> cpu_stolen_phys_particles{0};
  std::atomic<float> cpu_pm3_f2{0.0f};
  std::atomic<float> cpu_pp_f2{0.0f};

 private:
  static void atomic_max_float(std::atomic<float>& target, float val) {
    float cur = target.load(std::memory_order_relaxed);
    while (val > cur && !target.compare_exchange_weak(
                            cur, val, std::memory_order_relaxed)) {
    }
  }
};

}  // namespace cube_gpu
