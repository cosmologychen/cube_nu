// Dedicated GPU-host worker for CUBE2 (CUDA_OVERLAP mode only):
// 3-stream double-buffered parent-tile pipeline + Explicit DMA /
// Zero-Copy transport + lock-free safe tile inline merge + bidirectional
// SubtileWorkPool heterogeneous stealing.

#include "cube_gpu_dims.hpp"
#include "gpu_budget.hpp"
#include "subtile_work_pool.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>
#include <memory>
#include <thread>
#include <vector>

extern "C" {
int c_pm3_run_batch(const cube_gpu::BatchExecContext* ctx, const int* ratio_sf,
                    const int* rhoc_raw, const int64_t* idx_b_r_raw,
                    const float* const tf3[7], float mass, float a_mid,
                    float dt, double* pt_sum_out, double* pack_sec_out,
                    int* sub_batches_out);
int c_pp_run_batch(const cube_gpu::BatchExecContext* ctx, const int* ratio_sf,
                   const float* apm3, const int* rhoc_raw,
                   const int64_t* idx_b_r_raw, float mass_p_cdm, float a_mid,
                   float dt, double* pt_sum_out, double* pack_sec_out,
                   int* sub_chunks_out);
}

namespace {

using Clock = std::chrono::steady_clock;

double elapsed_sec(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double>(b - a).count();
}

double elapsed_ms(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double, std::milli>(b - a).count();
}

struct BatchTrace {
  int batch_id = 0;
  int slot_id = 0;
  int tile_begin = 0;
  int tile_end = 0;
  size_t n_buf = 0;
  size_t n_phys = 0;
  double h2d_s_ms = 0.0;
  double h2d_e_ms = 0.0;
  double pm3_s_ms = 0.0;
  double pm3_e_ms = 0.0;
  double pp_s_ms = 0.0;
  double pp_e_ms = 0.0;
  double d2h_s_ms = 0.0;
  double d2h_e_ms = 0.0;
  double ready_ms = 0.0;
};

struct alignas(64) TileDiagSlot {
  float vmax[3] = {0.0f, 0.0f, 0.0f};
  int omp_team = 0;
  double pm2_s_ms = 0.0;
  double pm2_e_ms = 0.0;
  double merge_s_ms = 0.0;
  double merge_e_ms = 0.0;
  uint8_t merged_in_pm2 = 0;
};

struct Work {
  std::thread thread;
  int istep = 0;
  uint64_t kick_gen = 0;
  int refresh_greens = 0;
  bool profile = false;
  int do_pp = 1;
  bool check_team = false;
  const int* rhoc = nullptr;
  const float* vfield = nullptr;
  float sigma_vi_merge = 0.0f;
  Clock::time_point kick_origin{};

  cube_gpu::GpuMemoryPlan plan;
  cube_gpu::SubtileWorkPool pool;
  std::atomic<bool> pool_ready{false};
  const float* h_dv_pool = nullptr;

  std::unique_ptr<std::atomic<uint8_t>[]> gpu_dv_ready;
  std::unique_ptr<std::atomic<uint8_t>[]> tile_merged;
  std::vector<uint8_t> tile_has_gpu_work;
  std::vector<TileDiagSlot> tile_diag;

  float pm3_f2 = 0.0f;
  float pp_f2 = 0.0f;
  double pm3_sec = 0.0;
  double pp_sec = 0.0;
  double pm3_particles = 0.0;
  double pp_particles = 0.0;
  int skipped_batches = 0;

  double diag_sched_sec = 0.0;
  double diag_pm3_pack_sec = 0.0;
  double diag_pp_pack_sec = 0.0;
  double diag_h2d_ev_sec = 0.0;
  double diag_d2h_ev_sec = 0.0;
  double diag_wait_sec = 0.0;
  int diag_pm3_sub_batches = 0;
  int diag_pp_sub_chunks = 0;
  double diag_worker_begin_s = 0.0;
  double diag_plan_ready_s = 0.0;
  double diag_all_sub_s = 0.0;
  double diag_last_d2h_s = 0.0;
  double diag_worker_end_s = 0.0;
  double diag_engine_alloc_mib = 0.0;
  double diag_vram_free_after_mib = 0.0;
  std::vector<BatchTrace> batch_traces;
};

static std::atomic<uint64_t> g_kick_gen_counter{0};

}  // namespace

extern "C" void* cube_overlap_gpu_start(
    const int* ires, const int* ixyz3, const int* ratio_sf, const float* apm3,
    int* rhoc, int64_t* idx_b_r, int16_t* xp, const float* tf3_2,
    const float* tf3_4, const float* tf3_6, const float* tf3_8, float mass_pm3,
    float mass_pp, float a_mid, float dt, int istep,
    const cube_gpu::Layout* layout, int do_pp, const float* vfield_arg,
    int has_vfield, float sigma_vi_merge, int refresh_greens) {
  if (layout) cube_gpu_set_layout(layout);
  const cube_gpu::Layout& L = cube_gpu::gpu_layout();
  auto w = std::make_unique<Work>();
  Work* raw = w.get();
  raw->istep = istep;
  raw->kick_gen = g_kick_gen_counter.fetch_add(1, std::memory_order_relaxed) + 1ULL;
  raw->refresh_greens = refresh_greens;
  raw->do_pp = do_pp;
  raw->rhoc = rhoc;
  raw->vfield = (has_vfield != 0) ? vfield_arg : nullptr;
  raw->sigma_vi_merge = sigma_vi_merge;

  const char* diag_env = std::getenv("CUBE_DIAGNOSTICS");
  raw->profile = diag_env && diag_env[0] == '1' && diag_env[1] == '\0';
  const char* bench_env = std::getenv("CUBE_BENCH_VALIDATE");
  raw->check_team = bench_env && bench_env[0] == '1' && bench_env[1] == '\0';
  const int nnt3 = static_cast<int>(L.nnt3);
  const int ns3 = static_cast<int>(L.ns3);
  raw->gpu_dv_ready.reset(new std::atomic<uint8_t>[static_cast<size_t>(nnt3)]);
  raw->tile_merged.reset(new std::atomic<uint8_t>[static_cast<size_t>(nnt3)]);
  raw->tile_has_gpu_work.assign(nnt3, 1);
  raw->tile_diag.assign(nnt3, TileDiagSlot{});
  for (int t = 0; t < nnt3; ++t) {
    raw->gpu_dv_ready[t].store(0, std::memory_order_relaxed);
    raw->tile_merged[t].store(0, std::memory_order_relaxed);
    raw->tile_has_gpu_work[t] = 1;
  }
  raw->kick_origin = Clock::now();

  w->thread = std::thread([=]() {
    const Clock::time_point worker_begin = Clock::now();
    raw->diag_worker_begin_s = elapsed_sec(raw->kick_origin, worker_begin);

    c_select_gpu_for_image();

    const int (*xyz)[6] = reinterpret_cast<const int (*)[6]>(ixyz3);
    std::vector<int> ires_by_loc(static_cast<size_t>(ns3), 0);
    std::vector<int> subtile_owner(static_cast<size_t>(ns3), 0);
    int max_lev = 2;

    const Clock::time_point sched_t0 = Clock::now();
    cube_gpu::build_location_tables(ires, xyz, ires_by_loc.data(),
                                    subtile_owner.data(), max_lev);
    cube_gpu::build_gpu_memory_plan(
        rhoc, idx_b_r, ires_by_loc.data(), max_lev, ratio_sf,
        cube_gpu::GpuTransportBackend::is_zerocopy(), raw->plan);
    raw->pool.init(raw->plan, ires_by_loc.data(), subtile_owner.data(), rhoc,
                   ratio_sf);
    raw->pool_ready.store(true, std::memory_order_release);
    const Clock::time_point sched_t1 = Clock::now();
    raw->diag_sched_sec = elapsed_sec(sched_t0, sched_t1);

    cube_gpu::GpuRuntimeState* st = c_get_gpu_runtime_state();
    st->transport.init_kick(xp, raw->plan.total_n_buf, raw->plan.total_n_phys,
                            cube_gpu::compute_np_image_max_safe());
    c_ensure_gpu_scratch_and_slots(raw->plan.scratch_bytes,
                                   raw->plan.max_batch_n_buf,
                                   raw->plan.max_batch_n_phys,
                                   raw->plan.budget_bytes);
    raw->h_dv_pool = st->transport.host_delta_pool();
    raw->diag_plan_ready_s = elapsed_sec(raw->kick_origin, Clock::now());

    const int num_batches = static_cast<int>(raw->plan.batches.size());
    const float* const tf3[7] = {nullptr, nullptr, tf3_2, tf3_4,
                                 tf3_6,   tf3_8,   nullptr};

    std::vector<cudaEvent_t> ev_pm3_s(num_batches), ev_pm3_e(num_batches),
        ev_pp_e(num_batches);
    std::vector<cudaEvent_t> ev_h2d_s, ev_h2d_e, ev_d2h_s, ev_d2h_e;
    cudaEvent_t ev_origin = nullptr;
    double gpu_origin_host_ms = 0.0;

    for (int b = 0; b < num_batches; ++b) {
      CUBE_CUDA_CHECK(cudaEventCreate(&ev_pm3_s[b]));
      CUBE_CUDA_CHECK(cudaEventCreate(&ev_pm3_e[b]));
      CUBE_CUDA_CHECK(cudaEventCreate(&ev_pp_e[b]));
    }
    if (raw->profile) {
      raw->batch_traces.clear();
      raw->batch_traces.reserve(num_batches);
      ev_h2d_s.resize(num_batches);
      ev_h2d_e.resize(num_batches);
      ev_d2h_s.resize(num_batches);
      ev_d2h_e.resize(num_batches);
      CUBE_CUDA_CHECK(cudaEventCreate(&ev_origin));
      for (int b = 0; b < num_batches; ++b) {
        CUBE_CUDA_CHECK(cudaEventCreate(&ev_h2d_s[b]));
        CUBE_CUDA_CHECK(cudaEventCreate(&ev_h2d_e[b]));
        CUBE_CUDA_CHECK(cudaEventCreate(&ev_d2h_s[b]));
        CUBE_CUDA_CHECK(cudaEventCreate(&ev_d2h_e[b]));
      }
      CUBE_CUDA_CHECK(cudaEventRecord(ev_origin, st->s_h2d));
      CUBE_CUDA_CHECK(cudaEventSynchronize(ev_origin));
      gpu_origin_host_ms = elapsed_ms(raw->kick_origin, Clock::now());
    }

    double pm3_gpu_ms = 0.0, pp_gpu_ms = 0.0;

    auto wait_and_mark_ready = [&](int b, int s, int extra_sleep_ms,
                                   double work_frac) {
      const cube_gpu::BatchPlan& bp = raw->plan.batches[b];
      const Clock::time_point w0 = Clock::now();
      CUBE_CUDA_CHECK(
          cudaEventSynchronize(st->transport.output_ready_event(s)));
      if (extra_sleep_ms > 0 && work_frac > 0.0) {
        const long ms =
            std::lround(static_cast<double>(extra_sleep_ms) * work_frac);
        if (ms > 0) {
          std::this_thread::sleep_for(std::chrono::milliseconds(ms));
        }
      }
      const Clock::time_point w1 = Clock::now();
      raw->diag_wait_sec += elapsed_sec(w0, w1);
      const double ready_ms = elapsed_ms(raw->kick_origin, w1);

      raw->pool.mark_gpu_batch_dv_ready(bp, ready_ms);
      // Publish tile completion after tile_has_gpu_work[] is set.
      for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
        raw->gpu_dv_ready[t].store(1, std::memory_order_release);
      }

      raw->pm3_f2 = std::max(raw->pm3_f2, st->h_f2_slots[s * 2 + 0]);
      raw->pp_f2 = std::max(raw->pp_f2, st->h_f2_slots[s * 2 + 1]);

      float dt_pm3 = 0.0f, dt_pp = 0.0f;
      CUBE_CUDA_CHECK(cudaEventElapsedTime(&dt_pm3, ev_pm3_s[b], ev_pm3_e[b]));
      if (raw->do_pp) {
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&dt_pp, ev_pm3_e[b], ev_pp_e[b]));
      }
      pm3_gpu_ms += dt_pm3;
      pp_gpu_ms += dt_pp;

      if (raw->profile) {
        CUBE_CUDA_CHECK(cudaEventSynchronize(ev_h2d_e[b]));
        CUBE_CUDA_CHECK(cudaEventSynchronize(ev_d2h_e[b]));
        BatchTrace tr{};
        tr.batch_id = b;
        tr.slot_id = s;
        tr.tile_begin = bp.tile_begin;
        tr.tile_end = bp.tile_end;
        tr.n_buf = bp.n_buf;
        tr.n_phys = bp.n_phys;
        float t1 = 0.f, t2 = 0.f, t3 = 0.f, t4 = 0.f, t5 = 0.f, t6 = 0.f,
              t7 = 0.f;
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&t1, ev_origin, ev_h2d_s[b]));
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&t2, ev_origin, ev_h2d_e[b]));
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&t3, ev_origin, ev_pm3_s[b]));
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&t4, ev_origin, ev_pm3_e[b]));
        if (raw->do_pp) {
          CUBE_CUDA_CHECK(cudaEventElapsedTime(&t5, ev_origin, ev_pp_e[b]));
        } else {
          t5 = t4;
        }
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&t6, ev_origin, ev_d2h_s[b]));
        CUBE_CUDA_CHECK(cudaEventElapsedTime(&t7, ev_origin, ev_d2h_e[b]));
        tr.h2d_s_ms = gpu_origin_host_ms + t1;
        tr.h2d_e_ms = gpu_origin_host_ms + t2;
        tr.pm3_s_ms = gpu_origin_host_ms + t3;
        tr.pm3_e_ms = gpu_origin_host_ms + t4;
        tr.pp_s_ms = tr.pm3_e_ms;
        tr.pp_e_ms = gpu_origin_host_ms + t5;
        tr.d2h_s_ms = gpu_origin_host_ms + t6;
        tr.d2h_e_ms = gpu_origin_host_ms + t7;
        tr.ready_ms = ready_ms;
        raw->diag_h2d_ev_sec += (tr.h2d_e_ms - tr.h2d_s_ms) / 1000.0;
        raw->diag_d2h_ev_sec += (tr.d2h_e_ms - tr.d2h_s_ms) / 1000.0;
        raw->batch_traces.push_back(tr);
      }
    };

    struct SubmittedBatch {
      int batch_id;
      int slot_id;
    };
    std::vector<SubmittedBatch> submitted;
    submitted.reserve(num_batches);
    size_t next_wait_idx = 0;
    const int throttle_ms = raw->pool.gpu_throttle_ms;

    for (int exec_idx = 0; exec_idx < num_batches; ++exec_idx) {
      const int b = raw->pool.gpu_batch_order[exec_idx];
      const cube_gpu::BatchPlan& bp = raw->plan.batches[b];
      raw->pool.gpu_batches_remaining.store(num_batches - 1 - exec_idx,
                                            std::memory_order_release);

      if (raw->pool.batch_pending_count(bp) == 0) {
        ++raw->skipped_batches;
        for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
          raw->tile_has_gpu_work[t] = 0;
          raw->gpu_dv_ready[t].store(1, std::memory_order_release);
        }
        if (raw->profile) {
          const double now_ms = elapsed_ms(raw->kick_origin, Clock::now());
          BatchTrace tr{};
          tr.batch_id = b;
          tr.slot_id = -1;
          tr.tile_begin = bp.tile_begin;
          tr.tile_end = bp.tile_end;
          tr.h2d_s_ms = tr.h2d_e_ms = tr.pm3_s_ms = tr.pm3_e_ms = tr.pp_s_ms =
              tr.pp_e_ms = tr.d2h_s_ms = tr.d2h_e_ms = tr.ready_ms = now_ms;
          raw->batch_traces.push_back(tr);
        }
        continue;
      }

      int claimed_cnt = 0;
      double work_frac = 0.0;
      const double claim_ms = elapsed_ms(raw->kick_origin, Clock::now());
      raw->pool.claim_gpu_batch(b, bp, claim_ms, claimed_cnt, work_frac,
                                raw->tile_has_gpu_work.data());
      if (claimed_cnt == 0) {
        ++raw->skipped_batches;
        for (int t = bp.tile_begin; t < bp.tile_end; ++t) {
          raw->tile_has_gpu_work[t] = 0;
          raw->gpu_dv_ready[t].store(1, std::memory_order_release);
        }
        if (raw->profile) {
          const double now_ms = elapsed_ms(raw->kick_origin, Clock::now());
          BatchTrace tr{};
          tr.batch_id = b;
          tr.slot_id = -1;
          tr.tile_begin = bp.tile_begin;
          tr.tile_end = bp.tile_end;
          tr.h2d_s_ms = tr.h2d_e_ms = tr.pm3_s_ms = tr.pm3_e_ms = tr.pp_s_ms =
              tr.pp_e_ms = tr.d2h_s_ms = tr.d2h_e_ms = tr.ready_ms = now_ms;
          raw->batch_traces.push_back(tr);
        }
        continue;
      }

      if (throttle_ms == 0 && (submitted.size() - next_wait_idx) >= 2) {
        const SubmittedBatch& prev = submitted[next_wait_idx++];
        wait_and_mark_ready(prev.batch_id, prev.slot_id, 0, 0.0);
      }

      const int s = static_cast<int>(submitted.size()) & 1;
      cube_gpu::BatchSliceDesc desc{};
      desc.batch_id = b;
      desc.slot_id = s;
      desc.tile_begin = bp.tile_begin;
      desc.tile_end = bp.tile_end;
      desc.xp_begin_idx = bp.xp_begin;
      desc.dv_begin_idx = bp.dv_begin;
      desc.n_buf = bp.n_buf;
      desc.n_phys = bp.n_phys;
      desc.host_xp_ptr = xp + bp.xp_begin * 3ULL;

      if (raw->profile) CUBE_CUDA_CHECK(cudaEventRecord(ev_h2d_s[b], st->s_h2d));
      cube_gpu::ParticleReadView xp_view =
          st->transport.acquire_batch_input(desc, st->s_h2d);
      if (raw->profile) CUBE_CUDA_CHECK(cudaEventRecord(ev_h2d_e[b], st->s_h2d));

      cube_gpu::VelocityDeltaWriteView dv_view =
          st->transport.get_batch_output_ptr(desc, st->s_comp);
      CUBE_CUDA_CHECK(cudaMemsetAsync(st->d_f2_slots + s * 2, 0,
                                      2 * sizeof(float), st->s_comp));

      cube_gpu::BatchExecContext ctx{};
      ctx.batch_id = b;
      ctx.slot_id = s;
      ctx.tile_begin = bp.tile_begin;
      ctx.tile_end = bp.tile_end;
      ctx.xp_begin_idx = bp.xp_begin;
      ctx.dv_begin_idx = bp.dv_begin;
      ctx.n_buf = bp.n_buf;
      ctx.n_phys = bp.n_phys;
      ctx.xp_view = xp_view;
      ctx.dv_view = dv_view;
      ctx.d_scratch = st->d_scratch;
      ctx.d_scratch_bytes = raw->plan.scratch_bytes;
      ctx.compute_stream = st->s_comp;
      ctx.nb_max = raw->plan.nb_max;
      ctx.tiles = raw->plan.tiles.data();
      ctx.rows = raw->plan.rows.data();
      ctx.ires_by_loc = ires_by_loc.data();
      ctx.subtile_owner = subtile_owner.data();
      ctx.subtile_mask = raw->pool.gpu_claim_mask.data();
      ctx.kick_gen = raw->kick_gen;
      ctx.refresh_greens = raw->refresh_greens;

      CUBE_CUDA_CHECK(cudaEventRecord(ev_pm3_s[b], st->s_comp));
      ctx.d_f2_out = st->d_f2_slots + s * 2 + 0;
      c_pm3_run_batch(&ctx, ratio_sf, rhoc, idx_b_r, tf3, mass_pm3, a_mid, dt,
                      &raw->pm3_particles, &raw->diag_pm3_pack_sec,
                      &raw->diag_pm3_sub_batches);
      CUBE_CUDA_CHECK(cudaEventRecord(ev_pm3_e[b], st->s_comp));

      if (raw->do_pp) {
        ctx.d_f2_out = st->d_f2_slots + s * 2 + 1;
        c_pp_run_batch(&ctx, ratio_sf, apm3, rhoc, idx_b_r, mass_pp, a_mid, dt,
                       &raw->pp_particles, &raw->diag_pp_pack_sec,
                       &raw->diag_pp_sub_chunks);
        CUBE_CUDA_CHECK(cudaEventRecord(ev_pp_e[b], st->s_comp));
      }

      if (raw->profile) CUBE_CUDA_CHECK(cudaEventRecord(ev_d2h_s[b], st->s_d2h));
      st->transport.release_batch_output(desc, st->s_comp, st->s_d2h,
                                         st->d_f2_slots + s * 2,
                                         st->h_f2_slots + s * 2, 2);
      if (raw->profile) CUBE_CUDA_CHECK(cudaEventRecord(ev_d2h_e[b], st->s_d2h));

      submitted.push_back({b, s});
      if (throttle_ms > 0) {
        next_wait_idx = submitted.size();
        wait_and_mark_ready(b, s, throttle_ms, work_frac);
      }
    }

    raw->diag_all_sub_s = elapsed_sec(raw->kick_origin, Clock::now());

    if (throttle_ms == 0) {
      while (next_wait_idx < submitted.size()) {
        const SubmittedBatch& prev = submitted[next_wait_idx++];
        wait_and_mark_ready(prev.batch_id, prev.slot_id, 0, 0.0);
      }
    }

    raw->diag_last_d2h_s = elapsed_sec(raw->kick_origin, Clock::now());
    raw->pool.gpu_worker_finished.store(true, std::memory_order_release);
    raw->pm3_sec = pm3_gpu_ms / 1000.0 + raw->diag_pm3_pack_sec;
    raw->pp_sec = pp_gpu_ms / 1000.0 + raw->diag_pp_pack_sec;

    for (int b = 0; b < num_batches; ++b) {
      CUBE_CUDA_CHECK(cudaEventDestroy(ev_pm3_s[b]));
      CUBE_CUDA_CHECK(cudaEventDestroy(ev_pm3_e[b]));
      CUBE_CUDA_CHECK(cudaEventDestroy(ev_pp_e[b]));
    }
    if (raw->profile) {
      CUBE_CUDA_CHECK(cudaEventDestroy(ev_origin));
      for (int b = 0; b < num_batches; ++b) {
        CUBE_CUDA_CHECK(cudaEventDestroy(ev_h2d_s[b]));
        CUBE_CUDA_CHECK(cudaEventDestroy(ev_h2d_e[b]));
        CUBE_CUDA_CHECK(cudaEventDestroy(ev_d2h_s[b]));
        CUBE_CUDA_CHECK(cudaEventDestroy(ev_d2h_e[b]));
      }
      size_t free_after = 0, total_after = 0;
      CUBE_CUDA_CHECK(cudaMemGetInfo(&free_after, &total_after));
      const size_t held_after =
          c_pm3_greens_device_bytes() + st->d_scratch_cap +
          st->transport.device_slot_bytes() + 4ULL * sizeof(float);
      raw->diag_engine_alloc_mib = held_after / (1024.0 * 1024.0);
      raw->diag_vram_free_after_mib = free_after / (1024.0 * 1024.0);
    }
    raw->diag_worker_end_s = elapsed_sec(raw->kick_origin, Clock::now());
  });

  return w.release();
}

extern "C" int cube_overlap_should_steal(void* opaque) {
  if (!opaque) return 0;
  Work* w = static_cast<Work*>(opaque);
  if (!w->pool_ready.load(std::memory_order_acquire)) return 0;
  return w->pool.should_steal();
}

extern "C" int cube_overlap_claim_cpu_subtile(void* opaque, int* it_fortran,
                                              int* itile_fortran) {
  if (!opaque || !it_fortran || !itile_fortran) return 0;
  Work* w = static_cast<Work*>(opaque);
  const double now_ms = elapsed_ms(w->kick_origin, Clock::now());
  int out_it = 0, out_itile = 0;
  const int ok = w->pool.claim_cpu_subtile(now_ms, out_it, out_itile);
  *it_fortran = out_it;
  *itile_fortran = out_itile;
  return ok;
}

extern "C" void cube_overlap_report_cpu_steal(void* opaque, int sub_idx,
                                              float f2max_pm3_sub,
                                              float f2max_pp_sub) {
  if (!opaque) return;
  Work* w = static_cast<Work*>(opaque);
  const double now_ms = elapsed_ms(w->kick_origin, Clock::now());
  w->pool.report_cpu_steal(sub_idx, f2max_pm3_sub, f2max_pp_sub, now_ms);
}

extern "C" void cube_overlap_try_merge_tile(void* opaque, int itile, int iteam,
                                            void* vp, double pm2_start_sec,
                                            double pm2_end_sec) {
  const cube_gpu::Layout& L = cube_gpu::gpu_layout();
  const int nnt3 = static_cast<int>(L.nnt3);
  if (!opaque) return;
  Work* w = static_cast<Work*>(opaque);
  const int t = itile - 1;
  if (static_cast<unsigned>(t) >= static_cast<unsigned>(nnt3)) return;

  if (w->profile) {
    w->tile_diag[t].omp_team = iteam;
    w->tile_diag[t].pm2_s_ms = pm2_start_sec * 1000.0;
    w->tile_diag[t].pm2_e_ms = pm2_end_sec * 1000.0;
  }

  if (w->gpu_dv_ready[t].load(std::memory_order_acquire) == 0) {
    return;
  }

  uint8_t expected = 0;
  if (!w->tile_merged[t].compare_exchange_strong(expected, 1,
                                                std::memory_order_acq_rel)) {
    return;
  }

  const Clock::time_point m0 = w->profile ? Clock::now() : Clock::time_point{};
  if (w->tile_has_gpu_work[t]) {
    cube_gpu::merge_tile_to_vp_any(
        t, w->plan.tiles[t],
        &w->plan.rows[static_cast<size_t>(t) * static_cast<int>(L.nt) * static_cast<int>(L.nt)],
        w->rhoc, w->h_dv_pool, vp, w->vfield, w->sigma_vi_merge,
        w->tile_diag[t].vmax);
    w->pool.mark_gpu_tile_done(t);
  } else {
    cube_gpu::compute_tile_vmax_any(
        w->plan.tiles[t],
        &w->plan.rows[static_cast<size_t>(t) * static_cast<int>(L.nt) * static_cast<int>(L.nt)],
        w->rhoc, vp, w->vfield, w->sigma_vi_merge, w->tile_diag[t].vmax);
  }
  w->tile_diag[t].merged_in_pm2 = 1;
  if (w->profile) {
    const Clock::time_point m1 = Clock::now();
    w->tile_diag[t].merge_s_ms = elapsed_ms(w->kick_origin, m0);
    w->tile_diag[t].merge_e_ms = elapsed_ms(w->kick_origin, m1);
  }
}

extern "C" void cube_overlap_gpu_finish(void* opaque, void* vp, float* pm3_f2,
                                        float* pp_f2, float vmax[3],
                                        double* pm3_sec, double* pp_sec,
                                        double* merge_sec, double* pm3_particles,
                                        double* pp_particles,
                                        double* pp_team_seconds,
                                        double* wait_sec) {
  const cube_gpu::Layout& L = cube_gpu::gpu_layout();
  const int nnt3 = static_cast<int>(L.nnt3);
  const int ns3 = static_cast<int>(L.ns3);
  if (!opaque) {
    std::fprintf(stderr, "cube_overlap_gpu_finish: null handle\n");
    std::abort();
  }
  std::unique_ptr<Work> w(static_cast<Work*>(opaque));
  const Clock::time_point t0 = Clock::now();
  w->thread.join();
  const Clock::time_point t1 = Clock::now();

  std::vector<int> rem_merge_tiles;
  std::vector<int> rem_vmax_tiles;
  rem_merge_tiles.reserve(static_cast<size_t>(nnt3));
  rem_vmax_tiles.reserve(static_cast<size_t>(nnt3));
  int pm2_merged_tiles = 0;
  for (int t = 0; t < nnt3; ++t) {
    if (w->tile_merged[t].load(std::memory_order_acquire) == 0) {
      if (w->tile_has_gpu_work[t]) {
        rem_merge_tiles.push_back(t);
      } else {
        rem_vmax_tiles.push_back(t);
      }
    } else {
      ++pm2_merged_tiles;
    }
  }

  const Clock::time_point m0 = Clock::now();
  if (!rem_merge_tiles.empty()) {
    std::vector<float> rem_vmax(rem_merge_tiles.size() * 3ULL, 0.0f);
    c_merge_tiles_mt(rem_merge_tiles.data(),
                     static_cast<int>(rem_merge_tiles.size()),
                     w->plan.tiles.data(), w->plan.rows.data(), w->rhoc,
                     w->h_dv_pool, vp, w->vfield, w->sigma_vi_merge,
                     rem_vmax.data());
    const double ms_beg = w->profile ? elapsed_ms(w->kick_origin, m0) : 0.0;
    const double ms_end =
        w->profile ? elapsed_ms(w->kick_origin, Clock::now()) : 0.0;
    for (size_t i = 0; i < rem_merge_tiles.size(); ++i) {
      const int t = rem_merge_tiles[i];
      w->tile_diag[t].vmax[0] = rem_vmax[i * 3 + 0];
      w->tile_diag[t].vmax[1] = rem_vmax[i * 3 + 1];
      w->tile_diag[t].vmax[2] = rem_vmax[i * 3 + 2];
      w->tile_diag[t].merge_s_ms = ms_beg;
      w->tile_diag[t].merge_e_ms = ms_end;
      w->tile_diag[t].merged_in_pm2 = 0;
      w->pool.mark_gpu_tile_done(t);
      w->tile_merged[t].store(1, std::memory_order_relaxed);
    }
  }
  if (!rem_vmax_tiles.empty()) {
    std::vector<float> rem_vmax(rem_vmax_tiles.size() * 3ULL, 0.0f);
    c_compute_tiles_vmax_mt(rem_vmax_tiles.data(),
                            static_cast<int>(rem_vmax_tiles.size()),
                            w->plan.tiles.data(), w->plan.rows.data(), w->rhoc,
                            vp, w->vfield, w->sigma_vi_merge, rem_vmax.data());
    const double ms_beg = w->profile ? elapsed_ms(w->kick_origin, m0) : 0.0;
    const double ms_end =
        w->profile ? elapsed_ms(w->kick_origin, Clock::now()) : 0.0;
    for (size_t i = 0; i < rem_vmax_tiles.size(); ++i) {
      const int t = rem_vmax_tiles[i];
      w->tile_diag[t].vmax[0] = rem_vmax[i * 3 + 0];
      w->tile_diag[t].vmax[1] = rem_vmax[i * 3 + 1];
      w->tile_diag[t].vmax[2] = rem_vmax[i * 3 + 2];
      w->tile_diag[t].merge_s_ms = ms_beg;
      w->tile_diag[t].merge_e_ms = ms_end;
      w->tile_diag[t].merged_in_pm2 = 0;
      w->tile_merged[t].store(1, std::memory_order_relaxed);
    }
  }
  const Clock::time_point t2 = Clock::now();

  int gpu_done = 0;
  int cpu_stolen = 0;
  int gpu_lev[7] = {0};
  int cpu_lev[7] = {0};
  for (int loc = 0; loc < ns3; ++loc) {
    const uint8_t st_val = w->pool.state[loc].load(std::memory_order_acquire);
    const uint8_t own_val = w->pool.owner[loc].load(std::memory_order_acquire);
    const int lev = w->pool.ires[loc];
    if (st_val != static_cast<uint8_t>(cube_gpu::SubtileState::DONE) ||
        (own_val != static_cast<uint8_t>(cube_gpu::SubtileExecOwner::GPU) &&
         own_val !=
             static_cast<uint8_t>(cube_gpu::SubtileExecOwner::CPU_STEAL))) {
      std::fprintf(
          stderr,
          "CUBE GPU overlap subtile state error at loc=%d: state=%u owner=%u iapm=%d\n",
          loc, static_cast<unsigned>(st_val), static_cast<unsigned>(own_val),
          lev);
      std::abort();
    }
    if (own_val == static_cast<uint8_t>(cube_gpu::SubtileExecOwner::GPU)) {
      ++gpu_done;
      ++gpu_lev[lev];
    } else {
      ++cpu_stolen;
      ++cpu_lev[lev];
    }
  }
  if (gpu_done + cpu_stolen != ns3) {
    std::fprintf(stderr, "CUBE GPU overlap conservation failure: %d + %d != %d\n",
                 gpu_done, cpu_stolen, ns3);
    std::abort();
  }

  vmax[0] = 0.0f;
  vmax[1] = 0.0f;
  vmax[2] = 0.0f;
  for (int t = 0; t < nnt3; ++t) {
    vmax[0] = std::max(vmax[0], w->tile_diag[t].vmax[0]);
    vmax[1] = std::max(vmax[1], w->tile_diag[t].vmax[1]);
    vmax[2] = std::max(vmax[2], w->tile_diag[t].vmax[2]);
  }

  w->pm3_f2 =
      std::max(w->pm3_f2, w->pool.cpu_pm3_f2.load(std::memory_order_acquire));
  w->pp_f2 =
      std::max(w->pp_f2, w->pool.cpu_pp_f2.load(std::memory_order_acquire));
  const double stolen_pts = static_cast<double>(
      w->pool.cpu_stolen_phys_particles.load(std::memory_order_acquire));

  *pm3_f2 = w->pm3_f2;
  *pp_f2 = w->pp_f2;
  *pm3_sec = w->pm3_sec;
  *pp_sec = w->pp_sec;
  *merge_sec = elapsed_sec(t1, t2);
  *pm3_particles = w->pm3_particles + stolen_pts;
  *pp_particles = w->pp_particles + stolen_pts;
  *pp_team_seconds = w->pp_sec;
  *wait_sec = elapsed_sec(t0, t1);

  if (w->check_team) {
    std::printf("CUBE_PP_TEAM %d\n", 1);
  }
  if (w->profile) {
    const double pm3_comp_s = std::max(0.0, w->pm3_sec - w->diag_pm3_pack_sec);
    const double pp_comp_s = std::max(0.0, w->pp_sec - w->diag_pp_pack_sec);
    std::printf("CUBE_PM3 %.9f %.9f %.9f %.9f %.9f %.9f %.9f %.9f %.9f\n",
                w->diag_sched_sec, w->diag_pm3_pack_sec, 0.0,
                w->diag_h2d_ev_sec, pm3_comp_s, 0.0, w->diag_h2d_ev_sec,
                w->diag_d2h_ev_sec, 0.0);
    std::printf("CUBE_PP %.9f %.9f %.9f %.9f %.9f %.9f %.9f %.9f\n",
                w->diag_pp_pack_sec, w->diag_h2d_ev_sec, pp_comp_s,
                w->diag_wait_sec, 0.0, w->diag_d2h_ev_sec, w->diag_d2h_ev_sec,
                *merge_sec);
    std::printf("CUBE_WORKER %.9f %.9f %.9f %.9f %.9f\n",
                w->diag_worker_begin_s, w->diag_plan_ready_s,
                w->diag_all_sub_s, w->diag_last_d2h_s, w->diag_worker_end_s);

    const char* mode_str =
        cube_gpu::GpuTransportBackend::is_zerocopy() ? "zerocopy" : "dma";
    const double limit_mib =
        (w->plan.limit_bytes == SIZE_MAX)
            ? -1.0
            : w->plan.limit_bytes / (1024.0 * 1024.0);
    std::printf(
        "CUBE_GPU_BUDGET %d %s %.2f %.2f %.2f %.2f %.2f %.2f %.2f %.2f %zu "
        "%zu %zu %.2f %.2f %d %d %d %d %d %d\n",
        w->istep, mode_str, limit_mib,
        w->plan.free_bytes / (1024.0 * 1024.0),
        w->plan.avail_bytes / (1024.0 * 1024.0),
        w->plan.budget_bytes / (1024.0 * 1024.0),
        w->plan.fixed_bytes / (1024.0 * 1024.0),
        w->plan.scratch_bytes / (1024.0 * 1024.0),
        w->plan.slot_cap_bytes / (1024.0 * 1024.0),
        w->plan.chunk_cap_bytes / (1024.0 * 1024.0),
        w->plan.batches.size(), w->plan.total_n_buf, w->plan.total_n_phys,
        w->diag_engine_alloc_mib, w->diag_vram_free_after_mib,
        w->plan.nb_max[2], w->plan.nb_max[3], w->plan.nb_max[4],
        w->plan.nb_max[5], w->diag_pm3_sub_batches, w->diag_pp_sub_chunks);

    for (const BatchTrace& tr : w->batch_traces) {
      std::printf(
          "CUBE_TRACE_BATCH %d %d %d %d %d %zu %zu %.4f %.4f %.4f %.4f %.4f "
          "%.4f %.4f %.4f %.4f\n",
          w->istep, tr.batch_id, tr.slot_id, tr.tile_begin, tr.tile_end,
          tr.n_buf, tr.n_phys, tr.h2d_s_ms, tr.h2d_e_ms, tr.pm3_s_ms,
          tr.pm3_e_ms, tr.pp_s_ms, tr.pp_e_ms, tr.d2h_s_ms, tr.d2h_e_ms,
          tr.ready_ms);
    }

    double inline_merge_sum_ms = 0.0;
    for (int t = 0; t < nnt3; ++t) {
      const TileDiagSlot& td = w->tile_diag[t];
      if (td.merged_in_pm2) {
        inline_merge_sum_ms += (td.merge_e_ms - td.merge_s_ms);
      }
      std::printf(
          "CUBE_TRACE_TILE %d %d %d %.4f %.4f %.4f %.4f %u %zu\n",
          w->istep, t, td.omp_team, td.pm2_s_ms, td.pm2_e_ms, td.merge_s_ms,
          td.merge_e_ms, static_cast<unsigned>(td.merged_in_pm2),
          w->plan.tiles[t].n_phys);
    }
    const size_t tail_total = rem_merge_tiles.size() + rem_vmax_tiles.size();
    std::printf("CUBE_STEP_MERGE %d %d %zu %zu %.4f %.4f\n", w->istep,
                pm2_merged_tiles, tail_total, w->plan.total_n_phys,
                inline_merge_sum_ms, (*merge_sec) * 1000.0);

    std::printf(
        "CUBE_STEAL_SUMMARY %d %d %d %d %d %d %d %d %d %d %d %d %d %d "
        "%.0f\n",
        w->istep, w->pool.steal_enabled ? 1 : 0, w->pool.gpu_throttle_ms,
        gpu_done, cpu_stolen, cpu_lev[2], cpu_lev[3], cpu_lev[4], cpu_lev[5],
        gpu_lev[2], gpu_lev[3], gpu_lev[4], gpu_lev[5], w->skipped_batches,
        stolen_pts);

    for (int loc = 0; loc < ns3; ++loc) {
      const uint8_t own_val =
          w->pool.owner[loc].load(std::memory_order_relaxed);
      const char* own_str =
          (own_val ==
           static_cast<uint8_t>(cube_gpu::SubtileExecOwner::CPU_STEAL))
              ? "CPU_STEAL"
              : "GPU";
      std::printf("CUBE_TRACE_SUBTILE %d %d %d %d %d %s %.4f %.4f %zu\n",
                  w->istep, loc, w->pool.tile_of_loc[loc],
                  w->pool.batch_of_loc[loc], w->pool.ires[loc], own_str,
                  w->pool.start_ms[loc], w->pool.end_ms[loc],
                  w->pool.sub_phys_particles[loc]);
    }
  }
  if (w->check_team || w->profile) std::fflush(stdout);
}
