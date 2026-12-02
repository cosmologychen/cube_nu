#pragma once

#include "cube_gpu_dims.hpp"
#include "gpu_transport.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace cube_gpu {

// 维度来自运行时 Layout（Fortran 侧 bind(C) 填入）；各函数内取局部常量。

inline size_t compute_np_image_max_safe() {
  // Fortran 侧按 variables.f90 的 np_image_max 定义给出，不再由 C 重算
  return static_cast<size_t>(gpu_layout().np_image_max);
}

inline size_t align_up_256(size_t v) { return (v + 255ULL) & ~255ULL; }

inline size_t pm3_scratch_required_bytes(int nft, int nfp, int nb,
                                         size_t fft_work_bytes) {
  const int ntt = gpu_layout().ntt;
  const size_t rr = static_cast<size_t>(nft + 2) * nft * nft;
  const size_t fs = static_cast<size_t>(nfp + 2) * (nfp + 2) * (nfp + 2);
  const size_t max_cells =
      static_cast<size_t>(nb) * (ntt + 2) * (ntt + 2) * (ntt + 2);
  size_t req = 0;
  req += align_up_256(static_cast<size_t>(nb) * rr * sizeof(float));
  req += align_up_256(static_cast<size_t>(nb) * 3ULL * fs * sizeof(float));
  req += align_up_256(fft_work_bytes);
  req += align_up_256(max_cells * 32ULL);
  req += align_up_256(static_cast<size_t>(nb) * sizeof(float));
  req += 256ULL;
  return req;
}

inline size_t pp_scratch_required_bytes(size_t N, size_t num_subtiles,
                                        size_t num_cells, size_t cells_per_sub,
                                        size_t cub_temp_bytes) {
  const size_t total_cells = num_subtiles * cells_per_sub;
  size_t req = 0;
  req += align_up_256(num_cells * 32ULL);
  req += align_up_256(N * sizeof(uint32_t)) * 5ULL;
  req += align_up_256(N * sizeof(float)) * 3ULL;
  req += align_up_256(N * sizeof(uint32_t));
  req += align_up_256(total_cells * sizeof(int)) * 2ULL;
  req += align_up_256(std::max<size_t>(cub_temp_bytes, 256ULL));
  req += 512ULL;
  return req;
}

struct RowPhysMeta {
  uint64_t xp_phys_start = 0;
  uint32_t tile_dv_offset = 0;
  uint32_t phys_count = 0;
};

struct TileMeta {
  int tile_idx = 0;
  int tx = 0;
  int ty = 0;
  int tz = 0;
  uint64_t xp_begin = 0;
  uint64_t xp_end = 0;
  uint64_t dv_begin = 0;
  size_t n_buf = 0;
  size_t n_phys = 0;
  size_t slot_bytes() const { return n_buf * 6ULL + n_phys * 12ULL; }
};

struct BatchPlan {
  int batch_id = 0;
  int slot_id = 0;
  int tile_begin = 0;
  int tile_end = 0;
  uint64_t xp_begin = 0;
  uint64_t dv_begin = 0;
  size_t n_buf = 0;
  size_t n_phys = 0;
};

struct GpuMemoryPlan {
  size_t free_bytes = 0;
  size_t total_bytes = 0;
  size_t limit_bytes = 0;
  size_t avail_bytes = 0;
  size_t budget_bytes = 0;
  size_t fixed_bytes = 0;
  size_t green_bytes = 0;
  size_t meta_bytes = 0;
  size_t scratch_floor_bytes = 0;
  size_t scratch_bytes = 0;
  size_t slot_cap_bytes = 0;
  size_t chunk_cap_bytes = 0;
  size_t total_n_buf = 0;
  size_t total_n_phys = 0;
  size_t max_tile_slot_bytes = 0;
  size_t max_batch_n_buf = 0;
  size_t max_batch_n_phys = 0;
  size_t max_subtile_pp_particles = 0;
  int max_lev = 2;
  int k_min = 8;
  int nb_max[7] = {0, 0, 1, 1, 1, 1, 1};
  std::vector<TileMeta> tiles;
  std::vector<RowPhysMeta> rows;
  std::vector<BatchPlan> batches;
};

struct BatchExecContext {
  int batch_id = 0;
  int slot_id = 0;
  int tile_begin = 0;
  int tile_end = 0;
  uint64_t xp_begin_idx = 0;
  uint64_t dv_begin_idx = 0;
  size_t n_buf = 0;
  size_t n_phys = 0;
  ParticleReadView xp_view;
  VelocityDeltaWriteView dv_view;
  void* d_scratch = nullptr;
  size_t d_scratch_bytes = 0;
  float* d_f2_out = nullptr;
  cudaStream_t compute_stream = nullptr;
  const int* nb_max = nullptr;
  const TileMeta* tiles = nullptr;
  const RowPhysMeta* rows = nullptr;
  const int* ires_by_loc = nullptr;
  const int* subtile_owner = nullptr;
  const uint8_t* subtile_mask = nullptr;
  uint64_t kick_gen = 0;
  int refresh_greens = 0;
};

struct GpuRuntimeState {
  GpuTransportBackend transport;
  void* d_scratch = nullptr;
  size_t d_scratch_cap = 0;
  float* d_f2_slots = nullptr;  // [slot0_pm3, slot0_pp, slot1_pm3, slot1_pp]
  float* h_f2_slots = nullptr;  // pinned 4 floats
  cudaStream_t s_h2d = nullptr;
  cudaStream_t s_comp = nullptr;
  cudaStream_t s_d2h = nullptr;
  bool streams_inited = false;
};

inline void merge_tile_to_vp(int /*tile_idx*/, const TileMeta& tmeta,
                             const RowPhysMeta* tile_rows,
                             const float* __restrict__ h_dv_pool,
                             float* __restrict__ vp, float out_vmax[3]) {
  const int nt = gpu_layout().nt;
  const float* __restrict__ src = h_dv_pool + tmeta.dv_begin * 3ULL;
  size_t dv_off = 0;
  float vm0 = 0.0f;
  float vm1 = 0.0f;
  float vm2 = 0.0f;
  const int n_rows = nt * nt;
  for (int r = 0; r < n_rows; ++r) {
    const RowPhysMeta& rm = tile_rows[r];
    const size_t cnt = rm.phys_count;
    float* __restrict__ dst = vp + rm.xp_phys_start * 3ULL;
    const float* __restrict__ row_src = src + dv_off * 3ULL;
    for (size_t i = 0; i < cnt; ++i) {
      const float vx = dst[i * 3 + 0] + row_src[i * 3 + 0];
      const float vy = dst[i * 3 + 1] + row_src[i * 3 + 1];
      const float vz = dst[i * 3 + 2] + row_src[i * 3 + 2];
      dst[i * 3 + 0] = vx;
      dst[i * 3 + 1] = vy;
      dst[i * 3 + 2] = vz;
      const float ax = vx < 0.0f ? -vx : vx;
      const float ay = vy < 0.0f ? -vy : vy;
      const float az = vz < 0.0f ? -vz : vz;
      if (ax > vm0) vm0 = ax;
      if (ay > vm1) vm1 = ay;
      if (az > vm2) vm2 = az;
    }
    dv_off += cnt;
  }
  if (out_vmax) {
    out_vmax[0] = vm0;
    out_vmax[1] = vm1;
    out_vmax[2] = vm2;
  }
}

inline void compute_tile_vmax(const RowPhysMeta* tile_rows,
                              const float* __restrict__ vp,
                              float out_vmax[3]) {
  const int nt = gpu_layout().nt;
  float vm0 = 0.0f;
  float vm1 = 0.0f;
  float vm2 = 0.0f;
  const int n_rows = nt * nt;
  for (int r = 0; r < n_rows; ++r) {
    const RowPhysMeta& rm = tile_rows[r];
    const size_t cnt = rm.phys_count;
    const float* __restrict__ dst = vp + rm.xp_phys_start * 3ULL;
    for (size_t i = 0; i < cnt; ++i) {
      const float vx = dst[i * 3 + 0];
      const float vy = dst[i * 3 + 1];
      const float vz = dst[i * 3 + 2];
      const float ax = vx < 0.0f ? -vx : vx;
      const float ay = vy < 0.0f ? -vy : vy;
      const float az = vz < 0.0f ? -vz : vz;
      if (ax > vm0) vm0 = ax;
      if (ay > vm1) vm1 = ay;
      if (az > vm2) vm2 = az;
    }
  }
  if (out_vmax) {
    out_vmax[0] = vm0;
    out_vmax[1] = vm1;
    out_vmax[2] = vm2;
  }
}

inline void merge_tile_to_vp_zipv(int /*tile_idx*/, const TileMeta& tmeta,
                                  const RowPhysMeta* tile_rows,
                                  const int* __restrict__ rhoc_raw,
                                  const float* __restrict__ h_dv_pool,
                                  int16_t* __restrict__ vp,
                                  const float* __restrict__ vfield,
                                  float sigma_vi_merge, float out_vmax[3]) {
  const Layout& L = gpu_layout();
  if (L.izipv != 2) {
    std::fprintf(stderr, "CUBE GPU ZIPV: unsupported izipv=%d (expected 2)\n",
                 L.izipv);
    std::abort();
  }
  const int nt = static_cast<int>(L.nt);
  const int ncb = static_cast<int>(L.ncb);
  const double pi = 3.14159265358979323846;
  const double nm1 = static_cast<double>(L.nvbin - 1);
  const double pi_over_nm1 = pi / nm1;
  const double nm1_over_pi = nm1 / pi;
  const double scale =
      std::sqrt(pi * 0.5) / (static_cast<double>(sigma_vi_merge) * L.vrel_boost);
  const double inv_scale = 1.0 / scale;

  const float* __restrict__ src = h_dv_pool + tmeta.dv_begin * 3ULL;
  size_t dv_off = 0;
  float vm0 = 0.0f;
  float vm1 = 0.0f;
  float vm2 = 0.0f;

  for (int k = 0; k < nt; ++k) {
    const int kz = ncb + k;
    for (int j = 0; j < nt; ++j) {
      const int jy = ncb + j;
      const RowPhysMeta& rm = tile_rows[k * nt + j];
      int16_t* __restrict__ dst = vp + rm.xp_phys_start * 3ULL;
      const float* __restrict__ row_src = src + dv_off * 3ULL;
      const size_t cell_row_base =
          rhoc_offset(L, ncb, jy, kz, tmeta.tx, tmeta.ty, tmeta.tz);
      size_t p_in_row = 0;
      for (int i = 0; i < nt; ++i) {
        const size_t cell_off = cell_row_base + static_cast<size_t>(i);
        const int cnt = rhoc_raw[cell_off];
        if (cnt <= 0) continue;
        const double vf0 = vfield ? static_cast<double>(vfield[cell_off * 3ULL + 0]) : 0.0;
        const double vf1 = vfield ? static_cast<double>(vfield[cell_off * 3ULL + 1]) : 0.0;
        const double vf2 = vfield ? static_cast<double>(vfield[cell_off * 3ULL + 2]) : 0.0;
        for (int c = 0; c < cnt; ++c) {
          const size_t idx3 = (p_in_row + static_cast<size_t>(c)) * 3ULL;
          const double vx =
              std::tan(pi_over_nm1 * static_cast<double>(dst[idx3 + 0])) * inv_scale +
              static_cast<double>(row_src[idx3 + 0]);
          const double vy =
              std::tan(pi_over_nm1 * static_cast<double>(dst[idx3 + 1])) * inv_scale +
              static_cast<double>(row_src[idx3 + 1]);
          const double vz =
              std::tan(pi_over_nm1 * static_cast<double>(dst[idx3 + 2])) * inv_scale +
              static_cast<double>(row_src[idx3 + 2]);
          dst[idx3 + 0] = static_cast<int16_t>(std::llround(nm1_over_pi * std::atan(scale * vx)));
          dst[idx3 + 1] = static_cast<int16_t>(std::llround(nm1_over_pi * std::atan(scale * vy)));
          dst[idx3 + 2] = static_cast<int16_t>(std::llround(nm1_over_pi * std::atan(scale * vz)));
          const float ax = static_cast<float>(std::fabs(vx + vf0));
          const float ay = static_cast<float>(std::fabs(vy + vf1));
          const float az = static_cast<float>(std::fabs(vz + vf2));
          if (ax > vm0) vm0 = ax;
          if (ay > vm1) vm1 = ay;
          if (az > vm2) vm2 = az;
        }
        p_in_row += static_cast<size_t>(cnt);
      }
      dv_off += rm.phys_count;
    }
  }
  if (out_vmax) {
    out_vmax[0] = vm0;
    out_vmax[1] = vm1;
    out_vmax[2] = vm2;
  }
}

inline void compute_tile_vmax_zipv(const TileMeta& tmeta,
                                   const RowPhysMeta* tile_rows,
                                   const int* __restrict__ rhoc_raw,
                                   const int16_t* __restrict__ vp,
                                   const float* __restrict__ vfield,
                                   float sigma_vi_merge, float out_vmax[3]) {
  const Layout& L = gpu_layout();
  if (L.izipv != 2) {
    std::fprintf(stderr, "CUBE GPU ZIPV: unsupported izipv=%d (expected 2)\n",
                 L.izipv);
    std::abort();
  }
  const int nt = static_cast<int>(L.nt);
  const int ncb = static_cast<int>(L.ncb);
  const double pi = 3.14159265358979323846;
  const double pi_over_nm1 = pi / static_cast<double>(L.nvbin - 1);
  const double inv_scale =
      (static_cast<double>(sigma_vi_merge) * L.vrel_boost) / std::sqrt(pi * 0.5);

  float vm0 = 0.0f;
  float vm1 = 0.0f;
  float vm2 = 0.0f;

  for (int k = 0; k < nt; ++k) {
    const int kz = ncb + k;
    for (int j = 0; j < nt; ++j) {
      const int jy = ncb + j;
      const RowPhysMeta& rm = tile_rows[k * nt + j];
      const int16_t* __restrict__ dst = vp + rm.xp_phys_start * 3ULL;
      const size_t cell_row_base =
          rhoc_offset(L, ncb, jy, kz, tmeta.tx, tmeta.ty, tmeta.tz);
      size_t p_in_row = 0;
      for (int i = 0; i < nt; ++i) {
        const size_t cell_off = cell_row_base + static_cast<size_t>(i);
        const int cnt = rhoc_raw[cell_off];
        if (cnt <= 0) continue;
        const double vf0 = vfield ? static_cast<double>(vfield[cell_off * 3ULL + 0]) : 0.0;
        const double vf1 = vfield ? static_cast<double>(vfield[cell_off * 3ULL + 1]) : 0.0;
        const double vf2 = vfield ? static_cast<double>(vfield[cell_off * 3ULL + 2]) : 0.0;
        for (int c = 0; c < cnt; ++c) {
          const size_t idx3 = (p_in_row + static_cast<size_t>(c)) * 3ULL;
          const double vx =
              std::tan(pi_over_nm1 * static_cast<double>(dst[idx3 + 0])) * inv_scale;
          const double vy =
              std::tan(pi_over_nm1 * static_cast<double>(dst[idx3 + 1])) * inv_scale;
          const double vz =
              std::tan(pi_over_nm1 * static_cast<double>(dst[idx3 + 2])) * inv_scale;
          const float ax = static_cast<float>(std::fabs(vx + vf0));
          const float ay = static_cast<float>(std::fabs(vy + vf1));
          const float az = static_cast<float>(std::fabs(vz + vf2));
          if (ax > vm0) vm0 = ax;
          if (ay > vm1) vm1 = ay;
          if (az > vm2) vm2 = az;
        }
        p_in_row += static_cast<size_t>(cnt);
      }
    }
  }
  if (out_vmax) {
    out_vmax[0] = vm0;
    out_vmax[1] = vm1;
    out_vmax[2] = vm2;
  }
}

inline void merge_tile_to_vp_any(int tile_idx, const TileMeta& tmeta,
                                 const RowPhysMeta* tile_rows,
                                 const int* __restrict__ rhoc_raw,
                                 const float* __restrict__ h_dv_pool,
                                 void* vp, const float* __restrict__ vfield,
                                 float sigma_vi_merge, float out_vmax[3]) {
  if (gpu_layout().zipv) {
    merge_tile_to_vp_zipv(tile_idx, tmeta, tile_rows, rhoc_raw, h_dv_pool,
                          static_cast<int16_t*>(vp), vfield, sigma_vi_merge,
                          out_vmax);
  } else {
    merge_tile_to_vp(tile_idx, tmeta, tile_rows, h_dv_pool,
                     static_cast<float*>(vp), out_vmax);
  }
}

inline void compute_tile_vmax_any(const TileMeta& tmeta,
                                  const RowPhysMeta* tile_rows,
                                  const int* __restrict__ rhoc_raw,
                                  const void* vp,
                                  const float* __restrict__ vfield,
                                  float sigma_vi_merge, float out_vmax[3]) {
  if (gpu_layout().zipv) {
    compute_tile_vmax_zipv(tmeta, tile_rows, rhoc_raw,
                           static_cast<const int16_t*>(vp), vfield,
                           sigma_vi_merge, out_vmax);
  } else {
    compute_tile_vmax(tile_rows, static_cast<const float*>(vp), out_vmax);
  }
}

}  // namespace cube_gpu

extern "C" {
void c_select_gpu_for_image();
void c_bind_selected_gpu_if_inited();
int c_gpu_ranks_per_device();
void c_pm3_query_metrics(int iapm, int nb, const int* ratio_sf,
                         size_t* out_scratch_bytes, size_t* out_green_bytes);
void c_pp_query_scratch_floor(size_t max_sub_particles, int max_rcp,
                              size_t* out_scratch_bytes);
size_t c_pm3_greens_device_bytes();
cube_gpu::GpuRuntimeState* c_get_gpu_runtime_state();
void c_ensure_gpu_scratch_and_slots(size_t scratch_bytes, size_t max_n_buf,
                                    size_t max_n_phys, size_t budget_bytes);
void c_merge_tiles_mt(const int* tile_indices, int count,
                      const cube_gpu::TileMeta* tiles,
                      const cube_gpu::RowPhysMeta* rows,
                      const int* rhoc_raw,
                      const float* h_dv_pool, void* vp,
                      const float* vfield, float sigma_vi_merge,
                      float* tile_vmax_out);
void c_compute_tiles_vmax_mt(const int* tile_indices, int count,
                             const cube_gpu::TileMeta* tiles,
                             const cube_gpu::RowPhysMeta* rows,
                             const int* rhoc_raw,
                             const void* vp, const float* vfield,
                             float sigma_vi_merge, float* tile_vmax_out);
}

namespace cube_gpu {

inline size_t read_env_size_mb(const char* name, size_t default_bytes) {
  const char* raw = std::getenv(name);
  if (!raw || !raw[0]) return default_bytes;
  char* endp = nullptr;
  unsigned long long mb = std::strtoull(raw, &endp, 10);
  if (endp == raw || mb == 0) return default_bytes;
  return static_cast<size_t>(mb) * 1024ULL * 1024ULL;
}

inline int read_env_int(const char* name, int default_val, int min_val) {
  const char* raw = std::getenv(name);
  if (!raw || !raw[0]) return default_val;
  char* endp = nullptr;
  long v = std::strtol(raw, &endp, 10);
  if (endp == raw || v < min_val) return default_val;
  return static_cast<int>(v);
}

inline void build_location_tables(const int* ires, const int (*xyz)[6],
                                  int* ires_by_loc,
                                  int* subtile_owner, int& out_max_lev) {
  const Layout& L = gpu_layout();
  const int nns = L.nns, nnt = L.nnt, ns3 = L.ns3;
  out_max_lev = 2;
  for (int it = 0; it < ns3; ++it) {
    const int sx = xyz[it][0] - 1;
    const int sy = xyz[it][1] - 1;
    const int sz = xyz[it][2] - 1;
    const int tx = xyz[it][3] - 1;
    const int ty = xyz[it][4] - 1;
    const int tz = xyz[it][5] - 1;
    const int lev = ires[it];
    if ((unsigned)sx >= (unsigned)nns || (unsigned)sy >= (unsigned)nns ||
        (unsigned)sz >= (unsigned)nns || (unsigned)tx >= (unsigned)nnt ||
        (unsigned)ty >= (unsigned)nnt || (unsigned)tz >= (unsigned)nnt ||
        lev < 2 || lev > 6) {
      std::fprintf(stderr, "Invalid subtile metadata at it=%d (ires=%d)\n", it,
                   lev);
      std::abort();
    }
    const int loc = (((tz * nnt + ty) * nnt + tx) * nns + sz) * nns * nns +
                    sy * nns + sx;
    ires_by_loc[loc] = lev;
    subtile_owner[loc] = it;
    if (lev > out_max_lev) out_max_lev = lev;
  }
}

inline void scan_box_topology(const int* rhoc_raw, const int64_t* idx_b_r_raw,
                              const int* ires_by_loc, GpuMemoryPlan& plan) {
  const Layout& L = gpu_layout();
  const int nnt = L.nnt, nte = L.nte, nt = L.nt, ncb = L.ncb;
  const int nns = L.nns, ntt = L.ntt, nnt3 = L.nnt3;
  // Fortran 列主序：idx_b_r(j,k,tx,ty,tz) 第一维最快，末维 tz
  auto idx_at = [&](int j, int k, int tx, int ty, int tz) -> int64_t {
    return idx_b_r_raw[idxb_offset(L, j, k, tx, ty, tz)];
  };

  plan.tiles.resize(nnt3);
  plan.rows.resize(static_cast<size_t>(nnt3) * nt * nt);
  plan.total_n_buf = 0;
  plan.total_n_phys = 0;
  plan.max_tile_slot_bytes = 0;
  plan.max_subtile_pp_particles = 0;

  const int last = nte - 1;
  uint64_t prev_xp_end = 0;
  uint64_t dv_cursor = 0;

  for (int t = 0; t < nnt3; ++t) {
    const int tx = t % nnt;
    const int ty = (t / nnt) % nnt;
    const int tz = t / (nnt * nnt);

    const int64_t xp_end64 = idx_at(last, last, tx, ty, tz);
    if (xp_end64 < 0 || static_cast<uint64_t>(xp_end64) < prev_xp_end) {
      std::fprintf(stderr, "Invalid idx_b_r monotonicity at tile %d (%lld < %llu)\n",
                   t, (long long)xp_end64, (unsigned long long)prev_xp_end);
      std::abort();
    }
    const uint64_t xp_end = static_cast<uint64_t>(xp_end64);
    const size_t n_buf = static_cast<size_t>(xp_end - prev_xp_end);

    TileMeta& tm = plan.tiles[t];
    tm.tile_idx = t;
    tm.tx = tx;
    tm.ty = ty;
    tm.tz = tz;
    tm.xp_begin = prev_xp_end;
    tm.xp_end = xp_end;
    tm.dv_begin = dv_cursor;
    tm.n_buf = n_buf;

    uint32_t tile_dv_cursor = 0;
    RowPhysMeta* trows = &plan.rows[static_cast<size_t>(t) * nt * nt];
    for (int k = 0; k < nt; ++k) {
      const int kz = ncb + k;
      for (int j = 0; j < nt; ++j) {
        const int jy = ncb + j;
        const size_t row_rhoc_base = rhoc_offset(L, 0, jy, kz, tx, ty, tz);
        const int* row_rhoc = rhoc_raw + row_rhoc_base;
        int64_t right_buf = 0;
        for (int i = ncb + nt; i < nte; ++i) right_buf += row_rhoc[i];
        int64_t phys_cnt64 = 0;
        for (int i = ncb; i < ncb + nt; ++i) phys_cnt64 += row_rhoc[i];
        const int64_t row_end = idx_at(jy, kz, tx, ty, tz) - right_buf;
        const int64_t row_start = row_end - phys_cnt64;
        if (row_start < static_cast<int64_t>(prev_xp_end) ||
            row_end > static_cast<int64_t>(xp_end) || phys_cnt64 < 0) {
          std::fprintf(stderr,
                       "Invalid physical row span at tile %d (j=%d,k=%d): "
                       "[%lld,%lld) outside [%llu,%llu)\n",
                       t, j, k, (long long)row_start, (long long)row_end,
                       (unsigned long long)prev_xp_end,
                       (unsigned long long)xp_end);
          std::abort();
        }
        RowPhysMeta& rm = trows[k * nt + j];
        rm.xp_phys_start = static_cast<uint64_t>(row_start);
        rm.tile_dv_offset = tile_dv_cursor;
        rm.phys_count = static_cast<uint32_t>(phys_cnt64);
        tile_dv_cursor += rm.phys_count;
      }
    }

    tm.n_phys = static_cast<size_t>(tile_dv_cursor);
    dv_cursor += tm.n_phys;
    prev_xp_end = xp_end;

    plan.total_n_buf += tm.n_buf;
    plan.total_n_phys += tm.n_phys;
    plan.max_tile_slot_bytes = std::max(plan.max_tile_slot_bytes, tm.slot_bytes());

    const int sub_base = t * nns * nns * nns;
    for (int sz = 0; sz < nns; ++sz) {
      const int k_lo = ncb + sz * ntt - 1;
      const int k_hi = ncb + (sz + 1) * ntt;
      for (int sy = 0; sy < nns; ++sy) {
        const int j_lo = ncb + sy * ntt - 1;
        const int j_hi = ncb + (sy + 1) * ntt;
        for (int sx = 0; sx < nns; ++sx) {
          const int i_lo = ncb + sx * ntt - 1;
          const int i_hi = ncb + (sx + 1) * ntt;
          size_t sub_cnt = 0;
          for (int k = k_lo; k <= k_hi; ++k) {
            for (int j = j_lo; j <= j_hi; ++j) {
              const int* rptr = rhoc_raw + rhoc_offset(L, 0, j, k, tx, ty, tz);
              for (int i = i_lo; i <= i_hi; ++i) {
                sub_cnt += static_cast<size_t>(rptr[i]);
              }
            }
          }
          plan.max_subtile_pp_particles =
              std::max(plan.max_subtile_pp_particles, sub_cnt);
          (void)ires_by_loc[sub_base + (sz * nns + sy) * nns + sx];
        }
      }
    }
  }
}

inline void build_gpu_memory_plan(const int* rhoc_raw,
                                  const int64_t* idx_b_r_raw,
                                  const int* ires_by_loc, int max_lev,
                                  const int* ratio_sf, bool is_zerocopy,
                                  GpuMemoryPlan& plan) {
  const Layout& L = gpu_layout();
  const int nnt3 = L.nnt3;
  plan.max_lev = max_lev;
  plan.k_min = read_env_int("CUBE_GPU_MIN_CHUNKS", 8, 1);

  scan_box_topology(rhoc_raw, idx_b_r_raw, ires_by_loc, plan);

  GpuRuntimeState* st = c_get_gpu_runtime_state();
  const size_t greens_held = c_pm3_greens_device_bytes();
  const size_t f2_held = st->d_f2_slots ? 4ULL * sizeof(float) : 0ULL;
  const size_t held_bytes =
      greens_held + st->d_scratch_cap + st->transport.device_slot_bytes() + f2_held;

  size_t raw_free = 0, raw_total = 0;
  CUBE_CUDA_CHECK(cudaMemGetInfo(&raw_free, &raw_total));
  plan.free_bytes = raw_free;
  plan.total_bytes = raw_total;
  const size_t effective_free = raw_free + held_bytes;
  const int ranks_per_gpu = std::max(1, c_gpu_ranks_per_device());
  const size_t shared_free =
      (ranks_per_gpu > 1)
          ? std::min(effective_free,
                     raw_total / static_cast<size_t>(ranks_per_gpu))
          : effective_free;
  plan.limit_bytes = read_env_size_mb("CUBE_GPU_MEM_LIMIT_MB", SIZE_MAX);
  plan.avail_bytes = std::min(shared_free, plan.limit_bytes);
  plan.budget_bytes = static_cast<size_t>(0.80 * static_cast<double>(plan.avail_bytes));

  size_t green_total = 0;
  for (int lev = 2; lev <= std::max(5, max_lev); ++lev) {
    size_t dummy_scratch = 0, g_bytes = 0;
    c_pm3_query_metrics(lev, 1, ratio_sf, &dummy_scratch, &g_bytes);
    green_total += g_bytes;
  }
  plan.green_bytes = green_total;
  plan.meta_bytes = 256ULL * 1024ULL;
  plan.fixed_bytes = plan.green_bytes + plan.meta_bytes;

  if (plan.budget_bytes <= plan.fixed_bytes) {
    std::fprintf(stderr,
                 "CUBE GPU budget infeasible: budget=%.2f MiB <= fixed=%.2f MiB "
                 "(limit=%.2f MiB, effective_free=%.2f MiB)\n",
                 plan.budget_bytes / (1024.0 * 1024.0),
                 plan.fixed_bytes / (1024.0 * 1024.0),
                 plan.limit_bytes == SIZE_MAX ? -1.0
                                              : plan.limit_bytes / (1024.0 * 1024.0),
                 effective_free / (1024.0 * 1024.0));
    std::abort();
  }

  const size_t m_dyn = plan.budget_bytes - plan.fixed_bytes;

  size_t pm3_floor = 0, g_dummy = 0;
  c_pm3_query_metrics(max_lev, 1, ratio_sf, &pm3_floor, &g_dummy);
  size_t pp_floor = 0;
  c_pp_query_scratch_floor(plan.max_subtile_pp_particles, ratio_sf[max_lev - 1],
                           &pp_floor);
  plan.scratch_floor_bytes = std::max(pm3_floor, pp_floor);

  const size_t two_slots_min = is_zerocopy ? 0ULL : 2ULL * plan.max_tile_slot_bytes;
  if (plan.scratch_floor_bytes + two_slots_min > m_dyn) {
    std::fprintf(
        stderr,
        "CUBE GPU budget infeasible for single unit/tile: m_dyn=%.2f MiB < "
        "scratch_floor=%.2f MiB + 2*max_tile=%.2f MiB (max_lev=%d, "
        "max_sub_pp=%zu)\n",
        m_dyn / (1024.0 * 1024.0),
        plan.scratch_floor_bytes / (1024.0 * 1024.0),
        two_slots_min / (1024.0 * 1024.0), max_lev,
        plan.max_subtile_pp_particles);
    std::abort();
  }

  const size_t scratch_cap =
      (L.ng <= 512) ? (2048ULL << 20)
                   : std::max<size_t>(2048ULL << 20, 64ULL * pm3_floor);
  const size_t max_allowed_scratch = m_dyn - two_slots_min;
  if (is_zerocopy) {
    const size_t target = std::min(static_cast<size_t>(0.60 * m_dyn), scratch_cap);
    plan.scratch_bytes =
        std::min(max_allowed_scratch, std::max(plan.scratch_floor_bytes, target));
    plan.slot_cap_bytes = m_dyn;  // zero-copy uses 0 device memory for slots
  } else {
    const size_t target = std::min(static_cast<size_t>(0.35 * m_dyn), scratch_cap);
    plan.scratch_bytes =
        std::min(max_allowed_scratch, std::max(plan.scratch_floor_bytes, target));
    plan.slot_cap_bytes = (m_dyn - plan.scratch_bytes) / 2ULL;
  }

  constexpr int buckets_desc[] = {64, 48, 32, 24, 16, 12, 8, 6, 4, 3, 2, 1};
  for (int lev = 2; lev <= 6; ++lev) {
    int chosen = 0;
    for (int nb : buckets_desc) {
      size_t req = 0, gd = 0;
      c_pm3_query_metrics(lev, nb, ratio_sf, &req, &gd);
      if (req <= plan.scratch_bytes) {
        chosen = nb;
        break;
      }
    }
    if (chosen == 0 && lev <= max_lev) {
      std::fprintf(stderr,
                   "CUBE GPU budget infeasible: scratch=%.2f MiB cannot fit nb=1 for lev=%d\n",
                   plan.scratch_bytes / (1024.0 * 1024.0), lev);
      std::abort();
    }
    plan.nb_max[lev] = std::max(1, chosen);
  }

  size_t sum_slot_bytes = 0;
  for (const auto& tm : plan.tiles) sum_slot_bytes += tm.slot_bytes();
  const size_t avg_chunk =
      (sum_slot_bytes + static_cast<size_t>(plan.k_min) - 1ULL) /
      static_cast<size_t>(plan.k_min);
  const size_t desired_chunk = std::max(plan.max_tile_slot_bytes, avg_chunk);
  plan.chunk_cap_bytes =
      is_zerocopy ? desired_chunk : std::min(plan.slot_cap_bytes, desired_chunk);

  plan.batches.clear();
  plan.max_batch_n_buf = 0;
  plan.max_batch_n_phys = 0;
  int t = 0;
  int b_id = 0;
  while (t < nnt3) {
    BatchPlan bp;
    bp.batch_id = b_id;
    bp.slot_id = b_id & 1;
    bp.tile_begin = t;
    bp.xp_begin = plan.tiles[t].xp_begin;
    bp.dv_begin = plan.tiles[t].dv_begin;
    size_t acc_bytes = 0;
    while (t < nnt3) {
      const size_t tb = plan.tiles[t].slot_bytes();
      if (t > bp.tile_begin && acc_bytes + tb > plan.chunk_cap_bytes) break;
      acc_bytes += tb;
      bp.n_buf += plan.tiles[t].n_buf;
      bp.n_phys += plan.tiles[t].n_phys;
      ++t;
    }
    bp.tile_end = t;
    plan.max_batch_n_buf = std::max(plan.max_batch_n_buf, bp.n_buf);
    plan.max_batch_n_phys = std::max(plan.max_batch_n_phys, bp.n_phys);
    plan.batches.push_back(bp);
    ++b_id;
  }
}

}  // namespace cube_gpu
