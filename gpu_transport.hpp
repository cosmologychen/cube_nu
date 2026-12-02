#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>

#define CUBE_CUDA_CHECK(call)                                                   \
  do {                                                                          \
    cudaError_t _err = (call);                                                  \
    if (_err != cudaSuccess) {                                                  \
      std::fprintf(stderr, "CUBE CUDA error at %s:%d (%s): %s\n", __FILE__,     \
                   __LINE__, __FUNCTION__, cudaGetErrorString(_err));           \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace cube_gpu {

/// GPU Kernel 只读粒子坐标视图（始终为设备可解引用指针，int16[3] 步长 3）
struct ParticleReadView {
  const int16_t* d_xp = nullptr;
  size_t count = 0;
  uint64_t base_global = 0;
};

/// GPU Kernel 写入速度增量视图（仅覆盖 batch 内物理粒子，float[3] 步长 3）
struct VelocityDeltaWriteView {
  float* d_dv = nullptr;
  size_t phys_count = 0;
};

/// 单个 Batch（对应双缓冲槽位 slot_id in {0, 1}）描述
struct BatchSliceDesc {
  int batch_id = 0;
  int slot_id = 0;
  int tile_begin = 0;
  int tile_end = 0;
  uint64_t xp_begin_idx = 0;
  uint64_t dv_begin_idx = 0;
  size_t n_buf = 0;
  size_t n_phys = 0;
  const int16_t* host_xp_ptr = nullptr;
};

/// 传输后端统一策略接口（Explicit DMA vs Zero-Copy 编译期切换）
class GpuTransportBackend {
 public:
  GpuTransportBackend() = default;
  ~GpuTransportBackend() = default;

  GpuTransportBackend(const GpuTransportBackend&) = delete;
  GpuTransportBackend& operator=(const GpuTransportBackend&) = delete;

  static constexpr bool is_zerocopy() {
#ifdef CUDA_TRANSPORT_ZEROCOPY
    return true;
#else
    return false;
#endif
  }

  void ensure_events() {
    if (events_inited_) return;
    for (int s = 0; s < 2; ++s) {
      CUBE_CUDA_CHECK(cudaEventCreateWithFlags(&ev_h2d_done_[s], cudaEventDisableTiming));
      CUBE_CUDA_CHECK(cudaEventCreateWithFlags(&ev_compute_done_[s], cudaEventDisableTiming));
      CUBE_CUDA_CHECK(cudaEventCreateWithFlags(&ev_d2h_done_[s], cudaEventDisableTiming));
      CUBE_CUDA_CHECK(cudaEventRecord(ev_h2d_done_[s], nullptr));
      CUBE_CUDA_CHECK(cudaEventRecord(ev_compute_done_[s], nullptr));
      CUBE_CUDA_CHECK(cudaEventRecord(ev_d2h_done_[s], nullptr));
#ifndef CUDA_TRANSPORT_ZEROCOPY
      CUBE_CUDA_CHECK(cudaEventCreateWithFlags(&ev_xp_bounce_done_[s],
                                               cudaEventDisableTiming));
      CUBE_CUDA_CHECK(cudaEventRecord(ev_xp_bounce_done_[s], nullptr));
#endif
    }
    events_inited_ = true;
  }

  void init_kick(const int16_t* host_xp_base, size_t n_used, size_t n_phys_tot,
                 size_t xp_cap_particles = 0) {
    ensure_events();

#ifdef CUDA_TRANSPORT_ZEROCOPY
    const size_t min_xp_bytes = n_used * 3ULL * sizeof(int16_t);
    if (host_xp_base && min_xp_bytes > 0) {
      const bool need_reregister =
          (host_xp_base != registered_xp_ptr_) ||
          (min_xp_bytes > registered_xp_bytes_);
      if (need_reregister) {
        unregister_xp();
        size_t target_particles = n_used;
        if (xp_cap_particles >= n_used) {
          const size_t slack = std::max<size_t>(n_used / 16ULL, 65536ULL);
          target_particles = std::min(xp_cap_particles, n_used + slack);
        }
        const size_t target_bytes = target_particles * 3ULL * sizeof(int16_t);

        constexpr unsigned int reg_flags =
            cudaHostRegisterMapped | cudaHostRegisterReadOnly;
        cudaError_t err = cudaHostRegister(
            const_cast<int16_t*>(host_xp_base), target_bytes, reg_flags);
        if (err != cudaSuccess && target_bytes > min_xp_bytes) {
          (void)cudaGetLastError();
          err = cudaHostRegister(
              const_cast<int16_t*>(host_xp_base), min_xp_bytes, reg_flags);
          if (err == cudaSuccess) {
            registered_xp_bytes_ = min_xp_bytes;
          }
        } else if (err == cudaSuccess) {
          registered_xp_bytes_ = target_bytes;
        }
        if (err != cudaSuccess) {
          std::fprintf(stderr,
                       "Zero-Copy cudaHostRegister(xp, %zu B) failed: %s\n",
                       min_xp_bytes, cudaGetErrorString(err));
          std::abort();
        }
        registered_xp_ptr_ = host_xp_base;
        void* d_ptr = nullptr;
        CUBE_CUDA_CHECK(cudaHostGetDevicePointer(
            &d_ptr, const_cast<int16_t*>(host_xp_base), 0));
        d_xp_mapped_base_ = static_cast<const int16_t*>(d_ptr);
      }
    }
#else
    // DMA 模式不对 Fortran Coarray xp 调 cudaHostRegister，始终通过独立
    // pinned bounce buffer 异步拷入 GPU 独立 d_xp 槽位。
    (void)host_xp_base;
    (void)n_used;
    (void)xp_cap_particles;
    ensure_xp_bounce();
#endif

    const size_t req_dv_floats = n_phys_tot * 3ULL;
    if (req_dv_floats > h_dv_pool_cap_floats_) {
      free_host_dv_pool();
      const size_t req_bytes = req_dv_floats * sizeof(float);
#ifdef CUDA_TRANSPORT_ZEROCOPY
      CUBE_CUDA_CHECK(
          cudaHostAlloc(&h_dv_pool_, req_bytes, cudaHostAllocMapped));
      void* d_dv_ptr = nullptr;
      CUBE_CUDA_CHECK(cudaHostGetDevicePointer(&d_dv_ptr, h_dv_pool_, 0));
      d_dv_mapped_base_ = static_cast<float*>(d_dv_ptr);
      h_dv_pool_cap_floats_ = req_dv_floats;
#else
      cudaError_t err = cudaMallocHost(&h_dv_pool_, req_bytes);
      if (err == cudaSuccess) {
        dv_pinned_ok_ = true;
      } else {
        (void)cudaGetLastError();
        h_dv_pool_ = static_cast<float*>(std::malloc(req_bytes));
        if (!h_dv_pool_) {
          std::fprintf(stderr, "Failed to allocate host dv pool (%zu B)\n",
                       req_bytes);
          std::abort();
        }
        dv_pinned_ok_ = false;
        ensure_dv_bounce();
      }
      h_dv_pool_cap_floats_ = req_dv_floats;
#endif
    }
  }

  void allocate_slot(int slot_id, size_t max_n_buf, size_t max_n_phys) {
#ifdef CUDA_TRANSPORT_ZEROCOPY
    (void)slot_id;
    (void)max_n_buf;
    (void)max_n_phys;
#else
    const int s = slot_id & 1;
    const size_t req_xp_elems = max_n_buf * 3ULL;
    const size_t req_dv_floats = max_n_phys * 3ULL;
    if (req_xp_elems > slots_[s].d_xp_cap_elems) {
      if (slots_[s].d_xp) {
        CUBE_CUDA_CHECK(cudaFree(slots_[s].d_xp));
        slots_[s].d_xp = nullptr;
      }
      if (req_xp_elems > 0) {
        CUBE_CUDA_CHECK(
            cudaMalloc(&slots_[s].d_xp, req_xp_elems * sizeof(int16_t)));
      }
      slots_[s].d_xp_cap_elems = req_xp_elems;
    }
    if (req_dv_floats > slots_[s].d_dv_cap_floats) {
      if (slots_[s].d_dv) {
        CUBE_CUDA_CHECK(cudaFree(slots_[s].d_dv));
        slots_[s].d_dv = nullptr;
      }
      if (req_dv_floats > 0) {
        CUBE_CUDA_CHECK(
            cudaMalloc(&slots_[s].d_dv, req_dv_floats * sizeof(float)));
      }
      slots_[s].d_dv_cap_floats = req_dv_floats;
    }
#endif
  }

  void ensure_slots(size_t max_n_buf, size_t max_n_phys,
                    size_t max_total_slot_bytes = 0) {
#ifdef CUDA_TRANSPORT_ZEROCOPY
    (void)max_n_buf;
    (void)max_n_phys;
    (void)max_total_slot_bytes;
#else
    if (max_total_slot_bytes > 0 &&
        device_slot_bytes() > max_total_slot_bytes) {
      for (int s = 0; s < 2; ++s) {
        if (slots_[s].d_xp) {
          CUBE_CUDA_CHECK(cudaFree(slots_[s].d_xp));
          slots_[s].d_xp = nullptr;
          slots_[s].d_xp_cap_elems = 0;
        }
        if (slots_[s].d_dv) {
          CUBE_CUDA_CHECK(cudaFree(slots_[s].d_dv));
          slots_[s].d_dv = nullptr;
          slots_[s].d_dv_cap_floats = 0;
        }
      }
    }
    allocate_slot(0, max_n_buf, max_n_phys);
    allocate_slot(1, max_n_buf, max_n_phys);
#endif
  }

  size_t device_slot_bytes() const {
#ifdef CUDA_TRANSPORT_ZEROCOPY
    return 0;
#else
    size_t tot = 0;
    for (int s = 0; s < 2; ++s) {
      tot += slots_[s].d_xp_cap_elems * sizeof(int16_t);
      tot += slots_[s].d_dv_cap_floats * sizeof(float);
    }
    return tot;
#endif
  }

  ParticleReadView acquire_batch_input(const BatchSliceDesc& desc,
                                       cudaStream_t h2d_stream) {
    ensure_events();
    const int s = desc.slot_id & 1;
    CUBE_CUDA_CHECK(cudaStreamWaitEvent(h2d_stream, ev_d2h_done_[s], 0));

#ifdef CUDA_TRANSPORT_ZEROCOPY
    CUBE_CUDA_CHECK(cudaEventRecord(ev_h2d_done_[s], h2d_stream));
    ParticleReadView view;
    view.d_xp = d_xp_mapped_base_ + desc.xp_begin_idx * 3ULL;
    view.count = desc.n_buf;
    view.base_global = desc.xp_begin_idx;
    return view;
#else
    const size_t total_elems = desc.n_buf * 3ULL;
    if (total_elems > 0) {
      ensure_xp_bounce();
      // 始终使用独立双槽 pinned bounce buffer 流水线拷贝，不对 Coarray xp 锁页。
      size_t offset = 0;
      while (offset < total_elems) {
        const size_t chunk = std::min(total_elems - offset, kBounceElemsXp);
        const int b_slot = xp_bounce_cursor_;
        xp_bounce_cursor_ ^= 1;
        CUBE_CUDA_CHECK(cudaEventSynchronize(ev_xp_bounce_done_[b_slot]));
        std::memcpy(h_xp_bounce_[b_slot], desc.host_xp_ptr + offset,
                    chunk * sizeof(int16_t));
        CUBE_CUDA_CHECK(cudaMemcpyAsync(slots_[s].d_xp + offset,
                                        h_xp_bounce_[b_slot],
                                        chunk * sizeof(int16_t),
                                        cudaMemcpyHostToDevice, h2d_stream));
        CUBE_CUDA_CHECK(
            cudaEventRecord(ev_xp_bounce_done_[b_slot], h2d_stream));
        offset += chunk;
      }
    }
    CUBE_CUDA_CHECK(cudaEventRecord(ev_h2d_done_[s], h2d_stream));
    ParticleReadView view;
    view.d_xp = slots_[s].d_xp;
    view.count = desc.n_buf;
    view.base_global = desc.xp_begin_idx;
    return view;
#endif
  }

  VelocityDeltaWriteView get_batch_output_ptr(const BatchSliceDesc& desc,
                                              cudaStream_t compute_stream) {
    ensure_events();
    const int s = desc.slot_id & 1;
    CUBE_CUDA_CHECK(cudaStreamWaitEvent(compute_stream, ev_h2d_done_[s], 0));
    CUBE_CUDA_CHECK(cudaStreamWaitEvent(compute_stream, ev_d2h_done_[s], 0));

    const size_t total_floats = desc.n_phys * 3ULL;
#ifdef CUDA_TRANSPORT_ZEROCOPY
    float* d_dst = d_dv_mapped_base_ + desc.dv_begin_idx * 3ULL;
    if (total_floats > 0) {
      CUBE_CUDA_CHECK(
          cudaMemsetAsync(d_dst, 0, total_floats * sizeof(float), compute_stream));
    }
    return VelocityDeltaWriteView{d_dst, desc.n_phys};
#else
    if (total_floats > 0) {
      CUBE_CUDA_CHECK(cudaMemsetAsync(slots_[s].d_dv, 0,
                                      total_floats * sizeof(float),
                                      compute_stream));
    }
    return VelocityDeltaWriteView{slots_[s].d_dv, desc.n_phys};
#endif
  }

  void release_batch_output(const BatchSliceDesc& desc,
                            cudaStream_t compute_stream,
                            cudaStream_t d2h_stream,
                            const float* extra_d_scalars = nullptr,
                            float* extra_h_scalars = nullptr,
                            size_t extra_scalar_floats = 0) {
    ensure_events();
    const int s = desc.slot_id & 1;
    CUBE_CUDA_CHECK(cudaEventRecord(ev_compute_done_[s], compute_stream));
    CUBE_CUDA_CHECK(cudaStreamWaitEvent(d2h_stream, ev_compute_done_[s], 0));

#ifndef CUDA_TRANSPORT_ZEROCOPY
    const size_t total_floats = desc.n_phys * 3ULL;
    float* h_dst = h_dv_pool_ + desc.dv_begin_idx * 3ULL;
    if (total_floats > 0) {
      if (dv_pinned_ok_) {
        CUBE_CUDA_CHECK(cudaMemcpyAsync(h_dst, slots_[s].d_dv,
                                        total_floats * sizeof(float),
                                        cudaMemcpyDeviceToHost, d2h_stream));
      } else {
        size_t offset = 0;
        int b_slot = 0;
        while (offset < total_floats) {
          const size_t chunk = std::min(total_floats - offset, kBounceFloatsDv);
          CUBE_CUDA_CHECK(cudaMemcpyAsync(h_dv_bounce_[b_slot],
                                          slots_[s].d_dv + offset,
                                          chunk * sizeof(float),
                                          cudaMemcpyDeviceToHost, d2h_stream));
          CUBE_CUDA_CHECK(cudaStreamSynchronize(d2h_stream));
          std::memcpy(h_dst + offset, h_dv_bounce_[b_slot],
                      chunk * sizeof(float));
          offset += chunk;
          b_slot ^= 1;
        }
      }
    }
#else
    (void)desc;
#endif
    if (extra_scalar_floats > 0 && extra_d_scalars && extra_h_scalars) {
      CUBE_CUDA_CHECK(cudaMemcpyAsync(
          extra_h_scalars, extra_d_scalars,
          extra_scalar_floats * sizeof(float), cudaMemcpyDeviceToHost,
          d2h_stream));
    }
    CUBE_CUDA_CHECK(cudaEventRecord(ev_d2h_done_[s], d2h_stream));
  }

  float* host_delta_pool() { return h_dv_pool_; }
  const float* host_delta_pool() const { return h_dv_pool_; }

  cudaEvent_t output_ready_event(int slot_id) const {
    return ev_d2h_done_[slot_id & 1];
  }

  void destroy() {
#ifdef CUDA_TRANSPORT_ZEROCOPY
    unregister_xp();
#endif
    free_host_dv_pool();
#ifndef CUDA_TRANSPORT_ZEROCOPY
    free_bounce();
    for (int s = 0; s < 2; ++s) {
      if (slots_[s].d_xp) {
        (void)cudaFree(slots_[s].d_xp);
        slots_[s].d_xp = nullptr;
      }
      if (slots_[s].d_dv) {
        (void)cudaFree(slots_[s].d_dv);
        slots_[s].d_dv = nullptr;
      }
      slots_[s].d_xp_cap_elems = 0;
      slots_[s].d_dv_cap_floats = 0;
    }
#endif
    if (events_inited_) {
      for (int s = 0; s < 2; ++s) {
        if (ev_h2d_done_[s]) (void)cudaEventDestroy(ev_h2d_done_[s]);
        if (ev_compute_done_[s]) (void)cudaEventDestroy(ev_compute_done_[s]);
        if (ev_d2h_done_[s]) (void)cudaEventDestroy(ev_d2h_done_[s]);
        ev_h2d_done_[s] = nullptr;
        ev_compute_done_[s] = nullptr;
        ev_d2h_done_[s] = nullptr;
#ifndef CUDA_TRANSPORT_ZEROCOPY
        if (ev_xp_bounce_done_[s]) (void)cudaEventDestroy(ev_xp_bounce_done_[s]);
        ev_xp_bounce_done_[s] = nullptr;
#endif
      }
      events_inited_ = false;
#ifndef CUDA_TRANSPORT_ZEROCOPY
      xp_bounce_cursor_ = 0;
#endif
    }
  }

 private:
#ifdef CUDA_TRANSPORT_ZEROCOPY
  void unregister_xp() {
    if (registered_xp_ptr_) {
      (void)cudaHostUnregister(const_cast<int16_t*>(registered_xp_ptr_));
      registered_xp_ptr_ = nullptr;
      registered_xp_bytes_ = 0;
    }
    d_xp_mapped_base_ = nullptr;
  }
#else
  static constexpr size_t kBounceElemsXp = 16ULL * 1024ULL * 1024ULL;
  static constexpr size_t kBounceFloatsDv = 8ULL * 1024ULL * 1024ULL;

  struct Slot {
    int16_t* d_xp = nullptr;
    size_t d_xp_cap_elems = 0;
    float* d_dv = nullptr;
    size_t d_dv_cap_floats = 0;
  };
#endif

  void free_host_dv_pool() {
    if (h_dv_pool_) {
#ifdef CUDA_TRANSPORT_ZEROCOPY
      (void)cudaFreeHost(h_dv_pool_);
#else
      if (dv_pinned_ok_) {
        (void)cudaFreeHost(h_dv_pool_);
      } else {
        std::free(h_dv_pool_);
      }
#endif
      h_dv_pool_ = nullptr;
    }
    h_dv_pool_cap_floats_ = 0;
#ifdef CUDA_TRANSPORT_ZEROCOPY
    d_dv_mapped_base_ = nullptr;
#else
    dv_pinned_ok_ = false;
#endif
  }

#ifndef CUDA_TRANSPORT_ZEROCOPY
  void ensure_xp_bounce() {
    for (int b = 0; b < 2; ++b) {
      if (!h_xp_bounce_[b]) {
        CUBE_CUDA_CHECK(cudaMallocHost(&h_xp_bounce_[b],
                                       kBounceElemsXp * sizeof(int16_t)));
      }
    }
  }

  void ensure_dv_bounce() {
    for (int b = 0; b < 2; ++b) {
      if (!h_dv_bounce_[b]) {
        CUBE_CUDA_CHECK(cudaMallocHost(&h_dv_bounce_[b],
                                       kBounceFloatsDv * sizeof(float)));
      }
    }
  }

  void free_bounce() {
    for (int b = 0; b < 2; ++b) {
      if (h_xp_bounce_[b]) {
        (void)cudaFreeHost(h_xp_bounce_[b]);
        h_xp_bounce_[b] = nullptr;
      }
      if (h_dv_bounce_[b]) {
        (void)cudaFreeHost(h_dv_bounce_[b]);
        h_dv_bounce_[b] = nullptr;
      }
    }
  }
#endif

#ifdef CUDA_TRANSPORT_ZEROCOPY
  const int16_t* registered_xp_ptr_ = nullptr;
  size_t registered_xp_bytes_ = 0;
  const int16_t* d_xp_mapped_base_ = nullptr;
  float* d_dv_mapped_base_ = nullptr;
#else
  Slot slots_[2];
  bool dv_pinned_ok_ = false;
  int16_t* h_xp_bounce_[2] = {nullptr, nullptr};
  float* h_dv_bounce_[2] = {nullptr, nullptr};
  cudaEvent_t ev_xp_bounce_done_[2] = {nullptr, nullptr};
  int xp_bounce_cursor_ = 0;
#endif

  float* h_dv_pool_ = nullptr;
  size_t h_dv_pool_cap_floats_ = 0;

  cudaEvent_t ev_h2d_done_[2] = {nullptr, nullptr};
  cudaEvent_t ev_compute_done_[2] = {nullptr, nullptr};
  cudaEvent_t ev_d2h_done_[2] = {nullptr, nullptr};
  bool events_inited_ = false;
};

}  // namespace cube_gpu
