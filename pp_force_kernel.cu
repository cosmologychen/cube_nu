// CUDA PP 对照纯 CPU 路径（kick.f90 的 PP_Force）：
//   CPU 对细格计数、做前缀和并散放粒子；GPU 生成细格键、用 CUB 排序，再找各格的连续区间。
//   CPU 的 self pp / neigh pp 对粒子对两端累加；GPU 每线程负责一个内部目标粒子，遍历附近粒子。
//   CPU 当场更新 vp；GPU 只把 PP 增量加到独立输出区，随后由主机与 PM3 结果一起归并。
// 这里也定义 CUDA 选卡、scratch 和主机端收尾；这些是 GPU 支撑代码，不是额外的 PP 算法。
#include "cube_gpu_dims.hpp"
#include "gpu_budget.hpp"

#include <cub/device/device_radix_sort.cuh>
#include <cuda_runtime.h>
#include <math.h>
#include <math_constants.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <thread>
#include <vector>

#define CUDA_CHECK(call)                                                       \
  do {                                                                         \
    cudaError_t err = (call);                                                  \
    if (err != cudaSuccess) {                                                  \
      std::fprintf(stderr, "PP CUDA error in %s (%s:%d): %s\n", __FUNCTION__,  \
                   __FILE__, __LINE__, cudaGetErrorString(err));               \
      std::abort();                                                            \
    }                                                                          \
  } while (0)

namespace {

// 运行时维度：由 Fortran 传入的 Layout 在首次进入时填充（线程安全）
static int ng_r = 0, nnt_r = 0, nns_r = 0, ratio_cs_r = 0, nt_r = 0, ntt_r = 0,
           ncb_r = 0, nte_r = 0, nnt3_r = 0, ns3_r = 0;
static std::once_flag dims_once_r;
static void ensure_dims_r() {
  std::call_once(dims_once_r, [] {
    const cube_gpu::Layout& L = cube_gpu::gpu_layout();
    ng_r = static_cast<int>(L.ng);   nnt_r = L.nnt;
    nns_r = L.nns;                   ratio_cs_r = L.ratio_cs;
    nt_r = static_cast<int>(L.nt);   ntt_r = static_cast<int>(L.ntt);
    ncb_r = static_cast<int>(L.ncb); nte_r = static_cast<int>(L.nte);
    nnt3_r = static_cast<int>(L.nnt3); ns3_r = static_cast<int>(L.ns3);
  });
}
// 取一次 Layout 引用（供偏移函数使用；调用前已 ensure）
static const cube_gpu::Layout& ensure_dims_const() {
  ensure_dims_r();
  return cube_gpu::gpu_layout();
}
static double app_runtime() { return cube_gpu::gpu_layout().app; }
static int ncore_runtime() { return cube_gpu::gpu_layout().ncore; }

constexpr int kUnpackThreads = 256;
constexpr int kCellBuildThreads = 256;
constexpr int kPPThreads = 128;

// 这是粗单元的描述符，不是 PP 细格表；细格编号要对该单元内每个粒子单独计算。
struct PPSubCellDesc {
  uint32_t xp_slot_base; // 输入视图的首粒子偏移
  uint32_t dv_base;     // 输出视图的首粒子偏移；buffer 单元用 UINT32_MAX 标记为不写回
  uint32_t pp_offset;   // 该单元在 PP 粒子列表中的起点，打包完成后相对于 chunk
  uint32_t count;       // 粗单元粒子数
  int16_t i_off;
  int16_t j_off;
  int16_t k_off;
  uint16_t sub_local_idx;
  uint8_t ux;
  uint8_t uy;
  uint8_t uz;
  uint8_t pad[5];
};
static_assert(sizeof(PPSubCellDesc) == 32, "PPSubCellDesc must be 32 bytes");

struct PPSubJob {
  int it;
  int tile_idx;
  int tx, ty, tz;
  int ux, uy, uz;
};

// 一个 chunk 里都是同一 iapm 的 subtile，一次执行细格排序和短程力 kernel。
struct PPSubChunk {
  int iapm;                // PM3/PP 网格级别，索引 ratio_sf 与 apm3
  int rcp;                 // 从粗单元到 PP 细格的细化倍数
  int stride_sub;          // 含 buffer 的细格表单边长度
  uint32_t cells_per_sub;  // 每个 subtile 的细格表容量，用来隔开不同 subtile 的排序键
  uint32_t num_subtiles;    // chunk 内任务数
  uint32_t num_particles;  // 排序粒子总数，包括用作邻居的 buffer 粒子
  size_t desc_offset;
  size_t desc_count;
  size_t cub_temp_bytes;
  int end_bit;
};

struct PPState {
  PPSubCellDesc* host_descs_pinned[2] = {nullptr, nullptr};
  size_t host_descs_cap[2] = {0, 0};
  std::vector<PPSubJob> iapm_jobs[7];
  std::vector<PPSubCellDesc> tmp_sub_descs;
  std::vector<PPSubChunk> sub_chunks;
} g_pp;

cube_gpu::GpuRuntimeState g_runtime;
std::mutex g_pp_mutex;
std::once_flag g_gpu_select_once;
bool g_atexit_registered = false;

int get_local_rank() {
  const char* vars[] = {"MPI_LOCALRANKID", "OMPI_COMM_WORLD_LOCAL_RANK",
                        "SLURM_LOCALID", "PMI_LOCAL_RANK", "PMI_RANK"};
  for (const char* var : vars) {
    const char* value = std::getenv(var);
    if (value != nullptr) return std::atoi(value);
  }
  return 0;
}

int get_local_size() {
  const char* vars[] = {"MPI_LOCALNRANKS", "OMPI_COMM_WORLD_LOCAL_SIZE",
                        "SLURM_NTASKS_PER_NODE", "PMI_LOCAL_SIZE", "PMI_SIZE"};
  for (const char* var : vars) {
    const char* value = std::getenv(var);
    if (value != nullptr) {
      const int v = std::atoi(value);
      if (v > 0) return v;
    }
  }
  return 1;
}

int g_selected_device = 0;
std::atomic<bool> g_gpu_selected{false};
int g_ranks_per_gpu = 1;

void ensure_runtime_streams_and_scalars() {
  if (!g_runtime.streams_inited) {
    CUDA_CHECK(cudaStreamCreateWithFlags(&g_runtime.s_h2d, cudaStreamNonBlocking));
    CUDA_CHECK(cudaStreamCreateWithFlags(&g_runtime.s_comp, cudaStreamNonBlocking));
    CUDA_CHECK(cudaStreamCreateWithFlags(&g_runtime.s_d2h, cudaStreamNonBlocking));
    CUDA_CHECK(cudaMalloc(&g_runtime.d_f2_slots, 4ULL * sizeof(float)));
    CUDA_CHECK(cudaMallocHost(&g_runtime.h_f2_slots, 4ULL * sizeof(float)));
    std::memset(g_runtime.h_f2_slots, 0, 4ULL * sizeof(float));
    g_runtime.streams_inited = true;
  }
}

// 与 PM3 的 ensure_pinned_cells_slot 同类：为所选槽保留足够的锁页主机缓冲区。
// req_count 以 PPSubCellDesc 为单位；只在容量不足时重新分配，结果写入 g_pp。
void ensure_pp_descs_slot(int slot, size_t req_count) {
  const int s = slot & 1;
  if (req_count <= g_pp.host_descs_cap[s]) return;
  const size_t new_cap = std::max<size_t>(
      req_count, g_pp.host_descs_cap[s] + g_pp.host_descs_cap[s] / 2 + 4096);
  if (g_pp.host_descs_pinned[s]) {
    CUDA_CHECK(cudaFreeHost(g_pp.host_descs_pinned[s]));
    g_pp.host_descs_pinned[s] = nullptr;
  }
  CUDA_CHECK(cudaMallocHost(&g_pp.host_descs_pinned[s], new_cap * sizeof(PPSubCellDesc)));
  g_pp.host_descs_cap[s] = new_cap;
}

void runtime_cleanup_internal() {
  if (g_gpu_selected.load(std::memory_order_acquire)) {
    (void)cudaSetDevice(g_selected_device);
  }
  if (g_runtime.streams_inited) {
    if (g_runtime.s_h2d) (void)cudaStreamSynchronize(g_runtime.s_h2d);
    if (g_runtime.s_comp) (void)cudaStreamSynchronize(g_runtime.s_comp);
    if (g_runtime.s_d2h) (void)cudaStreamSynchronize(g_runtime.s_d2h);
  }
  g_runtime.transport.destroy();
  if (g_runtime.d_scratch) {
    (void)cudaFree(g_runtime.d_scratch);
    g_runtime.d_scratch = nullptr;
    g_runtime.d_scratch_cap = 0;
  }
  if (g_runtime.d_f2_slots) {
    (void)cudaFree(g_runtime.d_f2_slots);
    g_runtime.d_f2_slots = nullptr;
  }
  if (g_runtime.h_f2_slots) {
    (void)cudaFreeHost(g_runtime.h_f2_slots);
    g_runtime.h_f2_slots = nullptr;
  }
  if (g_runtime.s_h2d) {
    (void)cudaStreamDestroy(g_runtime.s_h2d);
    g_runtime.s_h2d = nullptr;
  }
  if (g_runtime.s_comp) {
    (void)cudaStreamDestroy(g_runtime.s_comp);
    g_runtime.s_comp = nullptr;
  }
  if (g_runtime.s_d2h) {
    (void)cudaStreamDestroy(g_runtime.s_d2h);
    g_runtime.s_d2h = nullptr;
  }
  g_runtime.streams_inited = false;
  for (int s = 0; s < 2; ++s) {
    if (g_pp.host_descs_pinned[s]) {
      (void)cudaFreeHost(g_pp.host_descs_pinned[s]);
      g_pp.host_descs_pinned[s] = nullptr;
    }
    g_pp.host_descs_cap[s] = 0;
  }
}

void pp_atexit_cleanup() {
  runtime_cleanup_internal();
}

int ceil_log2_u64(uint64_t val) {
  int b = 1;
  while ((1ULL << b) < val && b < 32) ++b;
  return b;
}

// 描述符按粒子范围起点 pp_offset 排列；找最后一个 pp_offset <= ip1 的描述符。
// 例：起点为 0、12、20 时，粒子编号 17 落在 [12,20)，即第二个描述符、单元内偏移 5。
// lo/hi 都包含在候选区间内；mid 向上取整，使 lo=mid 时搜索区间仍然缩小。
__device__ __forceinline__ int find_cell_in_range(
    const PPSubCellDesc* __restrict__ descs, int lo, int hi, uint32_t ip1) {
  while (lo < hi) {
    const int mid = lo + ((hi - lo + 1) >> 1);
    if (descs[mid].pp_offset <= ip1) {
      lo = mid;
    } else {
      hi = mid - 1;
    }
  }
  return lo;
}

// 对应 PP_Force 的 Pass 1：由 ZIPX 位置确定 PP 细格。CPU 给 cell_count 加一；GPU 为排序生成键。
// 一个 block 先用共享变量限定描述符搜索范围，再由各线程查找自己的粒子。
__global__ void pp_sub_unpack_keys_kernel(
    const PPSubCellDesc* __restrict__ cell_descs, int num_cells, uint32_t N,
    cube_gpu::ParticleReadView xp_view, int rcp, int ntt, int stride_sub,
    uint32_t cells_per_sub, uint32_t* __restrict__ keys,
    uint32_t* __restrict__ values, uint32_t* __restrict__ cell_of_p) {
  __shared__ int s_c_lo;
  __shared__ int s_c_hi;

  const uint32_t block_first = blockIdx.x * blockDim.x;
  if (block_first >= N || num_cells <= 0) return;

  if (threadIdx.x == 0) {
    s_c_lo = find_cell_in_range(cell_descs, 0, num_cells - 1, block_first);
    uint32_t block_last = block_first + blockDim.x - 1;
    if (block_last >= N) block_last = N - 1;
    s_c_hi = find_cell_in_range(cell_descs, s_c_lo, num_cells - 1, block_last);
  }
  __syncthreads();

  // 最后一块可能不满；越界线程必须先通过上面的块内同步，之后才能各自退出。
  const uint32_t ip1 = block_first + threadIdx.x;
  if (ip1 >= N) return;

  const int c =
      (s_c_lo == s_c_hi)
          ? s_c_lo
          : find_cell_in_range(cell_descs, s_c_lo, s_c_hi, ip1);
  const PPSubCellDesc d = cell_descs[c];
  const uint32_t l = ip1 - d.pp_offset;
  const uint32_t xp_idx = d.xp_slot_base + l;
  const int16_t* __restrict__ xp = xp_view.d_xp;
  const size_t xp_off = static_cast<size_t>(xp_idx) * 3ULL;

  // 直接从 ZIPX int16 原码用整数计算 PP 细格号，彻底绕过浮点舍入，并做边界保护
  const uint32_t u0 = static_cast<uint16_t>(xp[xp_off + 0]);
  const uint32_t u1 = static_cast<uint16_t>(xp[xp_off + 1]);
  const uint32_t u2 = static_cast<uint16_t>(xp[xp_off + 2]);

  const uint32_t urcp = static_cast<uint32_t>(rcp);
  const int sub0 = static_cast<int>((urcp * (2u * u0 + 1u)) >> 17);
  const int sub1 = static_cast<int>((urcp * (2u * u1 + 1u)) >> 17);
  const int sub2 = static_cast<int>((urcp * (2u * u2 + 1u)) >> 17);

  int c0 = rcp * (static_cast<int>(d.i_off) - static_cast<int>(d.ux) * ntt + 1) + sub0;
  int c1 = rcp * (static_cast<int>(d.j_off) - static_cast<int>(d.uy) * ntt + 1) + sub1;
  int c2 = rcp * (static_cast<int>(d.k_off) - static_cast<int>(d.uz) * ntt + 1) + sub2;

  // 注意这里的边界处理：GPU 把键夹到扩展细格表内；CPU Pass 1 对超出 [0, npgrid+1] 的项打跳过标记。
  // 对照物理路径时不要把这两段细格建表当成逐行相同的实现。
  const int max_c = stride_sub - 1;
  if (c0 < 0) c0 = 0; else if (c0 > max_c) c0 = max_c;
  if (c1 < 0) c1 = 0; else if (c1 > max_c) c1 = max_c;
  if (c2 < 0) c2 = 0; else if (c2 > max_c) c2 = max_c;

  const uint32_t u_s = static_cast<uint32_t>(stride_sub);
  const uint32_t local_key =
      (static_cast<uint32_t>(c2) * u_s + static_cast<uint32_t>(c1)) * u_s +
      static_cast<uint32_t>(c0);

  // 键同时包含 chunk 内的 subtile 编号与细格编号，避免不同 subtile 的同名细格被混为一格。
  keys[ip1] = static_cast<uint32_t>(d.sub_local_idx) * cells_per_sub + local_key;
  values[ip1] = ip1;                       // 排序时随键一起移动的原粒子编号
  cell_of_p[ip1] = static_cast<uint32_t>(c); // 不参与排序；用原粒子编号查所属粗单元
}

// 对应 PP_Force 填充 xf / ip_local 的步骤：按排序后的原粒子编号取坐标和写回位置。
// GPU 把坐标平移到 subtile 原点，粒子间距离不变；用 dv_idx 哨兵区分写回粒子和 buffer 邻居，
// 不依赖 CPU 实现中「内部粒子排在连续前缀」的布局。
__global__ void pp_sub_gather_unpack_sorted_kernel(
    uint32_t N, const uint32_t* __restrict__ values_sorted,
    const uint32_t* __restrict__ cell_of_p,
    const PPSubCellDesc* __restrict__ cell_descs,
    cube_gpu::ParticleReadView xp_view, int ratio_cs, int ntt,
    float* __restrict__ xf0_sorted, float* __restrict__ xf1_sorted,
    float* __restrict__ xf2_sorted, uint32_t* __restrict__ dv_idx_sorted) {
  const uint32_t s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= N) return;

  const uint32_t ori = values_sorted[s];
  const uint32_t c = cell_of_p[ori];
  const PPSubCellDesc d = cell_descs[c];
  const uint32_t l = ori - d.pp_offset;
  const uint32_t xp_idx = d.xp_slot_base + l;
  const int16_t* __restrict__ xp = xp_view.d_xp;
  const size_t xp_off = static_cast<size_t>(xp_idx) * 3ULL;

  // 生成排序键只需要整数格号；这里才恢复格内分数，供后续计算真实粒子间距。
  // 三个方向分开存为三个连续数组；同一 s 取三个数组的元素就得到同一粒子的位置。
  const float px = (static_cast<float>(static_cast<uint16_t>(xp[xp_off + 0])) + 0.5f) *
                   (1.0f / 65536.0f);
  const float py = (static_cast<float>(static_cast<uint16_t>(xp[xp_off + 1])) + 0.5f) *
                   (1.0f / 65536.0f);
  const float pz = (static_cast<float>(static_cast<uint16_t>(xp[xp_off + 2])) + 0.5f) *
                   (1.0f / 65536.0f);

  const int di = static_cast<int>(d.i_off) - static_cast<int>(d.ux) * ntt;
  const int dj = static_cast<int>(d.j_off) - static_cast<int>(d.uy) * ntt;
  const int dk = static_cast<int>(d.k_off) - static_cast<int>(d.uz) * ntt;
  const float f_ratio_cs = static_cast<float>(ratio_cs);
  xf0_sorted[s] = f_ratio_cs * (static_cast<float>(di) + px);
  xf1_sorted[s] = f_ratio_cs * (static_cast<float>(dj) + py);
  xf2_sorted[s] = f_ratio_cs * (static_cast<float>(dk) + pz);
  dv_idx_sorted[s] = (d.dv_base != UINT32_MAX) ? (d.dv_base + l) : UINT32_MAX;
}

// 对应 CPU 的 cell_start / cell_count 邻居索引，但此处从排序边界求出 [start, end) 半开区间；
// 空细格的 start/end 保持清零，后面的邻居循环自然不访问它。
__global__ void build_cell_start_end_kernel(
    const uint32_t* __restrict__ keys_sorted, uint32_t N,
    int* __restrict__ cell_start, int* __restrict__ cell_end) {
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= N) return;

  const uint32_t k = keys_sorted[i];
  if (i == 0 || keys_sorted[i - 1] != k) cell_start[k] = static_cast<int>(i);
  if (i == N - 1 || keys_sorted[i + 1] != k) cell_end[k] = static_cast<int>(i + 1);
}

// 对照 CPU 的 F_ra_inline：分段 TSC 力核，用 Horner 形式计算多项式。
__device__ __forceinline__ float F_ra_dev(float r, float apm) {
  const float t = 2.0f * r / apm;
  if (apm == 0.0f || t > 2.0f) {
    return 1.0f / (r * r);
  } else if (t > 1.0f) {
    return (1.0f / 35.0f / (apm * apm)) *
           (((((((7.0f * t - 48.0f) * t + 70.0f) * t + 224.0f) * t - 840.0f) * t + 896.0f) * t - 224.0f)
            + 12.0f / (t * t));
  } else if (t > 0.0f) {
    return (1.0f / 35.0f / (apm * apm)) *
           (t * (224.0f + (t * t) * (-224.0f + t * (70.0f + t * (48.0f - 21.0f * t)))));
  }
  return 0.0f;
}

// 对照 CPU 的 F_pp_inline：同一分段短程修正公式，浮点运算次序不要求逐位一致。
__device__ __forceinline__ float F_pp_dev(float r, float app, float apm) {
  if (r > app && r > 0.5f * apm && r < apm) {
    const float e = 2.0f * r / apm;
    const float u = 2.0f * (apm - r) / apm;
    const float u2 = u * u;
    return (u2 * u2 * u) * (((7.0f * e + 22.0f) * e + 10.0f) * e + 4.0f) /
           (35.0f * apm * apm * e * e);
  }
  return F_ra_dev(r, app) - F_ra_dev(r, apm);
}

__device__ __forceinline__ void atomicMaxFloatNonNeg(float* addr, float val) {
  int* addr_i = reinterpret_cast<int*>(addr);
  int old = *addr_i;
  const int v = __float_as_int(val);
  while (old < v) {
    const int assumed = old;
    old = atomicCAS(addr_i, assumed, v);
    if (old == assumed) break;
  }
}

// 对应 CPU PP_Force 的 self pp、neigh pp 和 update v 三段。
// CPU 对一对粒子同时累加正负两端；GPU 每个线程只累加一个内部目标粒子的力，
// 因而两个内部粒子互为邻居时会分别计算，不需要对另一粒子的力做原子加法。
// buffer 粒子可作为邻居提供力，但没有速度增量写回位置。
__global__ void pp_sub_force_and_update_kernel(
    const float* __restrict__ xf0, const float* __restrict__ xf1,
    const float* __restrict__ xf2, const uint32_t* __restrict__ dv_idx_sorted,
    const uint32_t* __restrict__ keys_sorted, uint32_t N, int stride_sub,
    uint32_t cells_per_sub, int rcp, int ratio_cs, float pp_range, float app_local,
    float mass_pp, float a_mid, float dt, const int* __restrict__ cell_start,
    const int* __restrict__ cell_end, cube_gpu::VelocityDeltaWriteView dv_view,
    float* __restrict__ f2_global) {
  const uint32_t outer = blockIdx.x * blockDim.x + threadIdx.x;
  float f2 = 0.0f;

  if (outer < N) {
    const uint32_t dv_idx = dv_idx_sorted[outer];
    if (dv_idx != UINT32_MAX) {
      // outer 是排序后的位置，dv_idx 才是速度增量的写回位置。二者随粒子重排后通常不同。
      // 由排序键反推出 chunk 内的 subtile 和细格坐标；g_base 保证邻居搜索不跨 subtile。
      const uint32_t key = keys_sorted[outer];
      const uint32_t g = key / cells_per_sub;
      const uint32_t local_key = key - g * cells_per_sub;
      const uint32_t g_base = g * cells_per_sub;
      const uint32_t s2_stride = static_cast<uint32_t>(stride_sub) * stride_sub;
      const int c2 = static_cast<int>(local_key / s2_stride);
      const int rem = static_cast<int>(local_key - static_cast<uint32_t>(c2) * s2_stride);
      const int c1 = rem / stride_sub;
      const int c0 = rem - c1 * stride_sub;

      const float xo = xf0[outer], yo = xf1[outer], zo = xf2[outer];
      float ax = 0.0f, ay = 0.0f, az = 0.0f;
      const float pp2 = pp_range * pp_range;
      // 先把力的截断半径换算成细格搜索范围；真正是否相互作用仍以粒子间 r² 判断。
      const int r_cell =
          static_cast<int>(ceilf(pp_range * static_cast<float>(rcp) /
                                 static_cast<float>(ratio_cs)));

      for (int kk = -r_cell; kk <= r_cell; ++kk) {
        const int nk2 = c2 + kk;
        if (static_cast<unsigned>(nk2) >= static_cast<unsigned>(stride_sub))
          continue;
        for (int jj = -r_cell; jj <= r_cell; ++jj) {
          const int nj1 = c1 + jj;
          if (static_cast<unsigned>(nj1) >= static_cast<unsigned>(stride_sub))
            continue;
          for (int ii = -r_cell; ii <= r_cell; ++ii) {
            const int ni0 = c0 + ii;
            if (static_cast<unsigned>(ni0) >= static_cast<unsigned>(stride_sub))
              continue;
            const uint32_t nidx =
                g_base +
                static_cast<uint32_t>((nk2 * stride_sub + nj1) * stride_sub + ni0);
            const int in0 = cell_start[nidx];
            const int in1 = cell_end[nidx];
            for (int inner = in0; inner < in1; ++inner) {
              const float dx = xf0[inner] - xo;
              const float dy = xf1[inner] - yo;
              const float dz = xf2[inner] - zo;
              const float r2 = dx * dx + dy * dy + dz * dz;
              // r²>0 排除自身和零间距；通过截断测试后才求 1/r 和 r。
              // F_pp_dev 返回径向力的标量系数，乘 (dx,dy,dz)/r 得到各分量。
              if (r2 > 0.0f && r2 < pp2) {
                const float invr = rsqrtf(r2);
                const float r = r2 * invr;
                const float fpp = F_pp_dev(r, app_local, pp_range);
                const float g = fpp * invr;
                ax += g * dx;
                ay += g * dy;
                az += g * dz;
              }
            }
          }
        }
      }

      // 对应 CPU 的 f1=af*mass_scale 与 v_scale=a_mid*dt/(6*pi)：算力平方，另把 Δv 加到 PM3 的输出区。
      const float fax = ax * mass_pp;
      const float fay = ay * mass_pp;
      const float faz = az * mass_pp;
      f2 = fax * fax + fay * fay + faz * faz;
      const float coef = a_mid * dt / (6.0f * CUDART_PI_F);
      float* __restrict__ d_dv = dv_view.d_dv;
      const size_t out_off = static_cast<size_t>(dv_idx) * 3ULL;
      d_dv[out_off + 0] += fax * coef;
      d_dv[out_off + 1] += fay * coef;
      d_dv[out_off + 2] += faz * coef;
    }
  }

  // 每块先在共享内存求最大值，再由一个线程原子更新 PP 的输出标量。
  // 越界线程和 buffer 粒子贡献 0，但不能在此之前 return：这一块的所有线程要一起到达同步。
  // off 每轮减半，前半线程把两个位置的最大值存回前半；最后只剩 sf2[0] 含全块最大值。
  __shared__ float sf2[kPPThreads];
  sf2[threadIdx.x] = f2;
  __syncthreads();
  for (int off = blockDim.x / 2; off > 0; off >>= 1) {
    if (threadIdx.x < off) sf2[threadIdx.x] = fmaxf(sf2[threadIdx.x], sf2[threadIdx.x + off]);
    __syncthreads();
  }
  if (threadIdx.x == 0) atomicMaxFloatNonNeg(f2_global, sf2[0]);
}

}  // namespace

// 选卡和运行时初始化：把本机 rank 映射到可见 CUDA 设备；纯 CPU 的 PP_Force 无对应步骤。
extern "C" void c_select_gpu_for_image() {
  std::call_once(g_gpu_select_once, []() {
    int gpu_count = 0;
    CUDA_CHECK(cudaGetDeviceCount(&gpu_count));
    if (gpu_count < 1) {
      std::fprintf(stderr, "No CUDA GPU is visible\n");
      std::abort();
    }
    const int local_rank = get_local_rank();
    const int local_size = get_local_size();
    g_selected_device = (local_rank >= 0) ? (local_rank % gpu_count) : 0;
    g_ranks_per_gpu = std::max(1, (local_size + gpu_count - 1) / gpu_count);
    CUDA_CHECK(cudaSetDevice(g_selected_device));
    g_gpu_selected.store(true, std::memory_order_release);
    cudaDeviceProp prop{};
    CUDA_CHECK(cudaGetDeviceProperties(&prop, g_selected_device));
    std::fprintf(stderr,
                 "[GPU bind] local rank %d/%d -> CUDA device %d/%d (%s, ranks_per_gpu=%d)\n",
                 local_rank, local_size, g_selected_device, gpu_count, prop.name,
                 g_ranks_per_gpu);
    if (!g_atexit_registered) {
      std::atexit(pp_atexit_cleanup);
      g_atexit_registered = true;
    }
  });
  CUDA_CHECK(cudaSetDevice(g_selected_device));
}

extern "C" void c_bind_selected_gpu_if_inited() {
  if (g_gpu_selected.load(std::memory_order_acquire)) {
    (void)cudaSetDevice(g_selected_device);
  }
}

extern "C" int c_gpu_ranks_per_device() {
  return g_ranks_per_gpu;
}

extern "C" cube_gpu::GpuRuntimeState* c_get_gpu_runtime_state() {
  ensure_runtime_streams_and_scalars();
  return &g_runtime;
}

extern "C" void c_ensure_gpu_scratch_and_slots(size_t scratch_bytes,
                                               size_t max_n_buf,
                                               size_t max_n_phys,
                                               size_t budget_bytes) {
  ensure_runtime_streams_and_scalars();
  const size_t greens_bytes = c_pm3_greens_device_bytes();
  const size_t f2_bytes = 4ULL * sizeof(float);
  const size_t max_slot_budget =
      (budget_bytes > greens_bytes + f2_bytes + scratch_bytes)
          ? (budget_bytes - greens_bytes - f2_bytes - scratch_bytes)
          : 0ULL;

  const size_t total_after_reuse =
      greens_bytes + f2_bytes + g_runtime.d_scratch_cap +
      g_runtime.transport.device_slot_bytes();

  if (g_runtime.d_scratch &&
      (scratch_bytes > g_runtime.d_scratch_cap ||
       (budget_bytes > 0 && total_after_reuse > budget_bytes))) {
    CUDA_CHECK(cudaStreamSynchronize(g_runtime.s_comp));
    CUDA_CHECK(cudaFree(g_runtime.d_scratch));
    g_runtime.d_scratch = nullptr;
    g_runtime.d_scratch_cap = 0;
  }

  g_runtime.transport.ensure_slots(max_n_buf, max_n_phys, max_slot_budget);

  if (!g_runtime.d_scratch && scratch_bytes > 0) {
    CUDA_CHECK(cudaMalloc(&g_runtime.d_scratch, scratch_bytes));
    g_runtime.d_scratch_cap = scratch_bytes;
  }
}

extern "C" void c_pp_query_scratch_floor(size_t max_sub_particles, int max_rcp,
                                         size_t* out_scratch_bytes) {
  ensure_dims_r();
  const int stride_sub = (ntt_r + 2) * max_rcp;
  const size_t cells_per_sub =
      static_cast<size_t>(stride_sub) * stride_sub * stride_sub;
  const int end_bit = ceil_log2_u64(cells_per_sub);
  cub::DoubleBuffer<uint32_t> k_dummy(nullptr, nullptr);
  cub::DoubleBuffer<uint32_t> v_dummy(nullptr, nullptr);
  size_t cub_temp = 0;
  if (max_sub_particles > 0) {
    CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        nullptr, cub_temp, k_dummy, v_dummy, static_cast<int>(max_sub_particles),
        0, end_bit, nullptr));
  }
  const size_t max_sub_cells =
      static_cast<size_t>((ntt_r + 2) * (ntt_r + 2) * (ntt_r + 2));
  if (out_scratch_bytes) {
    *out_scratch_bytes = cube_gpu::pp_scratch_required_bytes(
        max_sub_particles, 1, max_sub_cells, cells_per_sub, cub_temp);
  }
}

namespace {

template <typename Fn>
void run_parallel_dynamic(int count, int max_threads, Fn&& fn) {
  if (count <= 0) return;
  const int nthreads = std::max(1, std::min(count, max_threads));
  if (nthreads <= 1) {
    for (int idx = 0; idx < count; ++idx) fn(idx);
    return;
  }
  std::atomic<int> next_idx{0};
  std::vector<std::thread> workers;
  workers.reserve(static_cast<size_t>(nthreads - 1));
  auto worker_loop = [&]() {
    while (true) {
      const int idx = next_idx.fetch_add(1, std::memory_order_relaxed);
      if (idx >= count) break;
      fn(idx);
    }
  };
  for (int t = 1; t < nthreads; ++t) {
    workers.emplace_back(worker_loop);
  }
  worker_loop();
  for (std::thread& th : workers) th.join();
}

}  // namespace

// 主机端收尾：对照 pm_thread / PP_Force 最后直接更新 vp 并求 vmax 的部分。
// GPU 路径在此一次加上输出区的增量，并根据 ZIPV 决定是否解压、重压缩；这不是设备 kernel。
extern "C" void c_merge_tiles_mt(const int* tile_indices, int count,
                                 const cube_gpu::TileMeta* tiles,
                                 const cube_gpu::RowPhysMeta* rows,
                                 const int* rhoc_raw,
                                 const float* h_dv_pool, void* vp,
                                 const float* vfield, float sigma_vi_merge,
                                 float* tile_vmax_out) {
  if (count <= 0) return;
  ensure_dims_r();
  run_parallel_dynamic(count, ncore_runtime(), [&](int idx) {
    const int t = tile_indices[idx];
    float local_vmax[3] = {0.0f, 0.0f, 0.0f};
    cube_gpu::merge_tile_to_vp_any(
        t, tiles[t], &rows[static_cast<size_t>(t) * nt_r * nt_r], rhoc_raw,
        h_dv_pool, vp, vfield, sigma_vi_merge,
        tile_vmax_out ? local_vmax : nullptr);
    if (tile_vmax_out) {
      tile_vmax_out[idx * 3 + 0] = local_vmax[0];
      tile_vmax_out[idx * 3 + 1] = local_vmax[1];
      tile_vmax_out[idx * 3 + 2] = local_vmax[2];
    }
  });
}

extern "C" void c_compute_tiles_vmax_mt(const int* tile_indices, int count,
                                        const cube_gpu::TileMeta* tiles,
                                        const cube_gpu::RowPhysMeta* rows,
                                        const int* rhoc_raw,
                                        const void* vp, const float* vfield,
                                        float sigma_vi_merge,
                                        float* tile_vmax_out) {
  if (count <= 0) return;
  ensure_dims_r();
  run_parallel_dynamic(count, ncore_runtime(), [&](int idx) {
    const int t = tile_indices[idx];
    float local_vmax[3] = {0.0f, 0.0f, 0.0f};
    cube_gpu::compute_tile_vmax_any(
        tiles[t], &rows[static_cast<size_t>(t) * nt_r * nt_r], rhoc_raw, vp,
        vfield, sigma_vi_merge, local_vmax);
    if (tile_vmax_out) {
      tile_vmax_out[idx * 3 + 0] = local_vmax[0];
      tile_vmax_out[idx * 3 + 1] = local_vmax[1];
      tile_vmax_out[idx * 3 + 2] = local_vmax[2];
    }
  });
}

// 主机端批次入口，对照 kick 的纯 CPU PP 循环逐个调用 PP_Force。
// 任务池决定哪些 subtile 由 GPU 计算；这里按 iapm 分组、打包，再按 scratch 容量分块提交。
extern "C" int c_pp_run_batch(const cube_gpu::BatchExecContext* ctx,
                              const int* ratio_sf, const float* apm3,
                              const int* rhoc_raw, const int64_t* idx_b_r_raw,
                              float mass_pp, float a_mid, float dt,
                              double* pt_sum_out, double* pack_sec_out,
                              int* sub_chunks_out) {
  ensure_dims_r();
  std::lock_guard<std::mutex> lk(g_pp_mutex);
  const auto t_pack0 = std::chrono::steady_clock::now();

  for (int iapm = 2; iapm <= 6; ++iapm) g_pp.iapm_jobs[iapm].clear();

  const int num_tiles_batch = ctx->tile_end - ctx->tile_begin;
  for (int t = ctx->tile_begin; t < ctx->tile_end; ++t) {
    const cube_gpu::TileMeta& tm = ctx->tiles[t];
    const int sub_base = t * nns_r * nns_r * nns_r;
    for (int sz = 0; sz < nns_r; ++sz) {
      for (int sy = 0; sy < nns_r; ++sy) {
        for (int sx = 0; sx < nns_r; ++sx) {
          const int loc = sub_base + (sz * nns_r + sy) * nns_r + sx;
          if (ctx->subtile_mask && ctx->subtile_mask[loc] == 0) continue;
          const int iapm = ctx->ires_by_loc[loc];
          const int it = ctx->subtile_owner[loc];
          PPSubJob jb{it, t, tm.tx, tm.ty, tm.tz, sx, sy, sz};
          g_pp.iapm_jobs[iapm].push_back(jb);
        }
      }
    }
  }

  const size_t max_descs_est =
      static_cast<size_t>(num_tiles_batch) * (nns_r * nns_r * nns_r) *
      static_cast<size_t>((ntt_r + 2) * (ntt_r + 2) * (ntt_r + 2));
  const int slot = ctx->slot_id & 1;
  ensure_pp_descs_slot(slot, std::max<size_t>(max_descs_est, 1024ULL));
  PPSubCellDesc* h_descs_base = g_pp.host_descs_pinned[slot];
  size_t total_descs_written = 0;

  g_pp.sub_chunks.clear();
  double pt_batch = 0.0;
  const cudaStream_t stream = ctx->compute_stream;
  cub::DoubleBuffer<uint32_t> k_dummy(nullptr, nullptr);
  cub::DoubleBuffer<uint32_t> v_dummy(nullptr, nullptr);

  for (int iapm = 2; iapm <= 6; ++iapm) {
    const std::vector<PPSubJob>& jobs = g_pp.iapm_jobs[iapm];
    if (jobs.empty()) continue;

    const int rcp = ratio_sf[iapm - 1];
    const int stride_sub = (ntt_r + 2) * rcp;
    const uint32_t cells_per_sub =
        static_cast<uint32_t>(stride_sub) * stride_sub * stride_sub;
    const uint32_t max_sub_u32 = UINT32_MAX / cells_per_sub;

    uint32_t cur_M = 0;
    uint32_t cur_N = 0;
    size_t cur_desc_off = total_descs_written;
    size_t cur_desc_cnt = 0;
    size_t cur_cub_temp = 0;
    int cur_end_bit = 1;

    auto flush_chunk = [&]() {
      if (cur_M == 0 || cur_N == 0) {
        cur_M = 0;
        cur_N = 0;
        cur_desc_off = total_descs_written;
        cur_desc_cnt = 0;
        return;
      }
      PPSubChunk sc{};
      sc.iapm = iapm;
      sc.rcp = rcp;
      sc.stride_sub = stride_sub;
      sc.cells_per_sub = cells_per_sub;
      sc.num_subtiles = cur_M;
      sc.num_particles = cur_N;
      sc.desc_offset = cur_desc_off;
      sc.desc_count = cur_desc_cnt;
      sc.cub_temp_bytes = cur_cub_temp;
      sc.end_bit = cur_end_bit;
      g_pp.sub_chunks.push_back(sc);
      cur_M = 0;
      cur_N = 0;
      cur_desc_off = total_descs_written;
      cur_desc_cnt = 0;
      cur_cub_temp = 0;
      cur_end_bit = 1;
    };

    for (const PPSubJob& jb : jobs) {
      g_pp.tmp_sub_descs.clear();
      uint32_t sub_N = 0;

      const int tx = jb.tx, ty = jb.ty, tz = jb.tz;
      const int t = jb.tile_idx;
      const cube_gpu::TileMeta& tm = ctx->tiles[t];
      const cube_gpu::RowPhysMeta* trows =
          &ctx->rows[static_cast<size_t>(t) * nt_r * nt_r];
      const uint32_t tile_dv_in_batch =
          static_cast<uint32_t>(tm.dv_begin - ctx->dv_begin_idx);

      const int a[3] = {jb.ux * ntt_r + ncb_r, jb.uy * ntt_r + ncb_r, jb.uz * ntt_r + ncb_r};
      const int e[3] = {(jb.ux + 1) * ntt_r + ncb_r - 1,
                        (jb.uy + 1) * ntt_r + ncb_r - 1,
                        (jb.uz + 1) * ntt_r + ncb_r - 1};
      const int q_begin = a[0] - 1;
      const int q_end = e[0] + 1;

      // 和 CPU Pass 1 一样遍历内部范围及每侧一层粗网格 buffer，并从 idx_b_r 和 rhoc 算粒子起点。
      for (int k = a[2] - 1; k <= e[2] + 1; ++k) {
        const bool active_z = (k >= a[2] && k <= e[2]);
        for (int j = a[1] - 1; j <= e[1] + 1; ++j) {
          const bool active_yz = active_z && (j >= a[1] && j <= e[1]);
          cube_gpu::RowPhysMeta rm{};
          if (active_yz) rm = trows[(k - ncb_r) * nt_r + (j - ncb_r)];

          const size_t row_base =
              cube_gpu::rhoc_offset(ensure_dims_const(), 0, j, k, tx, ty, tz);
          const int* row_rhoc = rhoc_raw + row_base;
          const int64_t row_end_idx =
              idx_b_r_raw[cube_gpu::idxb_offset(ensure_dims_const(), j, k, tx, ty, tz)];
          int64_t sum = 0;
          for (int q = q_begin; q < nte_r; ++q) sum += row_rhoc[q];

          for (int i = q_begin; i <= q_end; ++i) {
            const int cnt = row_rhoc[i];
            const bool is_real = active_yz && (i >= a[0] && i <= e[0]);
            if (cnt > 0) {
              const int64_t base64 = row_end_idx - sum;
              if (is_real) {
                pt_batch += static_cast<double>(cnt);
              }
              PPSubCellDesc cd{};
              cd.xp_slot_base = static_cast<uint32_t>(
                  static_cast<uint64_t>(base64) - ctx->xp_begin_idx);
              cd.dv_base =
                  is_real
                      ? (tile_dv_in_batch + rm.tile_dv_offset +
                         static_cast<uint32_t>(static_cast<uint64_t>(base64) -
                                               rm.xp_phys_start))
                      : UINT32_MAX;
              cd.pp_offset = sub_N;  // offset within this subtile first
              cd.count = static_cast<uint32_t>(cnt);
              cd.i_off = static_cast<int16_t>(i - ncb_r);
              cd.j_off = static_cast<int16_t>(j - ncb_r);
              cd.k_off = static_cast<int16_t>(k - ncb_r);
              cd.sub_local_idx = 0;
              cd.ux = static_cast<uint8_t>(jb.ux);
              cd.uy = static_cast<uint8_t>(jb.uy);
              cd.uz = static_cast<uint8_t>(jb.uz);
              g_pp.tmp_sub_descs.push_back(cd);
              sub_N += static_cast<uint32_t>(cnt);
            }
            sum -= cnt;
          }
        }
      }

      if (sub_N == 0 || g_pp.tmp_sub_descs.empty()) continue;

      // 加入下一个 subtile 前检查键宽、粒子数上限和 scratch。若装不下就封存当前 chunk；
      // CPU 逐 subtile 建表，不需要这一层显存打包。
      auto check_fits = [&](uint32_t cand_M, uint32_t cand_N, size_t cand_cells,
                            size_t& out_cub, int& out_bits) -> bool {
        if (cand_M > max_sub_u32 || cand_M > 65535U ||
            static_cast<uint64_t>(cand_N) > static_cast<uint64_t>(INT32_MAX)) {
          return false;
        }
        const uint64_t tot_cells =
            static_cast<uint64_t>(cand_M) * static_cast<uint64_t>(cells_per_sub);
        out_bits = ceil_log2_u64(tot_cells);
        out_cub = 0;
        CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
            nullptr, out_cub, k_dummy, v_dummy, static_cast<int>(cand_N), 0,
            out_bits, stream));
        const size_t req = cube_gpu::pp_scratch_required_bytes(
            cand_N, cand_M, cand_cells, cells_per_sub, out_cub);
        return req <= ctx->d_scratch_bytes;
      };

      size_t cand_cub = 0;
      int cand_bits = 1;
      const uint32_t cand_M = cur_M + 1;
      const uint64_t cand_N64 = static_cast<uint64_t>(cur_N) + sub_N;
      const size_t cand_cells = cur_desc_cnt + g_pp.tmp_sub_descs.size();

      bool fits = (cand_N64 <= static_cast<uint64_t>(INT32_MAX)) &&
                  check_fits(cand_M, static_cast<uint32_t>(cand_N64),
                             cand_cells, cand_cub, cand_bits);
      if (!fits) {
        if (cur_M > 0) {
          flush_chunk();
          if (!check_fits(1, sub_N, g_pp.tmp_sub_descs.size(), cand_cub,
                          cand_bits)) {
            std::fprintf(stderr,
                         "Single subtile (iapm=%d, N=%u) exceeds PP d_scratch=%zu\n",
                         iapm, sub_N, ctx->d_scratch_bytes);
            std::abort();
          }
        } else {
          std::fprintf(stderr,
                       "Single subtile (iapm=%d, N=%u) exceeds PP d_scratch=%zu\n",
                       iapm, sub_N, ctx->d_scratch_bytes);
          std::abort();
        }
      }

      const uint32_t base_p_off = cur_N;
      const uint16_t sub_idx = static_cast<uint16_t>(cur_M);
      for (PPSubCellDesc& d : g_pp.tmp_sub_descs) {
        d.pp_offset += base_p_off;
        d.sub_local_idx = sub_idx;
        h_descs_base[total_descs_written++] = d;
      }
      cur_M += 1;
      cur_N += sub_N;
      cur_desc_cnt += g_pp.tmp_sub_descs.size();
      cur_cub_temp = cand_cub;
      cur_end_bit = cand_bits;
    }

    flush_chunk();
  }

  const auto t_pack1 = std::chrono::steady_clock::now();
  if (pack_sec_out) {
    *pack_sec_out += std::chrono::duration<double>(t_pack1 - t_pack0).count();
  }
  if (pt_sum_out) *pt_sum_out += pt_batch;
  if (sub_chunks_out) *sub_chunks_out += static_cast<int>(g_pp.sub_chunks.size());

  // mass_pp 由 Fortran 侧算好（与主线一致：sim%mass_p_cdm，含中微子修正时再乘 (1-f_nu)**2）
  const float mass_scale_pp = mass_pp;

  // 从这里对着 CPU 的三遍建表读：生成细格键 → CUB 排序 → 连续存放坐标 → 建细格区间。
  // 最后一个 kernel 搜索邻居、累加短程力并写速度增量；这些操作在同一计算 stream 排队。
  for (const PPSubChunk& sc : g_pp.sub_chunks) {
    const size_t total_cells =
        static_cast<size_t>(sc.num_subtiles) * sc.cells_per_sub;
    char* ptr = static_cast<char*>(ctx->d_scratch);
    // 不是每次都调用 cudaMalloc：这个小函数从已分配的显存中切一段，再推进字节指针 ptr。
    // [&] 让它能修改外面的 ptr；-> void* 表示先返回无类型地址，由调用处指定数组元素类型。
    auto alloc_slice = [&](size_t bytes) -> void* {
      void* res = ptr;
      ptr += cube_gpu::align_up_256(bytes);
      return res;
    };

    PPSubCellDesc* d_descs =
        static_cast<PPSubCellDesc*>(alloc_slice(sc.desc_count * 32ULL));
    uint32_t* d_keys =
        static_cast<uint32_t*>(alloc_slice(sc.num_particles * sizeof(uint32_t)));
    uint32_t* d_keys_alt =
        static_cast<uint32_t*>(alloc_slice(sc.num_particles * sizeof(uint32_t)));
    uint32_t* d_values =
        static_cast<uint32_t*>(alloc_slice(sc.num_particles * sizeof(uint32_t)));
    uint32_t* d_values_alt =
        static_cast<uint32_t*>(alloc_slice(sc.num_particles * sizeof(uint32_t)));
    uint32_t* d_cell_of_p =
        static_cast<uint32_t*>(alloc_slice(sc.num_particles * sizeof(uint32_t)));
    float* d_xf0 =
        static_cast<float*>(alloc_slice(sc.num_particles * sizeof(float)));
    float* d_xf1 =
        static_cast<float*>(alloc_slice(sc.num_particles * sizeof(float)));
    float* d_xf2 =
        static_cast<float*>(alloc_slice(sc.num_particles * sizeof(float)));
    uint32_t* d_dv_idx_sorted =
        static_cast<uint32_t*>(alloc_slice(sc.num_particles * sizeof(uint32_t)));
    int* d_cell_start =
        static_cast<int*>(alloc_slice(total_cells * sizeof(int)));
    int* d_cell_end = static_cast<int*>(alloc_slice(total_cells * sizeof(int)));
    void* d_sort_temp =
        alloc_slice(std::max<size_t>(sc.cub_temp_bytes, 256ULL));

    if (static_cast<size_t>(ptr - static_cast<char*>(ctx->d_scratch)) >
        ctx->d_scratch_bytes) {
      std::fprintf(stderr, "PP arena overflow: %zu > %zu\n",
                   static_cast<size_t>(ptr - static_cast<char*>(ctx->d_scratch)),
                   ctx->d_scratch_bytes);
      std::abort();
    }

    CUDA_CHECK(cudaMemcpyAsync(d_descs, h_descs_base + sc.desc_offset,
                               sc.desc_count * sizeof(PPSubCellDesc),
                               cudaMemcpyHostToDevice, stream));

    const int unpack_blocks =
        static_cast<int>((sc.num_particles + kUnpackThreads - 1) / kUnpackThreads);
    pp_sub_unpack_keys_kernel<<<unpack_blocks, kUnpackThreads, 0, stream>>>(
        d_descs, static_cast<int>(sc.desc_count), sc.num_particles, ctx->xp_view,
        sc.rcp, ntt_r, sc.stride_sub, sc.cells_per_sub, d_keys, d_values, d_cell_of_p);
    CUDA_CHECK(cudaGetLastError());

    // CUB 基数排序：按细格键排序，原粒子编号随键移动。Current() 返回最后装结果的那一套数组。
    // 这里的 DoubleBuffer 是排序算法的主/备用工作数组，不是 worker 的两个传输槽。
    cub::DoubleBuffer<uint32_t> keys_db(d_keys, d_keys_alt);
    cub::DoubleBuffer<uint32_t> values_db(d_values, d_values_alt);
    size_t sort_temp_bytes = std::max<size_t>(sc.cub_temp_bytes, 256ULL);
    CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        d_sort_temp, sort_temp_bytes, keys_db, values_db,
        static_cast<int>(sc.num_particles), 0, sc.end_bit, stream));

    const uint32_t* d_keys_sorted = keys_db.Current();
    const uint32_t* d_values_sorted = values_db.Current();

    pp_sub_gather_unpack_sorted_kernel<<<unpack_blocks, kUnpackThreads, 0, stream>>>(
        sc.num_particles, d_values_sorted, d_cell_of_p, d_descs, ctx->xp_view,
        ratio_cs_r, ntt_r, d_xf0, d_xf1, d_xf2, d_dv_idx_sorted);
    CUDA_CHECK(cudaGetLastError());

    CUDA_CHECK(cudaMemsetAsync(d_cell_start, 0, total_cells * sizeof(int), stream));
    CUDA_CHECK(cudaMemsetAsync(d_cell_end, 0, total_cells * sizeof(int), stream));
    const int cell_blocks =
        static_cast<int>((sc.num_particles + kCellBuildThreads - 1) / kCellBuildThreads);
    build_cell_start_end_kernel<<<cell_blocks, kCellBuildThreads, 0, stream>>>(
        d_keys_sorted, sc.num_particles, d_cell_start, d_cell_end);
    CUDA_CHECK(cudaGetLastError());

    const int pp_blocks =
        static_cast<int>((sc.num_particles + kPPThreads - 1) / kPPThreads);
    pp_sub_force_and_update_kernel<<<pp_blocks, kPPThreads, 0, stream>>>(
        d_xf0, d_xf1, d_xf2, d_dv_idx_sorted, d_keys_sorted, sc.num_particles,
        sc.stride_sub, sc.cells_per_sub, sc.rcp, ratio_cs_r, apm3[sc.iapm - 1],
        static_cast<float>(app_runtime()), mass_scale_pp, a_mid, dt,
        d_cell_start, d_cell_end, ctx->dv_view, ctx->d_f2_out);
    CUDA_CHECK(cudaGetLastError());
  }

  return static_cast<int>(g_pp.sub_chunks.size());
}


extern "C" void c_gpu_velocity_finalize() {
  runtime_cleanup_internal();
}
