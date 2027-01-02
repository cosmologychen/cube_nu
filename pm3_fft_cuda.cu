// CUDA PM3 对照纯 CPU 路径（kick.f90）：
//   pm_thread 的 PM3 分支：TSC 沉积 → FFT → 乘 tf3 → 逆 FFT → 力网格 → TSC 插值。
//   GPU 对应：dep → cuFFT R2C → green_mul → cuFFT C2R → grad → interp。
//   CPU 逐 subtile 直接更新 vp；GPU 按 iapm 分批执行，先写速度增量，再由主机归并。
// 读物理计算时可先从 c_pm3_run_batch 末尾的 kernel 调用顺序读起。
#include "cube_gpu_dims.hpp"
#include "gpu_budget.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>
#include <cufft.h>
#include <mutex>
#include <vector>

#define CK(x)                                                                  \
  do {                                                                         \
    cudaError_t e = (x);                                                       \
    if (e != cudaSuccess) {                                                    \
      std::fprintf(stderr, "PM3 CUDA error at %s:%d: %s\n", __FILE__,          \
                   __LINE__, cudaGetErrorString(e));                           \
      std::abort();                                                            \
    }                                                                          \
  } while (0)

#define FK(x)                                                                  \
  do {                                                                         \
    cufftResult e = (x);                                                       \
    if (e != CUFFT_SUCCESS) {                                                  \
      std::fprintf(stderr, "PM3 cuFFT error at %s:%d: %d\n", __FILE__,         \
                   __LINE__, (int)e);                                          \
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
static const cube_gpu::Layout& ensure_dims_const() {
  ensure_dims_r();
  return cube_gpu::gpu_layout();
}

constexpr int T = 256;

// CPU pm_thread 从 rhoc 和 idx_b_r 现场找粒子；GPU 先把非空粗单元打包成描述符。
struct CellDesc {
  uint32_t xp_slot_base; // 输入视图内首粒子的偏移，以粒子为单位
  uint32_t dv_base;     // 输出视图内首粒子的偏移；只对 active 单元有效
  uint32_t count;       // 该单元的粒子数
  int16_t cell[3];      // 父 tile 的扩展粗网格坐标，包含 buffer 偏移
  int16_t utile[3];     // 父 tile 内的 subtile 坐标，对应 pm%utile_shift
  uint16_t batch;       // 当前 FFT 切片内的网格编号，不是外层 batch_id
  uint8_t active;       // 内部单元：参与沉积和插值；buffer 单元只参与沉积
  uint8_t pad[5];
};
static_assert(sizeof(CellDesc) == 32, "PM3 CellDesc must be 32 bytes");

struct Job {
  int it, iapm, tx, ty, tz, ux, uy, uz;
  int nc1[3], nc2[3];
};

struct FFTPlan {
  int nft = 0, nb = 0;
  cufftHandle fw = 0, bw = 0;
  size_t fw_work = 0, bw_work = 0;
  cudaStream_t bound_stream = nullptr;
  void* bound_work = nullptr;
  uint64_t last_use = 0;
};

struct Green {
  const float* host = nullptr;
  size_t count = 0;
  float* device = nullptr;
  uint64_t uploaded_gen = 0;
};

struct WorkSizeEntry {
  int nft = 0;
  int nb = 0;
  size_t max_work = 0;
};

struct PM3State {
  std::vector<FFTPlan> plans;
  std::vector<Green> greens;
  std::vector<WorkSizeEntry> work_cache;
  size_t greens_bytes = 0;
  uint64_t plan_clock = 0;
  CellDesc* host_cells_pinned[2] = {nullptr, nullptr};
  size_t host_cells_cap[2] = {0, 0};
  std::vector<Job> iapm_jobs[7];
} g_pm3;

std::mutex g_pm3_mutex;

// 主机端子程序：void 表示不返回值，分配结果和容量保存在 g_pm3 中。
// slot 选双缓冲的一个槽；req_count 是所需的 CellDesc 元素个数，不是字节数。
// pinned 是锁页主机内存（不是显存），用于 cudaMemcpyAsync 上传描述符。
void ensure_pinned_cells_slot(int slot, size_t req_count) {
  const int s = slot & 1; // & 1 取最低位：偶数为 0，奇数为 1
  if (req_count <= g_pm3.host_cells_cap[s]) return; // 容量够用：不分配、不拷贝
  // 至少满足本次请求；预留额外容量，避免相邻批次稍大一点就重新分配。
  const size_t new_cap = std::max<size_t>(
      req_count, g_pm3.host_cells_cap[s] + g_pm3.host_cells_cap[s] / 2 + 4096);
  if (g_pm3.host_cells_pinned[s]) { // 指针非空表示已有一块缓冲区
    CK(cudaFreeHost(g_pm3.host_cells_pinned[s]));
    g_pm3.host_cells_pinned[s] = nullptr;
  }
  // & 取的是「存指针的变量」的地址，cudaMallocHost 通过它写回新缓冲区的首地址。
  // sizeof(CellDesc) 是单个元素的字节数，这里才把元素个数换算成分配字节数。
  CK(cudaMallocHost(&g_pm3.host_cells_pinned[s], new_cap * sizeof(CellDesc)));
  g_pm3.host_cells_cap[s] = new_cap;
}

void drop_pm3_state() {
  for (const FFTPlan& plan : g_pm3.plans) {
    if (plan.fw) FK(cufftDestroy(plan.fw));
    if (plan.bw) FK(cufftDestroy(plan.bw));
  }
  g_pm3.plans.clear();
  for (const Green& green : g_pm3.greens) {
    if (green.device) CK(cudaFree(green.device));
  }
  g_pm3.greens.clear();
  g_pm3.work_cache.clear();
  g_pm3.greens_bytes = 0;
  for (int s = 0; s < 2; ++s) {
    if (g_pm3.host_cells_pinned[s]) {
      CK(cudaFreeHost(g_pm3.host_cells_pinned[s]));
      g_pm3.host_cells_pinned[s] = nullptr;
    }
    g_pm3.host_cells_cap[s] = 0;
  }
  g_pm3.plan_clock = 0;
}

// 缓存 CPU pm_thread 使用的 tf3；需要刷新时按 kick 编号重新上传，不在 GPU 重新求格林函数。
Green* green_for(const float* host, size_t count, cudaStream_t stream,
                 uint64_t kick_gen, int refresh_greens,
                 bool* out_uploaded = nullptr) {
  if (out_uploaded) *out_uploaded = false;
  if (!host) {
    std::fprintf(stderr, "PM3 error: null Green/tf3 host pointer (count=%zu)\n",
                 count);
    std::abort();
  }
  for (Green& green : g_pm3.greens) {
    if (green.host == host && green.count == count) {
      if (refresh_greens != 0 && green.uploaded_gen != kick_gen) {
        CK(cudaMemcpyAsync(green.device, host, count * sizeof(float),
                           cudaMemcpyHostToDevice, stream));
        green.uploaded_gen = kick_gen;
        if (out_uploaded) *out_uploaded = true;
      }
      return &green;
    }
  }
  Green green;
  green.host = host;
  green.count = count;
  green.uploaded_gen = kick_gen;
  CK(cudaMalloc(&green.device, count * sizeof(float)));
  CK(cudaMemcpyAsync(green.device, host, count * sizeof(float),
                     cudaMemcpyHostToDevice, stream));
  CK(cudaStreamSynchronize(stream));
  g_pm3.greens.push_back(green);
  g_pm3.greens_bytes += count * sizeof(float);
  if (out_uploaded) *out_uploaded = true;
  return &g_pm3.greens.back();
}

// 对照 CPU 的 plan3/iplan3：这里缓存 (FFT 边长 nft, 切片批量 nb) 对应的 cuFFT 正逆计划。
// 复用时更新 stream 和外部分配的 FFT 工作区，不改变变换的网格定义。
FFTPlan* plan_for(int nft, int nb, cudaStream_t stream, void* fft_work_ptr,
                  size_t fft_work_avail, bool* out_miss = nullptr) {
  if (out_miss) *out_miss = false;
  for (FFTPlan& plan : g_pm3.plans) {
    if (plan.nft == nft && plan.nb == nb) {
      plan.last_use = ++g_pm3.plan_clock;
      const size_t req_work = std::max(plan.fw_work, plan.bw_work);
      if (req_work > fft_work_avail) {
        std::fprintf(stderr,
                     "PM3 cached plan (nft=%d, nb=%d) work=%zu exceeds slice avail=%zu\n",
                     nft, nb, req_work, fft_work_avail);
        std::abort();
      }
      if (plan.bound_stream != stream) {
        FK(cufftSetStream(plan.fw, stream));
        FK(cufftSetStream(plan.bw, stream));
        plan.bound_stream = stream;
      }
      if (plan.bound_work != fft_work_ptr) {
        if (plan.fw_work) FK(cufftSetWorkArea(plan.fw, fft_work_ptr));
        if (plan.bw_work) FK(cufftSetWorkArea(plan.bw, fft_work_ptr));
        plan.bound_work = fft_work_ptr;
      }
      return &plan;
    }
  }

  if (out_miss) *out_miss = true;
  constexpr size_t max_cached_plans = 40;
  if (g_pm3.plans.size() == max_cached_plans) {
    auto old = std::min_element(
        g_pm3.plans.begin(), g_pm3.plans.end(),
        [](const FFTPlan& a, const FFTPlan& b) { return a.last_use < b.last_use; });
    CK(cudaStreamSynchronize(stream));
    FK(cufftDestroy(old->fw));
    FK(cufftDestroy(old->bw));
    *old = g_pm3.plans.back();
    g_pm3.plans.pop_back();
  }

  FFTPlan plan;
  plan.nft = nft;
  plan.nb = nb;
  plan.last_use = ++g_pm3.plan_clock;
  const size_t rr = static_cast<size_t>(nft + 2) * nft * nft;
  const size_t kk = static_cast<size_t>(nft / 2 + 1) * nft * nft;
  int d[3] = {nft, nft, nft}, ie[3] = {nft, nft, nft + 2}, oe[3] = {nft, nft, nft / 2 + 1};
  FK(cufftCreate(&plan.fw));
  FK(cufftCreate(&plan.bw));
  FK(cufftSetAutoAllocation(plan.fw, 0));
  FK(cufftSetAutoAllocation(plan.bw, 0));
  FK(cufftMakePlanMany(plan.fw, 3, d, ie, 1, rr, oe, 1, kk, CUFFT_R2C, nb,
                       &plan.fw_work));
  FK(cufftMakePlanMany(plan.bw, 3, d, oe, 1, kk, ie, 1, rr, CUFFT_C2R, nb,
                       &plan.bw_work));
  const size_t req_work = std::max(plan.fw_work, plan.bw_work);
  if (req_work > fft_work_avail) {
    std::fprintf(stderr,
                 "PM3 plan (nft=%d, nb=%d) work=%zu exceeds arena avail=%zu\n",
                 nft, nb, req_work, fft_work_avail);
    std::abort();
  }
  FK(cufftSetStream(plan.fw, stream));
  FK(cufftSetStream(plan.bw, stream));
  plan.bound_stream = stream;
  if (plan.fw_work) FK(cufftSetWorkArea(plan.fw, fft_work_ptr));
  if (plan.bw_work) FK(cufftSetWorkArea(plan.bw, fft_work_ptr));
  plan.bound_work = fft_work_ptr;
  g_pm3.plans.push_back(plan);
  return &g_pm3.plans.back();
}

// 对应 CPU pm_thread 的 ZIPX 坐标解码、idx0 和 dx：整数拆出细格编号及格内分数，
// 再给出一维 TSC 的三个权重。沉积与插值都调用这一段。
__device__ inline void tsc_zipx(int16_t raw, int base_g, int scale, int& c,
                                float q[3]) {
  // int& c 是输出引用；q 是调用者提供的三个权重位置。这两项都由函数就地写回。
  // 把 16 位压缩码读为无符号 u：格内采样点是 (u+0.5)/65536。
  // 乘 scale 后写成 num/2^17：右移取整数格号，低 17 位给出格内小数。
  const uint64_t u = static_cast<uint16_t>(raw);
  const uint64_t num = static_cast<uint64_t>(scale) * (2ULL * u + 1ULL);
  const int sub_c = static_cast<int>(num >> 17);
  const float f = static_cast<float>(num & 131071ULL) * (1.0f / 131072.0f);
  c = base_g + sub_c + 1;
  q[0] = 0.5f * (1.0f - f) * (1.0f - f);
  q[2] = 0.5f * f * f;
  q[1] = 1.0f - q[0] - q[2];
}

// 只用于非负力平方：这些 float 的位模式可按整数比较大小。
// atomicCAS 只在内存仍等于旧值时写入，并返回当时的旧值；若被其他线程抢先修改就重试。
__device__ inline void mx(float* p, float v) {
  int* ip = reinterpret_cast<int*>(p);
  int o = *ip;
  int n = __float_as_int(v);
  while (o < n) {
    int a = o;
    o = atomicCAS(ip, a, n);
    if (o == a) break;
  }
}

// 对应 pm_thread 的 rho_th 沉积以及乘 sim%mass_p_cdm：每个 CUDA block 处理一个粗单元。
// 同一细网格点可能收到多块的贡献，GPU 用 atomicAdd；CPU 用分层循环安排并行写入。
// 每粒子按三个方向的 TSC 权重乘积加到最多 27 个网格点，buffer 粒子也参与。
__global__ void dep(const CellDesc* __restrict__ p, int N,
                    cube_gpu::ParticleReadView xp_view, float* __restrict__ r,
                    int nft, int nfp, int rcp, int ncb, int ratio_cs, int nfb,
                    float mass, size_t stride) {
  const int q = blockIdx.x;
  if (q >= N) return;
  const CellDesc d = p[q];
  const int lo = 1 - nfb;
  const int scale = ratio_cs * rcp;
  const int base_x = (d.cell[0] - ncb) * scale - d.utile[0] * nfp;
  const int base_y = (d.cell[1] - ncb) * scale - d.utile[1] * nfp;
  const int base_z = (d.cell[2] - ncb) * scale - d.utile[2] * nfp;
  const int16_t* __restrict__ xp = xp_view.d_xp;
  float* __restrict__ R = r + d.batch * stride; // 第 d.batch 个实网格的首地址
  // 一个粗单元可能有很多粒子。每个线程从自己的块内编号开始，每次跨过一个块的线程数。
  // xp 相邻三个元素是同一粒子的 x/y/z；ip 是输入视图中的粒子号，不是元素号。
  for (uint32_t l = threadIdx.x; l < d.count; l += blockDim.x) {
    const uint32_t ip = d.xp_slot_base + l;
    int x, y, z;
    float a[3], b[3], c[3];
    tsc_zipx(xp[3ULL * ip + 0], base_x, scale, x, a);
    tsc_zipx(xp[3ULL * ip + 1], base_y, scale, y, b);
    tsc_zipx(xp[3ULL * ip + 2], base_z, scale, z, c);
    for (int k = -1; k < 2; k++)
      for (int j = -1; j < 2; j++)
        for (int i = -1; i < 2; i++) {
          const int X = x + i - lo, Y = y + j - lo, Z = z + k - lo;
          // 减 lo 把 Fortran 风格的下界 1-nfb 变成从 0 起算。
          // 转为无符号后，负数也会因过大而被排除；存储时 x 的行距含 FFT 填充。
          if ((unsigned)X < (unsigned)nft && (unsigned)Y < (unsigned)nft &&
              (unsigned)Z < (unsigned)nft) {
            atomicAdd(R + ((size_t)Z * nft + Y) * (nft + 2) + X,
                      mass * a[i + 1] * b[j + 1] * c[k + 1]);
          }
        }
  }
}

// 对应 CPU 的 rho3k_* = rho3k_* * tf3_*。同一 iapm 切片内各网格共用一份核，i % nk 取网格内谱下标。
__global__ void green_mul(cufftComplex* a, const float* __restrict__ g,
                          size_t nk, size_t total) {
  const size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < total) {
    const float v = g[i % nk];
    a[i].x *= v;
    a[i].y *= v;
  }
}

// 对应 CPU potential_to_force：对逆 FFT 结果用 nft^3 归一化，再用 ±1、±2 四点差分求力。
// GPU 把归一化并入差分，并同时计算内部网格的最大力平方，对照 CPU 随后的 maxval(sum(force_th**2))。
__global__ void grad(const float* __restrict__ r, float* __restrict__ f,
                     float* __restrict__ f2, int nft, int nfp, int nfb, int nb,
                     size_t rs, size_t fs) {
  const size_t q = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  const size_t tot = static_cast<size_t>(nb) * fs;
  if (q >= tot) return;
  // 全局线程号 q 除以单网格元素数 fs，得到切片内网格号；余数 u 是该网格内的扁平下标。
  // 力网格覆盖 0..nfp+1 供 TSC 插值，但最大力平方只统计内部 1..nfp。
  const int B = static_cast<int>(q / fs);
  const size_t u = q - static_cast<size_t>(B) * fs;
  const int nf = nfp + 2;
  const int x = static_cast<int>(u % nf);
  const int y = static_cast<int>((u / nf) % nf);
  const int z = static_cast<int>(u / ((size_t)nf * nf));
  const int lo = 1 - nfb;
  const int s = nft + 2;
  const float* __restrict__ R = r + static_cast<size_t>(B) * rs;
  // A 是当前 GPU 线程中的小函数，不启动新线程；[&] 让它直接使用本线程的 R、lo、s 等变量。
  // 输入 X/Y/Z 是网格坐标，返回展平后的势数组元素；x 最快，行距 s=nft+2。
  auto A = [&](int X, int Y, int Z) {
    return R[(static_cast<size_t>(Z - lo) * nft + (Y - lo)) * s + (X - lo)];
  };
  const float h = 1.f / (static_cast<float>(nft) * nft * nft);
  const float a = (A(x - 2, y, z) - 8 * A(x - 1, y, z) + 8 * A(x + 1, y, z) -
                   A(x + 2, y, z)) *
                  h / 12.f;
  const float b = (A(x, y - 2, z) - 8 * A(x, y - 1, z) + 8 * A(x, y + 1, z) -
                   A(x, y + 2, z)) *
                  h / 12.f;
  const float c = (A(x, y, z - 2) - 8 * A(x, y, z - 1) + 8 * A(x, y, z + 1) -
                   A(x, y, z + 2)) *
                  h / 12.f;
  float* __restrict__ F = f + static_cast<size_t>(B) * 3 * fs;
  // 与 Fortran force_th(分量,x,y,z) 不同，此处先放一整块 Fx，再放 Fy、Fz。
  F[u] = a;
  F[fs + u] = b;
  F[2 * fs + u] = c;
  if (x >= 1 && x <= nfp && y >= 1 && y <= nfp && z >= 1 && z <= nfp) {
    mx(f2 + B, a * a + b * b + c * c);
  }
}

// 把各 subtile 的最大力平方归约到 batch 的输出，对照 CPU 外层 reduction(max:f2max)。
// 只读 n 个实际 job，不把为 cuFFT 批量规格填充的空网格算进去。
__global__ void reduce_f2_batch_kernel(const float* __restrict__ f2_arr, int n,
                                       float* __restrict__ f2_out) {
  float v = 0.0f;
  for (int i = threadIdx.x; i < n; i += blockDim.x) {
    v = fmaxf(v, f2_arr[i]);
  }
  __shared__ float sm[64];
  sm[threadIdx.x] = v;
  __syncthreads();
  for (int off = 32; off > 0; off >>= 1) {
    if (threadIdx.x < off) sm[threadIdx.x] = fmaxf(sm[threadIdx.x], sm[threadIdx.x + off]);
    __syncthreads();
  }
  if (threadIdx.x == 0) mx(f2_out, sm[0]);
}

// 对应 pm_thread 的 update velocity 循环：只对内部粒子做 TSC 插值，再乘 a_mid*dt/(6*pi)。
// CPU 当场更新 vp（ZIPV 时还要解码和重压缩）；这里先累加到独立的速度增量区，不直接写 vp。
__global__ void interp(const CellDesc* __restrict__ p, int N,
                       cube_gpu::ParticleReadView xp_view,
                       const float* __restrict__ f,
                       cube_gpu::VelocityDeltaWriteView dv_view, int nfp,
                       int ncb, int ratio_cs, int ng, int nnt, int nns,
                       float kick, size_t fs) {
  const int q = blockIdx.x;
  if (q >= N || !p[q].active) return;
  const CellDesc d = p[q];
  const int nf = nfp + 2;
  const int16_t* __restrict__ xp = xp_view.d_xp;
  float* __restrict__ dv = dv_view.d_dv;
  const float* __restrict__ F = f + static_cast<size_t>(d.batch) * 3 * fs;
  const int rcp_val = nfp / (ng / (nnt * nns));
  const int scale = ratio_cs * rcp_val;
  const int base_x = (d.cell[0] - ncb) * scale - d.utile[0] * nfp;
  const int base_y = (d.cell[1] - ncb) * scale - d.utile[1] * nfp;
  const int base_z = (d.cell[2] - ncb) * scale - d.utile[2] * nfp;
  for (uint32_t l = threadIdx.x; l < d.count; l += blockDim.x) {
    const uint32_t xp_idx = d.xp_slot_base + l;
    int x, y, z;
    float a[3], b[3], c[3], X = 0, Y = 0, Z = 0;
    tsc_zipx(xp[3ULL * xp_idx + 0], base_x, scale, x, a);
    tsc_zipx(xp[3ULL * xp_idx + 1], base_y, scale, y, b);
    tsc_zipx(xp[3ULL * xp_idx + 2], base_z, scale, z, c);
    for (int k = -1; k < 2; k++)
      for (int j = -1; j < 2; j++)
        for (int i = -1; i < 2; i++) {
          const int xx = x + i, yy = y + j, zz = z + k;
          if ((unsigned)xx < (unsigned)nf && (unsigned)yy < (unsigned)nf &&
              (unsigned)zz < (unsigned)nf) {
            const size_t u = ((size_t)zz * nf + yy) * nf + xx;
            const float v = a[i + 1] * b[j + 1] * c[k + 1];
            X += F[u] * v;
            Y += F[fs + u] * v;
            Z += F[2 * fs + u] * v;
          }
        }
    const size_t dv_idx = static_cast<size_t>(d.dv_base + l) * 3ULL;
    dv[dv_idx] += X * kick;
    dv[dv_idx + 1] += Y * kick;
    dv[dv_idx + 2] += Z * kick;
  }
}

int fft_batch_bucket(int jobs) {
  constexpr int buckets[] = {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64};
  for (int bucket : buckets) {
    if (jobs <= bucket) return bucket;
  }
  std::fprintf(stderr, "PM3 batch size %d exceeds bucket capacity 64\n", jobs);
  std::abort();
}

}  // namespace

// 只估算 cuFFT 工作区、计算 scratch 和核表的字节数，供显存分批使用；不执行 PM3。
extern "C" void c_pm3_query_metrics(int iapm, int nb, const int* ratio_sf,
                                    size_t* out_scratch_bytes,
                                    size_t* out_green_bytes) {
  ensure_dims_r();   // 首次 kick 时由 build_gpu_memory_plan 先行调用，必须先取运行时维度
  const int rcp = ratio_sf[iapm - 1];
  const int nfp = ng_r / (nnt_r * nns_r) * rcp;
  const int nfb = ratio_cs_r * rcp;
  const int nft = nfp + 2 * nfb;
  const size_t rr = static_cast<size_t>(nft + 2) * nft * nft;
  const size_t kk = static_cast<size_t>(nft / 2 + 1) * nft * nft;

  size_t max_work = 0;
  {
    std::lock_guard<std::mutex> lk(g_pm3_mutex);
    bool found = false;
    for (const WorkSizeEntry& e : g_pm3.work_cache) {
      if (e.nft == nft && e.nb == nb) {
        max_work = e.max_work;
        found = true;
        break;
      }
    }
    if (!found) {
      int d[3] = {nft, nft, nft}, ie[3] = {nft, nft, nft + 2},
          oe[3] = {nft, nft, nft / 2 + 1};
      size_t fw_work = 0, bw_work = 0;
      cufftHandle h_fw = 0, h_bw = 0;
      FK(cufftCreate(&h_fw));
      FK(cufftCreate(&h_bw));
      FK(cufftSetAutoAllocation(h_fw, 0));
      FK(cufftSetAutoAllocation(h_bw, 0));
      FK(cufftGetSizeMany(h_fw, 3, d, ie, 1, rr, oe, 1, kk, CUFFT_R2C, nb,
                          &fw_work));
      FK(cufftGetSizeMany(h_bw, 3, d, oe, 1, kk, ie, 1, rr, CUFFT_C2R, nb,
                          &bw_work));
      FK(cufftDestroy(h_fw));
      FK(cufftDestroy(h_bw));
      max_work = std::max(fw_work, bw_work);
      g_pm3.work_cache.push_back({nft, nb, max_work});
    }
  }
  if (out_scratch_bytes) {
    *out_scratch_bytes =
        cube_gpu::pm3_scratch_required_bytes(nft, nfp, nb, max_work);
  }
  if (out_green_bytes) {
    *out_green_bytes = kk * sizeof(float);
  }
}

extern "C" size_t c_pm3_greens_device_bytes() {
  std::lock_guard<std::mutex> lk(g_pm3_mutex);
  return g_pm3.greens_bytes;
}

// 主机端批次入口：对照 kick 的 CPU PM3 循环（按 ires 选择 rho3_* 再调用 pm_thread）。
// 这里只接收任务池分给 GPU 的 subtile；同一 iapm 的任务共用细化倍数、网格尺寸和核表。
extern "C" int c_pm3_run_batch(const cube_gpu::BatchExecContext* ctx,
                               const int* ratio_sf, const int* rhoc_raw,
                               const int64_t* idx_b_r_raw,
                               const float* const tf3[7], float mass,
                               float a_mid, float dt, double* pt_sum_out,
                               double* pack_sec_out, int* sub_batches_out) {
  std::lock_guard<std::mutex> lk(g_pm3_mutex);
  ensure_dims_r();
  const auto t_pack0 = std::chrono::steady_clock::now();

  for (int iapm = 2; iapm <= 6; ++iapm) g_pm3.iapm_jobs[iapm].clear();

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
          Job j{};
          j.it = it;
          j.iapm = iapm;
          j.tx = tm.tx;
          j.ty = tm.ty;
          j.tz = tm.tz;
          j.ux = sx;
          j.uy = sy;
          j.uz = sz;
          j.nc1[0] = sx * ntt_r + 1;
          j.nc1[1] = sy * ntt_r + 1;
          j.nc1[2] = sz * ntt_r + 1;
          j.nc2[0] = (sx + 1) * ntt_r;
          j.nc2[1] = (sy + 1) * ntt_r;
          j.nc2[2] = (sz + 1) * ntt_r;
          g_pm3.iapm_jobs[iapm].push_back(j);
        }
      }
    }
  }

  // 先按每个 subtile 的粗网格（含一层 buffer）估算描述符上限，一次分配或扩容固定页主机内存。
  // CPU 版直接用 rhoc/idx_b_r 遍历，不需要这次为异步上传而做的打包。
  size_t est_cells = 0;
  for (int iapm = 2; iapm <= 6; ++iapm) {
    est_cells += g_pm3.iapm_jobs[iapm].size() *
                 static_cast<size_t>((ntt_r + 2) * (ntt_r + 2) * (ntt_r + 2));
  }
  const int slot = ctx->slot_id & 1;
  ensure_pinned_cells_slot(slot, std::max<size_t>(est_cells, 1024ULL));
  CellDesc* h_cells_base = g_pm3.host_cells_pinned[slot];
  size_t total_cells_written = 0;

  // 外层 batch 来自显存计划；这里再将同等级的任务分成若干 FFT 切片。
  struct SlicePlan {
    int iapm;          // 该切片的 PM3 网格级别
    int nb;            // cuFFT 计划的批量规格，可能大于实际任务数
    int job_count;     // 实际 subtile 数，补齐的空网格不参与统计
    size_t cell_offset; // 该切片在锁页描述符数组中的起点（元素下标）
    size_t cell_count;  // 该切片的描述符数量，不是 FFT 网格点数
  };
  std::vector<SlicePlan> slices;
  slices.reserve(64);
  double pt_batch = 0.0;

  for (int iapm = 2; iapm <= 6; ++iapm) {
    const std::vector<Job>& jobs = g_pm3.iapm_jobs[iapm];
    if (jobs.empty()) continue;
    const int cap = std::max(1, ctx->nb_max[iapm]);
    const size_t n_jobs = jobs.size();
    for (size_t start = 0; start < n_jobs; start += static_cast<size_t>(cap)) {
      const int job_count =
          static_cast<int>(std::min<size_t>(cap, n_jobs - start));
      const int nb = fft_batch_bucket(job_count);
      const size_t cell_off = total_cells_written;
      for (int b = 0; b < job_count; ++b) {
        const Job& j = jobs[start + b];
        const int tx = j.tx, ty = j.ty, tz = j.tz;
        const int t = (tz * nnt_r + ty) * nnt_r + tx;
        const cube_gpu::TileMeta& tm = ctx->tiles[t];
        const cube_gpu::RowPhysMeta* trows =
            &ctx->rows[static_cast<size_t>(t) * nt_r * nt_r];
        const uint32_t tile_dv_in_batch =
            static_cast<uint32_t>(tm.dv_begin - ctx->dv_begin_idx);

        // a/e 对应 CPU 的 pm%nc1/nc2，转为扩展粗网格的 0 起算下标；循环另向外各取一层 buffer。
        int a[3], e[3];
        for (int d = 0; d < 3; ++d) {
          a[d] = j.nc1[d] + ncb_r - 1;
          e[d] = j.nc2[d] + ncb_r - 1;
        }
        const int q_begin = a[0] - 1;
        const int q_end = e[0] + 1;
        for (int k = a[2] - 1; k <= e[2] + 1; ++k) {
          for (int y = a[1] - 1; y <= e[1] + 1; ++y) {
            const bool active_yz =
                (y >= a[1] && y <= e[1] && k >= a[2] && k <= e[2]);
            cube_gpu::RowPhysMeta rm{};
            if (active_yz) {
              rm = trows[(k - ncb_r) * nt_r + (y - ncb_r)];
            }
            int64_t sum = 0;
            for (int q = q_begin; q < nt_r + 2 * ncb_r; ++q) {
              sum += rhoc_raw[cube_gpu::rhoc_offset(ensure_dims_const(), q, y, k, tx, ty, tz)];
            }
            // 对照 CPU 的 nzero = idx_b_r - sum(rhoc(i:,...))；逐格移动时从后缀和减去本格计数。
            const int64_t row_end_idx =
                idx_b_r_raw[cube_gpu::idxb_offset(ensure_dims_const(), y, k, tx, ty, tz)];
            for (int q = q_begin; q <= q_end; ++q) {
              const int cnt = rhoc_raw[cube_gpu::rhoc_offset(ensure_dims_const(), q, y, k, tx, ty, tz)];
              const int64_t base64 = row_end_idx - sum;
              const bool ac = active_yz && (q >= a[0] && q <= e[0]);
              if (ac) {
                pt_batch += static_cast<double>(cnt);
              }
              if (cnt > 0) {
                CellDesc& cd = h_cells_base[total_cells_written++];
                cd.xp_slot_base =
                    static_cast<uint32_t>(static_cast<uint64_t>(base64) - ctx->xp_begin_idx);
                cd.dv_base =
                    ac ? (tile_dv_in_batch + rm.tile_dv_offset +
                          static_cast<uint32_t>(static_cast<uint64_t>(base64) -
                                                rm.xp_phys_start))
                       : 0U;
                cd.count = static_cast<uint32_t>(cnt);
                cd.cell[0] = static_cast<int16_t>(q);
                cd.cell[1] = static_cast<int16_t>(y);
                cd.cell[2] = static_cast<int16_t>(k);
                cd.utile[0] = static_cast<int16_t>(j.ux);
                cd.utile[1] = static_cast<int16_t>(j.uy);
                cd.utile[2] = static_cast<int16_t>(j.uz);
                cd.batch = static_cast<uint16_t>(b);
                cd.active = ac ? 1 : 0;
                std::memset(cd.pad, 0, sizeof(cd.pad));
              }
              sum -= cnt;
            }
          }
        }
      }
      slices.push_back(
          {iapm, nb, job_count, cell_off, total_cells_written - cell_off});
    }
  }

  const auto t_pack1 = std::chrono::steady_clock::now();
  if (pack_sec_out) {
    *pack_sec_out += std::chrono::duration<double>(t_pack1 - t_pack0).count();
  }
  if (pt_sum_out) *pt_sum_out += pt_batch;
  if (sub_batches_out) *sub_batches_out += static_cast<int>(slices.size());

  const float kick_coef = a_mid * dt / (6.0f * 3.141592653589793f);
  char* scratch_base = static_cast<char*>(ctx->d_scratch);
  const cudaStream_t stream = ctx->compute_stream;

  for (const SlicePlan& sp : slices) {
    const int rcp = ratio_sf[sp.iapm - 1];
    const int nfp = ng_r / (nnt_r * nns_r) * rcp;
    const int nfb = ratio_cs_r * rcp;
    const int nft = nfp + 2 * nfb;
    const size_t rs = static_cast<size_t>(nft + 2) * nft * nft; // 单个实网格存储量；原位 FFT 的最快维留出填充
    const size_t nk = static_cast<size_t>(nft / 2 + 1) * nft * nft; // 单个实数 FFT 网格的复谱元素数
    const size_t fs = static_cast<size_t>(nfp + 2) * (nfp + 2) * (nfp + 2); // 单分量力网格，含插值边界

    const size_t rho_bytes =
        cube_gpu::align_up_256(static_cast<size_t>(sp.nb) * rs * sizeof(float));
    const size_t force_bytes = cube_gpu::align_up_256(
        static_cast<size_t>(sp.nb) * 3ULL * fs * sizeof(float));
    const size_t cells_bytes =
        cube_gpu::align_up_256(sp.cell_count * sizeof(CellDesc));
    const size_t f2_bytes =
        cube_gpu::align_up_256(static_cast<size_t>(sp.nb) * sizeof(float));

    const size_t used_without_work =
        rho_bytes + force_bytes + cells_bytes + f2_bytes;
    if (used_without_work >= ctx->d_scratch_bytes) {
      std::fprintf(stderr, "PM3 slice exceeds d_scratch (%zu >= %zu)\n",
                   used_without_work, ctx->d_scratch_bytes);
      std::abort();
    }

    // 从一块设备 scratch 划出密度/势、力网格、描述符和 FFT 工作区，避免每个切片重新分配。
    // scratch_base 是 char*，所以加的偏移以字节计；reinterpret_cast 再把地址当作所需的数组类型。
    float* d_rho = reinterpret_cast<float*>(scratch_base);
    float* d_force = reinterpret_cast<float*>(scratch_base + rho_bytes);
    CellDesc* d_cells =
        reinterpret_cast<CellDesc*>(scratch_base + rho_bytes + force_bytes);
    float* d_f2 = reinterpret_cast<float*>(scratch_base + rho_bytes +
                                           force_bytes + cells_bytes);
    void* d_fft_work = scratch_base + used_without_work;
    const size_t fft_work_avail = ctx->d_scratch_bytes - used_without_work;

    FFTPlan* plan = plan_for(nft, sp.nb, stream, d_fft_work, fft_work_avail);
    Green* gf =
        green_for(tf3[sp.iapm], nk, stream, ctx->kick_gen, ctx->refresh_greens);

    if (sp.cell_count > 0) {
      CK(cudaMemcpyAsync(d_cells, h_cells_base + sp.cell_offset,
                         sp.cell_count * sizeof(CellDesc),
                         cudaMemcpyHostToDevice, stream));
    }
    CK(cudaMemsetAsync(d_rho, 0, static_cast<size_t>(sp.nb) * rs * sizeof(float),
                       stream));
    CK(cudaMemsetAsync(d_f2, 0, static_cast<size_t>(sp.nb) * sizeof(float),
                       stream));

    // 从这里对着 CPU pm_thread 读：沉积 → 正 FFT → 乘 tf3 → 逆 FFT → 求梯度 → 插值回粒子。
    // <<<块数, 每块线程数, 动态共享内存字节数, stream>>> 把 kernel 排入同一 stream。
    const int bl = static_cast<int>(sp.cell_count);
    if (bl > 0) {
      dep<<<bl, T, 0, stream>>>(d_cells, bl, ctx->xp_view, d_rho, nft, nfp, rcp,
                                ncb_r, ratio_cs_r, nfb, mass, rs);
    }
    // 原位 FFT：同一块 d_rho 先按实数读写、再按复数谱读写。转换指针不复制数据。
    // R2C 是实数转复数，C2R 相反；逆变换后的 1/nft^3 由 grad 处理。
    FK(cufftExecR2C(plan->fw, d_rho, reinterpret_cast<cufftComplex*>(d_rho)));
    green_mul<<<(static_cast<size_t>(sp.nb) * nk + T - 1) / T, T, 0, stream>>>(
        reinterpret_cast<cufftComplex*>(d_rho), gf->device, nk,
        static_cast<size_t>(sp.nb) * nk);
    FK(cufftExecC2R(plan->bw, reinterpret_cast<cufftComplex*>(d_rho), d_rho));
    grad<<<(static_cast<size_t>(sp.nb) * fs + T - 1) / T, T, 0, stream>>>(
        d_rho, d_force, d_f2, nft, nfp, nfb, sp.nb, rs, fs);
    if (bl > 0) {
      interp<<<bl, T, 0, stream>>>(d_cells, bl, ctx->xp_view, d_force,
                                   ctx->dv_view, nfp, ncb_r, ratio_cs_r, ng_r,
                                   nnt_r, nns_r, kick_coef, fs);
    }
    reduce_f2_batch_kernel<<<1, 64, 0, stream>>>(d_f2, sp.job_count,
                                                 ctx->d_f2_out);
    CK(cudaGetLastError());
  }

  return static_cast<int>(slices.size());
}


extern "C" void c_pm3_fft_finalize() {
  std::lock_guard<std::mutex> lk(g_pm3_mutex);
  c_bind_selected_gpu_if_inited();
  drop_pm3_state();
}
