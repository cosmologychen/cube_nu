// 运行时布局：取代 tools/gen_cuda_parameters.py 生成头。
// 所有维度均由 Fortran 侧按实际定义算出后经 bind(C) 传入（不在此重算、不打折扣）。
// 依据主线 main 底稿：
//   parameters.f90: nc=ng/ratio_cs, nt=nc/nnt, ntt=nt/nns, ncb=4, nte=nt+2*ncb,
//                   ngp=ng/nnt, ngt=ngp+2*ngb, ngb=16
//   variables.f90 : np_image=(nc*np_nc)**3*merge(2,1,body_centered_cubic),
//                   np_image_max, np_tile_max
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace cube_gpu {

// 与 Fortran type, bind(C) :: cube_gpu_layout_t 的字段顺序/类型一一对应。
// integer(8) -> int64_t，integer -> int32_t，logical(c_bool) -> int32_t，real(8) -> double。
struct Layout {
  int64_t ng;
  int64_t nc;
  int64_t nt;
  int64_t ntt;
  int64_t ncb;
  int64_t nte;
  int64_t ngp;
  int64_t ngt;
  int64_t nnt3;
  int64_t ns3;
  int64_t np_image;
  int64_t np_image_max;
  int64_t np_tile_max;
  int32_t nnt;
  int32_t nns;
  int32_t ratio_cs;
  int32_t np_nc;
  int32_t ngb;
  int32_t ncore;
  int32_t body_centered_cubic;   // 0/1
  double image_buffer;
  double tile_buffer;
  double app;
  int64_t nvbin;
  int32_t zipv;                  // 0/1
  int32_t izipv;
  double vrel_boost;
};

// 单一共享访问器：Fortran 在 worker 启动前写入一次（cube_gpu_set_layout），
// 之后只读；worker 线程创建前已完成，线程生命周期内不再写。
Layout& gpu_layout_mutable();
inline const Layout& gpu_layout() {
  const Layout& l = gpu_layout_mutable();
  if (l.ng <= 0 || l.nte <= 0) {
    std::fprintf(stderr, "cube_gpu: layout 未初始化（Fortran 未调用 cube_gpu_set_layout）\n");
    std::abort();
  }
  return l;
}

// rhoc / idx_b_r 的扁平偏移（Fortran 列主序，零基）：
//   rhoc(i,j,k,tx,ty,tz)  -> i + nte*(j + nte*(k + nte*(tx + nnt*(ty + nnt*tz))))
//   idx_b_r(j,k,tx,ty,tz) ->     j + nte*(k + nte*(tx + nnt*(ty + nnt*tz)))
inline size_t rhoc_offset(const Layout& L, int i, int j, int k, int tx, int ty, int tz) {
  const size_t n = static_cast<size_t>(L.nte);
  const size_t tn = static_cast<size_t>(L.nnt);
  return static_cast<size_t>(i) + n * (static_cast<size_t>(j) +
         n * (static_cast<size_t>(k) + n * (static_cast<size_t>(tx) +
         tn * (static_cast<size_t>(ty) + tn * static_cast<size_t>(tz)))));
}
inline size_t idxb_offset(const Layout& L, int j, int k, int tx, int ty, int tz) {
  const size_t n = static_cast<size_t>(L.nte);
  const size_t tn = static_cast<size_t>(L.nnt);
  return static_cast<size_t>(j) + n * (static_cast<size_t>(k) +
         n * (static_cast<size_t>(tx) + tn * (static_cast<size_t>(ty) +
         tn * static_cast<size_t>(tz))));
}

}  // namespace cube_gpu

extern "C" void cube_gpu_set_layout(const cube_gpu::Layout* l);
