// 运行时布局的唯一存储点：Fortran 在首次 GPU 调用前写入，其余翻译单元只读。
#include "cube_gpu_dims.hpp"

#include <mutex>

namespace cube_gpu {
namespace {
Layout g_layout;          // 进程内唯一实例（单 image 单 GPU 范围）
std::mutex g_layout_mu;
}  // namespace

Layout& gpu_layout_mutable() { return g_layout; }

}  // namespace cube_gpu

extern "C" void cube_gpu_set_layout(const cube_gpu::Layout* l) {
  if (l == nullptr) return;
  std::lock_guard<std::mutex> guard(cube_gpu::g_layout_mu);
  cube_gpu::g_layout = *l;
}
