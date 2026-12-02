! GPU 运行时布局的 Fortran 侧定义：与 cube_gpu_dims.hpp 的 cube_gpu::Layout 字段一一对应。
! 整数宽度按 C 侧固定宽度声明（integer(c_int64_t)/integer(c_int32_t)），
! body_centered_cubic 用 integer(c_int32_t)（0/1），不用 logical(c_bool)。
module cube_gpu_layout_mod
   use iso_c_binding
   implicit none

   type, bind(C) :: cube_gpu_layout_t
      integer(c_int64_t) :: ng
      integer(c_int64_t) :: nc
      integer(c_int64_t) :: nt
      integer(c_int64_t) :: ntt
      integer(c_int64_t) :: ncb
      integer(c_int64_t) :: nte
      integer(c_int64_t) :: ngp
      integer(c_int64_t) :: ngt
      integer(c_int64_t) :: nnt3
      integer(c_int64_t) :: ns3
      integer(c_int64_t) :: np_image
      integer(c_int64_t) :: np_image_max
      integer(c_int64_t) :: np_tile_max
      integer(c_int32_t) :: nnt
      integer(c_int32_t) :: nns
      integer(c_int32_t) :: ratio_cs
      integer(c_int32_t) :: np_nc
      integer(c_int32_t) :: ngb
      integer(c_int32_t) :: ncore
      integer(c_int32_t) :: body_centered_cubic
      real(c_double)    :: image_buffer
      real(c_double)    :: tile_buffer
      real(c_double)    :: app
      integer(c_int64_t) :: nvbin
      integer(c_int32_t) :: zipv
      integer(c_int32_t) :: izipv
      real(c_double)    :: vrel_boost
   end type cube_gpu_layout_t

contains

   ! 直接按 parameters.f90 / variables.f90 的实际定义填充（不重算、不折扣）
   subroutine cube_gpu_fill_layout(l)
      use parameters
      use variables, only: np_image, np_image_max, np_tile_max
      implicit none
      type(cube_gpu_layout_t), intent(out) :: l

      l%ng   = int(ng, c_int64_t)
      l%nc   = int(nc, c_int64_t)
      l%nt   = int(nt, c_int64_t)
      l%ntt  = int(ntt, c_int64_t)
      l%ncb  = int(ncb, c_int64_t)
      l%nte  = int(nte, c_int64_t)
      l%ngp  = int(ngp, c_int64_t)
      l%ngt  = int(ngt, c_int64_t)
      l%nnt3 = int(nnt, c_int64_t)**3
      l%nns  = int(nns, c_int32_t)
      l%nnt  = int(nnt, c_int32_t)
      l%ns3  = l%nnt3 * int(nns, c_int64_t)**3
      l%np_image     = int(np_image, c_int64_t)
      l%np_image_max = int(np_image_max, c_int64_t)
      l%np_tile_max  = int(np_tile_max, c_int64_t)
      l%ratio_cs = int(ratio_cs, c_int32_t)
      l%np_nc    = int(np_nc, c_int32_t)
      l%ngb     = int(ngb, c_int32_t)
      l%ncore   = int(ncore, c_int32_t)
      l%body_centered_cubic = merge(1_c_int32_t, 0_c_int32_t, body_centered_cubic)
      l%image_buffer = real(image_buffer, c_double)
      l%tile_buffer  = real(tile_buffer, c_double)
      l%app          = real(app, c_double)
      l%nvbin        = int(nvbin, c_int64_t)
#ifdef ZIPV
      l%zipv         = 1_c_int32_t
#else
      l%zipv         = 0_c_int32_t
#endif
      l%izipv        = int(izipv, c_int32_t)
      l%vrel_boost   = real(vrel_boost, c_double)
   end subroutine cube_gpu_fill_layout

end module cube_gpu_layout_mod
