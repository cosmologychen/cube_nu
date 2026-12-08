#ifndef ZIPX
#error "CUDA requires -DZIPX"
#endif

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

   ! GPU worker 的 C 接口声明（由 cube_gpu_worker.cpp 实现）
   interface
      function cube_gpu_start(ires,ixyz3,ratio_sf,apm3, &
                rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8,mass_pm3,mass_pp,a_mid,dt,istep, &
                layout,do_pp,vfield_arg,has_vfield,sigma_vi_merge,refresh_greens) &
                bind(C,name='cube_gpu_start') result(handle)
          use iso_c_binding
          import :: cube_gpu_layout_t
          integer(c_int),intent(in) :: ires(*),ixyz3(*),ratio_sf(*) ! PM3 网格级别、subtile 坐标表、网格细化倍数
          real(c_float),intent(in) :: apm3(*) ! 各 PM3 网格级别对应的 PP 修正作用半径
          integer(c_int),intent(inout) :: rhoc(*) ! 网格单元的粒子数（含 buffer）
          integer(c_int64_t),intent(inout) :: idx_b_r(*) ! 扩展区域右边界的粒子索引
          integer(c_int16_t),intent(inout) :: xp(*) ! ZIPX 压缩粒子坐标
          real(c_float),intent(in) :: tf3_2(*),tf3_4(*),tf3_6(*),tf3_8(*) ! 各 PM3 级别的傅里叶空间核
          real(c_float),value :: mass_pm3,mass_pp,a_mid,dt ! PM3/PP 粒子质量、步中尺度因子、时间步长
          integer(c_int),value :: istep ! 当前时间步编号
          type(cube_gpu_layout_t),intent(in) :: layout ! GPU 运行时布局参数
          integer(c_int),value :: do_pp ! 是否计算 PP（0/1）
          real(c_float),intent(in) :: vfield_arg(*) ! ZIPV 所用速度场；无速度场时传占位数组
          integer(c_int),value :: has_vfield ! 是否传入有效速度场（0/1）
          real(c_float),value :: sigma_vi_merge ! ZIPV 速度增量归并使用的速度弥散
          integer(c_int),value :: refresh_greens ! 是否刷新 PM3 格林函数（0/1）
          type(c_ptr) :: handle ! 返回的 GPU worker 句柄
      end function cube_gpu_start
      subroutine cube_gpu_try_merge_tile(handle,itile,iteam,vp,pm2_start_sec,pm2_end_sec) &
                    bind(C,name='cube_gpu_try_merge_tile')
          use iso_c_binding
          type(c_ptr),value :: handle ! GPU worker 句柄
          integer(c_int),value :: itile,iteam ! PM2 tile 编号和 OpenMP team 内线程编号
#ifdef ZIPV
          integer(c_int16_t),intent(inout) :: vp(*) ! 待归并 GPU 增量的 ZIPV 压缩粒子速度
#else
          real(c_float),intent(inout) :: vp(*) ! 待归并 GPU 增量的未压缩粒子速度
#endif
          real(c_double),value :: pm2_start_sec,pm2_end_sec ! PM2 起止时刻诊断字段（秒）；不采集时传 0
      end subroutine cube_gpu_try_merge_tile
      function cube_gpu_should_steal(handle) &
                    bind(C,name='cube_gpu_should_steal') result(res)
          use iso_c_binding
          type(c_ptr),value :: handle ! GPU worker 句柄
          integer(c_int) :: res ! 是否值得由 CPU 接手剩余任务（0/1）
      end function cube_gpu_should_steal
      function cube_gpu_claim_cpu_subtile(handle,it_fortran,itile_fortran) &
                    bind(C,name='cube_gpu_claim_cpu_subtile') result(ok)
          use iso_c_binding
          type(c_ptr),value :: handle ! GPU worker 句柄
          integer(c_int),intent(out) :: it_fortran,itile_fortran ! 任务池位置和 ixyz3 列号，均从 1 起算
          integer(c_int) :: ok ! 是否领取成功（0/1）
      end function cube_gpu_claim_cpu_subtile
      subroutine cube_gpu_report_cpu_steal(handle,sub_idx,f2max_pm3_sub,f2max_pp_sub) &
                    bind(C,name='cube_gpu_report_cpu_steal')
          use iso_c_binding
          type(c_ptr),value :: handle ! GPU worker 句柄
          integer(c_int),value :: sub_idx ! 从 0 起算的任务池位置
          real(c_float),value :: f2max_pm3_sub,f2max_pp_sub ! 此 subtile 的 PM3 和 PP 最大力平方
      end subroutine cube_gpu_report_cpu_steal
      subroutine cube_gpu_finish(handle,vp,pm3_f2,pp_f2,vmax, &
                    t_pm3,t_pp,t_merge,pt_pm3,pt_pp,team_pp,wait_sec) &
                    bind(C,name='cube_gpu_finish')
          use iso_c_binding
          type(c_ptr),value :: handle ! 待收尾的 GPU worker 句柄
#ifdef ZIPV
          integer(c_int16_t),intent(inout) :: vp(*) ! 待归并剩余 GPU 增量的 ZIPV 压缩粒子速度
#else
          real(c_float),intent(inout) :: vp(*) ! 待归并剩余 GPU 增量的未压缩粒子速度
#endif
          real(c_float),intent(out) :: pm3_f2,pp_f2,vmax(3) ! PM3/PP 最大力平方、各方向最大绝对速度
          real(c_double),intent(out) :: t_pm3,t_pp,t_merge ! GPU PM3、GPU PP 和末尾增量归并耗时（秒）
          real(c_double),intent(out) :: pt_pm3,pt_pp,team_pp,wait_sec ! PM3/PP 粒子计数、PP team 耗时、等待耗时
      end subroutine cube_gpu_finish
   end interface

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

   ! 在 CPU PM1/PM2 开始前启动 GPU PM3/PP 异步 worker 线程
   subroutine gpu_start(ires, PM3, PP, PP_corr, handle)
      use variables
      implicit none
      integer, target, intent(in) :: ires(ns3) ! 各 subtile 的 PM3 网格级别，供 GPU worker 异步读取
      logical, intent(in) :: PM3, PP, PP_corr ! PM3、PP 和 PP 中微子修正开关
      type(c_ptr), intent(out) :: handle ! GPU worker 句柄；PM3 关闭时为空

      type(cube_gpu_layout_t) :: gpu_layout ! 传给 GPU 的网格、粒子容量和 buffer 布局参数
      real :: mass_pp_val ! PP 使用的粒子质量；开启中微子修正时乘以 (1-f_nu)**2
      real(c_float) :: mass_pm3_c, mass_pp_c, sigma_vi_merge_c, vfield_dummy(1) ! C 侧 PM3/PP 质量、归并用速度弥散、速度场占位
      integer(c_int32_t) :: do_pp_c, has_vfield_c, refresh_greens_c ! C 侧 0/1 标志：执行 PP、速度场可用、刷新格林函数

      if (.not. PM3) then
         handle = c_null_ptr
         return
      endif

      if (PP_corr .and. Mass_nu > 0) then
         mass_pp_val = sim%mass_p_cdm*((1-f_nu)**2)
      else
         mass_pp_val = sim%mass_p_cdm
      endif

      ! 布局只写一次（worker 线程创建前），线程生命周期内只读
      call cube_gpu_fill_layout(gpu_layout)
      mass_pm3_c = real(sim%mass_p_cdm, c_float)
      mass_pp_c = real(mass_pp_val, c_float)
      ! PP 以 PM3 为前提：PM3 关闭时不启动 worker，也不发 PP
      do_pp_c = merge(1_c_int32_t, 0_c_int32_t, PP .and. PM3)
      refresh_greens_c = merge(1_c_int32_t, 0_c_int32_t, Mass_nu > 0)
      sigma_vi_merge_c = real(sigma_vi_new, c_float)
      vfield_dummy(1) = 0.0_c_float

#ifdef ZIPV
      if (allocated(vfield)) then
         has_vfield_c = 1_c_int32_t
         handle = cube_gpu_start(ires,ixyz3,ratio_sf,apm3, &
              rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8, &
              mass_pm3_c,mass_pp_c,a_mid,dt,int(istep,c_int),gpu_layout,do_pp_c, &
              vfield,has_vfield_c,sigma_vi_merge_c,refresh_greens_c)
      else
         has_vfield_c = 0_c_int32_t
         handle = cube_gpu_start(ires,ixyz3,ratio_sf,apm3, &
              rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8, &
              mass_pm3_c,mass_pp_c,a_mid,dt,int(istep,c_int),gpu_layout,do_pp_c, &
              vfield_dummy,has_vfield_c,sigma_vi_merge_c,refresh_greens_c)
      endif
#else
      has_vfield_c = 0_c_int32_t
      handle = cube_gpu_start(ires,ixyz3,ratio_sf,apm3, &
           rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8, &
           mass_pm3_c,mass_pp_c,a_mid,dt,int(istep,c_int),gpu_layout,do_pp_c, &
           vfield_dummy,has_vfield_c,sigma_vi_merge_c,refresh_greens_c)
#endif
      if (.not. c_associated(handle)) error stop 'GPU worker did not start'
   end subroutine gpu_start

   ! PM2 单个 tile 完成后，尝试及时归并 GPU 已完成的 PM3/PP 速度增量
   subroutine gpu_merge_tile(handle, itile, iteam)
      use variables, only: vp
      implicit none
      type(c_ptr), intent(in) :: handle ! GPU worker 句柄，用于查询 tile 是否可归并
      integer, intent(in) :: itile, iteam ! PM2 tile 编号和 OpenMP team 内线程编号

      ! 不再采集 PM2 逐 tile 时间戳，诊断字段置零。
      call cube_gpu_try_merge_tile(handle, itile, iteam, vp, 0.0_c_double, 0.0_c_double)
   end subroutine gpu_merge_tile

   ! 等待 GPU worker 完成并归并剩余速度增量，更新 dt_pm3/dt_pp 与日志统计
   subroutine gpu_finish(handle, PM3, PP, steal_vmax_all)
      use variables
      implicit none
      type(c_ptr), intent(in) :: handle ! 待收尾的 GPU worker 句柄
      logical, intent(in) :: PM3, PP ! PM3 和 PP 开关
      real, intent(in) :: steal_vmax_all(3) ! CPU 接手的 subtile 的各方向最大绝对速度

      real(c_float) :: pm3_f2, pp_f2 ! PM3 和 PP 的最大力平方，已计入 CPU 接手结果
      real(c_double) :: t_pm3, t_pp, t_merge ! GPU PM3、GPU PP 和末尾增量归并耗时（秒）
      real(c_double) :: pt_pm3, pt_pp, team_pp, wait_sec ! PM3/PP 粒子计数、PP team 耗时、等待耗时

      if (PM3) then
         call cube_gpu_finish(handle,vp,pm3_f2,pp_f2,vmax,t_pm3,t_pp,t_merge,pt_pm3,pt_pp,team_pp,wait_sec)
         vmax = max(vmax, steal_vmax_all)
         sim%dt_pm3 = 0.5*sqrt(1. / (sqrt(pm3_f2)*a_mid*G_grid))
         if (PP) then
            f2max = pp_f2
            sim%dt_pp = 0.05*sqrt(1./(sqrt(f2max)*a_mid*G_grid))
         else
            sim%dt_pp = huge(sim%dt_pp)
         endif
         tcat(13,istep) = real(t_pm3)
         tcat(14,istep) = real(t_pp)
         tcat(15,istep) = real(t_merge)
         if (head) then
            print*, 'PM3 [GPU]'
            print*, '  sum of PM3 density', pt_pm3
            print*, '  f2max =',pm3_f2
            print*, '  real time =',tcat(13,istep),'secs'
            print*, 'PP [GPU]'
            print*, '  sum of PP count',pt_pp
            print*, '  vmax =',vmax
            print*, '  f2max =',pp_f2
            print*, '  total team time =',team_pp,'secs'
            print*, '  real time =',tcat(14,istep),'secs'
         endif
      else
         ! PM3 关闭：不启动/不等待 worker，保留 CPU PM1/PM2 的 vmax，禁用 dt
         sim%dt_pm3 = huge(sim%dt_pm3)
         sim%dt_pp = huge(sim%dt_pp)
         tcat(13,istep) = 0.0; tcat(14,istep) = 0.0; tcat(15,istep) = 0.0
      endif
   end subroutine gpu_finish

end module cube_gpu_layout_mod
