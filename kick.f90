subroutine kick
   use omp_lib
   use variables
   use pencil_fft
   use cubefft
   use power_nu
#ifdef CUDA
   use iso_c_binding
#endif
#ifdef CUDA_OVERLAP
   use cube_gpu_layout_mod
#ifndef ZIPX
#error "CUDA_OVERLAP requires -DZIPX"
#endif
#endif
   implicit none
#ifdef CUDA
  interface
#ifdef CUDA_OVERLAP
      function cube_overlap_gpu_start(ires,ixyz3,ratio_sf,apm3, &
                rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8,mass_pm3,mass_pp,a_mid,dt,istep, &
                layout,do_pp,vfield_arg,has_vfield,sigma_vi_merge,refresh_greens) &
                bind(C,name='cube_overlap_gpu_start') result(handle)
          use iso_c_binding
          import :: cube_gpu_layout_t
          integer(c_int),intent(in) :: ires(*),ixyz3(*),ratio_sf(*)
          real(c_float),intent(in) :: apm3(*)
          integer(c_int),intent(inout) :: rhoc(*)
          integer(c_int64_t),intent(inout) :: idx_b_r(*)
          integer(c_int16_t),intent(inout) :: xp(*)
          real(c_float),intent(in) :: tf3_2(*),tf3_4(*),tf3_6(*),tf3_8(*)
          real(c_float),value :: mass_pm3,mass_pp,a_mid,dt
          integer(c_int),value :: istep
          type(cube_gpu_layout_t),intent(in) :: layout
          integer(c_int),value :: do_pp
          real(c_float),intent(in) :: vfield_arg(*)
          integer(c_int),value :: has_vfield
          real(c_float),value :: sigma_vi_merge
          integer(c_int),value :: refresh_greens
          type(c_ptr) :: handle
      end function cube_overlap_gpu_start
      subroutine cube_overlap_try_merge_tile(handle,itile,iteam,vp,pm2_start_sec,pm2_end_sec) &
                    bind(C,name='cube_overlap_try_merge_tile')
          use iso_c_binding
          type(c_ptr),value :: handle
          integer(c_int),value :: itile,iteam
#ifdef ZIPV
          integer(c_int16_t),intent(inout) :: vp(*)
#else
          real(c_float),intent(inout) :: vp(*)
#endif
          real(c_double),value :: pm2_start_sec,pm2_end_sec
      end subroutine cube_overlap_try_merge_tile
      function cube_overlap_should_steal(handle) &
                    bind(C,name='cube_overlap_should_steal') result(res)
          use iso_c_binding
          type(c_ptr),value :: handle
          integer(c_int) :: res
      end function cube_overlap_should_steal
      function cube_overlap_claim_cpu_subtile(handle,it_fortran,itile_fortran) &
                    bind(C,name='cube_overlap_claim_cpu_subtile') result(ok)
          use iso_c_binding
          type(c_ptr),value :: handle
          integer(c_int),intent(out) :: it_fortran,itile_fortran
          integer(c_int) :: ok
      end function cube_overlap_claim_cpu_subtile
      subroutine cube_overlap_report_cpu_steal(handle,sub_idx,f2max_pm3_sub,f2max_pp_sub) &
                    bind(C,name='cube_overlap_report_cpu_steal')
          use iso_c_binding
          type(c_ptr),value :: handle
          integer(c_int),value :: sub_idx
          real(c_float),value :: f2max_pm3_sub,f2max_pp_sub
      end subroutine cube_overlap_report_cpu_steal
      subroutine cube_overlap_gpu_finish(handle,vp,pm3_f2,pp_f2,vmax, &
                    t_pm3,t_pp,t_merge,pt_pm3,pt_pp,team_pp,wait_sec) &
                    bind(C,name='cube_overlap_gpu_finish')
          use iso_c_binding
          type(c_ptr),value :: handle
#ifdef ZIPV
          integer(c_int16_t),intent(inout) :: vp(*)
#else
          real(c_float),intent(inout) :: vp(*)
#endif
          real(c_float),intent(out) :: pm3_f2,pp_f2,vmax(3)
          real(c_double),intent(out) :: t_pm3,t_pp,t_merge
          real(c_double),intent(out) :: pt_pm3,pt_pp,team_pp,wait_sec
      end subroutine cube_overlap_gpu_finish
#endif
  end interface
#endif

  logical,parameter :: PM3=.true.
  logical,parameter :: PP=.true.
   logical,parameter :: PP_corr=.true.
   logical :: cube_diag
   integer :: cd_len, cd_stat
   character(len=8) :: cd_env
   logical,parameter :: speedtest=.false.
   integer inode,itile,np_phy,nl(3),nh(3),i1,i2,it,i3,ires(ns3)
#ifndef CUDA_OVERLAP
   integer isort(ns3)
#endif
   real,allocatable :: rho_th(:,:,:),phi_th(:,:,:),force_th(:,:,:,:)
   real(8),allocatable :: ptotal(:),ttotal(:)
   real(8) pt
   real npc_max(ns3),overden_phy
   real(8) :: timeline(4)
#ifdef CUDA_OVERLAP
   real :: mass_pp_val
   real(8) :: worker_anchor, pm2_t0, pm2_t1
   type(c_ptr) :: overlap_handle
   real(c_float) :: overlap_pm3_f2, overlap_pp_f2
   real(c_double) :: overlap_t_pm3,overlap_t_pp,overlap_t_merge
   real(c_double) :: overlap_pt_pm3,overlap_pt_pp,overlap_team_pp,overlap_wait
   real(c_double) :: overlap_t_steal, steal_t0
   type(cube_gpu_layout_t) :: gpu_layout
   real(c_float) :: mass_pm3_c, mass_pp_c, sigma_vi_merge_c, vfield_dummy(1)
   integer(c_int32_t) :: do_pp_c, has_vfield_c, refresh_greens_c
   integer(c_int) :: steal_it_c, steal_itile_c, steal_claimed
   real :: steal_f2_pm3, steal_f2_pp, steal_vmax_pm3(3), steal_vmax_sub(3), steal_vmax_all(3)
#endif

   real rho_std(ngp*nnt,ngp*nnt,ngp*nnt)
   real rho_fin(ngp*nnt*nns,ngp*nnt*nns,ngp*nnt*nns)
   cube_diag=.false.
#ifdef CUDA_OVERLAP
   worker_anchor=0.0d0
#endif
   call get_environment_variable('CUBE_DIAGNOSTICS', cd_env, cd_len, cd_stat)
   if (cd_stat==0 .and. cd_len>=1 .and. cd_env(1:1)=='1') cube_diag=.true.

   !nu
   if (Mass_nu > 0) then
      call tic(99)
      call get_tf_cb2matter
      call toc(99); if (head) print*,'  real time =  ',tcat(96:99,istep),'secs';
      if (head) print*,''
      if (head) print*,''
   endif
   ! call interp_Pk_CDM

#ifdef CUDA_OVERLAP
   if (PP_corr .and. Mass_nu > 0) then
      mass_pp_val = sim%mass_p_cdm*((1-f_nu)**2)
   else
      mass_pp_val = sim%mass_p_cdm
   endif
#endif
#ifdef ZIPV
   if (sigma_vi_new <= 0.) sigma_vi_new = sigma_vi
#endif

#ifdef CUDA_OVERLAP
   ! PM3/PP depend on particle positions and clustering, not PM1/PM2 vp.
   ! Prepare the metadata before launching CPU PM1.  Keep CPU PM unchanged.
   napm=0
   do itile=1,ns3
      nl=(ixyz3(1:3,itile)-1)*ntt+1; nh=ixyz3(1:3,itile)*ntt
      i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile)
      np_phy=sum(rhoc(nl(1):nh(1),nl(2):nh(2),nl(3):nh(3),i1,i2,i3))
      overden_phy=(real(np_phy)/(ntt*np_nc)**3)-1
      npc_max(itile)=maxval(rhoc(nl(1):nh(1),nl(2):nh(2),nl(3):nh(3),i1,i2,i3))/64.
      if (npc_max(itile)<24) then
         ires(itile)=2
      elseif (npc_max(itile)<114) then
         ires(itile)=3
      elseif (npc_max(itile)<320) then
         ires(itile)=4
      else
         ires(itile)=5
      endif
      napm(ires(itile))=napm(ires(itile))+1
   enddo
   ! Spawn the GPU host thread BEFORE the CPU starts PM1/PM2.
   if (cube_diag) worker_anchor=omp_get_wtime()
   ! 布局只写一次（worker 线程创建前），线程生命周期内只读
   call cube_gpu_fill_layout(gpu_layout)
   mass_pm3_c = real(sim%mass_p_cdm, c_float)
   mass_pp_c = real(mass_pp_val, c_float)
   ! PP 以 PM3 为前提：PM3 关闭时不启动 worker，也不发 PP
   do_pp_c = merge(1_c_int32_t, 0_c_int32_t, PP .and. PM3)
   refresh_greens_c = merge(1_c_int32_t, 0_c_int32_t, Mass_nu > 0)
   sigma_vi_merge_c = real(sigma_vi_new, c_float)
   vfield_dummy(1) = 0.0_c_float
   if (PM3) then
#ifdef ZIPV
      if (allocated(vfield)) then
         has_vfield_c = 1_c_int32_t
         overlap_handle=cube_overlap_gpu_start(ires,ixyz3,ratio_sf,apm3, &
              rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8, &
              mass_pm3_c,mass_pp_c,a_mid,dt,int(istep,c_int),gpu_layout,do_pp_c, &
              vfield,has_vfield_c,sigma_vi_merge_c,refresh_greens_c)
      else
         has_vfield_c = 0_c_int32_t
         overlap_handle=cube_overlap_gpu_start(ires,ixyz3,ratio_sf,apm3, &
              rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8, &
              mass_pm3_c,mass_pp_c,a_mid,dt,int(istep,c_int),gpu_layout,do_pp_c, &
              vfield_dummy,has_vfield_c,sigma_vi_merge_c,refresh_greens_c)
      endif
#else
      has_vfield_c = 0_c_int32_t
      overlap_handle=cube_overlap_gpu_start(ires,ixyz3,ratio_sf,apm3, &
           rhoc,idx_b_r,xp,tf3_2,tf3_4,tf3_6,tf3_8, &
           mass_pm3_c,mass_pp_c,a_mid,dt,int(istep,c_int),gpu_layout,do_pp_c, &
           vfield_dummy,has_vfield_c,sigma_vi_merge_c,refresh_greens_c)
#endif
   else
      overlap_handle=c_null_ptr
   endif
   if (PM3 .and. .not.c_associated(overlap_handle)) error stop 'GPU worker did not start'
#endif
   if (head) print*,'PM1' ! =====================================================
   call tic(11)
   if (cube_diag) timeline(1)=omp_get_wtime()
   iapm=1; pm%pm_layer=1; pm%iapm=iapm; pm%nwork=nt; pm%nstart(:)=1; pm%nend(:)=nc
   pm%tile1(:)=1; pm%tile2(:)=nnt; pm%nloop=1; pm%nex=2; pm%nphy=nt; pm%gridsize=ratio_cs
   pm%tile_shift=1; pm%utile_shift=0; pm%m1=1; pm%m2=nt; pm%nforce=nc; pm%m1phi(:)=-2; pm%m2phi(:)=nc+3
   pm%sigv1=sigma_vi; pm%sigv2=sigma_vi; pm%nc1(:)=1; pm%nc2(:)=nt; testrho=0; pm%f2max=0
   call particle_mesh(rho1)
   sim%dt_pm1=0.5*sqrt(1./(sqrt(pm%f2max)*a_mid*G_grid))
   call toc(11)
   if (cube_diag) timeline(2)=omp_get_wtime()
   if (head) then
      print*,'  pm%f2max =',pm%f2max; print*,'    sum of PM1 density =',testrho
      print*,'  real time =',tcat(11,istep),'secs'; print*,''
   endif
   sync all

   if (head) print*,'PM2' ! =====================================================
   call tic(12)
   if (cube_diag) timeline(3)=omp_get_wtime()
   vmax=0; f2max=0; pt=0
#ifdef CUDA_OVERLAP
   pm2_t0=0.0d0; pm2_t1=0.0d0
#endif
   allocate(ptotal(nnt**3),ttotal(nnt**3)); ptotal=0
#ifdef CUDA_OVERLAP
   !$omp paralleldo num_threads(nteam) schedule(dynamic,1) default(shared) &
   !$omp& private(itile,iteam,pm,rho_th,force_th,vmax_team,f2max_team,pm2_t0,pm2_t1) reduction(max:vmax,f2max) reduction(+:pt)
#else
   !$omp paralleldo num_threads(nteam) schedule(dynamic,1) default(shared) &
   !$omp& private(itile,iteam,pm,rho_th,force_th,vmax_team,f2max_team) reduction(max:vmax,f2max) reduction(+:pt)
#endif
   do itile=1,nnt**3
      iteam=omp_get_thread_num()+1; iapm=1; pm%pm_layer=2; pm%iapm=iapm; pm%nwork=ngt; pm%nstart(:)=1-ngb
      pm%nend(:)=ngp+ngb; pm%nend(1)=pm%nend(1)+2; pm%tile1(:)=ixyz2(:,itile); pm%tile2(:)=ixyz2(:,itile)
      pm%nloop=ncb; pm%nex=ngb+1; pm%nphy=ngp; pm%gridsize=1; pm%tile_shift=0; pm%utile_shift=0;
      pm%m1=1-ngb; pm%m2=ngp+ngb; pm%nforce=ngp; pm%m1phi(:)=1-ngb; pm%m2phi(:)=ngp+ngb; pm%m2phi(1)=pm%m2phi(1)+2
      pm%sigv1=sigma_vi; pm%sigv2=sigma_vi_new; pm%nc1(:)=1; pm%nc2(:)=nt
      allocate(rho_th(1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex))
      allocate(force_th(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1))
#ifdef CUDA_OVERLAP
      if (cube_diag) then
         pm2_t0=omp_get_wtime()-worker_anchor
      else
         pm2_t0=0.0d0
      endif
      call pm_thread(rho2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
      if (cube_diag) then
         pm2_t1=omp_get_wtime()-worker_anchor
      else
         pm2_t1=0.0d0
      endif

      deallocate(rho_th,force_th)
      if (PM3) call cube_overlap_try_merge_tile(overlap_handle,itile,iteam,vp,pm2_t0,pm2_t1)
#else
      call pm_thread(rho2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
      deallocate(rho_th,force_th)
#endif
      f2max=max(f2max,f2max_team); vmax=max(vmax,vmax_team)
   enddo
   !$omp endparalleldo
   sigma_vi=sigma_vi_new;
   sim%vsim2phys=(1.5/sim%a)*box*h0*100.*sqrt(omega_m)/ng_global
   sim%dt_pm2=0.5*sqrt( 1. / (sqrt(f2max)*a_mid*G_grid) )
   call toc(12)
   if (cube_diag) timeline(4)=omp_get_wtime()
   if (head .and. cube_diag) write(*,'(A,1X,I0,4(1X,ES24.16E3))') "CUBE_CPU", istep, timeline
   if (head) then
      print*,'  sum of PM2 density',sum(ptotal),pt; print*,'  vmax =',vmax; print*,'  f2max =',f2max
      !print*,'  team time =',ttotal
      print*,'  total team time =',sum(ttotal),'secs'; print*,'  real time =',tcat(12,istep),'secs'; print*,''
   endif
   deallocate(ptotal,ttotal)
   sync all
   ! print*,'  node',image,'     vmax =',vmax,'     f2max =',f2max
   ! sync all


   !       print*,'+++++++++++++++++++++++++++++++++++++++++++++'
   !       print*,'+++++++++++++++++++++++++++++++++++++++++++++'
   !       print*,'+++++++++++++++++++++++++++++++++++++++++++++'
   !       print*,'+++++++++++++++++++++++++++++++++++++++++++++'
   !       print*,sim%timestep

   !       write(str_z,'(f8.1)') Mass_nu
   !       open(11,file='./delat_tile_'//trim(adjustl(str_z))//'.bin',status='replace',access='stream')
   !       do itile=1,ngp*nnt
   !         ! print*,itile
   !         write(11) rho_std(:,:,itile) ! write layer by layer to avoid bug
   !       enddo
   !       close(11)
   !       open(11,file='./tf2.bin',status='replace',access='stream')
   !       do itile=1,ngt
   !         ! print*,itile
   !         write(11) tf2(:,:,itile) ! write layer by layer to avoid bug
   !       enddo
   !       close(11)




   ! error stop


#ifdef CUDA_OVERLAP
   ! CPU PM1/PM2 are now finished; if GPU still has sufficient pending subtiles,
   ! steal low-density subtiles from the tail before joining GPU and merging delta.
   if (PM3) then
   overlap_t_steal=0.0d0
   steal_vmax_all=0.0
   if (cube_overlap_should_steal(overlap_handle) /= 0_c_int) then
      steal_t0=omp_get_wtime()
      allocate(ptotal(ns3),ttotal(ns3))
      ptotal=0.0d0
      ttotal=0.0d0
      pt=0.0d0
      !$omp parallel num_threads(nteam) default(shared) &
      !$omp& private(iteam,steal_it_c,steal_itile_c,steal_claimed,itile,iapm,pm,rho_th,force_th, &
      !$omp&         steal_f2_pm3,steal_f2_pp,steal_vmax_pm3,steal_vmax_sub) &
      !$omp& reduction(max:steal_vmax_all) reduction(+:pt)
      iteam=omp_get_thread_num()+1
      do
         steal_claimed=cube_overlap_claim_cpu_subtile(overlap_handle,steal_it_c,steal_itile_c)
         if (steal_claimed == 0_c_int) exit
         itile=int(steal_itile_c)
         iapm=ires(itile)
         pm%pm_layer=3; pm%iapm=iapm; pm%nwork=nft(iapm)
         pm%nstart(:)=1-nfb(iapm); pm%nend(:)=nfp(iapm)+nfb(iapm); pm%nend(1)=pm%nend(1)+2
         pm%tile1(:)=ixyz3(4:6,itile); pm%tile2(:)=ixyz3(4:6,itile); pm%nloop=1; pm%nex=nfb(iapm)+1; pm%nphy=nfp(iapm)
         pm%gridsize=1./ratio_sf(iapm); pm%tile_shift=0; pm%utile_shift=ixyz3(1:3,itile)-1; pm%m1=1-nfb(iapm)
         pm%m2=nfp(iapm)+nfb(iapm); pm%nforce=nfp(iapm); pm%m1phi(:)=1-nfb(iapm); pm%m2phi(:)=nfp(iapm)+nfb(iapm)
         pm%m2phi(1)=pm%m2phi(1)+2; pm%sigv1=sigma_vi; pm%sigv2=sigma_vi
         pm%nc1(:)=(ixyz3(1:3,itile)-1)*ntt+1; pm%nc2(:)=ixyz3(1:3,itile)*ntt
         allocate(rho_th(1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex))
         allocate(force_th(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1))
         select case(iapm)
          case(2)
            call pm_thread(rho3_2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,steal_f2_pm3,steal_vmax_pm3)
          case(3)
            call pm_thread(rho3_4(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,steal_f2_pm3,steal_vmax_pm3)
          case(4)
            call pm_thread(rho3_6(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,steal_f2_pm3,steal_vmax_pm3)
          case(5)
            call pm_thread(rho3_8(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,steal_f2_pm3,steal_vmax_pm3)
         end select
         deallocate(rho_th,force_th)
         steal_f2_pp=0.0; steal_vmax_sub=0.0
         if (do_pp_c /= 0_c_int32_t) call PP_Force(pm,itile,iteam,steal_f2_pp,steal_vmax_sub)
         steal_vmax_all=max(steal_vmax_all,max(steal_vmax_pm3,steal_vmax_sub))
         call cube_overlap_report_cpu_steal(overlap_handle,int(steal_it_c-1_c_int,c_int), &
              real(steal_f2_pm3,c_float),real(steal_f2_pp,c_float))
      enddo
      !$omp end parallel
      deallocate(ptotal,ttotal)
      overlap_t_steal=omp_get_wtime()-steal_t0
   endif

   ! CPU PM1/PM2 (and any tail subtile stealing) are now finished; wait for GPU PM3/PP and merge delta.
   ! This prevents a race between the CPU force updates and GPU increments.
   call cube_overlap_gpu_finish(overlap_handle,vp,overlap_pm3_f2,overlap_pp_f2,vmax, &
        overlap_t_pm3,overlap_t_pp,overlap_t_merge,overlap_pt_pm3, &
        overlap_pt_pp,overlap_team_pp,overlap_wait)
   vmax=max(vmax,steal_vmax_all)
   sim%dt_pm3=0.5*sqrt(1. / (sqrt(overlap_pm3_f2)*a_mid*G_grid))
   if (do_pp_c /= 0_c_int32_t) then
      f2max=overlap_pp_f2
      sim%dt_pp=0.05*sqrt(1./(sqrt(f2max)*a_mid*G_grid))
   else
      sim%dt_pp=huge(sim%dt_pp)
   endif
   if (head .and. cube_diag) write(*,'(A,1X,I0,3(1X,ES24.16E3))') &
      "CUBE_OVERLAP", istep, worker_anchor, overlap_wait, overlap_t_merge
   if (head .and. cube_diag) write(*,'(A,1X,I0,1X,ES24.16E3)') &
      "CUBE_CPU_STEAL", istep, overlap_t_steal
   tcat(13,istep)=real(overlap_t_pm3)
   tcat(14,istep)=real(overlap_t_pp)
   tcat(15,istep)=real(overlap_t_merge)
   if (head) then
      print*, 'PM3 [GPU overlap worker]'
      print*, '  sum of PM3 density', overlap_pt_pm3
      print*, '  f2max =',overlap_pm3_f2
      print*, '  real time =',tcat(13,istep),'secs'
      print*, 'PP [GPU overlap worker]'
      print*, '  sum of PP count',overlap_pt_pp
      print*, '  vmax =',vmax
      print*, '  f2max =',overlap_pp_f2
      print*, '  total team time =',overlap_team_pp,'secs'
      print*, '  real time =',tcat(14,istep),'secs'
      print*, '  overlap join wait =',overlap_wait,'secs'
      print*, '  overlap CPU delta merge =',tcat(15,istep),'secs'
      print*, '  overlap CPU steal =',overlap_t_steal,'secs'
   endif
   else
      ! PM3 关闭：不启动/不等待 worker，保留 CPU PM1/PM2 的 vmax，禁用 dt
      sim%dt_pm3=huge(sim%dt_pm3)
      sim%dt_pp=huge(sim%dt_pp)
      overlap_t_steal=0.0d0
      overlap_t_pm3=0.0d0; overlap_t_pp=0.0d0; overlap_t_merge=0.0d0
      overlap_pt_pm3=0.0d0; overlap_pt_pp=0.0d0; overlap_team_pp=0.0d0; overlap_wait=0.0d0
      tcat(13,istep)=0.0; tcat(14,istep)=0.0; tcat(15,istep)=0.0
   endif
#else
   if (PM3 .or. PP) then  ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      napm=0
      do itile=1,ns3 ! count clustering
         nl=(ixyz3(1:3,itile)-1)*ntt+1; nh=ixyz3(1:3,itile)*ntt
         i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile)
         np_phy=sum(rhoc(nl(1):nh(1),nl(2):nh(2),nl(3):nh(3),i1,i2,i3))
         overden_phy=(real(np_phy)/(ntt*np_nc)**3)-1
         npc_max(itile)=maxval(rhoc(nl(1):nh(1),nl(2):nh(2),nl(3):nh(3),i1,i2,i3))/64.
         if (npc_max(itile)<24) then
            ires(itile)=2
         elseif (npc_max(itile)<114) then
            ires(itile)=3
         elseif (npc_max(itile)<320) then
            ires(itile)=4
         else
            ires(itile)=5
         endif
         napm(ires(itile))=napm(ires(itile))+1
      enddo
      call indexed_sort(ns3,-npc_max,isort)
   endif  ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   sync all

   if (speedtest) then
      allocate(ptotal(ns3),ttotal(ns3)); ptotal=0
      do iapm=2,5
         if (head) print*,'speed test: iapm =',iapm
         !$omp paralleldo num_threads(nteam) schedule(dynamic,1)&
         !$omp& default(shared) private(it,iteam,itile,nl,nh,i1,i2,i3,pm,rho_th,force_th,vmax_team,f2max_team)&
         !$omp& reduction(max:vmax,f2max) reduction(+:pt)
         do it=1,ns3
            iteam=omp_get_thread_num()+1; itile=isort(it); nl=(ixyz3(1:3,itile)-1)*ntt+1; nh=ixyz3(1:3,itile)*ntt
            i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile); pm%pm_layer=3; pm%iapm=iapm; pm%nwork=nft(iapm)
            pm%nstart(:)=1-nfb(iapm); pm%nend(:)=nfp(iapm)+nfb(iapm); pm%nend(1)=pm%nend(1)+2
            pm%tile1(:)=ixyz3(4:6,itile); pm%tile2(:)=ixyz3(4:6,itile); pm%nloop=1; pm%nex=nfb(iapm)+1; pm%nphy=nfp(iapm);
            pm%gridsize=1./ratio_sf(iapm); pm%tile_shift=0; pm%utile_shift=ixyz3(1:3,itile)-1; pm%m1=1-nfb(iapm);
            pm%m2=nfp(iapm)+nfb(iapm);pm%nforce=nfp(iapm); pm%m1phi(:)=1-nfb(iapm); pm%m2phi(:)=nfp(iapm)+nfb(iapm);
            pm%m2phi(1)=pm%m2phi(1)+2; pm%sigv1=sigma_vi; pm%sigv2=sigma_vi
            pm%nc1(:)=(ixyz3(1:3,itile)-1)*ntt+1; pm%nc2(:)=ixyz3(1:3,itile)*ntt
            allocate(rho_th(1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex))
            allocate(force_th(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1))
            selectcase(iapm)
             case(2)
               call pm_thread(rho3_2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
             case(3)
               call pm_thread(rho3_4(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
             case(4)
               call pm_thread(rho3_6(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
             case(5)
               call pm_thread(rho3_8(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
            endselect
            deallocate(rho_th,force_th)
            speed(1,iapm,itile)=npc_max(itile)
            speed(3,iapm,itile)=ttotal(itile)
         enddo
         !$omp paralleldo num_threads(nteam) schedule(dynamic,1)&
         !$omp& default(shared) private(it,iteam,itile,i1,i2,i3,pm,vmax_team,f2max_team)&
         !$omp& reduction(max:vmax,f2max) reduction(+:pt)
         do it=1,ns3
            iteam=omp_get_thread_num()+1; itile=isort(it); i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile);
            pm%pm_layer=3; pm%iapm=iapm; pm%nwork=nft(iapm); pm%nstart(:)=1-nfb(iapm); pm%nend(:)=nfp(iapm)+nfb(iapm); pm%nend(1)=pm%nend(1)+2
            pm%tile1(:)=ixyz3(4:6,itile); pm%tile2(:)=ixyz3(4:6,itile);pm%nloop=1; pm%nex=nfb(iapm)+1; pm%nphy=nfp(iapm);
            pm%gridsize=1./ratio_sf(iapm); pm%tile_shift=0; pm%utile_shift=ixyz3(1:3,itile)-1; pm%m1=1-nfb(iapm); pm%m2=nfp(iapm)+nfb(iapm);pm%nforce=nfp(iapm); pm%m1phi(:)=1-nfb(iapm); pm%m2phi(:)=nfp(iapm)+nfb(iapm); pm%m2phi(1)=pm%m2phi(1)+2
            pm%sigv1=sigma_vi; pm%sigv2=sigma_vi; pm%nc1(:)=(ixyz3(1:3,itile)-1)*ntt+1; pm%nc2(:)=ixyz3(1:3,itile)*ntt
            call PP_Force(pm,itile,iteam,f2max_team,vmax_team)
            speed(4,iapm,itile)=ttotal(itile)
         enddo
         !$omp endparalleldo
      enddo
      deallocate(ptotal,ttotal)
      sync all
      if (head) then
         do inode=1,nn**3
            speed_global(:,:,:,inode)=speed(:,:,:)[inode]
         enddo
         sim%cur_checkpoint=sim%cur_checkpoint-1
         open(102,file=output_name('speedtest'),status='replace',access='stream')
         write(102) speed_global
         close(102)
         print*,'speed test complete.'
      endif
      sync all
      error stop
   endif

   if (PM3) then ! =====================================================
      if (head) print*, 'PM3'
      call tic(13)
      allocate(ptotal(ns3),ttotal(ns3)); ptotal=0
      pm%f2max=0; f2_max_pp=0; vmax=0; f2max=0; pt=0;
      !$omp paralleldo num_threads(nteam) schedule(dynamic,1)&
      !$omp& default(shared) private(it,iteam,itile,iapm,nl,nh,i1,i2,i3,pm,rho_th,force_th,vmax_team,f2max_team)&
      !$omp& reduction(max:vmax,f2max) reduction(+:pt)
      do it=1,ns3
         iteam=omp_get_thread_num()+1; itile=isort(it); iapm=ires(itile); nl=(ixyz3(1:3,itile)-1)*ntt+1; nh=ixyz3(1:3,itile)*ntt
         i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile); pm%pm_layer=3; pm%iapm=iapm; pm%nwork=nft(iapm)
         pm%nstart(:)=1-nfb(iapm); pm%nend(:)=nfp(iapm)+nfb(iapm); pm%nend(1)=pm%nend(1)+2
         pm%tile1(:)=ixyz3(4:6,itile); pm%tile2(:)=ixyz3(4:6,itile);pm%nloop=1; pm%nex=nfb(iapm)+1; pm%nphy=nfp(iapm);
         pm%gridsize=1./ratio_sf(iapm); pm%tile_shift=0; pm%utile_shift=ixyz3(1:3,itile)-1; pm%m1=1-nfb(iapm);
         pm%m2=nfp(iapm)+nfb(iapm);pm%nforce=nfp(iapm); pm%m1phi(:)=1-nfb(iapm); pm%m2phi(:)=nfp(iapm)+nfb(iapm);
         pm%m2phi(1)=pm%m2phi(1)+2; pm%sigv1=sigma_vi; pm%sigv2=sigma_vi
         pm%nc1(:)=(ixyz3(1:3,itile)-1)*ntt+1; pm%nc2(:)=ixyz3(1:3,itile)*ntt
         allocate(rho_th(1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex))
         allocate(force_th(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1))
         selectcase(iapm)
          case(2)
            call pm_thread(rho3_2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
          case(3)
            call pm_thread(rho3_4(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
          case(4)
            call pm_thread(rho3_6(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
          case(5)
            call pm_thread(rho3_8(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
         endselect
         deallocate(rho_th,force_th)
         f2max=max(f2max,f2max_team); vmax=max(vmax,vmax_team)
      enddo
      !$omp endparalleldo
      sim%dt_pm3=0.5*sqrt( 1. / (sqrt(f2max)*a_mid*G_grid) )
      call toc(13)
      if (head) then
         print*,'  sum of PM3 density',sum(ptotal); print*,'  vmax =',vmax; print*,'  f2max =',f2max
         print*,'  total team time =',sum(ttotal),'secs'; print*,'  real time =',tcat(13,istep),'secs'; print*,''
      endif
      deallocate(ptotal,ttotal)
      sync all
   endif !PM3

   sync all

   if (PP) then ! =====================================================
      if (head) print*,'PP'
      call tic(14)
      allocate(ptotal(ns3),ttotal(ns3))
      vmax=0; f2max=0; pt=0
      !$omp paralleldo num_threads(ncore) schedule(dynamic,1)&
      !$omp& default(shared) private(it,iteam,itile,iapm,i1,i2,i3,pm,vmax_team,f2max_team)&
      !$omp& reduction(max:vmax,f2max) reduction(+:pt)
      do it=1,ns3
         iteam=omp_get_thread_num()+1; itile=isort(it); iapm=ires(itile);i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile);
         pm%pm_layer=3; pm%iapm=iapm; pm%nwork=nft(iapm); pm%nstart(:)=1-nfb(iapm); pm%nend(:)=nfp(iapm)+nfb(iapm); pm%nend(1)=pm%nend(1)+2
         pm%tile1(:)=ixyz3(4:6,itile); pm%tile2(:)=ixyz3(4:6,itile);pm%nloop=1; pm%nex=nfb(iapm)+1; pm%nphy=nfp(iapm);
         pm%gridsize=1./ratio_sf(iapm); pm%tile_shift=0; pm%utile_shift=ixyz3(1:3,itile)-1; pm%m1=1-nfb(iapm); pm%m2=nfp(iapm)+nfb(iapm);pm%nforce=nfp(iapm); pm%m1phi(:)=1-nfb(iapm); pm%m2phi(:)=nfp(iapm)+nfb(iapm); pm%m2phi(1)=pm%m2phi(1)+2
         pm%sigv1=sigma_vi; pm%sigv2=sigma_vi; pm%nc1(:)=(ixyz3(1:3,itile)-1)*ntt+1; pm%nc2(:)=ixyz3(1:3,itile)*ntt
         call PP_Force(pm,itile,iteam,f2max_team,vmax_team)
         f2max=max(f2max,f2max_team); vmax=max(vmax,vmax_team)
      enddo
      !$omp endparalleldo
      sim%dt_pp=0.05*sqrt( 1. / (sqrt(f2max)*a_mid*G_grid) )
      call toc(14)
      if (head) then
         print*,'  sum of PP count',sum(ptotal); print*,'  vmax =',vmax; print*,'  f2max =',f2max
         if(PP_corr .and. Mass_nu > 0) print*,'  PP_corr =',((1-f_nu)**2)
         print*,'  total team time =',sum(ttotal),'secs'; print*,'  real time =',tcat(14,istep),'secs'; print*,''
      endif
      deallocate(ptotal,ttotal)
      sync all
   endif ! PP
#endif
   sync all

   sim%dt_vmax=vbuf*14/maxval(vmax)
   sim%vz_max=vmax(3)
   if (head) then ! gather info from all nodes
      inode = 1
      ! print*,'  node',1
      ! print*,'    dt_vmax=',sim[inode]%dt_vmax
      ! print*,'    dt_pm1 =',sim[inode]%dt_pm1
      ! print*,'    dt_pm2 =',sim[inode]%dt_pm2
      ! print*,'    dt_pm3 =',sim[inode]%dt_pm3
      ! print*,'    dt_pp  =',sim[inode]%dt_pp
      do inode=2,nn**3
         napm(:)=napm(:)+napm(:)[inode]
         sim%dt_pm1=min(sim%dt_pm1,sim[inode]%dt_pm1)
         sim%dt_pm2=min(sim%dt_pm2,sim[inode]%dt_pm2)
         sim%dt_pm3=min(sim%dt_pm3,sim[inode]%dt_pm3)
         sim%dt_pp=min(sim%dt_pp,sim[inode]%dt_pp)
         sim%dt_vmax=min(sim%dt_vmax,sim[inode]%dt_vmax)
         ! print*,'  node',inode
         ! print*,'    dt_vmax=',sim[inode]%dt_vmax
         ! print*,'    dt_pm1 =',sim[inode]%dt_pm1
         ! print*,'    dt_pm2 =',sim[inode]%dt_pm2
         ! print*,'    dt_pm3 =',sim[inode]%dt_pm3
         ! print*,'    dt_pp  =',sim[inode]%dt_pp
      enddo
   endif
   sync all ! broadcast
   napm(:)=napm(:)[1]
   sim%dt_pm1=sim[1]%dt_pm1
   sim%dt_pm2=sim[1]%dt_pm2
   sim%dt_pm3=sim[1]%dt_pm3
   sim%dt_pp=sim[1]%dt_pp
   sim%dt_vmax=sim[1]%dt_vmax
   sync all

   if (head) then
      tcat(61:67,istep)=napm
      print*,'    napm =',napm
      print*,'  real time =',tcat(13,istep),real(t2-t1)/t_rate,'secs'
   endif
   call toc(5)

contains




   pure elemental real function F_ra_inline(r,apm)
      ! 分段 TSC 力核（Horner 多项式形式，用于 PP 回退区间）
      real,intent(in) :: r,apm
      real t
      F_ra_inline=0
      t=2*r/apm
      if (apm==0 .or. t>2) then
         F_ra_inline=r**(-2)
      elseif (t>1) then
         F_ra_inline=(1./35./apm**2)*(((((((7*t-48)*t+70)*t+224)*t-840)*t+896)*t-224)+12/(t*t))
      elseif (t>0) then
         F_ra_inline=(1./35./apm**2)*(t*(224+(t*t)*(-224+t*(70+t*(48-21*t)))))
      end if
   endfunction

   pure elemental real function F_pp_inline(r,app,apm)
      ! 粒子对短程 PP 修正力
      real,intent(in) :: r,app,apm
      real e,u
      if (r>app .and. r>0.5*apm .and. r<apm) then
         e=2*r/apm
         u=2*(apm-r)/apm
         F_pp_inline=u**5*(((7*e+22)*e+10)*e+4)/(35*apm*apm*e*e)
      else
         F_pp_inline=F_ra_inline(r,app)-F_ra_inline(r,apm)
      endif
   endfunction

   subroutine PP_Force(pm,itile,iteam,f2max_t,vmax_t)
      use omp_lib
      implicit none
      type(type_pm) pm
      integer(4) i_neighbor,nptile,itile,iteam,iapm,rcp,npgrid,ncount,tteam1,tteam2,tteam_rate
      integer i,j,k,np,l,idx(3),ip1,ip2,pos,cnt,i_act,s1,e1,s2,e2
      integer n_phy_cnt,n_ext_cnt,n_act,n_act_ext
      integer,allocatable :: cell_start(:,:,:),cell_count(:,:,:),cell_offset(:,:,:),p_cell(:,:)
      integer,allocatable :: active_ijk(:,:),active_ext_ijk(:,:)
#ifdef ZIPV
      integer,allocatable :: p_ijk_tmp(:,:),p_ijk_phy(:,:)
      real vreal(3)
#endif
      integer(8) ip,nzero
      integer(8),allocatable :: ip_tmp(:),ip_local(:)
      real xvec(3),rvec(3),rmag,r2,fpp(3),f1(3),pp_range,pp_range2,f2max_t,vmax_t(:),nbb,mass_scale,v_scale
      real,allocatable :: xf_tmp(:,:),xf(:,:),af(:,:)

      call system_clock(tteam1,tteam_rate)
      iapm=pm%iapm
      pp_range=apm3(iapm); pp_range2=pp_range**2; rcp=ratio_sf(iapm); npgrid=ntt*rcp
      f2max_t=0; vmax_t=0; nbb = npgrid+rcp

      nptile=sum(rhoc(pm%nc1(1)-1:pm%nc2(1)+1,pm%nc1(2)-1:pm%nc2(2)+1,pm%nc1(3)-1:pm%nc2(3)+1, &
                      pm%tile1(1),pm%tile1(2),pm%tile1(3)))
      if (nptile == 0) then
         ptotal(itile)=0
         call system_clock(tteam2,tteam_rate)
         ttotal(itile)=real(tteam2-tteam1)/tteam_rate
         return
      endif

      allocate(cell_start(0:npgrid+1,0:npgrid+1,0:npgrid+1))
      allocate(cell_count(0:npgrid+1,0:npgrid+1,0:npgrid+1))
      allocate(cell_offset(0:npgrid+1,0:npgrid+1,0:npgrid+1))
      allocate(p_cell(3,nptile),xf_tmp(3,nptile),ip_tmp(nptile))
#ifdef ZIPV
      allocate(p_ijk_tmp(3,nptile))
#endif

      cell_count=0; ip1=0; n_phy_cnt=0; n_ext_cnt=0

      ! Pass 1: compute fine cell indices and count particles in [0..npgrid+1]^3
      do k=pm%nc1(3)-1,pm%nc2(3)+1
         do j=pm%nc1(2)-1,pm%nc2(2)+1
            do i=pm%nc1(1)-1,pm%nc2(1)+1
               np=rhoc(i,j,k,pm%tile1(1),pm%tile1(2),pm%tile1(3))
               nzero=idx_b_r(j,k,pm%tile1(1),pm%tile1(2),pm%tile1(3))-sum(rhoc(i:,j,k,pm%tile1(1),pm%tile1(2),pm%tile1(3)))
               do l=1,np
                  ip=nzero+l; ip1=ip1+1; ip_tmp(ip1)=ip
#ifdef ZIPV
                  p_ijk_tmp(:,ip1)=[i,j,k]
#endif
#ifdef ZIPX
                  xvec=[i,j,k]-1+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
#else
                  xvec = xp(:,ip)/ratio_cs - (pm%tile1(:)-1)*nt
#endif
                  xf_tmp(:,ip1)=xvec*ratio_cs
                  xvec = rcp*(xvec-pm%utile_shift*ntt)
#ifndef ZIPX
                  if ( xvec(1) == nbb ) xvec(1)= 1-rcp
                  if ( xvec(2) == nbb ) xvec(2)= 1-rcp
                  if ( xvec(3) == nbb ) xvec(3)= 1-rcp
#endif
                  idx=floor(xvec)+1
                  if (minval(idx)<1-rcp .or. maxval(idx)>npgrid+rcp) then
                     print*,ip,'out of bound',1-rcp,npgrid+rcp,npgrid,nbb
                     print*,ip,'ijk',i,j,k
                     print*,ip,'xp',xp(:,ip)
                     print*,ip,'xvec',xp(:,ip)/ratio_cs - (pm%tile1(:)-1)*nt
                     print*,ip,'xf',xf_tmp(:,ip1)
                     print*,ip,'xfg',xp(:,ip)/ratio_cs - (pm%tile1(:)-1)*nt-pm%utile_shift*ntt
                     print*,ip,'xff',xvec
                     print*,ip,'idx',idx
                     print*,ip,'tile',pm%tile1,pm%utile_shift
                     print*,ip,'nc1',pm%nc1
                     print*,ip,'nc2',pm%nc2
                     error stop
                  endif
                  if (minval(idx)>=0 .and. maxval(idx)<=npgrid+1) then
                     p_cell(:,ip1)=idx
                     cell_count(idx(1),idx(2),idx(3))=cell_count(idx(1),idx(2),idx(3))+1
                     n_ext_cnt=n_ext_cnt+1
                     if (minval(idx)>=1 .and. maxval(idx)<=npgrid) then
                        n_phy_cnt=n_phy_cnt+1
                     endif
                  else
                     p_cell(1,ip1)=-999
                  endif
               enddo
            enddo
         enddo
      enddo

      allocate(active_ijk(3,max(1,n_phy_cnt)))
      allocate(active_ext_ijk(3,max(1,n_ext_cnt)))
      allocate(xf(3,max(1,n_ext_cnt)))
      allocate(af(3,max(1,n_ext_cnt)))
      allocate(ip_local(max(1,n_phy_cnt)))
#ifdef ZIPV
      allocate(p_ijk_phy(3,max(1,n_phy_cnt)))
#endif
      af=0.0

      ! Pass 2: prefix sum over fine cells (physical 1..npgrid first, then ghost cells in 0..npgrid+1)
      pos=1; n_act=0; n_act_ext=0
      do k=1,npgrid
         do j=1,npgrid
            do i=1,npgrid
               cnt=cell_count(i,j,k)
               cell_start(i,j,k)=pos
               cell_offset(i,j,k)=pos
               pos=pos+cnt
               if (cnt>0) then
                  n_act=n_act+1
                  active_ijk(:,n_act)=[i,j,k]
               endif
            enddo
         enddo
      enddo

      do k=0,npgrid+1
         do j=0,npgrid+1
            do i=0,npgrid+1
               cnt=cell_count(i,j,k)
               if (cnt>0) then
                  n_act_ext=n_act_ext+1
                  active_ext_ijk(:,n_act_ext)=[i,j,k]
               endif
               if (i>=1 .and. i<=npgrid .and. j>=1 .and. j<=npgrid .and. k>=1 .and. k<=npgrid) cycle
               cell_start(i,j,k)=pos
               cell_offset(i,j,k)=pos
               pos=pos+cnt
            enddo
         enddo
      enddo

      ! Pass 3: scatter particles into contiguous CSR order
      do l=1,ip1
         if (p_cell(1,l)/=-999) then
            pos=cell_offset(p_cell(1,l),p_cell(2,l),p_cell(3,l))
            xf(:,pos)=xf_tmp(:,l)
            if (pos<=n_phy_cnt) then
               ip_local(pos)=ip_tmp(l)
#ifdef ZIPV
               p_ijk_phy(:,pos)=p_ijk_tmp(:,l)
#endif
            endif
            cell_offset(p_cell(1,l),p_cell(2,l),p_cell(3,l))=pos+1
         endif
      enddo

      deallocate(p_cell,cell_offset,xf_tmp,ip_tmp)
#ifdef ZIPV
      deallocate(p_ijk_tmp)
#endif

      !self pp
      do i_act=1,n_act
         i=active_ijk(1,i_act); j=active_ijk(2,i_act); k=active_ijk(3,i_act)
         s1=cell_start(i,j,k)
         e1=s1+cell_count(i,j,k)-1
         do ip1=s1,e1-1
            f1=af(:,ip1)
            do ip2=ip1+1,e1
               rvec=xf(:,ip2)-xf(:,ip1)
               r2=rvec(1)*rvec(1)+rvec(2)*rvec(2)+rvec(3)*rvec(3)
               if (0.<r2 .and. r2<pp_range2) then
                  rmag=sqrt(r2)
                  fpp=rvec/rmag*F_pp_inline(rmag,app,pp_range)
                  f1=f1+fpp
                  af(:,ip2)=af(:,ip2)-fpp
               endif
            enddo
            af(:,ip1)=f1
         enddo
      enddo

      !neigh pp: include active ghost cells in 0..npgrid+1
      do i_act=1,n_act_ext
         i=active_ext_ijk(1,i_act); j=active_ext_ijk(2,i_act); k=active_ext_ijk(3,i_act)
         s1=cell_start(i,j,k)
         e1=s1+cell_count(i,j,k)-1
         do i_neighbor=1,n_neighbor
            idx=[i,j,k]+ijk(:,i_neighbor)
            if (minval(idx)<0 .or. maxval(idx)>npgrid+1) cycle
            ! Neither buffer cell contributes to a physical particle update.
            if (min(i,j,k)==0 .or. max(i,j,k)==npgrid+1) then
               if (minval(idx)==0 .or. maxval(idx)==npgrid+1) cycle
            endif
            if (cell_count(idx(1),idx(2),idx(3))==0) cycle
            s2=cell_start(idx(1),idx(2),idx(3))
            e2=s2+cell_count(idx(1),idx(2),idx(3))-1
            do ip1=s1,e1
               f1=af(:,ip1)
               do ip2=s2,e2
                  rvec=xf(:,ip2)-xf(:,ip1)
                  r2=rvec(1)*rvec(1)+rvec(2)*rvec(2)+rvec(3)*rvec(3)
                  if (r2<pp_range2) then
                     rmag=sqrt(r2)
                     fpp=rvec/rmag*F_pp_inline(rmag,app,pp_range)
                     f1=f1+fpp
                     af(:,ip2)=af(:,ip2)-fpp
                  endif
               enddo
               af(:,ip1)=f1
            enddo
         enddo
      enddo

      !update v: physical particles occupy the contiguous prefix
      if (PP_corr .and. Mass_nu > 0) then
         mass_scale=sim%mass_p_cdm*((1-f_nu)**2)
      else
         mass_scale=sim%mass_p_cdm
      endif
      v_scale=a_mid*dt/6/pi
      ncount=n_phy_cnt
      do ip1=1,ncount
         f1=af(:,ip1)*mass_scale
         f2max_t=max(f2max_t,sum(f1**2))
         ip=ip_local(ip1)
#ifdef ZIPV
         vreal=tan(pi*real(vp(:,ip))/real(nvbin-1))/(sqrt(pi/2)/(pm%sigv1*vrel_boost))
         vreal=vreal+f1*v_scale
         if (allocated(vfield)) then
            vmax_t=max(vmax_t,abs(vreal+vfield(:,p_ijk_phy(1,ip1),p_ijk_phy(2,ip1),p_ijk_phy(3,ip1), &
                                               pm%tile1(1),pm%tile1(2),pm%tile1(3))))
         else
            vmax_t=max(vmax_t,abs(vreal))
         endif
         vp(:,ip)=nint(real(nvbin-1)*atan(sqrt(pi/2)/(pm%sigv2*vrel_boost)*vreal)/pi,kind=izipv)
#else
         vp(:,ip)=vp(:,ip)+f1*v_scale
         vmax_t=max(vmax_t,abs(vp(:,ip)))
#endif
      enddo

      deallocate(cell_start,cell_count,active_ijk,active_ext_ijk,xf,af,ip_local)
#ifdef ZIPV
      deallocate(p_ijk_phy)
#endif
      ptotal(itile)=ncount
      call system_clock(tteam2,tteam_rate)
      ttotal(itile)=real(tteam2-tteam1)/tteam_rate
   endsubroutine PP_Force



   !! call pm_thread(rho2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam)
   subroutine pm_thread(density,rho_th,force_th,pm,itile,iteam,f2max_t,vmax_t)
      use omp_lib
      use ieee_arithmetic
      implicit none
      integer,parameter :: nlayer=3 ! thread save for TSC intepolation
      type(type_pm) pm
      real density(pm%nstart(1):,pm%nstart(2):,pm%nstart(3):)
      !complex density_k(pm%nwork/2+1,pm%nwork,pm%nwork)
      real rho_th(1-pm%nex:,1-pm%nex:,1-pm%nex:),force_th(1:,0:,0:,0:)
      integer(4) itile,iteam,iapm,i_0,j_0,k_0,i_n(4),j_n(4),k_n(4),tteam1,tteam2,tteam_rate
      integer i,j,k,l,np,idx0(ndim,p+1),ilayer,i1,i2,i3,ix,iy,iz,n1(ndim),n2(ndim)
      integer(8) ip,nzero
      real(8) xpos(ndim),nbb
      real dx(ndim,p+1),l3(ndim),dv(ndim),vreal(ndim),f2max_t,vmax_t(:)
      !equivalence(density,density_k)

      call system_clock(tteam1,tteam_rate)
      iapm=pm%iapm; density=0; nbb=pm%nphy+pm%nex-1
      do iz=pm%tile1(3),pm%tile2(3) ! interpolate particles to density field
         do iy=pm%tile1(2),pm%tile2(2)
            do ix=pm%tile1(1),pm%tile2(1)
               !print*,ix,iy,iz
               rho_th=0
               do ilayer=0,nlayer-1
                  !$omp paralleldo default(shared) num_threads(nnest) schedule(dynamic,1)&
                  !$omp& private(k,j,i,np,nzero,l,ip,xpos,idx0,l3,dx,i3,i2,i1)
                  do k=pm%nc1(3)-pm%nloop+ilayer,pm%nc2(3)+pm%nloop,nlayer
                     !do k=pm%nc1(3)-pm%nloop,pm%nc2(3)+pm%nloop
                     do j=pm%nc1(2)-pm%nloop,pm%nc2(2)+pm%nloop
                        do i=pm%nc1(1)-pm%nloop,pm%nc2(1)+pm%nloop
                           np=rhoc(i,j,k,ix,iy,iz)
                           nzero=idx_b_r(j,k,ix,iy,iz)-sum(rhoc(i:,j,k,ix,iy,iz))
                           do l=1,np
                              ip=nzero+l
#ifdef ZIPX
                              xpos=([i,j,k]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
                              xpos=xpos*ratio_cs/pm%gridsize-pm%utile_shift*nfp(iapm)
#else
                              xpos = (xp(:,ip)-([ix,iy,iz]-1)*nt*ratio_cs)   &
                                 /pm%gridsize-pm%utile_shift*nfp(iapm)

                              if ( xpos(1) == nbb ) xpos(1)= 1-pm%nex
                              if ( xpos(2) == nbb ) xpos(2)= 1-pm%nex
                              if ( xpos(3) == nbb ) xpos(3)= 1-pm%nex

                              ! xpos = xp(:,ip)-([ix,iy,iz]-1)*nt*ratio_cs
                              ! xpos = xpos/pm%gridsize-pm%utile_shift*nfp(iapm)
                              ! ! if (minval(xpos) < -pm%nex .or. maxval(xpos) > pm%nphy+pm%nex) then
                              ! !    print*,'particle out of range'
                              ! !    print*,'tile',ix,iy,iz,i,j,k,l
                              ! !    print*,'xp',xp(:,ip)
                              ! !    print*,'xpos',xpos
                              ! !    error stop
                              ! ! endif
                              ! xpos = modulo(xpos+spread(real(pm%nex),dim=1,ncopies=3),real(pm%nphy+2*pm%nex))-spread(real(pm%nex),dim=1,ncopies=3)
#endif
                              idx0(:,2)=floor(xpos)+1
                              idx0(:,1)=idx0(:,2)-1
                              idx0(:,3)=idx0(:,2)+1
                              l3=xpos-floor(xpos)
                              dx(:,1)=(1-l3)**2/2
                              dx(:,3)=l3**2/2
                              dx(:,2)=1-dx(:,1)-dx(:,3)
                              if (minval(idx0)<1-pm%nex .or. maxval(idx0)>pm%nphy+pm%nex) then
                                 print*,'mass assignment out of range'
                                 print*,ip,ix,iy,iz,i,j,k
                                 print*,ip,pm%nex,pm%nphy
                                 print*,ip,pm%utile_shift, nfp(iapm)
                                 print*,ip, xp(:,ip)
#ifdef ZIPX
                                 print*,ip,  'tile shift',([i,j,k]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
#endif
                                 print*,ip,'xpos',xpos
                                 print*,ip,'idx0',idx0
                                 error stop
                              endif
                              do i3=1,p+1
                                 do i2=1,p+1
                                    do i1=1,p+1
                                       rho_th(idx0(1,i1),idx0(2,i2),idx0(3,i3))=rho_th(idx0(1,i1),idx0(2,i2),idx0(3,i3))+dx(1,i1)*dx(2,i2)*dx(3,i3)
                                    enddo
                                 enddo
                              enddo
                           enddo
                        enddo
                     enddo
                  enddo
                  !$omp endparalleldo
               enddo ! ilayer
               !print*,'    from rho_ex',pm%m1,pm%m2
               n1(:)=pm%nstart+pm%tile_shift*([ix,iy,iz]-1)*pm%nphy
               n2(:)=n1(:)+pm%nwork-1
               !print*,'     to density (',n1(1),':',n2(1),',',n1(2),':',n2(2),',',n1(3),':',n2(3),')'
               density(n1(1):n2(1),n1(2):n2(2),n1(3):n2(3))=rho_th(pm%m1:pm%m2,pm%m1:pm%m2,pm%m1:pm%m2)*sim%mass_p_cdm
               ptotal(itile)=ptotal(itile)+sum(1d0*rho_th(1:pm%nphy,1:pm%nphy,1:pm%nphy))
               pt=pt+sum(1d0*rho_th(1:pm%nphy,1:pm%nphy,1:pm%nphy))
            enddo
         enddo
      enddo

      selectcase(pm%pm_layer)
       case(0)
       case(1)
       case(2)
         call sfftw_execute(plan2(iteam))
         rho2k(:,:,:,iteam)=rho2k(:,:,:,iteam)*tf2
         call sfftw_execute(iplan2(iteam))
       case(3)
         call sfftw_execute(plan3(iteam,iapm))
         selectcase(iapm)
          case(2)
            rho3k_2(:,:,:,iteam) =rho3k_2(:,:,:,iteam)*tf3_2
          case(3)
            rho3k_4(:,:,:,iteam) =rho3k_4(:,:,:,iteam)*tf3_4
          case(4)
            rho3k_6(:,:,:,iteam) =rho3k_6(:,:,:,iteam)*tf3_6
          case(5)
            rho3k_8(:,:,:,iteam) =rho3k_8(:,:,:,iteam)*tf3_8
            !  case(6)
            !    rho3k_12(:,:,:,iteam)=rho3k_12(:,:,:,iteam)*tf3_12
         endselect
         call sfftw_execute(iplan3(iteam,iapm))
      endselect
      call potential_to_force(force_th,density,pm)
      f2max_t=maxval(sum(force_th(:,1:pm%nforce,1:pm%nforce,1:pm%nforce)**2,1))
      vmax_t=0

      ! if ( abs(f2max_t) > 1.0e11 .and. ieee_is_finite(f2max_t)) then
      !    open(11,file=output_name('error_phi'),status='replace',access='stream')
      !    write(11) density
      !    close(11)

      !    call sfftw_execute(plan3(iteam,iapm))
      !    selectcase(iapm)
      !     case(2)
      !       rho3k_2(:,:,:,iteam) =rho3k_2(:,:,:,iteam)/tf3_2
      !     case(3)
      !       rho3k_4(:,:,:,iteam) =rho3k_4(:,:,:,iteam)/tf3_4
      !     case(4)
      !       rho3k_6(:,:,:,iteam) =rho3k_6(:,:,:,iteam)/tf3_6
      !     case(5)
      !       rho3k_8(:,:,:,iteam) =rho3k_8(:,:,:,iteam)/tf3_8
      !     case(6)
      !       rho3k_12(:,:,:,iteam)=rho3k_12(:,:,:,iteam)/tf3_12
      !    endselect
      !    call sfftw_execute(iplan3(iteam,iapm))

      !    open(11,file=output_name('error_rho3'),status='replace',access='stream')
      !    write(11) density
      !    close(11)
      !    error stop
      ! endif
      nbb = pm%nforce
      do iz=pm%tile1(3),pm%tile2(3) ! update velocity
         do iy=pm%tile1(2),pm%tile2(2)
            do ix=pm%tile1(1),pm%tile2(1)
               !$omp paralleldo num_threads(nnest) default(shared) schedule(dynamic)&
               !$omp& private(k,j,i,np,nzero,l,ip,xpos,idx0,l3,dx,vreal,dv,i3,i2,i1)&
               !$omp& reduction(max:vmax_t)
               do k=pm%nc1(3),pm%nc2(3)
                  do j=pm%nc1(2),pm%nc2(2)
                     do i=pm%nc1(1),pm%nc2(1)
                        np=rhoc(i,j,k,ix,iy,iz)
                        nzero=idx_b_r(j,k,ix,iy,iz)-sum(rhoc(i:,j,k,ix,iy,iz))
                        do l=1,np ! loop over particle
                           ip=nzero+l
#ifdef ZIPX
                           xpos=pm%tile_shift*([ix,iy,iz]-1)*nt+([i,j,k]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
                           xpos=xpos*ratio_cs/pm%gridsize-pm%utile_shift*nfp(iapm)
#else
                           xpos = (xp(:,ip)-([ix,iy,iz]-1) * nt * ratio_cs) &
                              /pm%gridsize-pm%utile_shift*nfp(iapm)

                           if ( xpos(1) == nbb ) xpos(1)= 0
                           if ( xpos(2) == nbb ) xpos(2)= 0
                           if ( xpos(3) == nbb ) xpos(3)= 0
#endif
                           idx0(:,2)=floor(xpos)+1
                           idx0(:,1)=idx0(:,2)-1
                           idx0(:,3)=idx0(:,2)+1
                           l3=xpos-floor(xpos)
                           dx(:,1)=(1-l3)**2/2
                           dx(:,3)=l3**2/2
                           dx(:,2)=1-dx(:,1)-dx(:,3)
#ifdef ZIPV
                           vreal=tan(pi*real(vp(:,ip))/real(nvbin-1))/(sqrt(pi/2)/(pm%sigv1*vrel_boost))
#endif
                           dv=0
                           if (minval(idx0)<0 .or. maxval(idx0)>pm%nforce+1) then
                              print*,'update velocity out of range'
                              print*,'tile',ix,iy,iz,i,j,k,l
                              print*,'nforce',pm%nforce
                              print*,'xp',xp(:,ip)
                              print*,'xpos',xpos
                              print*,'dx',xpos-floor(xpos)
                              print*,'idx',idx0
                              error stop
                           endif
                           do i3=1,p+1
                              do i2=1,p+1
                                 do i1=1,p+1
                                    dv=dv+force_th(:,idx0(1,i1),idx0(2,i2),idx0(3,i3))*dx(1,i1)*dx(2,i2)*dx(3,i3)
                                 enddo
                              enddo
                           enddo
#ifdef ZIPV
                           vreal=vreal+dv*a_mid*dt/6/pi
                           if (allocated(vfield)) then
                              vmax_t=max(vmax_t,abs(vreal+vfield(:,i,j,k,ix,iy,iz)))
                           else
                              vmax_t=max(vmax_t,abs(vreal))
                           endif
                           vp(:,ip)=nint(real(nvbin-1)*atan(sqrt(pi/2)/(pm%sigv2*vrel_boost)*vreal)/pi,kind=izipv)
#else
                           vp(:,ip)=vp(:,ip)+dv*a_mid*dt/6/pi
                           vmax_t=max(vmax_t,abs(vp(:,ip)))
#endif

                           ! if ( maxval(vp(:,ip)) > 10000 .or. maxval(vmax_t) > 10000) then
                           !    print*,'update velocity out of range',ix,iy,iz,i,j,k,l,xpos,iapm,vp(:,ip)
                           !    print*,output_name('error_phi')
                           !    open(11,file=output_name('error_phi'),status='replace',access='stream')
                           !    write(11) density
                           !    close(11)

                           !    ! do k_0=k-1,k+1 ! interpolate particles to density field
                           !    !    do j_0=j-1,j+1
                           !    !       do i_0=i-1,i+1
                           !    !          np=rhoc(i_0,j_0,k_0,ix,iy,iz)
                           !    !          nzero=idx_b_r(j_0,k_0,ix,iy,iz)-sum(rhoc(i_0:,j_0,k_0,ix,iy,iz))
                           !    !          do ilayer=1,np ! loop over particle
                           !    !             ip=nzero+ilayer
                           !    !             xpos=([i_0,j_0,k_0]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
                           !    !             xpos=xpos*ratio_cs/pm%gridsize-pm%utile_shift*nfp(iapm)
                           !    !             print '(I16,"  xp ",3(F10.6),"  vp ",3(F10.6))', ip, xpos, vp(:,ip)
                           !    !          enddo
                           !    !       enddo
                           !    !    enddo
                           !    ! enddo

                           !    error stop
                           ! endif

                        enddo
                     enddo
                  enddo
               enddo
               !$omp endparalleldo
            enddo
         enddo
      enddo
      call system_clock(tteam2,tteam_rate)
      ttotal(itile)=real(tteam2-tteam1)/tteam_rate
   endsubroutine pm_thread

   subroutine potential_to_force(force,phi,pm)
      use omp_lib
      implicit none
      type(type_pm) pm
      integer i_0,j_0,k_0,i_n(4),j_n(4),k_n(4)
      real force(1:,0:,0:,0:)
      real phi(pm%m1phi(1):,pm%m1phi(2):,pm%m1phi(3):)
      phi=phi/(real(pm%nwork)**3) ! dividing factor in cubefft
      !$omp paralleldo num_threads(nnest) default(shared) schedule(dynamic)&
      !$omp& private(k_0,j_0,i_0,i_n,j_n,k_n)
      do k_0=0,pm%nforce+1
         do j_0=0,pm%nforce+1
            do i_0=0,pm%nforce+1
               i_n=i_0+[-2,-1,1,2]
               j_n=j_0+[-2,-1,1,2]
               k_n=k_0+[-2,-1,1,2]
               force(1,i_0,j_0,k_0)=sum(phi(i_n,j_0,k_0)*weight)
               force(2,i_0,j_0,k_0)=sum(phi(i_0,j_n,k_0)*weight)
               force(3,i_0,j_0,k_0)=sum(phi(i_0,j_0,k_n)*weight)
            enddo
         enddo
      enddo
      !$omp endparalleldo
   endsubroutine

   subroutine indexed_sort(N,ARRIN,INDX)
      implicit none
      integer(4) N ! number of halos to sort
      integer(4) IR
      integer(4) INDX(:),INDXT,J,L,I
      real ARRIN(N),Q

      DO 11 J=1,N
         INDX(J)=J
11    CONTINUE
      L=N/2+1
      IR=N
10    CONTINUE
      IF(L.GT.1)THEN
         L=L-1
         INDXT=INDX(L)
         Q=ARRIN(INDXT)
      ELSE
         INDXT=INDX(IR)
         Q=ARRIN(INDXT)
         INDX(IR)=INDX(1)
         IR=IR-1
         IF(IR.EQ.1)THEN
            INDX(1)=INDXT
            RETURN
         ENDIF
      ENDIF
      I=L
      J=L+L
20    IF(J.LE.IR)THEN
         IF(J.LT.IR)THEN
            IF(ARRIN(INDX(J)).LT.ARRIN(INDX(J+1)))J=J+1
         ENDIF
         IF(Q.LT.ARRIN(INDX(J)))THEN
            INDX(I)=INDX(J)
            I=J
            J=J+J
         ELSE
            J=IR+1
         ENDIF
         GO TO 20
      ENDIF
      INDX(I)=INDXT
      GO TO 10
   endsubroutine indexed_sort
endsubroutine kick
