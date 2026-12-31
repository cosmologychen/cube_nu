subroutine kick
   use omp_lib
   use variables
   use pencil_fft
   use cubefft
   use power_nu
#ifdef CUDA
   use cube_gpu_layout_mod, only: c_ptr, gpu_start, gpu_merge_tile, gpu_finish
#endif
   implicit none

   logical,parameter :: PM3=.true.
   logical,parameter :: PP=.true.
   logical,parameter :: PP_corr=.true.
   logical,parameter :: speedtest=.false.
   integer inode,itile
#ifdef CUDA
   integer,target :: ires(ns3) ! 各 subtile 的 PM3 网格级别；GPU worker 异步读取，直到收尾完成
#else
   integer ires(ns3),nl(3),nh(3),i1,i2,it,i3,isort(ns3)
#endif
   real,allocatable :: rho_th(:,:,:),phi_th(:,:,:),force_th(:,:,:,:)
   real(8),allocatable :: ptotal(:),ttotal(:)
   real(8) pt
   real npc_max(ns3) ! 各 subtile 内单元最大粒子数除以 64，用于分级
   ! PP shared physical-r2 lookup table. Both paths use this same table.
   integer,parameter :: pp_r2_lut_n=262144
   integer(8),parameter :: pp_hcoord=131072_8
   integer(8),parameter :: pp_r2_num=49_8, pp_r2_den=4_8
   integer(8),parameter :: pp_h2=pp_hcoord*pp_hcoord
   real,allocatable :: pp_r2_lut(:,:)
   integer :: pp_lut_i,pp_lut_j
   real(8) :: pp_lut_r2,pp_lut_r,pp_lut_k,pp_lut_dr2
   integer(8) :: pp_lut_scaled,pp_lut_base,pp_lut_rem,pp_lut_den
#ifdef CUDA
   type(c_ptr) :: gpu_handle ! 本次 kick 的 GPU worker 句柄
   real :: steal_vmax_all(3) ! CPU 接手的 subtile 中，各方向速度绝对值的最大值
#endif
   real rho_std(ngp*nnt,ngp*nnt,ngp*nnt)
   real rho_fin(ngp*nnt*nns,ngp*nnt*nns,ngp*nnt*nns)

   !nu
   if (Mass_nu > 0) then
      call tic(99)
      call get_tf_cb2matter
      call toc(99); if (head) print*,'  real time =  ',tcat(96:99,istep),'secs';
      if (head) print*,''
      if (head) print*,''
   endif
   ! call interp_Pk_CDM

#ifdef ZIPV
   if (sigma_vi_new <= 0.) sigma_vi_new = sigma_vi
#endif

#ifdef CUDA
   ! PM3/PP can start before CPU PM1/PM2 update velocities.
   call classify_subtiles(ires,npc_max)
   call gpu_start(ires,PM3,PP,PP_corr,gpu_handle)
#endif
   if (head) print*,'PM1' ! =====================================================
   call tic(11)
   iapm=1; pm%pm_layer=1; pm%iapm=iapm; pm%nwork=nt; pm%nstart(:)=1; pm%nend(:)=nc
   pm%tile1(:)=1; pm%tile2(:)=nnt; pm%nloop=1; pm%nex=2; pm%nphy=nt; pm%gridsize=ratio_cs
   pm%tile_shift=1; pm%utile_shift=0; pm%m1=1; pm%m2=nt; pm%nforce=nc; pm%m1phi(:)=-2; pm%m2phi(:)=nc+3
   pm%sigv1=sigma_vi; pm%sigv2=sigma_vi; pm%nc1(:)=1; pm%nc2(:)=nt; testrho=0; pm%f2max=0
   call particle_mesh(rho1)
   sim%dt_pm1=0.5*sqrt(1./(sqrt(pm%f2max)*a_mid*G_grid))
   call toc(11)
   if (head) then
      print*,'  pm%f2max =',pm%f2max; print*,'    sum of PM1 density =',testrho
      print*,'  real time =',tcat(11,istep),'secs'; print*,''
   endif
   sync all

   if (head) print*,'PM2' ! =====================================================
   call tic(12)
   vmax=0; f2max=0; pt=0
   allocate(ptotal(nnt**3),ttotal(nnt**3)); ptotal=0
   !$omp paralleldo num_threads(nteam) schedule(dynamic,1) default(shared) &
   !$omp& private(itile,iteam,pm,rho_th,force_th,vmax_team,f2max_team) reduction(max:vmax,f2max) reduction(+:pt)
   do itile=1,nnt**3
      iteam=omp_get_thread_num()+1; iapm=1; pm%pm_layer=2; pm%iapm=iapm; pm%nwork=ngt; pm%nstart(:)=1-ngb
      pm%nend(:)=ngp+ngb; pm%nend(1)=pm%nend(1)+2; pm%tile1(:)=ixyz2(:,itile); pm%tile2(:)=ixyz2(:,itile)
      pm%nloop=ncb; pm%nex=ngb+1; pm%nphy=ngp; pm%gridsize=1; pm%tile_shift=0; pm%utile_shift=0;
      pm%m1=1-ngb; pm%m2=ngp+ngb; pm%nforce=ngp; pm%m1phi(:)=1-ngb; pm%m2phi(:)=ngp+ngb; pm%m2phi(1)=pm%m2phi(1)+2
      pm%sigv1=sigma_vi; pm%sigv2=sigma_vi_new; pm%nc1(:)=1; pm%nc2(:)=nt
      allocate(rho_th(1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex,1-pm%nex:pm%nphy+pm%nex))
      allocate(force_th(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1))
      call pm_thread(rho2(:,:,:,iteam),rho_th,force_th,pm,itile,iteam,f2max_team,vmax_team)
      deallocate(rho_th,force_th)
#ifdef CUDA
      if (PM3) call gpu_merge_tile(gpu_handle,itile,iteam)
#endif
      f2max=max(f2max,f2max_team); vmax=max(vmax,vmax_team)
   enddo
   !$omp endparalleldo
   sigma_vi=sigma_vi_new;
   sim%vsim2phys=(1.5/sim%a)*box*h0*100.*sqrt(omega_m)/ng_global
   sim%dt_pm2=0.5*sqrt( 1. / (sqrt(f2max)*a_mid*G_grid) )
   call toc(12)
   if (head) then
      print*,'  sum of PM2 density',sum(ptotal),pt; print*,'  vmax =',vmax; print*,'  f2max =',f2max
      !print*,'  team time =',ttotal
      print*,'  total team time =',sum(ttotal),'secs'; print*,'  real time =',tcat(12,istep),'secs'; print*,''
   endif
   deallocate(ptotal,ttotal)
   sync all


#ifdef CUDA
   ! Finish CPU work before joining the GPU worker and merging remaining increments.
   steal_vmax_all=0.0
   if (PM3) call gpu_steal_subtiles(gpu_handle,ires,PP,steal_vmax_all)
   call gpu_finish(gpu_handle,PM3,PP,steal_vmax_all)
#else
   if (PM3 .or. PP) then  ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      call classify_subtiles(ires,npc_max)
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
      ! Build one table uniformly in physical r2. sqrt is used only here, outside pair loops.
      allocate(pp_r2_lut(pp_r2_lut_n+2,7))
      pp_lut_dr2=real(pp_r2_num,8)/(real(pp_r2_den,8)*real(pp_r2_lut_n,8))
      pp_r2_lut=0.0
      do pp_lut_i=1,7
         do pp_lut_j=2,pp_r2_lut_n+1
            pp_lut_r2=real(pp_lut_j-1,8)*pp_lut_dr2
            if (pp_lut_r2 < real(apm3(pp_lut_i),8)**2) then
               pp_lut_r=sqrt(pp_lut_r2)
               pp_lut_k=real(F_pp_inline(real(pp_lut_r),app,apm3(pp_lut_i)),8)/pp_lut_r
               pp_r2_lut(pp_lut_j,pp_lut_i)=real(pp_lut_k,4)
            endif
         enddo
         pp_r2_lut(1,pp_lut_i)=pp_r2_lut(2,pp_lut_i)
      enddo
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
      deallocate(pp_r2_lut)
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

   subroutine classify_subtiles(ires,npc_max)
      integer,intent(out) :: ires(ns3) ! 各 subtile 的 PM3 网格级别
      real,intent(out) :: npc_max(ns3) ! 各 subtile 内单元最大粒子数除以 64
      integer itile,np_phy,nl(3),nh(3),i1,i2,i3 ! subtile 编号、内部粒子数、网格上下界、所属 tile 的三维坐标
      integer i,j,k,peak
      real overden_phy ! subtile 内部相对平均粒子数密度的超密度

      napm=0
      do itile=1,ns3 ! count clustering
         nl=(ixyz3(1:3,itile)-1)*ntt+1; nh=ixyz3(1:3,itile)*ntt
         i1=ixyz3(4,itile); i2=ixyz3(5,itile); i3=ixyz3(6,itile)
         np_phy=sum(rhoc(nl(1):nh(1),nl(2):nh(2),nl(3):nh(3),i1,i2,i3))
         overden_phy=(real(np_phy)/(ntt*np_nc)**3)-1
         peak=0
         do k=nl(3),nh(3)
            do j=nl(2),nh(2)
               !$omp simd reduction(max:peak)
               do i=nl(1),nh(1)
                  peak=max(peak,rhoc(i,j,k,i1,i2,i3))
               enddo
               !$omp end simd
            enddo
         enddo
         npc_max(itile)=peak/64.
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
   end subroutine classify_subtiles

#ifdef CUDA
   subroutine gpu_steal_subtiles(gpu_handle,ires,do_pp,steal_vmax_all)
      use cube_gpu_layout_mod, only: c_int, c_float, &
         cube_gpu_should_steal, cube_gpu_claim_cpu_subtile, cube_gpu_report_cpu_steal
      type(c_ptr),intent(in) :: gpu_handle ! GPU worker 句柄，用于访问共享任务池
      integer,intent(in) :: ires(ns3) ! 各 subtile 的 PM3 网格级别
      logical,intent(in) :: do_pp ! CPU 接手后是否在 PM3 之外计算 PP
      real,intent(inout) :: steal_vmax_all(3) ! CPU 接手的全部 subtile 的各方向最大绝对速度
      integer(c_int) :: steal_it_c, steal_itile_c, steal_claimed ! 任务池位置、Fortran subtile 编号、领取状态
      integer :: itile ! 当前接手的 subtile 编号，用于索引 ixyz3
      real,allocatable :: rho_th(:,:,:),force_th(:,:,:,:) ! 各线程的 PM3 密度与力网格工作数组（含 buffer）
      real :: steal_f2_pm3, steal_f2_pp, steal_vmax_pm3(3), steal_vmax_sub(3) ! 当前 subtile 的 PM3/PP 最大力平方与各方向最大绝对速度

      ! ptotal, ttotal and pt are host-associated in pm_thread and PP_Force.
      if (cube_gpu_should_steal(gpu_handle) /= 0_c_int) then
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
            steal_claimed=cube_gpu_claim_cpu_subtile(gpu_handle,steal_it_c,steal_itile_c)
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
            if (do_pp) call PP_Force(pm,itile,iteam,steal_f2_pp,steal_vmax_sub)
            steal_vmax_all=max(steal_vmax_all,max(steal_vmax_pm3,steal_vmax_sub))
            call cube_gpu_report_cpu_steal(gpu_handle,int(steal_it_c-1_c_int,c_int), &
                 real(steal_f2_pm3,c_float),real(steal_f2_pp,c_float))
         enddo
         !$omp end parallel
         deallocate(ptotal,ttotal)
      endif
   end subroutine gpu_steal_subtiles
#endif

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
      integer(8),parameter :: hcoord=2_8*65536_8
      integer(8) coord2(3),grid2(3),qfloor,dcoord(3),d2,cutoff2
      integer d
      integer cellijk(3)
      integer(8),allocatable :: ip_tmp(:),ip_local(:)
      real xvec(3),rvec(3),rmag,r2,fpp(3),f1(3),pp_range,pp_range2,f2max_t,vmax_t(:),nbb,mass_scale,v_scale
#ifdef ZIPX
      integer(4),allocatable :: xcode_tmp(:,:),xcode(:,:)
#else
      real,allocatable :: xf_tmp(:,:),xf(:,:)
#endif
      real,allocatable :: af(:,:)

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
      allocate(p_cell(3,nptile),ip_tmp(nptile))
#ifdef ZIPX
      allocate(xcode_tmp(3,nptile))
#else
      allocate(xf_tmp(3,nptile))
#endif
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
                  cellijk=[i,j,k]
                  do d=1,3
                     coord2(d)=(int(cellijk(d)-1,8)*hcoord + &
                        2_8*int(iand(int(xp(d,ip),4),65535),8) + 1_8)*ratio_cs
#ifdef PP_INTEGER_CHECK
                     if (abs(coord2(d))>int(huge(0_4),8)) error stop 'PP integer coordinate overflow'
#endif
                     xcode_tmp(d,ip1)=int(coord2(d),4)
                     grid2(d)=((int(cellijk(d)-1,8)*hcoord + &
                        2_8*int(iand(int(xp(d,ip),4),65535),8) + 1_8)*rcp) - &
                        hcoord*int(pm%utile_shift(d)*ntt*rcp,8)
                     qfloor=grid2(d)/hcoord
                     if (grid2(d)<0_8 .and. modulo(grid2(d),hcoord)/=0_8) qfloor=qfloor-1_8
                     idx(d)=int(qfloor)+1
                  enddo
#else
                  xvec = xp(:,ip)/ratio_cs - (pm%tile1(:)-1)*nt
                  xf_tmp(:,ip1)=xvec*ratio_cs
                  xvec = rcp*(xvec-pm%utile_shift*ntt)
                  if ( xvec(1) == nbb ) xvec(1)= 1-rcp
                  if ( xvec(2) == nbb ) xvec(2)= 1-rcp
                  if ( xvec(3) == nbb ) xvec(3)= 1-rcp
                  idx=floor(xvec)+1
#endif
                  if (minval(idx)<1-rcp .or. maxval(idx)>npgrid+rcp) then
                     print*,ip,'out of bound',1-rcp,npgrid+rcp,npgrid,nbb
                     print*,ip,'ijk',i,j,k
                     print*,ip,'xp',xp(:,ip)
#ifdef ZIPX
                     print*,ip,'xcode',xcode_tmp(:,ip1)
                     print*,ip,'grid2',grid2
#else
                     print*,ip,'xvec',xvec
                     print*,ip,'xf',xf_tmp(:,ip1)
#endif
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
#ifdef ZIPX
      allocate(xcode(3,max(1,n_ext_cnt)))
#else
      allocate(xf(3,max(1,n_ext_cnt)))
#endif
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
#ifdef ZIPX
            xcode(:,pos)=xcode_tmp(:,l)
#else
            xf(:,pos)=xf_tmp(:,l)
#endif
            if (pos<=n_phy_cnt) then
               ip_local(pos)=ip_tmp(l)
#ifdef ZIPV
               p_ijk_phy(:,pos)=p_ijk_tmp(:,l)
#endif
            endif
            cell_offset(p_cell(1,l),p_cell(2,l),p_cell(3,l))=pos+1
         endif
      enddo

      deallocate(p_cell,cell_offset,ip_tmp)
#ifdef ZIPX
      deallocate(xcode_tmp)
#else
      deallocate(xf_tmp)
#endif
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
#ifdef ZIPX
               do d=1,3
                  dcoord(d)=int(xcode(d,ip2),8)-int(xcode(d,ip1),8)
               enddo
               d2=dcoord(1)*dcoord(1)+dcoord(2)*dcoord(2)+dcoord(3)*dcoord(3)
               cutoff2=(pp_r2_num*pp_h2)/(pp_r2_den*int(rcp,8)*int(rcp,8))
               if (0_8<d2 .and. d2<cutoff2) then
                  pp_lut_den=pp_h2*pp_r2_num
                  pp_lut_scaled=d2*int(pp_r2_lut_n,8)*pp_r2_den
                  pp_lut_base=pp_lut_scaled/pp_lut_den
                  pp_lut_rem=pp_lut_scaled-pp_lut_base*pp_lut_den
                  pp_lut_base=min(int(pp_r2_lut_n-1,8),pp_lut_base)
                  fpp=real(dcoord,4)/real(pp_hcoord,4) * &
                       (pp_r2_lut(pp_lut_base+1,iapm)+(pp_r2_lut(pp_lut_base+2,iapm)-pp_r2_lut(pp_lut_base+1,iapm))* &
                       real(pp_lut_rem,4)/real(pp_lut_den,4))
                  f1=f1+fpp
                  af(:,ip2)=af(:,ip2)-fpp
               endif
#else
               rvec=xf(:,ip2)-xf(:,ip1)
               r2=rvec(1)*rvec(1)+rvec(2)*rvec(2)+rvec(3)*rvec(3)
               if (0.<r2 .and. r2<pp_range2) then
                  pp_lut_scaled=int(real(r2,8)/pp_lut_dr2,8)
                  pp_lut_base=min(int(pp_r2_lut_n-1,8),pp_lut_scaled)
                  pp_lut_rem=0_8
                  fpp=rvec*(pp_r2_lut(pp_lut_base+1,iapm)+(pp_r2_lut(pp_lut_base+2,iapm)-pp_r2_lut(pp_lut_base+1,iapm))* &
                       real(r2-real(pp_lut_base,4)*real(pp_lut_dr2,4),4)/real(pp_lut_dr2,4))
                  f1=f1+fpp
                  af(:,ip2)=af(:,ip2)-fpp
               endif
#endif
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
#ifdef ZIPX
                  do d=1,3
                     dcoord(d)=int(xcode(d,ip2),8)-int(xcode(d,ip1),8)
                  enddo
                  d2=dcoord(1)*dcoord(1)+dcoord(2)*dcoord(2)+dcoord(3)*dcoord(3)
                  cutoff2=(pp_r2_num*pp_h2)/(pp_r2_den*int(rcp,8)*int(rcp,8))
                  if (0_8<d2 .and. d2<cutoff2) then
                     pp_lut_den=pp_h2*pp_r2_num
                     pp_lut_scaled=d2*int(pp_r2_lut_n,8)*pp_r2_den
                     pp_lut_base=pp_lut_scaled/pp_lut_den
                     pp_lut_rem=pp_lut_scaled-pp_lut_base*pp_lut_den
                     pp_lut_base=min(int(pp_r2_lut_n-1,8),pp_lut_base)
                     fpp=real(dcoord,4)/real(pp_hcoord,4) * &
                          (pp_r2_lut(pp_lut_base+1,iapm)+(pp_r2_lut(pp_lut_base+2,iapm)-pp_r2_lut(pp_lut_base+1,iapm))* &
                          real(pp_lut_rem,4)/real(pp_lut_den,4))
                     f1=f1+fpp
                     af(:,ip2)=af(:,ip2)-fpp
                  endif
#else
                  rvec=xf(:,ip2)-xf(:,ip1)
                  r2=rvec(1)*rvec(1)+rvec(2)*rvec(2)+rvec(3)*rvec(3)
                  if (r2<pp_range2) then
                     pp_lut_scaled=int(real(r2,8)/pp_lut_dr2,8)
                     pp_lut_base=min(int(pp_r2_lut_n-1,8),pp_lut_scaled)
                     pp_lut_rem=0_8
                     fpp=rvec*(pp_r2_lut(pp_lut_base+1,iapm)+(pp_r2_lut(pp_lut_base+2,iapm)-pp_r2_lut(pp_lut_base+1,iapm))* &
                          real(r2-real(pp_lut_base,4)*real(pp_lut_dr2,4),4)/real(pp_lut_dr2,4))
                     f1=f1+fpp
                     af(:,ip2)=af(:,ip2)-fpp
                  endif
#endif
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

      deallocate(cell_start,cell_count,active_ijk,active_ext_ijk,af,ip_local)
#ifdef ZIPX
      deallocate(xcode)
#else
      deallocate(xf)
#endif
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
      real,contiguous :: density(pm%nstart(1):,pm%nstart(2):,pm%nstart(3):)
      !complex density_k(pm%nwork/2+1,pm%nwork,pm%nwork)
      real,contiguous :: rho_th(1-pm%nex:,1-pm%nex:,1-pm%nex:)
      real,contiguous :: force_th(1:,0:,0:,0:)
      integer(4) itile,iteam,iapm,i_0,j_0,k_0,i_n(4),j_n(4),k_n(4),tteam1,tteam2,tteam_rate
      integer i,j,k,l,np,idx0(ndim,p+1),ilayer,i1,i2,i3,ix,iy,iz,n1(ndim),n2(ndim)
      integer(8) ip,nzero
      real(8) xpos(ndim),nbb,rho_sum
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
#if defined(ZIPX) && !defined(ZIPV)
                           if (np>0) call pm_cell(pm,i,j,k,nzero,np,rho=rho_th)
#else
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
#endif
                        enddo
                     enddo
                  enddo
                  !$omp endparalleldo
               enddo ! ilayer
               !print*,'    from rho_ex',pm%m1,pm%m2
               n1(:)=pm%nstart+pm%tile_shift*([ix,iy,iz]-1)*pm%nphy
               n2(:)=n1(:)+pm%nwork-1
               !print*,'     to density (',n1(1),':',n2(1),',',n1(2),':',n2(2),',',n1(3),':',n2(3),')'
               rho_sum=0d0
               do k=pm%m1,pm%m2
                  do j=pm%m1,pm%m2
                     !$omp simd reduction(+:rho_sum)
                     do i=pm%m1,pm%m2
                        density(n1(1)+i-pm%m1,n1(2)+j-pm%m1,n1(3)+k-pm%m1)=rho_th(i,j,k)*sim%mass_p_cdm
                        if (i>=1 .and. i<=pm%nphy .and. j>=1 .and. j<=pm%nphy .and. k>=1 .and. k<=pm%nphy) &
                           rho_sum=rho_sum+real(rho_th(i,j,k),8)
                     enddo
                     !$omp end simd
                  enddo
               enddo
               ptotal(itile)=ptotal(itile)+rho_sum
               pt=pt+rho_sum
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
      call potential_to_force(force_th,density,pm,f2max_t)
      vmax_t=0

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
#if defined(ZIPX) && !defined(ZIPV)
                        if (np>0) call pm_cell(pm,i,j,k,nzero,np,force=force_th,vpeak=vmax_t)
#else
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

                        enddo
#endif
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

   subroutine potential_to_force(force,phi,pm,f2max_t)
      use omp_lib
      implicit none
      type(type_pm) pm
      integer i_0,j_0,k_0
      real fx,fy,fz,f2max_t
      logical physical_row
      real force(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1)
      real phi(pm%m1phi(1):pm%m2phi(1),pm%m1phi(2):pm%m2phi(2),pm%m1phi(3):pm%m2phi(3))
      phi=phi/(real(pm%nwork)**3) ! dividing factor in cubefft
      f2max_t=0
      !$omp paralleldo num_threads(nnest) default(shared) schedule(dynamic)&
      !$omp& private(k_0,j_0,i_0,physical_row) reduction(max:f2max_t)
      do k_0=0,pm%nforce+1
         do j_0=0,pm%nforce+1
            physical_row=j_0>=1 .and. j_0<=pm%nforce .and. k_0>=1 .and. k_0<=pm%nforce
            !$omp simd private(fx,fy,fz) reduction(max:f2max_t)
            do i_0=0,pm%nforce+1
               fx=phi(i_0-2,j_0,k_0)*weight(1)+phi(i_0-1,j_0,k_0)*weight(2) &
                 +phi(i_0+1,j_0,k_0)*weight(3)+phi(i_0+2,j_0,k_0)*weight(4)
               fy=phi(i_0,j_0-2,k_0)*weight(1)+phi(i_0,j_0-1,k_0)*weight(2) &
                 +phi(i_0,j_0+1,k_0)*weight(3)+phi(i_0,j_0+2,k_0)*weight(4)
               fz=phi(i_0,j_0,k_0-2)*weight(1)+phi(i_0,j_0,k_0-1)*weight(2) &
                 +phi(i_0,j_0,k_0+1)*weight(3)+phi(i_0,j_0,k_0+2)*weight(4)
               force(1,i_0,j_0,k_0)=fx
               force(2,i_0,j_0,k_0)=fy
               force(3,i_0,j_0,k_0)=fz
               if (physical_row .and. i_0>=1 .and. i_0<=pm%nforce) f2max_t=max(f2max_t,fx*fx+fy*fy+fz*fz)
            enddo
            !$omp end simd
         enddo
      enddo
      !$omp endparalleldo
   endsubroutine

#if defined(ZIPX) && !defined(ZIPV)
   include 'pm32_order.inc'

   subroutine pm_cell(pm,i,j,k,nzero,np,rho,force,vpeak)
      implicit none
      type(type_pm),intent(in) :: pm
      integer,intent(in) :: i,j,k,np
      integer(8),intent(in) :: nzero
      ! 连续实参按原存储顺序关联，格号从零开始，力的三分量仍交错存放。
      real,optional,intent(inout) :: rho(0:(pm%nphy+2*pm%nex)**3-1)
      real,optional,intent(in) :: force(ndim,0:(pm%nforce+2)**3-1)
      real,optional,intent(inout) :: vpeak(:)
      integer,parameter :: w=8
      integer perm(np),edge(np),s,m,q,d,i1,i2,i3,lo,hi,span,offset,r,nuniq
      integer center(w,ndim),origin(ndim),cell(w)
      integer(8) ip(w)
      real(8) xpos,shift(ndim),frac(w,ndim)
      real t,wt(w,ndim,3),xy,wt3(w,3,3,3),total,dv(w,ndim),f(ndim)
      real vel(w,ndim),mx,my,mz
      logical same

      ! 仅重排本粗格的下标，保留原粒子存储和速度写回位置。
      if (np>=w) then
         call pm32_order(nzero,np,pm%pm_layer,perm,edge)
      else
         do q=1,np
            perm(q)=q
            edge(q)=np
         enddo
      endif
      origin=[i,j,k]-1
      shift=pm%utile_shift*nfp(pm%iapm)
      if (present(rho)) then
         lo=1-pm%nex
         hi=pm%nphy+pm%nex
      else
         origin=origin+pm%tile_shift*(pm%tile1-1)*nt
         lo=0
         hi=pm%nforce+1
         mx=vpeak(1); my=vpeak(2); mz=vpeak(3)
      endif
      span=hi-lo+1

      s=1
      do while (s<=np)
         ! 长段优先在段内组批，短段拼批后仍按实际三轴中心判断。
         m=min(w,np-s+1)
         if (edge(s)-s+1>=w/2) m=min(m,edge(s)-s+1)
         ip(1:m)=nzero+perm(s:s+m-1)
         call simd_zipx(w,m,ip,frac)
         do d=1,ndim
            !$omp simd private(xpos,t)
            do q=1,w
               xpos=origin(d)+frac(q,d)
               xpos=xpos*ratio_cs/pm%gridsize-shift(d)
               center(q,d)=floor(xpos)+1
               t=real(xpos-(center(q,d)-1),4)
               wt(q,d,1)=(1-t)**2/2
               wt(q,d,3)=t**2/2
               wt(q,d,2)=1-wt(q,d,1)-wt(q,d,3)
            enddo
            !$omp end simd
         enddo
         if (minval(center)<=lo .or. maxval(center)>=hi) then
            print*,'PM TSC out of range',pm%pm_layer,pm%iapm,i,j,k,lo,hi
            print*,'ip',ip(1:m),'center',center(1:m,:)
            error stop
         endif
         !$omp simd
         do q=1,w
            cell(q)=center(q,1)-lo+span*(center(q,2)-lo+span*(center(q,3)-lo))
         enddo
         !$omp end simd
         same=all(cell==cell(1))

         if (present(rho)) then
            ! 短批的补位与末粒子同中心，沉积时将其三维权重置零。
            if (m<w) wt(m+1:w,1,:)=0
            do i2=1,3
               do i1=1,3
                  !$omp simd private(xy)
                  do q=1,w
                     xy=wt(q,1,i1)*wt(q,2,i2)
                     wt3(q,i1,i2,1)=xy*wt(q,3,1)
                     wt3(q,i1,i2,2)=xy*wt(q,3,2)
                     wt3(q,i1,i2,3)=xy*wt(q,3,3)
                  enddo
                  !$omp end simd
               enddo
            enddo
            if (.not.same) then
               ! 同中心的贡献先合并。固定偏移下，余下各中心的目标格互异。
               nuniq=0
               do q=1,m
                  do r=1,nuniq
                     if (cell(r)==cell(q)) exit
                  enddo
                  if (r>nuniq) then
                     nuniq=r
                     if (r==q) cycle
                     cell(r)=cell(q)
                     wt3(r,:,:,:)=wt3(q,:,:,:)
                  else
                     wt3(r,:,:,:)=wt3(r,:,:,:)+wt3(q,:,:,:)
                  endif
               enddo
            endif
            do i3=1,3
               do i2=1,3
                  do i1=1,3
                     offset=i1-2+span*(i2-2+span*(i3-2))
                     if (same) then
                        total=0
                        !$omp simd reduction(+:total)
                        do q=1,w
                           total=total+wt3(q,i1,i2,i3)
                        enddo
                        !$omp end simd
                        rho(cell(1)+offset)=rho(cell(1)+offset)+total
                     else
                        !$omp simd
                        do q=1,nuniq
                           rho(cell(q)+offset)=rho(cell(q)+offset)+wt3(q,i1,i2,i3)
                        enddo
                        !$omp end simd
                     endif
                  enddo
               enddo
            enddo
         else
            dv=0
            do i3=1,3
               do i2=1,3
                  do i1=1,3
                     offset=i1-2+span*(i2-2+span*(i3-2))
                     if (same) then
                        f=force(:,cell(1)+offset)
                        !$omp simd
                        do q=1,w
                           dv(q,1)=dv(q,1)+f(1)*wt(q,1,i1)*wt(q,2,i2)*wt(q,3,i3)
                           dv(q,2)=dv(q,2)+f(2)*wt(q,1,i1)*wt(q,2,i2)*wt(q,3,i3)
                           dv(q,3)=dv(q,3)+f(3)*wt(q,1,i1)*wt(q,2,i2)*wt(q,3,i3)
                        enddo
                        !$omp end simd
                     else
                        !$omp simd
                        do q=1,w
                           dv(q,1)=dv(q,1)+force(1,cell(q)+offset)*wt(q,1,i1)*wt(q,2,i2)*wt(q,3,i3)
                           dv(q,2)=dv(q,2)+force(2,cell(q)+offset)*wt(q,1,i1)*wt(q,2,i2)*wt(q,3,i3)
                           dv(q,3)=dv(q,3)+force(3,cell(q)+offset)*wt(q,1,i1)*wt(q,2,i2)*wt(q,3,i3)
                        enddo
                        !$omp end simd
                     endif
                  enddo
               enddo
            enddo
            call simd_load_v(w,m,ip,vel)
            !$omp simd reduction(max:mx,my,mz)
            do q=1,w
               vel(q,1)=vel(q,1)+dv(q,1)*a_mid*dt/6/pi
               vel(q,2)=vel(q,2)+dv(q,2)*a_mid*dt/6/pi
               vel(q,3)=vel(q,3)+dv(q,3)*a_mid*dt/6/pi
               mx=max(mx,abs(vel(q,1)))
               my=max(my,abs(vel(q,2)))
               mz=max(mz,abs(vel(q,3)))
            enddo
            !$omp end simd
            call simd_store_v(w,m,ip,vel)
         endif
         s=s+m
      enddo
      if (present(vpeak)) vpeak=[mx,my,mz]
   end subroutine pm_cell
#endif

   subroutine indexed_sort(N,ARRIN,INDX)
      implicit none
      integer(4) N ! number of subtiles to sort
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
