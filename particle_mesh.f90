subroutine particle_mesh(density)
   use, intrinsic :: iso_c_binding, only: c_size_t
   use omp_lib
   use variables
   use pencil_fft
   use cubefft
   implicit none
   real,allocatable :: phi(:,:,:)[:,:,:]
   real,pointer,contiguous :: rho_ex(:,:,:),force(:,:,:,:),words(:)
   integer rho_lower,rho_upper,force_upper
   integer,parameter :: nlayer=3 ! thread save for TSC intepolation
   integer i,j,k,l,np,idx(ndim,p+1),ilayer,i1,i2,i3,ix,iy,iz,n1(ndim),n2(ndim)
   integer(8) ip,nzero
   real :: density(pm%nstart(1):pm%nend(1),pm%nstart(2):pm%nend(2),pm%nstart(3):pm%nend(3))
   real(8) xpos(ndim),nbb
   real dx(ndim,p+1),l3(ndim),dv(ndim),vreal(ndim)
#ifdef ZIPX
#ifndef ZIPV
#define PM1_BATCH
#endif
#endif
#ifdef PM1_BATCH
   integer,parameter :: lanes=16
#ifdef SPEEDTEST
   integer,parameter :: divisor=1000
#else
   integer,parameter :: divisor=6
#endif
   integer q,nb,cx,cy,cz
   integer(8) slots(lanes)
   real(4) vel(lanes,3)
   real wxy(lanes,3,3),wz(lanes,3),dvx(lanes),dvy(lanes),dvz(lanes)
   real dep,w,fx,fy,fz,vxmax,vymax,vzmax
   ! PM1 uses one mesh cell per coarse cell. ZIPX offsets lie strictly inside it.
   if (pm%gridsize/=ratio_cs.or.any(pm%utile_shift/=0).or.pm%nwork/=pm%nphy.or.pm%m1/=1) &
      error stop 'invalid PM1 mesh'
#endif

   !print*,'  allocate rho_ex:',1-pm%nex,pm%nphy+pm%nex
   rho_lower=1-pm%nex
   rho_upper=pm%nphy+pm%nex
   call borrow_pm1((int(rho_upper,c_size_t)-rho_lower+1)**3,words)
   if (associated(words)) then
      rho_ex(rho_lower:rho_upper,rho_lower:rho_upper,rho_lower:rho_upper) => words
   else
      allocate(rho_ex(rho_lower:rho_upper,rho_lower:rho_upper,rho_lower:rho_upper))
   endif
   density=0
   nbb=pm%nphy+pm%nex-1
   !call system_clock(t1,t_rate)
   do iz=pm%tile1(3),pm%tile2(3) ! interpolate particles to density field
      do iy=pm%tile1(2),pm%tile2(2)
         do ix=pm%tile1(1),pm%tile2(1)
            rho_ex=0
            do ilayer=0,nlayer-1
               !$omp paralleldo default(shared) schedule(dynamic)&
#ifdef PM1_BATCH
               !$omp& private(q,nb,slots,wxy,wz,dep) &
#endif
               !$omp& private(k,j,i,np,nzero,l,ip,xpos,idx,l3,dx,i3,i2,i1)
               do k=pm%nc1(3)-pm%nloop+ilayer,pm%nc2(3)+pm%nloop,nlayer
                  !do k=pm%nc1(3)-pm%nloop,pm%nc2(3)+pm%nloop
                  do j=pm%nc1(2)-pm%nloop,pm%nc2(2)+pm%nloop
                     do i=pm%nc1(1)-pm%nloop,pm%nc2(1)+pm%nloop
                        np=rhoc(i,j,k,ix,iy,iz)
                        if (np==0) cycle
                        nzero=idx_b_r(j,k,ix,iy,iz)-sum(rhoc(i:,j,k,ix,iy,iz))
#ifdef PM1_BATCH
                        if (min(i,j,k)-1<1-pm%nex.or.max(i,j,k)+1>pm%nphy+pm%nex) &
                           error stop 'mass assignment out of range'
                        do l=1,np,lanes
                           nb=min(lanes,np-l+1)
                           ip=nzero+l
                           call pm1_weights(ip,nb,slots,wxy,wz)
                           do i3=1,3
                              do i2=1,3
                                 do i1=1,3
                                    dep=0
                                    !$omp simd reduction(+:dep)
                                    do q=1,lanes
                                       dep=dep+wxy(q,i1,i2)*wz(q,i3)
                                    enddo
                                    !$omp end simd
                                    rho_ex(i+i1-2,j+i2-2,k+i3-2)=rho_ex(i+i1-2,j+i2-2,k+i3-2)+dep
                                 enddo
                              enddo
                           enddo
                        enddo
#else
                        do l=1,np
                           ip=nzero+l
#ifdef ZIPX
                           xpos=([i,j,k]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
                           xpos=xpos*ratio_cs/pm%gridsize-pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)
#else
                           xpos = (xp(:,ip)-([ix,iy,iz]-1)*nt*ratio_cs)/pm%gridsize &
                                 -pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)
                           if ( xpos(1) == nbb ) xpos(1)= 1-pm%nex
                           if ( xpos(2) == nbb ) xpos(2)= 1-pm%nex
                           if ( xpos(3) == nbb ) xpos(3)= 1-pm%nex
                            
                           ! xpos = xp(:,ip)-pm%tile_shift*([ix,iy,iz]-1)*nt*ratio_cs
                           ! xpos = xpos/pm%gridsize-pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)
                           ! if (minval(xpos) < -pm%nex .or. maxval(xpos) > pm%nphy+pm%nex) then
                           !    print*,'particle out of range'
                           !    print*,'tile',ix,iy,iz,i,j,k,l
                           !    print*,'xp',xp(:,ip)
                           !    print*,'xpos',xpos
                           !    error stop
                           ! endif
                           ! xpos = modulo(xpos+spread(real(pm%nex),dim=1,ncopies=3),real(pm%nphy+2*pm%nex))-spread(real(pm%nex),dim=1,ncopies=3)
#endif
                           idx(:,2)=floor(xpos)+1
                           idx(:,1)=idx(:,2)-1
                           idx(:,3)=idx(:,2)+1
                           l3=xpos-floor(xpos)
                           dx(:,1)=(1-l3)**2/2
                           dx(:,3)=l3**2/2
                           dx(:,2)=1-dx(:,1)-dx(:,3)
                           if (minval(idx)<1-pm%nex .or. maxval(idx)>pm%nphy+pm%nex) then
                              print*,'mass assignment out of range'
                              print*,ip,ix,iy,iz,i,j,k
                              print*,ip,pm%nex,pm%nphy
                              print*,ip, xp(:,ip)
#ifdef ZIPX
                              print*,ip,  ([i,j,k]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
! #else
!                               print*, ([ix,iy,iz]-1)*nt*ratio_cs
!                               print*,ip,'a', (xp(:,ip)-([ix,iy,iz]-1)*nt*ratio_cs)
!                               print*,ip,'b', (xp(:,ip)-([ix,iy,iz]-1)*nt*ratio_cs)/pm%gridsize &
!                                              -pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)       &
!                                              +spread(real(pm%nex-1),dim=1,ncopies=3)                         
!                               print*,ip, modulo(                                                     &
!                                                    (xp(:,ip)-([ix,iy,iz]-1)*nt*ratio_cs)/pm%gridsize &
!                                                    -pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)       &
!                                                    +spread(real(pm%nex-1),dim=1,ncopies=3) ,         &
!                                                    real(pm%nphy+2*pm%nex-2)                &
!                                                 )    
#endif
                              print*,ip,'xpos',xpos
                              print*,ip,'idx',idx
                              error stop
                           endif
                           do i3=1,p+1
                              do i2=1,p+1
                                 do i1=1,p+1
                                    rho_ex(idx(1,i1),idx(2,i2),idx(3,i3))=rho_ex(idx(1,i1),idx(2,i2),idx(3,i3))+dx(1,i1)*dx(2,i2)*dx(3,i3)
                                 enddo
                              enddo
                           enddo
                        enddo
#endif
                     enddo
                  enddo
                  ! if (head .and. sim%a > 0.999)print*, '  interpolate particles to density field',iz,iy,ix,k
               enddo
               !$omp endparalleldo
            enddo ! ilayer
            !print*,'    from rho_ex',pm%m1,pm%m2
            n1(:)=pm%nstart+pm%tile_shift*([ix,iy,iz]-1)*pm%nphy
            n2(:)=n1(:)+pm%nwork-1
            !print*,'     to density (',n1(1),':',n2(1),',',n1(2),':',n2(2),',',n1(3),':',n2(3),')'
#ifdef PM1_BATCH
            do k=1,pm%nphy
               do j=1,pm%nphy
                  !$omp simd reduction(+:testrho)
                  do i=1,pm%nphy
                     testrho=testrho+dble(rho_ex(i,j,k))
                     density(n1(1)+i-1,n1(2)+j-1,n1(3)+k-1)=rho_ex(i,j,k)*sim%mass_p_cdm
                  enddo
                  !$omp end simd
               enddo
            enddo
#else
            density(n1(1):n2(1),n1(2):n2(2),n1(3):n2(3))=rho_ex(pm%m1:pm%m2,pm%m1:pm%m2,pm%m1:pm%m2)*sim%mass_p_cdm
            testrho=testrho+sum(1d0*rho_ex(1:pm%nphy,1:pm%nphy,1:pm%nphy))
#endif
         enddo
      enddo
   enddo
   if (.not.associated(words)) deallocate(rho_ex)
   nullify(rho_ex,words)
   !sync all; call system_clock(t2,t_rate); !if (head) print*, 'den',real(t2-t1)/t_rate

   if (head .and. pm%pm_layer==1) print*, '  assign density done'
   selectcase(pm%pm_layer) ! solve Poisson Eq. in Fourier space, diff potential to get force field
   !  case(0) ! single PM on standard grid
   !    call sfftw_execute(plan0)
   !    rho0k=rho0k*Gk0
   !    call sfftw_execute(iplan0)
   !    rho0=rho0/real(ng)/real(ng)/real(ng)
   !    allocate(phi(-2:ng+3,-2:ng+3,-2:ng+3)[nn,nn,*])
   !    phi(1:ng,1:ng,1:ng)=rho0(:ng,:,:)
   !    call buffer_potential(phi,ng)
   !    allocate(force(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1))
   !    call grad(force,phi)
   !    deallocate(phi)
    case(1) ! coarse grid PM
      if (head) print*, '     forward start'
      call system_clock(t1,t_rate)
      call pencil_fft_forward
      sync all; call system_clock(t2,t_rate); if (head) print*, '     forward done.',real(t2-t1)/t_rate
      ! PM1 TF
      do k=1,npen
         do j=1,nw
            !$omp simd
            do i=1,nw_global/2+1
               cxyz(i,j,k)=cxyz(i,j,k)*tf1(i,j,k)
            enddo
            !$omp end simd
         enddo
      enddo
      call system_clock(t1,t_rate)
      call pencil_fft_backward
      sync all; call system_clock(t2,t_rate); if (head) print*, '     backward done.',real(t2-t1)/t_rate

      allocate(phi(-2:nc+3,-2:nc+3,-2:nc+3)[nn,nn,*])
      phi=0
      phi(1:nc,1:nc,1:nc)=rho1
      call buffer_potential(phi,nc)
      force_upper=pm%nforce+1
      call borrow_pm1(ndim*(int(force_upper,c_size_t)+1)**3,words)
      if (associated(words)) then
         force(1:ndim,0:force_upper,0:force_upper,0:force_upper) => words
      else
         allocate(force(ndim,0:force_upper,0:force_upper,0:force_upper))
      endif
      call grad(force,phi)
      deallocate(phi)
   endselect ! pm%pm_layer

   !call system_clock(t1,t_rate)
   nbb = pm%nforce
   do iz=pm%tile1(3),pm%tile2(3) ! update velocity
      do iy=pm%tile1(2),pm%tile2(2)
         do ix=pm%tile1(1),pm%tile2(1)
            !$omp paralleldo default(shared) schedule(dynamic)&
#ifdef PM1_BATCH
            !$omp& private(q,nb,cx,cy,cz,slots,vel,wxy,wz,dvx,dvy,dvz,w,fx,fy,fz,vxmax,vymax,vzmax) &
#endif
            !$omp& private(k,j,i,np,nzero,l,ip,xpos,idx,l3,dx,vreal,dv,i3,i2,i1) &
            !$omp& reduction(max:vmax)
            do k=pm%nc1(3),pm%nc2(3)
#ifdef PM1_BATCH
               vxmax=0; vymax=0; vzmax=0
               cz=k+pm%tile_shift*(iz-1)*nt
#endif
               do j=pm%nc1(2),pm%nc2(2)
                  do i=pm%nc1(1),pm%nc2(1)
                     np=rhoc(i,j,k,ix,iy,iz)
                     if (np==0) cycle
                     nzero=idx_b_r(j,k,ix,iy,iz)-sum(rhoc(i:,j,k,ix,iy,iz))
#ifdef PM1_BATCH
                     cx=i+pm%tile_shift*(ix-1)*nt
                     cy=j+pm%tile_shift*(iy-1)*nt
                     if (min(cx,cy,cz)<1.or.max(cx,cy,cz)>pm%nforce) error stop 'update velocity out of range'
                     do l=1,np,lanes
                        nb=min(lanes,np-l+1)
                        ip=nzero+l
                        call pm1_weights(ip,nb,slots,wxy,wz)
                        dvx=0; dvy=0; dvz=0
                        do i3=1,3
                           do i2=1,3
                              do i1=1,3
                                 fx=force(1,cx+i1-2,cy+i2-2,cz+i3-2)
                                 fy=force(2,cx+i1-2,cy+i2-2,cz+i3-2)
                                 fz=force(3,cx+i1-2,cy+i2-2,cz+i3-2)
                                 !$omp simd private(w)
                                 do q=1,lanes
                                    w=wxy(q,i1,i2)*wz(q,i3)
                                    dvx(q)=dvx(q)+fx*w
                                    dvy(q)=dvy(q)+fy*w
                                    dvz(q)=dvz(q)+fz*w
                                 enddo
                                 !$omp end simd
                              enddo
                           enddo
                        enddo
                        call simd_load_v(lanes,nb,slots,vel)
                        !$omp simd reduction(max:vxmax,vymax,vzmax)
                        do q=1,nb
                           vel(q,1)=vel(q,1)+dvx(q)*a_mid*dt/divisor/pi
                           vel(q,2)=vel(q,2)+dvy(q)*a_mid*dt/divisor/pi
                           vel(q,3)=vel(q,3)+dvz(q)*a_mid*dt/divisor/pi
                           vxmax=max(vxmax,abs(vel(q,1)))
                           vymax=max(vymax,abs(vel(q,2)))
                           vzmax=max(vzmax,abs(vel(q,3)))
                        enddo
                        !$omp end simd
                        call simd_store_v(lanes,nb,slots,vel)
                     enddo
#else
                     do l=1,np ! loop over particle
                        ip=nzero+l
#ifdef ZIPX
                        xpos=pm%tile_shift*([ix,iy,iz]-1)*nt+([i,j,k]-1)+(int(xp(:,ip)+ishift,izipx)+rshift)*x_resolution
                        xpos=xpos*ratio_cs/pm%gridsize-pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)
#else
                        xpos = xp(:,ip)/pm%gridsize-pm%utile_shift*([ifx,ify,ifz]-1)*nfp(iapm)
                        ! if (minval(xpos) < 0 .or. maxval(xpos) > pm%nforce) then
                        !    print*,'particle out of range'
                        !    print*,'tile',ix,iy,iz,i,j,k,l
                        !    print*,'xp',xp(:,ip)
                        !    print*,'xpos',xpos
                        !    error stop
                        ! endif
                        if ( xpos(1) == nbb ) xpos(1)= 0
                        if ( xpos(2) == nbb ) xpos(2)= 0
                        if ( xpos(3) == nbb ) xpos(3)= 0
#endif

                        idx(:,2)=floor(xpos)+1
                        idx(:,1)=idx(:,2)-1
                        idx(:,3)=idx(:,2)+1
                        l3=xpos-floor(xpos)
                        dx(:,1)=(1-l3)**2/2
                        dx(:,3)=l3**2/2
                        dx(:,2)=1-dx(:,1)-dx(:,3)
                        !vreal=tan(pi*real(vp(:,ip))/real(nvbin-1))/(sqrt(pi/2)/(pm%sigv1*vrel_boost))
                        dv=0
                        if (minval(idx)<0 .or. maxval(idx)>pm%nforce+1) then
                           print*,'update velocity out of range'
                           print*,'xpos',xpos
                           print*,'idx',idx
                           error stop
                        endif
                        do i3=1,p+1
                           do i2=1,p+1
                              do i1=1,p+1
                                 dv=dv+force(:,idx(1,i1),idx(2,i2),idx(3,i3))*dx(1,i1)*dx(2,i2)*dx(3,i3)
                              enddo
                           enddo
                        enddo
#ifdef SPEEDTEST
                        !vreal=vreal+dv*a_mid*dt/30/pi
                        vp(:,ip)=vp(:,ip)+dv*a_mid*dt/1000/pi
#else
                        !vreal=vreal+dv*a_mid*dt/6/pi
                        vp(:,ip)=vp(:,ip)+dv*a_mid*dt/6/pi
#endif
                        !vmax=max(vmax,abs(vreal+vfield(:,i,j,k,ix,iy,iz)))
                        vmax=max(vmax,abs(vp(:,ip)))
                        !vp(:,ip)=nint(real(nvbin-1)*atan(sqrt(pi/2)/(pm%sigv2*vrel_boost)*vreal)/pi,kind=izipv)
                     enddo
#endif
                  enddo
               enddo
#ifdef PM1_BATCH
               vmax=max(vmax,[vxmax,vymax,vzmax])
#endif
            enddo
            !$omp endparalleldo
         enddo
      enddo
   enddo
   if (.not.associated(words)) deallocate(force)
   nullify(force,words)
   !call system_clock(t2,t_rate)
   !print*, 'update v',real(t2-t1)/t_rate

#ifdef PM1_BATCH
contains
   subroutine pm1_weights(first,n,ip_batch,xy,z)
      integer,intent(in) :: n
      integer(8),intent(in) :: first
      integer(8),intent(out) :: ip_batch(lanes)
      real(8) frac(lanes,3)
      real,intent(out) :: xy(lanes,3,3),z(lanes,3)
      real wx(lanes,3),wy(lanes,3),tx,ty,tz
      integer a,b,s
      do s=1,n
         ip_batch(s)=first+s-1
      enddo
      call simd_zipx(lanes,n,ip_batch,frac)
      !$omp simd private(tx,ty,tz)
      do s=1,lanes
         tx=real(frac(s,1),4)
         ty=real(frac(s,2),4)
         tz=real(frac(s,3),4)
         wx(s,1)=(1-tx)**2/2; wx(s,3)=tx**2/2; wx(s,2)=1-wx(s,1)-wx(s,3)
         wy(s,1)=(1-ty)**2/2; wy(s,3)=ty**2/2; wy(s,2)=1-wy(s,1)-wy(s,3)
         z(s,1)=(1-tz)**2/2; z(s,3)=tz**2/2; z(s,2)=1-z(s,1)-z(s,3)
      enddo
      !$omp end simd
      ! 尾批补位只用于安全计算，把 Z 权重置零即可消去无效的三维贡献。
      if (n<lanes) z(n+1:,:)=0
      do b=1,3
         do a=1,3
            !$omp simd
            do s=1,lanes
               xy(s,a,b)=wx(s,a)*wy(s,b)
            enddo
            !$omp end simd
         enddo
      enddo
   end subroutine
#endif

endsubroutine

subroutine grad(force,phi)
   use omp_lib
   use variables
   implicit none

   integer i_0,j_0,k_0
   real fx,fy,fz,f2max_t
   logical physical_row
   real force(ndim,0:pm%nforce+1,0:pm%nforce+1,0:pm%nforce+1)
   real phi(pm%m1phi(1):pm%m2phi(1),pm%m1phi(2):pm%m2phi(2),pm%m1phi(3):pm%m2phi(3))
   f2max_t=0
   !$omp paralleldo default(shared) schedule(dynamic)&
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
   pm%f2max=max(pm%f2max,f2max_t)
endsubroutine
