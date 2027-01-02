module variables
   use, intrinsic :: iso_c_binding, only: c_int16_t
   use omp_lib
   use parameters
   implicit none

   !nu
   ! integer(8) nntpk,nnspk
   ! integer(4),allocatable :: ntpk(:),nspk(:)
   ! real(4),allocatable :: rand_num(:)pic
   real stime(istep_max),s2a(istep_max),s2tau(istep_max),s2H(istep_max)
   integer ia
   real dtau,H_i,H_0
   character(20) str_z,str_i
   real(4) Pk_cb_check(npbin,nmax_redshift),Pk_nu_check(npbin,nmax_redshift),sPk_step(npbin,0:istep_max),Pk_nus(npbin,3),Pk_nu(npbin),Pk_nu_ic(npbin,3),sq_Pk_nu_ic(npbin,3)

   real(8) k_mnu_2d(npbin,3)
   real s_f,s_fi,k_fs,f_nr(3), f_growth_nu
   real a_step(0:istep_max)[*],tau_step(0:istep_max)[*],sf_step(0:istep_max)[*]
   real kh_lin(npbin),kh_lin_log(npbin)
   real tf_F(npbin)[*],tf_F_log(npbin),tf_pp! transfer function array for neutrinos
   real tf1(nw_global/2+1,nw,npen),tf2(ngt/2+1,ngt,ngt),tf3_2(nft(2)/2+1,nft(2),nft(2))
   real tf3_4(nft(3)/2+1,nft(3),nft(3)),tf3_6(nft(4)/2+1,nft(4),nft(4)),tf3_8(nft(5)/2+1,nft(5),nft(5))!,tf3_12(nft(6)/2+1,nft(6),nft(6))

   integer(8),parameter :: np_image=(nc*np_nc)**3*merge(2,1,body_centered_cubic) ! average number of particles per image
   integer(8),parameter :: np_image_max=np_image*(nte*1./nt)**3*image_buffer
   integer(8),parameter :: np_tile_max=np_image/nnt**3*(nte*1./nt)**3*tile_buffer
   real,parameter :: dt_max=1
   real,parameter :: G_grid=1.0/6.0/pi

   integer ifs,itx,ity,itz,ifx,ify,ifz,iapm,napm(7)[*]
   integer(8) plan1,iplan1,plan0,iplan0 ! FFT plans
   integer(4) ijk(3,n_neighbor),iteam,ipm2,ipm3,ixyz2(3,nnt**3),ixyz3(6,(nnt*nns)**3)
   ! integer(OMP_integer_kind) ith,nth

   real dt[*],dt_old[*],dt_mid[*],dt_e,da[*],a_mid[*],f2_max_pp[*]
   real vmax(3),vmax_team(3),f2max,f2max_team,overhead_tile[*],overhead_image[*],sigma_vi,sigma_vi_new,svz(500,2),svr(100,2)
   real(8) testrho,std_vsim_c[*],std_vsim_res[*],std_vsim[*]

   real,allocatable :: Gk1(:,:,:),Gk2(:,:,:),Gk3_2(:,:,:),Gk3_4(:,:,:)
   real,allocatable :: Gk3_6(:,:,:),Gk3_8(:,:,:)!,Gk3_12(:,:,:),Gk3_16(:,:,:),Gk0(:,:,:) ! Green's functions

   integer(4),allocatable :: rhoc(:,:,:,:,:,:)[:,:,:]
#ifdef ZIPX
   integer(izipx),allocatable :: xp(:,:)[:,:,:]
   integer(izipx),allocatable,target :: xp_new(:,:)
#else
   real(4),allocatable :: xp(:,:)[:,:,:]
   real(4),allocatable,target :: xp_new(:,:)
#endif


#ifdef ZIPV
   integer(izipv),allocatable :: vp(:,:)[:,:,:]
   integer(izipv),allocatable,target :: vp_new(:,:)
   real(4),allocatable :: vfield(:,:,:,:,:,:,:)[:,:,:]
#else
   real(4),allocatable :: vp(:,:)[:,:,:]
   real(4),allocatable,target :: vp_new(:,:)
#endif

#ifdef PID
   integer,parameter,private :: pid_word_bits=bit_size(0_c_int16_t)
   type, bind(C) :: pid_slot
      integer(c_int16_t) :: words(izipi)
   end type pid_slot
   type(pid_slot),parameter :: empty_pid=pid_slot(spread(0_c_int16_t,1,izipi))
   integer(8),parameter,private :: pid_slot_max=merge(huge(0_8),ishft(1_8,pid_word_bits*min(izipi,3))-1_8,izipi>=4)
   integer,parameter,private :: pid_io_chunk=65536
   type(pid_slot),allocatable :: pid(:)[:,:,:]
   type(pid_slot),allocatable,target :: pid_new(:)
#endif

   integer,parameter :: ns3=(nnt*nns)**3
   real(4) speed(4,7,ns3)[*],speed_global(4,7,ns3,nn**3)

   real rho0(ng+2,ng,ng)
   complex rho0k(ng/2+1,ng,ng)
   equivalence(rho0,rho0k)

   integer(8),dimension(1-ncb:nt+ncb,1-ncb:nt+ncb,nnt,nnt,nnt),codimension[nn,nn,*] :: idx_b_l,idx_b_r
   integer(8),dimension(nt,nt,nnt,nnt,nnt),codimension[nn,nn,*] :: ppl0,pplr,pprl,ppr0,ppl,ppr

   type type_pm
      integer pm_layer ! 1=coarse, 2=standard, 3=fine
      integer iapm
      integer nwork ! grid number to assign density. = nt,ngt,nft(iapm)
      integer nstart(ndim),nend(ndim) ! density index range; for cubefft, do FFT padding
      integer tile1(ndim),tile2(ndim) ! tiles to work on
      integer nloop ! additional layer of coarse cells to loop over particles
      integer nex ! additional layers of grids for density assignment
      integer nphy ! physical density assignment per tile. =nt,ngp,nfp(iapm)
      real gridsize ! determines gravity strength
      real f2max ! get maximum force squared
      real sigv1,sigv2 ! in/out-come velocity conversion coefficient
      integer tile_shift,utile_shift(ndim) ! tile and subtile offset
      integer m1,m2 ! density assignment per tile. = [1,nt],[1-ngb,ngp+ngb],[1-nfb(iapm),nfp(iapm)+nfb(iapm)]
      integer nforce ! grid number to update velocity. = nc,ngp,nfp(iapm)
      integer m1phi(ndim),m2phi(ndim) ! potential index range. [-2,nc+3],
      integer nc1(ndim),nc2(ndim) ! coarse grid iteration
   endtype
   type(type_pm) pm

contains
   include 'simd.inc'
#ifdef PID
   ! Packed PID storage: izipi counts int16 words (2, 3, or 4); disk IDs stay 8-byte.
   pure function unpack_pid(slot) result(value)
      type(pid_slot), intent(in) :: slot
      integer(pid_disk_kind) :: value
      integer k

      value=0_pid_disk_kind
      do k=1,izipi
         value=ior(value,ishft(iand(int(slot%words(k),pid_disk_kind),65535_pid_disk_kind),pid_word_bits*(k-1)))
      enddo
   end function unpack_pid

   pure function pack_pid(value) result(slot)
      integer(pid_disk_kind), intent(in) :: value
      type(pid_slot) :: slot
      integer k, word

      do k=1,izipi
         word=int(ibits(value,pid_word_bits*(k-1),pid_word_bits))
         if (word>=32768) word=word-65536
         slot%words(k)=int(word,c_int16_t)
      enddo
   end function pack_pid

   subroutine read_particle_ids(unit,n,limits)
      integer, intent(in) :: unit
      integer(8), intent(in) :: n
      integer(pid_disk_kind), intent(out) :: limits(2)
      integer(pid_disk_kind) :: values(pid_io_chunk)
      integer(8) :: first,last,i
      integer(pid_disk_kind) :: value,lowest,highest

      if (izipi<2 .or. izipi>4 .or. storage_size(empty_pid)/=pid_word_bits*izipi) &
         error stop 'PID: invalid izipi or slot size'
      lowest=huge(0_pid_disk_kind)
      highest=-lowest
      do first=1,n,pid_io_chunk
         last=min(first+pid_io_chunk-1,n)
         read(unit) values(:last-first+1)
         do i=first,last
            value=values(i-first+1)
            if (value<1_pid_disk_kind .or. value>pid_slot_max) then
               print*, 'PID out of range: value=',value,' izipi=',izipi,' max=',pid_slot_max
               error stop 'PID: checkpoint ID outside current izipi range (increase izipi / IZIPI_OVERRIDE)'
            endif
            lowest=min(lowest,value)
            highest=max(highest,value)
            pid(i)=pack_pid(value)
         enddo
      enddo
      limits=[lowest,highest]
   end subroutine read_particle_ids

   subroutine write_particle_ids(unit,n,limits)
      integer, intent(in) :: unit
      integer(8), intent(in) :: n
      integer(pid_disk_kind), intent(out) :: limits(2)
      integer(pid_disk_kind) :: values(pid_io_chunk)
      integer(8) :: first,last,i
      integer(pid_disk_kind) :: value,lowest,highest

      lowest=huge(0_pid_disk_kind)
      highest=-lowest
      do first=1,n,pid_io_chunk
         last=min(first+pid_io_chunk-1,n)
         do i=first,last
            value=unpack_pid(pid(i))
            lowest=min(lowest,value)
            highest=max(highest,value)
            values(i-first+1)=value
         enddo
         write(unit) values(:last-first+1)
      enddo
      limits=[lowest,highest]
   end subroutine write_particle_ids

   function particle_id_range(n) result(limits)
      integer(8), intent(in) :: n
      integer(pid_disk_kind) :: limits(2)
      integer(8) :: i
      integer(pid_disk_kind) :: value,lowest,highest

      lowest=huge(0_pid_disk_kind)
      highest=-lowest
      !$omp simd private(value) reduction(min:lowest) reduction(max:highest)
      do i=1,n
         value=unpack_pid(pid(i))
         lowest=min(lowest,value)
         highest=max(highest,value)
      enddo
      limits=[lowest,highest]
   end function particle_id_range

   logical function invalid_particle_ids(n) result(invalid)
      integer(8), intent(in) :: n
      integer(8) i

      invalid=.false.
      !$omp simd reduction(.or.:invalid)
      do i=1,n
         invalid=invalid.or.pid_is_zero(pid(i))
      enddo
   end function invalid_particle_ids

   elemental logical function pid_is_zero(slot)
      type(pid_slot), intent(in) :: slot
      pid_is_zero=all(slot%words==0_c_int16_t)
   end function pid_is_zero

   subroutine write_gadget_ids(unit,first,last)
      integer, intent(in) :: unit
      integer(8), intent(in) :: first,last
      integer(8) i
      write(unit) (unpack_pid(pid(i)),i=first,last)
   end subroutine write_gadget_ids

   subroutine report_invalid_ids(n)
      integer(8), intent(in) :: n

      print*, '  pid are not all positive'
      print*, '  number of 0s =',count(pid_is_zero(pid(:n)))
      print*, '  first zero =',findloc(pid_is_zero(pid(:n)),.true.,dim=1)
   end subroutine report_invalid_ids
#endif

   subroutine reserve_drift_buffers(slots)
      integer(8), intent(in) :: slots

      if (allocated(xp_new)) then
         if (size(xp_new,2,kind=8)>=slots) return
         call free_drift_buffers()
      endif
      allocate(xp_new(3,slots),vp_new(3,slots))
#ifdef PID
      allocate(pid_new(slots))
#endif
   end subroutine reserve_drift_buffers

   subroutine free_drift_buffers()
      if (.not.allocated(xp_new)) return
      deallocate(xp_new,vp_new)
#ifdef PID
      deallocate(pid_new)
#endif
   end subroutine free_drift_buffers
   subroutine buffer_potential(pot,n)
      implicit none
      integer(8) n
      real pot(-2:n+3,-2:n+3,-2:n+3)[nn,nn,*]
      real,allocatable :: send1(:,:,:)[:,:,:], send2(:,:,:)[:,:,:]
      sync all
       if (nn==1) then
          pot(:0,:,:)=pot(n-2:n,:,:)
          pot(n+1:,:,:)=pot(1:3,:,:)
          sync all
          pot(:,:0,:)=pot(:,n-2:n,:)
          pot(:,n+1:,:)=pot(:,1:3,:)
          sync all
          pot(:,:,:0)=pot(:,:,n-2:n)
          pot(:,:,n+1:)=pot(:,:,1:3)
       else
          allocate(send1(3,n+6,n+6)[nn,nn,*], send2(3,n+6,n+6)[nn,nn,*])
          block
             real :: recv1(3,n+6,n+6), recv2(3,n+6,n+6)
             sync all
             send1 = pot(n-2:n,:,:)
             send2 = pot(1:3,:,:)
             sync all
             recv1 = send1(:,:,:)[inx,icy,icz]
             recv2 = send2(:,:,:)[ipx,icy,icz]
             pot(:0,:,:) = recv1
             pot(n+1:,:,:) = recv2
             sync all
          end block
          deallocate(send1, send2)

          allocate(send1(n+6,3,n+6)[nn,nn,*], send2(n+6,3,n+6)[nn,nn,*])
          block
             real :: recv1(n+6,3,n+6), recv2(n+6,3,n+6)
             sync all
             send1 = pot(:,n-2:n,:)
             send2 = pot(:,1:3,:)
             sync all
             recv1 = send1(:,:,:)[icx,iny,icz]
             recv2 = send2(:,:,:)[icx,ipy,icz]
             pot(:,:0,:) = recv1
             pot(:,n+1:,:) = recv2
             sync all
          end block
          deallocate(send1, send2)

          allocate(send1(n+6,n+6,3)[nn,nn,*], send2(n+6,n+6,3)[nn,nn,*])
          block
             real :: recv1(n+6,n+6,3), recv2(n+6,n+6,3)
             sync all
             send1 = pot(:,:,n-2:n)
             send2 = pot(:,:,1:3)
             sync all
             recv1 = send1(:,:,:)[icx,icy,inz]
             recv2 = send2(:,:,:)[icx,icy,ipz]
             pot(:,:,:0) = recv1
             pot(:,:,n+1:) = recv2
             sync all
          end block
          deallocate(send1, send2)
       endif
       sync all
   endsubroutine

! #ifdef ZIPX
   subroutine spine_tile(rhoce,idx_ex_r,pp_l,pp_r,ppe_l,ppe_r)
      !! make a particle index (cumulative sumation) on tile
      !! used in update_particle, initial_conditions
      !! input:
      !! rhoce -- particle number density on tile, with 2x buffer depth
      !! output:
      !! idx_ex_r -- last extended index on extended right boundary
      !! ppe_r -- last extended index on physical right boundary
      !! pp_l -- first physical index on physical left boundary
      !! pp_r -- last physical index on physical right boundary
      !! ppe_l -- first extended index on physical left boundary
      use omp_lib
      implicit none
      integer(4),intent(in) :: rhoce(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb)
      integer(8),dimension(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb),intent(out) :: idx_ex_r
      integer(8),dimension(nt,nt),intent(out) :: pp_l,pp_r,ppe_l,ppe_r
      integer(8) nsum,np_phy
      integer igz,igy
      ! spine := yz-plane to record cumulative sum
      nsum=0
      do igz=1-2*ncb,nt+2*ncb
         do igy=1-2*ncb,nt+2*ncb
            nsum=nsum+sum(int(rhoce(:,igy,igz),8))
            idx_ex_r(igy,igz)=nsum ! right index
         enddo
      enddo
      !$omp paralleldo default(shared) private(igz,igy)
      do igz=1,nt
         do igy=1,nt
            ppe_r(igy,igz)=idx_ex_r(igy,igz)-sum(int(rhoce(nt+1:,igy,igz),8))
         enddo
      enddo
      !$omp endparalleldo
      nsum=0
      do igz=1,nt
         do igy=1,nt
            pp_l(igy,igz)=nsum+1
            np_phy=sum(int(rhoce(1:nt,igy,igz),8))
            nsum=nsum+np_phy
            pp_r(igy,igz)=nsum
            ppe_l(igy,igz)=ppe_r(igy,igz)-np_phy+1
         enddo
      enddo
   endsubroutine

   subroutine spine_image(rhoc,idx_b_l,idx_b_r,ppe_l0,ppe_lr,ppe_rl,ppe_r0,ppl,ppr)
      !! make a particle index (cumulative sumation) on image
      !! used in buffer_grid
      !! input:
      !! rhoc -- particle number density on image, with 1x buffer depth
      !! output:
      !! idx_b_l -- zeroth extended index on extended left boundary
      !! idx_b_r -- last extended index on extended right boundary
      !! ppl -- zeroth physical index on physical left boundary
      !! ppr -- last physical index on physical right boundary
      !! ppe_l0 -- zeroth extended index on physical left boundary
      !! ppe_r0 -- last extended index on physical right boundary
      !! ppe_lr -- zeroth extended index on inner left boundary
      !! ppe_rl -- last extended index on inner right boundary
      implicit none
      integer(4),intent(in) :: rhoc(1-ncb:nt+ncb,1-ncb:nt+ncb,1-ncb:nt+ncb,nnt,nnt,nnt)
      integer(8),dimension(1-ncb:nt+ncb,1-ncb:nt+ncb,nnt,nnt,nnt),intent(out) :: idx_b_l,idx_b_r
      integer(8),dimension(nt,nt,nnt,nnt,nnt),intent(out) :: ppe_l0,ppe_lr,ppe_rl,ppe_r0,ppl,ppr
      integer(8) nsum,nsum_p,np_phy,ihz,ihy,ihx,igz,igy,ctile_mass(nnt,nnt,nnt),ctile_mass_p(nnt,nnt,nnt)
      ! spine := yz-plane to record cumulative sum
      nsum=0;nsum_p=0
      do ihz=1,nnt ! sum cumulative tile mass first
         do ihy=1,nnt
            do ihx=1,nnt
               ctile_mass(ihx,ihy,ihz)=nsum
               ctile_mass_p(ihx,ihy,ihz)=nsum_p
               nsum=nsum+sum(rhoc(:,:,:,ihx,ihy,ihz))
               nsum_p=nsum_p+sum(rhoc(1:nt,1:nt,1:nt,ihx,ihy,ihz))
            enddo
         enddo
      enddo
      !$omp paralleldo default(shared) private(ihz,ihy,ihx,nsum,igz,igy)
      do ihz=1,nnt ! calculate extended spine cumulative index on both sides
         do ihy=1,nnt
            do ihx=1,nnt
               nsum=ctile_mass(ihx,ihy,ihz)
               do igz=1-ncb,nt+ncb
                  do igy=1-ncb,nt+ncb
                     idx_b_l(igy,igz,ihx,ihy,ihz)=nsum
                     nsum=nsum+sum(rhoc(:,igy,igz,ihx,ihy,ihz))
                     idx_b_r(igy,igz,ihx,ihy,ihz)=nsum
                  enddo
               enddo
            enddo
         enddo
      enddo
      !$omp endparalleldo
      !$omp paralleldo default(shared) private(ihz,ihy,ihx,nsum_p,igz,igy,np_phy)
      do ihz=1,nnt ! calculate physical spine
         do ihy=1,nnt
            do ihx=1,nnt
               nsum_p=ctile_mass_p(ihx,ihy,ihz)
               do igz=1,nt
                  do igy=1,nt
                     ppl(igy,igz,ihx,ihy,ihz)=nsum_p
                     np_phy=sum(rhoc(1:nt,igy,igz,ihx,ihy,ihz))
                     nsum_p=nsum_p+np_phy
                     ppr(igy,igz,ihx,ihy,ihz)=nsum_p

                     ppe_r0(igy,igz,ihx,ihy,ihz)=idx_b_r(igy,igz,ihx,ihy,ihz)-sum(rhoc(nt+1:,igy,igz,ihx,ihy,ihz))
                     ppe_rl(igy,igz,ihx,ihy,ihz)= ppe_r0(igy,igz,ihx,ihy,ihz)-sum(rhoc(nt-ncb+1:nt,igy,igz,ihx,ihy,ihz))

                     ppe_l0(igy,igz,ihx,ihy,ihz)=idx_b_l(igy,igz,ihx,ihy,ihz)+sum(rhoc(:0,igy,igz,ihx,ihy,ihz))
                     ppe_lr(igy,igz,ihx,ihy,ihz)=ppe_l0(igy,igz,ihx,ihy,ihz) +sum(rhoc(1:ncb,igy,igz,ihx,ihy,ihz))
                  enddo
               enddo
            enddo
         enddo
      enddo
      !$omp endparalleldo
   endsubroutine
! #endif

   real function interp_sigmav(aa,rr)
      implicit none
      integer(8) ii,i1,i2
      real aa,rr,term_z,term_r
      i1=1
      i2=500
      do while (i2-i1>1)
         ii=(i1+i2)/2
         if (aa>svz(ii,1)) then
            i1=ii
         else
            i2=ii
         endif
      enddo
      term_z=svz(i1,2)+(svz(i2,2)-svz(i1,2))*(aa-svz(i1,1))/(svz(i2,1)-svz(i1,1))
      i1=1
      i2=100
      do while (i2-i1>1)
         ii=(i1+i2)/2
         if (rr>svr(ii,1)) then
            i1=ii
         else
            i2=ii
         endif
      enddo
      term_r=svr(i1,2)+(svr(i2,2)-svr(i1,2))*(rr-svr(i1,1))/(svr(i2,1)-svr(i1,1))
      interp_sigmav=term_z*term_r
      print*,term_z,term_r
   endfunction

endmodule
