!! read existing random seed to regenerate noise (disable READ_NOISE below)
! #define READ_SEED

!! read same random noise to generate same initial conditions
#define READ_NOISE
!#define macbook
!#define ELUCID_big
! #define IC_LIGHTCONE

program initial_conditions
   use omp_lib
   use parameters ! 分层求解使用局部 FFT 工作区
   use pencil_fft_c, only: create_penfft_plan, destroy_penfft_plan, pencil_fft_forward, pencil_fft_backward
   use, intrinsic :: iso_c_binding
   use iso_fortran_env, only : int64
   ! use powerspectrum
   implicit none

   include 'fftw3.f03'

   integer,parameter :: nk=npbin ! transfer function length

   !! buffer
   integer,parameter :: n_buffer=1 ! depth in coarse cells

   integer(8) i,j,k,ip,l,nzero,itx,ity,itz,idx,imove,g(3),iq(3)
   integer(4) seedsize,ilayer,nlayer,istat,icore
   real temp_r,temp_theta
   ! real xi(10,0:nbin)[*]
   real(8) xq(3),vreal(3)
   integer(int64) time64

   integer(4),allocatable :: iseed(:),rhoce(:,:,:)
   real,allocatable :: rseed_all(:,:),rho1(:,:,:)

   !! zip format arrays
   integer(8),parameter :: npt=nt*np_nc ! np (number of particle) / tile / dimension (dim)
   integer(8),parameter :: npb=n_buffer*np_nc ! np / buffer depth
   integer(8),parameter :: npmax=2*(npt+2*npb)**3 ! maximum np in memory
   integer(1),allocatable :: rholocal(:,:,:)
   integer(8) idx_ex_r(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb) ! index_extended_rhs
   integer(8),dimension(nt,nt) :: pp_l,pp_r,ppe_l,ppe_r ! for particle index

#ifdef ZIPX
   integer(izipx),allocatable :: xp(:,:)
#else
   real(4),allocatable :: xp(:,:)
#endif

   real(4),allocatable :: vp(:,:)
#ifdef PID
   integer(8),allocatable :: pid(:)
#endif
   real vmax(3),vf ! max velocity; velocity factor
   real diff_x(2,2,2),diff_y(2,2,2),diff_z(2,2,2)
   real(4) svz(500,2),svr(100,2) ! for velocity conversion between integers and reals
   real(8) sigma_vc,sigma_vf ! coarse- and fine- grid based velocity dispersion
   real(8) std_vsim_c,std_vsim_res,std_vsim ! velocity dispersion measured in simulation

   ! 分层网格、局部 FFT 和位移缓存 --------------------------------------
   ! 局部残差势求解的 FFT 工作区，n 为单轴 FFT 长度
   type :: local_fft_workspace
      integer :: n = 0
      integer(8) :: forward = 0, backward = 0
      real(4), pointer :: rho(:,:,:) => null()
      complex, pointer :: ft(:,:,:) => null()
      complex, allocatable :: green(:,:,:) ! 势核的傅里叶系数
   end type local_fft_workspace

   ! 分层 IC 网格和分块尺寸
   integer,parameter :: s=2 ! 粗细网格间距之比
   integer,parameter :: nbcb=2 ! 粗块每侧缓冲宽度（粗格数）
   integer,parameter :: ncic=nw_global/s, ncic_loc=ncic/nn ! 全盒和本 image 每维粗网格数
   ! 每个 tile 对应一个块，nblk 为全盒每维块数，nbc 为粗块边长
   integer,parameter :: nblk=nn*nnt, nbc=ncic/nblk
   integer,parameter :: nsp=s*nbc, nsb=s*nbcb ! 细块边长和单侧缓冲宽度（细格数）
   integer,parameter :: nst=nsp+2*nsb, nsc=nbc+2*nbcb ! 含两侧缓冲的细、粗块边长
   integer,parameter :: n_fft_f=2*(nsp+nsb), n_fft_c=2*(nbc+nbcb) ! 补零后细、粗局部 FFT 长度
   integer,parameter :: nps=nsp/(ratio_cs*nic/np_nc) ! 每块每维粒子数
   real(8),parameter :: dx_f=box/real(nw_global,8), dx_c=box/real(ncic,8) ! 细、粗网格间距（Mpc/h）

   ! I4 每分量的正负范围，以标准格为单位，可设为 0.5、1、2 或 4
   real(8),parameter :: dsp_range=1d0
   ! 位移以 CUBE 粗网格间距 box/nc_global 为单位，step_coarse 为 I4 量化步长
   real(8),parameter :: step_coarse=dsp_range/(real(huge(0_4),8)*ratio_cs), scale_to_int=1d0/step_coarse
   real(8) :: pk_ic(2,nk), dsp(3), dsp_max(3) ! k 与 P_cb 谱表、粒子位移、各方向最大绝对位移
   integer(4),allocatable :: dsp_i4(:,:,:,:)[:,:,:] ! 本 image 粒子的 I4 位移，维序为 (分量,x,y,z)
   integer(4) :: team_max_dsp_i4(3)[*] ! 跨 image 归约各方向的 I4 最大绝对位移

   ! 局部粗、细网格势求解工作区
   type(local_fft_workspace) :: local_fine_fft, local_coarse_fft
   ! 粗噪声和带缓冲的粗密度供局部块使用，全局粗势供局部细势插值
   real(4),allocatable :: noise_c(:,:,:)[:,:,:], rho_c(:,:,:)[:,:,:], phi_c(:,:,:)[:,:,:]
   ! 内存模式的三个细密度层，以及周期首面和交替保存的上一层上表面
   real(4),allocatable :: rho_layers(:,:,:,:)[:], rho_strips(:,:,:,:)[:]

   ! 六个邻面位移缓冲区，lo/hi 对应每轴低端/高端，供跨 image 粒子打包查表
   real(8),allocatable :: buffer_z_lo(:,:,:,:), buffer_z_hi(:,:,:,:)
   real(8),allocatable :: buffer_y_lo(:,:,:,:), buffer_y_hi(:,:,:,:)
   real(8),allocatable :: buffer_x_lo(:,:,:,:), buffer_x_hi(:,:,:,:)
   integer(8) :: loc(3) ! 本 image 的粒子格点索引
   integer :: rank_block_start(3) ! 首块在全盒的索引

#ifdef IC_LIGHTCONE
   ! 坐标换算、观察者位置和 a_grid 间距均使用 Mpc/h
   real(8),parameter :: grid2phys=box/real(ng_global,8)
   real(8),parameter :: observer_x=box/2d0, observer_y=box/2d0, observer_z=box/2d0
   real(8),allocatable :: stime(:), s2a(:), s2chi(:), s2tau_tmp(:) ! 历史表的 t、a、chi 和读入时暂存的 tau
   real(8) :: a_checkpoint, t_checkpoint ! 初始 a 和 t
   real :: vf_cell ! 粒子所在位置的光锥速度因子
#endif

   call system_clock(ttt1,t_rate)
   call omp_set_num_threads(ncore)
   call geometry !! initialize some basic variables and parameters
   if (num_images()/=nn**3) error stop 'ic_multi: number of images must equal nn**3'
   if (mod(ncic,nblk)/=0 .or. mod(nbc,2)/=0) stop 'ic_multi: invalid ncic/nblk/nbc divisibility'
   if (head .or. image==nn**3) print*, this_image(),'/',num_images()
   call system('mkdir -p '//opath//'image'//image2str(image)) !! create output directory
   ! stop

   sim%cur_checkpoint=1 !! set current checkpoint to 1
   open(16,file='./z_checkpoint.txt',status='old') !! open redshift list to do checkpoint
   read(16,fmt='(f8.4)') z_checkpoint(sim%cur_checkpoint)
   close(16)

   if (head) then
      print*, ''
      print*, 'CUBE Multi-level IC run on',int(nn**3,2),' images x',int(ncore,1),'cores'
      print*, 'IC resolution: ngic =', int(ngic*nn,2)
      print*, 'CUBE resolution: ng =', int(ng*nn,2)
      print*, 'at redshift=',z_checkpoint(sim%cur_checkpoint)
      if (body_centered_cubic) then
         print*, 'To genterate npglobal = 2 x', int(np_nc*ng/ratio_cs*nn,2),'^3'
      else
         print*, 'To genterate npglobal =', int(np_nc*ng/ratio_cs*nn,2),'^3'
      endif
      print*, 'Box size', box
      print*, 'body_centered_cubic =',body_centered_cubic
      print*, 'Tiling: s=',s,' nblk=',nblk,' nbc=',nbc,' nbcb=',nbcb,' nnt=',nnt
      print*, 'output: ', opath
      print*, '-----------------------------------------'
      call system('mkdir -p '//opath//'code')
      call system('cp ./utilities/*.f90 '//opath//'code/')
      call system('cp ./neutrinos/*.f90 '//opath//'code/')
      call system('cp ./*.f90 '//opath//'code/')
      call system('cp ./z_*.txt '//opath//'code/')
      ! print*, 'export PYTHONUNBUFFERED=1'
      ! call system('which python')
      ! call system('python --version')
      ! call system('echo $PYTHONPATH')
      ! call system('export PYTHONUNBUFFERED=1')
      ! print*, 'python ./neutrinos/Pk.py'
      ! call system('python ./neutrinos/Pk.py')
   endif


   sync all
   !! initialize the simulation information in 'sim' structure
   sim%nplocal=0 ! local (on this image) CDM particle number
   sim%a=1./(1+z_checkpoint(sim%cur_checkpoint)) ! scale factor of the universe
   sim%t=0 ! time
   sim%tau=0 ! conformal time

   sim%timestep=0 ! number of timesteps
   sim%dt_pm1=9999;  sim%dt_pm2=9999;  sim%dt_pm3=9999;  sim%dt_pp=9999;  sim%dt_vmax=9999

   sim%cur_checkpoint=1 ! current checkpoint
   sim%box=box ! box size in Mpc/h
   sim%image=image ! image number
   sim%nn=nn ! image per (/) dim
   sim%nnt=nnt ! number of tiles / image / dim
   sim%nt=nt ! number of coarse grid / tile / dim
   sim%ncb=ncb ! buffer depth in coarse cell; always 6
   sim%izipx=izipx ! integer format for CDM position
   sim%izipv=izipv ! integer format for CDM velocity

   sim%h0=h0 ! Hubble
   sim%omega_m=omega_m
   sim%omega_l=omega_l
   sim%s8=s8 ! sigma_8
   sim%vsim2phys=(150./sim%a)*box*sqrt(omega_m)/ng_global ! velocity unit
   sim%z_i=z_checkpoint(sim%cur_checkpoint) ! initial redshift
   sim%Mass_nu=Mass_nu
   sim%m_nu=m_nu
   sim%cur_powerpoint=1
   sim%calculate_PK=calculate_PK
   sim%npglobal=0; sim%ncell=nt*nnt; sim%cur_halofind=1; sim%cic_iapm=0; sim%omega_nu=omega_nu; sim%vz_max=0
   sync all

#ifdef IC_LIGHTCONE
   allocate(stime(istep_max), s2a(istep_max), s2chi(istep_max))
   if (head) then
      allocate(s2tau_tmp(istep_max))
      print*, 'Reading expansion history file...'
      open(10,file=nupath//'s_a_tau_H.txt',form='formatted')
      read(10,*) stime
      read(10,*) s2a
      read(10,*) s2tau_tmp
      read(10,*) s2chi
      close(10)
      deallocate(s2tau_tmp)
   endif
   call co_broadcast(stime, source_image=1)
   call co_broadcast(s2a, source_image=1)
   call co_broadcast(s2chi, source_image=1)
   a_checkpoint=real(sim%a,8)
   t_checkpoint=find_t_from_a(a_checkpoint)
#endif

   if (head) print*,''
   if (head) print*,'Creating FFT plans'
#ifndef macbook
   istat=0
   call sfftw_init_threads(istat)
   if(head) print*, '   sfftw_init_threads status',istat
   icore=omp_get_max_threads()
   if(head) print*, '   omp_get_max_threads() =',icore
   call sfftw_plan_with_nthreads(ncore)
#endif

   ! transferfnc --------------------------------------
   if (head) print*,''
   if (head) print*,'Transfer function'
   call system_clock(t1,t_rate)

   if(head) print*,'    read Pk_ic from '//nupath//'IC/Pcb_ic.txt'
   open(11,file=nupath//'IC/Pcb_ic.txt',form='formatted')
   read(11,*) pk_ic ! 卷积时按粗、细网格分别归一化
   close(11)
   sync all
   ! stop

   ! noisemap -------------------------------------
   ! 每个粗格取 8 个细格噪声的均值乘 sqrt(8)
   allocate(noise_c(-nbcb:ncic_loc+nbcb-1,-nbcb:ncic_loc+nbcb-1,-nbcb:ncic_loc+nbcb-1)[nn,nn,*])

#ifndef READ_NOISE
   if (head) print*,''
   if (head) print*,'Generating random noise'
   call random_seed(size=seedsize) ! generate random seed
   if (head) print*,'  min seedsize =', seedsize
   seedsize=max(seedsize,12)
   allocate(iseed(seedsize))
   allocate(rseed_all(seedsize,nn**3))
#ifdef READ_SEED
   if (head) print*, '  Copy and read seeds from ../confings/'
   open(11,file=output_dir()//'seed'//output_suffix(),status='old',access='stream')
   read(11) iseed
   close(11)
   ! Input iseed
   call random_seed(put=iseed)
   if (head) print*, 'iseed', iseed
#else
   ! Generate at least 12 seeds according to system clock
   call system_clock(time64)
   do i = 1, seedsize
      iseed(i) = lcg(time64) + image*137
      !print*,'time64,iseed(',int(i,1),')=',time64,iseed(i)
   enddo
   ! Input iseed to system
   call random_seed(put=iseed) ! generate random seed
   !print*, 'iseed', iseed
   ! Write iseed into file
   open(11,file=output_dir()//'seed'//output_suffix(),status='replace',access='stream')
   write(11) iseed
   close(11)
   ! execute the following line if you want to save seeds
   !call system('cp ../output/universe1/image*/seed* ../configs/')
#endif

   deallocate(iseed)
   deallocate(rseed_all)
   sync all
#endif

   ! 只读入本 image 的细噪声，归并后在分配粗层 FFT 前释放
   call system_clock(t1,t_rate)
   allocate(rho1(1:ngic,1:ngic,1:ngic))
#ifdef READ_NOISE
   open(11,file=output_dir()//'noise'//output_suffix(),access='stream')
   read(11) rho1
   close(11)
   if (head .or. this_image()==num_images()) print*, '  READ IN NOISE MAP:', rho1(1,1,1), rho1(ngic,ngic,ngic)
#else
   call random_number(rho1) ! generate random numbers ! tophat [0,1) distribution
   open(11,file=output_dir()//'noise'//output_suffix(),status='replace',access='stream')
   write(11) rho1 ! write random numbers into a file
   close(11)
   if (head .or. this_image()==num_images()) print*, '  noise',int(image,1),rho1(1:2,1,1)
#endif
   sync all

   ! Box-Muller transform ----------------------------------------------
   ! convert to standard Normal (Gaussian) distribution
   if (head) print*,'  Box-Muller transform'
   sync all
   !$omp paralleldo&
   !$omp& default(shared) &
   !$omp& private(k,j,i,temp_theta,temp_r)
   do k=1,ngic
      do j=1,ngic
         do i=1,ngic,2
            temp_theta=2*pi*rho1(i,j,k)
            temp_r=sqrt(-2*log(1-rho1(i+1,j,k)))
            rho1(i,j,k)=temp_r*cos(temp_theta)
            rho1(i+1,j,k)=temp_r*sin(temp_theta)
         enddo
      enddo
   enddo
   !$omp endparalleldo
   sync all
   call system_clock(t2,t_rate)
   sync all
   if (head) print*, '  elapsed time =',real(t2-t1)/t_rate,'secs';
   sync all

   !$omp parallel do collapse(3) private(i,j,k)
   do k=0,ncic_loc-1
      do j=0,ncic_loc-1
         do i=0,ncic_loc-1
            noise_c(i,j,k)=sqrt(8.0)*0.125*(&
               rho1(2*i+1,2*j+1,2*k+1)+rho1(2*i+2,2*j+1,2*k+1)+&
               rho1(2*i+1,2*j+2,2*k+1)+rho1(2*i+2,2*j+2,2*k+1)+&
               rho1(2*i+1,2*j+1,2*k+2)+rho1(2*i+2,2*j+1,2*k+2)+&
               rho1(2*i+1,2*j+2,2*k+2)+rho1(2*i+2,2*j+2,2*k+2))
         enddo
      enddo
   enddo
   !$omp end parallel do
   deallocate(rho1)
   ! delta_field / Potential field ------------------------------------------
   ! 全局粗密度和粗势，逐 tile 求细层密度、残差势和 I4 位移
   if (head) print*, ''
   if (head) print*, 'Global coarse delta & potential'
   call system_clock(t1,t_rate)
   allocate(rho_c(-nbcb:ncic_loc+nbcb-1,-nbcb:ncic_loc+nbcb-1,-nbcb:ncic_loc+nbcb-1)[nn,nn,*])
   allocate(phi_c(-1:ncic_loc,-1:ncic_loc,-1:ncic_loc)[nn,nn,*])
   call create_penfft_plan(ncic_loc)
   call convolve_coarse_noise()
   call solve_global_coarse_phi()
   call destroy_penfft_plan()
   sync all
   call fill_coarse_buffer(nbcb, noise_c)
   call fill_coarse_buffer(nbcb, rho_c)
   call fill_coarse_buffer(1, phi_c)
   sync all
   call system_clock(t2,t_rate)
   if (head) print*, '  elapsed time =',real(t2-t1)/t_rate,'secs';

   if (head) print*, ''
   if (head) print*, 'Tile two-pass RKF + B potential'
   call system_clock(t1,t_rate)
   diff_x(1,:,:)=-0.5; diff_x(2,:,:)=0.5
   diff_y(:,1,:)=-0.5; diff_y(:,2,:)=0.5
   diff_z(:,:,1)=-0.5; diff_z(:,:,2)=0.5
   rank_block_start = [int(icx-1), int(icy-1), int(icz-1)] * nnt
   allocate(dsp_i4(1:3,1:ng,1:ng,1:ng)[nn,nn,*])
   dsp_i4 = 0_4
   call init_workspace(local_fine_fft, n_fft_f)
   call init_workspace(local_coarse_fft, n_fft_c)
   call init_green_kernel(local_fine_fft, int(nw_global), .false.)
   call init_green_kernel(local_coarse_fft, ncic, .true.)
   call compute_tile_displacements(rank_block_start)
   call release_workspace(local_coarse_fft)
   call release_workspace(local_fine_fft)
   deallocate(noise_c, rho_c, phi_c)
   call system_clock(t2,t_rate)
   if (head) print*, '  elapsed time =',real(t2-t1)/t_rate,'secs'; sync all

   ! zip checkpoints ------------------------------------------------
   if (head) print*, ''
   if (head) print*, 'zip checkpoints'
   vf=vfactor(sim%a) ! velocity factor
   if (head) print*, '  vf =',vf
   !! maximum displacement from dsp_i4
   call compute_max_displacement(dsp_max)
   vmax=real(dsp_max*ratio_cs*vf, 4) ! maximum velocity
   sim%dt_vmax=9999.
   if (maxval(abs(vmax))>0.) sim%dt_vmax=vbuf*16./maxval(abs(vmax)) ! constrain dt by maximum velocity
   sim%vz_max=vmax(3)
   nlayer=2*ceiling(dsp_max(3)*np_nc)+3 ! for OpenMP
   if (head) then
      print*, '  dsp_max',dsp_max
      print*, '  vmax',vmax
      print*, '  vz_max',sim%vz_max
      if (maxval(dsp_max)>=real(npb,8)/np_nc) then
         print*, '  particle dsp > buffer' ! particle might move beyond buffer depth
         print*, maxval(dsp_max),real(npb,8)/np_nc
         stop
      endif
      print*,'  Thread save nlayer =',nlayer
      print*,''
   endif
   sync all

   ! velocity conversion as a function of redshift and scale
   open(11,file='./velocity_conversion/sigmav_z.bin',access='stream')
   read(11) svz
   close(11)
   open(11,file='./velocity_conversion/sigmav_r.bin',access='stream')
   read(11) svr
   close(11)

   sigma_vf=interp_sigmav(sim%a,box/ng_global) ! sigma(v) on scale of fine grid, in km/s
   sigma_vc=interp_sigmav(sim%a,box/nc_global) ! sigma(v) on scale of coarse grid, in km/s
   sim%sigma_vres=sqrt(sigma_vf**2-sigma_vc**2) ! sigma(v) residual, in km/s
   sim%sigma_vi=sim%sigma_vres/sim%vsim2phys/sqrt(3.) ! sigma(v_i) residual, in sim unit
   sync all
   if (head) then
      print*, ''
      print*, 'Read velocity dispersion prediction'
      print*,'sigma_vf(a=',sim%a,', r=',box/ng_global,'Mpc/h)=',real(sigma_vf,4),'km/s'
      print*,'sigma_vc(a=',sim%a,', r=',box/nc_global,'Mpc/h)=',real(sigma_vc,4),'km/s'
      print*,'sigma_vres=',real(sim%sigma_vres,4),'km/s'
      print*,'sigma_vi =',real(sim%sigma_vi,4),'(simulation unit)'
   endif

   sync all
   ! create particles (no communication) ----------------------------
   if (head) print*,''
   if (head) print*, 'Create particles'
   call system_clock(t1,t_rate)
   ! 分层求解完成后分配打包缓冲区并填充位移缓冲区
   allocate(rhoce(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb))
   allocate(rholocal(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb))
   allocate(xp(3,npmax),vp(3,npmax))
#ifdef PID
   allocate(pid(npmax))
#endif
   if (nn>1) then
      call fetch_displacement_buffers()
      sync all
   endif
   open(11,file=output_name('xp'),status='replace',access='stream') ! position list
   open(12,file=output_name('vp'),status='replace',access='stream') ! velocitie list
   open(13,file=output_name('np'),status='replace',access='stream') ! particle number list (integer density on coarse grid)
   !open(14,file=output_name('vc'),status='replace',access='stream') ! velocity_coarse-grid list
#ifdef PID
   if (head) print*, '  also create PID'
   open(15,file=output_name('id'),status='replace',access='stream') ! particle ID list
#endif
   if (body_centered_cubic .and. ratio_cs/np_nc/2==0) stop 'ratio_cs/np_nc/2 = 0, unsuitable for body centered cubic'
   !vfield=0
   std_vsim_c=0; std_vsim_res=0; std_vsim=0; !np_prev=0
   do itz=1,nnt ! loop tile by tile
      do ity=1,nnt
         do itx=1,nnt
            !print*,'tile',itx,ity,itz
            rhoce=0; rholocal=0
            ! first loop to create integer number density field "rhoce", and coarse velocity field "vfield"
            do ilayer=0,nlayer-1
               !$omp paralleldo default(shared) num_threads(ncore) schedule(dynamic,1) private(k,j,i,imove,xq,dsp,loc,g,vreal)
               do k=1-npb+ilayer,npt+npb,nlayer
                  do j=1-npb,npt+npb
                     do i=1-npb,npt+npb
                        do imove=0,merge(1,0,body_centered_cubic)
                           xq=([i,j,k]-1d0)/np_nc + (0.5d0/nic+imove*(ratio_cs/np_nc/2))/ratio_cs ! Lagrangian position q, in coarse grid
                           loc=[itx-1_8,ity-1_8,itz-1_8]*npt+[i,j,k]
                           dsp=lookup_local_dsp(loc) ! dsp_i4 或位移缓冲区
                           g=ceiling(xq+dsp) ! g(1:3) is the grid index
                           if (any(g<1-2*ncb) .or. any(g>nt+2*ncb)) stop 'ic_multi: landing index outside tile'
                           rhoce(g(1),g(2),g(3))=rhoce(g(1),g(2),g(3))+1 ! increment in an extended density field
                        enddo ! imove
                     enddo
                  enddo
               enddo !k
               !$omp endparalleldo
            enddo ! ilayer
            if (maxval(rhoce)>huge(0_1)) stop 'ic_multi: cell count exceeds I1 packing counter'
            call spine_tile(rhoce,idx_ex_r,pp_l,pp_r,ppe_l,ppe_r) ! spine structure to speed up indexing
            ! second loop to create particles, according to rhoce
            ! also assign vp according to vfield
            do ilayer=0,nlayer-1
               !$omp paralleldo default(shared) num_threads(ncore) schedule(dynamic,1)&
#ifdef IC_LIGHTCONE
               !$omp& private(vf_cell)&
#endif
               !$omp& private(k,j,i,imove,xq,dsp,loc,g,idx,vreal,iq)
               do k=1-npb+ilayer,npt+npb,nlayer
                  do j=1-npb,npt+npb
                     do i=1-npb,npt+npb
                        do imove=0,merge(1,0,body_centered_cubic)
                           loc=[itx-1_8,ity-1_8,itz-1_8]*npt+[i,j,k]
                           dsp=lookup_local_dsp(loc)
                           xq=([i,j,k]-1d0)/np_nc + (0.5d0/nic+imove*(ratio_cs/np_nc/2))/ratio_cs + dsp

                           g=ceiling(xq)
                           !print*, g
                           rholocal(g(1),g(2),g(3))=rholocal(g(1),g(2),g(3))+1 ! number of particles have been written in the current coarse cell
                           idx=idx_ex_r(g(2),g(3))-sum(rhoce(g(1):,g(2),g(3)))+rholocal(g(1),g(2),g(3))
                           !print*,idx
                           if (idx<1 .or. idx>npmax) then
                              print*,'idx out of range',idx
                              stop
                           endif
#ifdef ZIPX
                           xp(:,idx)=floor((xq)/x_resolution,kind=8)
#else
                           xp(:,idx)=(xq + ([itx,ity,itz]-1)*nt)*np_nc
#endif
#       ifdef PID
                           !! particle IDs are unique according to their Lagrangian positions, not necessarily consecutive
                           iq = ([icx,icy,icz]-1)*ng + ([itx,ity,itz]-1)*ngp + (ratio_cs/np_nc)*([i,j,k]-1)+imove
                           iq = modulo(iq,ng_global)
                           pid(idx)=iq(1)+ng_global*iq(2)+ng_global**2*iq(3)+1
                           !print*,pid(idx)
                           if (pid(idx)<1) stop
#       endif
#ifdef IC_LIGHTCONE
                           vf_cell=vfactor(real(particle_lightcone_a(loc),4))
                           vp(:,idx)=dsp*ratio_cs*vf_cell
#else
                           vp(:,idx)=dsp*ratio_cs*vf
#endif
                        enddo ! imove
                     enddo
                  enddo
               enddo ! k
               !$omp endparalleldo
            enddo ! ilayer

            do k=1,nt ! delete buffer particles
               do j=1,nt
                  if (pp_l(j,k)<1 .or. ppe_l(j,k)<1) then
                     print*,pp_l(j,k),ppe_l(j,k)
                     stop
                  endif
                  xp(:,pp_l(j,k):pp_r(j,k))=xp(:,ppe_l(j,k):ppe_r(j,k))
                  vp(:,pp_l(j,k):pp_r(j,k))=vp(:,ppe_l(j,k):ppe_r(j,k))
#     ifdef PID
                  pid(pp_l(j,k):pp_r(j,k))=pid(ppe_l(j,k):ppe_r(j,k))
                  if(minval(pid(pp_l(j,k):pp_r(j,k)))<1) then
                     print*,'there is zero',k,j
                     !print*,pp_l(j,k),pp_r(j,k)
                     !print*,ppe_l(j,k),ppe_r(j,k)
                     !print*,pid(ppe_l(j,k):ppe_r(j,k))
                     !stop
                  endif
#     endif
               enddo
            enddo

            ! velocity analysis
            !$omp paralleldo&
            !$omp& default(shared) &
            !$omp& private(k,j,i,nzero,l,ip,vreal)&
            !$omp& reduction(+:std_vsim_c,std_vsim_res,std_vsim)
            do k=1,nt
               do j=1,nt
                  do i=1,nt
                     nzero=pp_r(j,k)-sum(rhoce(i:nt,j,k))
                     !std_vsim_c=std_vsim_c+sum(vfield(:,i,j,k)**2)
                     do l=1,rhoce(i,j,k)
                        ip=nzero+l
                        !vreal=tan(pi*real(vp(:,ip))/real(nvbin-1))/(sqrt(pi/2)/(sim%sigma_vi*vrel_boost))
                        !std_vsim_res=std_vsim_res+sum(vreal**2)
                        !vreal=vreal+vfield(:,i,j,k)
                        !std_vsim=std_vsim+sum(vreal**2)
                     enddo
                  enddo
               enddo
            enddo
            !$omp endparalleldo

            write(11) xp(:,1:pp_r(nt,nt))
            write(12) vp(:,1:pp_r(nt,nt))
            write(13) rhoce(1:nt,1:nt,1:nt)
            !write(14) vfield(:,1:nt,1:nt,1:nt)
#   ifdef PID
            if (minval(pid(1:pp_r(nt,nt))) <1 ) then
               print*, 'nonpositive PID',itx,ity,itz
               print*, count(pid(1:pp_r(nt,nt))==0),minval(pid(1:pp_r(nt,nt)))
               stop
            endif
            write(15) pid(1:pp_r(nt,nt))
#   endif
            sim%nplocal=sim%nplocal+pp_r(nt,nt)
         enddo
      enddo
   enddo ! end of tile loop

   close(11)
   close(12)
   close(13)
   !close(14)
# ifdef PID
   close(15)
# endif
   if (nn>1) deallocate(buffer_z_lo,buffer_z_hi,buffer_y_lo,buffer_y_hi,buffer_x_lo,buffer_x_hi)
   deallocate(rhoce,rholocal,xp,vp,dsp_i4)
#ifdef PID
   deallocate(pid)
#endif
#ifdef IC_LIGHTCONE
   call write_a_grid_output()
   deallocate(stime,s2a,s2chi)
#endif
   call system_clock(t2,t_rate)
   sync all

   if (head) print*, '  elapsed time =',real(t2-t1)/t_rate,'secs';

   if (head) then
      !print*,''
      !print*,'Velocity analysis on head node'
      !std_vsim_res=sqrt(std_vsim_res/sim%nplocal)
      !std_vsim_c=sqrt(std_vsim_c/nc/nc/nc)
      !std_vsim=sqrt(std_vsim/sim%nplocal)
      !print*,'  std_vsim         ',real(std_vsim*sim%vsim2phys,4),'km/s'
      !print*,'  std_vsim_c       ',real(std_vsim_c*sim%vsim2phys,4),'km/s'
      !print*,'  std_vsim_res     ',real(std_vsim_res*sim%vsim2phys,4),'km/s'
      !print*,'  std_vi (sim unit)',real(std_vsim_res/sqrt(3.),4),'(simulation unit)'
      !print*,''
   endif
   sync all

   if (head .or. this_image()==num_images()) print*,'image',image,', nplocal',sim%nplocal
   sim%npglobal=0
   if (head) then
      do i=1,nn**3
         sim%npglobal=sim%npglobal+sim[i]%nplocal
      enddo
   endif
   sync all
   sim%npglobal=sim[1]%npglobal
   if (head) then
      print*, 'npglobal =',sim%npglobal
      if (sim%npglobal/=merge(2,1,body_centered_cubic)*(np_nc*nc*nn)**3) then
         print*, 'warning: incorrect npglobal'
      endif
   endif
   sim%mass_p_cdm=real(ng_global**3,kind=8)/sim%npglobal ! particle mass in unit of fine cell
   if (head) print*,'sim%mass_p_cdm =',sim%mass_p_cdm
   sync all

   call print_header(sim)

   sync all
   open(10,file=output_name('info'),status='replace',access='stream')
   write(10) sim
   close(10)
   sync all

   call system_clock(ttt2,t_rate)
   if (head) print*, 'total elapsed time =',real(ttt2-ttt1)/t_rate,'secs';
   if (head) print*, 'initial condition done'

contains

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
         if (rr>svz(ii,1)) then
            i1=ii
         else
            i2=ii
         endif
      enddo
      term_r=svr(i1,2)+(svr(i2,2)-svr(i1,2))*(rr-svr(i1,1))/(svr(i2,1)-svr(i1,1))
      interp_sigmav=term_z*term_r
   endfunction


   function tophat(x)
      implicit none
      real :: x,tophat
      !if (x/=0) then
      !  tophat=3*(sin(x)-cos(x)*x)/x**3
      !else
      !  tophat=1
      !endif
      tophat=merge(1d0,3*(sin(x*1d0)-cos(x*1d0)*x*1d0)/(x*1d0)**3,x==0)
   endfunction tophat

   function Dgrow(a) ! growth function
      implicit none
      real, parameter :: om=omega_m
      real, parameter :: ol=omega_l
      real a
      real Dgrow
      real g,ga,hsq,oma,ola
      hsq=om/a**3+(1-om-ol)/a**2+ol
      oma=om/(a**3*hsq)
      ola=ol/hsq
      g=2.5*om/(om**(4./7)-ol+(1+om/2)*(1+ol/70))
      ga=2.5*oma/(oma**(4./7)-ola+(1+oma/2)*(1+ola/70))
      Dgrow=a*ga/g
   end function Dgrow

   real function vfactor(a)
      implicit none
      real :: a
      real :: H,km,lm
      lm=omega_l/omega_m
      km=(1-omega_m-omega_l)/omega_m
      H=2/(3*sqrt(a**3))*sqrt(1+a*km+a**3*lm)
      vfactor=a**2*H
   endfunction

   function lcg(s) ! Linear congruential generator
      implicit none
      integer(4) :: lcg
      integer(int64) :: s
      if (s == 0) then
         s = 104729
      else
         s = mod(s, 4294967296_int64)
      end if
      s = mod(s * 279470273_int64, 4294967291_int64)
      lcg = int(mod(s, int(huge(0), int64)), kind(0))
   endfunction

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
            nsum=nsum+sum(rhoce(:,igy,igz))
            idx_ex_r(igy,igz)=nsum ! right index
         enddo
      enddo
      !$omp paralleldo default(shared) private(igz,igy)
      do igz=1,nt
         do igy=1,nt
            ppe_r(igy,igz)=idx_ex_r(igy,igz)-sum(rhoce(nt+1:,igy,igz))
         enddo
      enddo
      !$omp endparalleldo
      nsum=0
      do igz=1,nt
         do igy=1,nt
            pp_l(igy,igz)=nsum+1
            np_phy=sum(rhoce(1:nt,igy,igz))
            nsum=nsum+np_phy
            pp_r(igy,igz)=nsum
            ppe_l(igy,igz)=ppe_r(igy,igz)-np_phy+1
         enddo
      enddo
   endsubroutine

   function str_replace(old, new, str)
      implicit none
      character(len=*), intent(in) :: old, new, str
      character(len=100) :: str_replace
      integer :: i, str_len, old_len

      str_len = len(trim(str))
      old_len = len(trim(old))

      i = index(trim(str), trim(old))

      if (i .eq. 0) then
         ! print*,'0str:',str,old,new,str(str_len - old_len:str_len-1)
         ! print*,i,str_len,old_len,len(trim(str(str_len - old_len:str_len-1)))
         if (str_len >= old_len .and. str(str_len - old_len:str_len-1) == old) then
            i = str_len - old_len
            ! print*,i
            str_replace = trim(str(1:i-1) //trim(new)//str(i+old_len:))
         else
            str_replace = str
         end if
      else
         ! print*,'istr:',str,old,new,str(str_len - old_len:str_len-1)
         ! print*,i,str_len,old_len
         str_replace = str(1:i-1) // trim(new) // str(i+old_len:)
      end if
      ! print*,trim(str_replace),len(trim(str_replace))
   end function str_replace

   ! ===========================================================================
   ! 以下均为分层初始条件与可选光锥新增过程（与原版 utilities/ic.f90 无冲突）
   ! ===========================================================================

   !> 1) 白噪声变换、粗场边界缓冲与细密度磁盘缓存
   subroutine apply_box_muller(arr, nx, ny, nz)
      integer, intent(in) :: nx, ny, nz
      real(4), intent(inout) :: arr(1:,1:,1:)
      integer :: ix, iy, iz
      real(4) :: t_theta, t_r

      !$omp parallel do collapse(2) default(shared) private(iz, iy, ix, t_theta, t_r)
      do iz = 1, nz
         do iy = 1, ny
            do ix = 1, nx, 2
               t_theta = 2 * pi * arr(ix, iy, iz)
               t_r = sqrt(-2 * log(1 - arr(ix + 1, iy, iz)))
               arr(ix, iy, iz) = t_r * cos(t_theta)
               arr(ix + 1, iy, iz) = t_r * sin(t_theta)
            enddo
         enddo
      enddo
      !$omp end parallel do
   end subroutine apply_box_muller

   pure function image_noise_path(img_id) result(fpath)
      integer, intent(in) :: img_id
      character(:), allocatable :: fpath, s_img
      s_img = image2str(int(img_id, 8))
      fpath = opath // 'image' // s_img // '/noise_' // s_img // '.bin'
   end function image_noise_path

   subroutine fill_coarse_buffer(depth, field)
      integer, intent(in) :: depth
      real(4), intent(inout) :: field(-depth:,-depth:,-depth:)[nn,nn,*]
      integer :: span, ix, iy, iz, offset(3), owner(3), lo(3), hi(3), src_lo(3), src_hi(3), extent(3)
      real(4), allocatable :: send_buf(:,:,:)[:,:,:], recv_buf(:,:,:)

      ! 沿用原版 halo 的连续 coarray 收发缓冲；仍只读物理区，写扩展边界。
      span=(depth+ncic_loc-1)/ncic_loc
      do iz=-span,span
         do iy=-span,span
            do ix=-span,span
               if (ix==0 .and. iy==0 .and. iz==0) cycle
               offset=[ix,iy,iz]*ncic_loc
               owner=modulo(int([icx,icy,icz])-1+[ix,iy,iz],nn)+1
               lo=max(offset,-depth)
               hi=min(offset+ncic_loc-1,ncic_loc+depth-1)
               src_lo=lo-offset
               src_hi=hi-offset
               extent=hi-lo+1
               allocate(send_buf(extent(1),extent(2),extent(3))[nn,nn,*])
               allocate(recv_buf(extent(1),extent(2),extent(3)))
               send_buf(:,:,:)=field(src_lo(1):src_hi(1),src_lo(2):src_hi(2),src_lo(3):src_hi(3))
               sync all
               recv_buf(:,:,:)=send_buf(:,:,:)[owner(1),owner(2),owner(3)]
               field(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3))=recv_buf
               sync all
               deallocate(send_buf,recv_buf)
            enddo
         enddo
      enddo
   end subroutine fill_coarse_buffer

   pure function rho_cache_path(prefix, img, slot) result(path)
      character(*), intent(in) :: prefix
      integer, intent(in) :: img, slot
      character(:), allocatable :: path
      path=prefix//'-'//image2str(int(img,8))//'-'//image2str(int(slot,8))//'.bin'
   end function rho_cache_path

   pure integer function rho_slot(tile_z)
      integer, intent(in) :: tile_z
      ! 最后一层先写入并保留，供周期边界和本 image 倒数第二层读取。
      rho_slot=min(3,nnt)
      if (tile_z<nnt-1) rho_slot=1+modulo(tile_z,2)
   end function rho_slot

   subroutine read_fine_patch(first, patch, cache_prefix, tile_z)
      integer, intent(in) :: first(3)
      real(4), intent(out) :: patch(0:,0:,0:)
      character(*), optional, intent(in) :: cache_prefix
      integer, optional, intent(in) :: tile_z
      integer :: side, divide, lower(3), upper(3), owner(3), wrapped(3), img_xyz(3)
      integer :: px, py, pz, origin(3), lo(3), hi(3), img, unit, y, z, center_z
      integer :: tile(3), slot, skip_z, file_depth, x1,x2,y1,y2,z1,z2
      integer(8) :: record_offset, pos
      character(:), allocatable :: path

      side=ngic
      if (present(cache_prefix)) side=nsp
      divide=int(nw_global)/side
      lower=modulo(first,int(nw_global))
      upper=lower+shape(patch)-1
      center_z=(lower(3)+nsb)/side
      ! 按文件归属拆开周期窗口，每次只读所需的 x 连续段。
      do pz=lower(3)/side,upper(3)/side
         do py=lower(2)/side,upper(2)/side
            do px=lower(1)/side,upper(1)/side
               owner=[px,py,pz]
               origin=owner*side
               lo=max(origin,lower)
               hi=min(origin+side-1,upper)
               wrapped=modulo(owner,divide)
               record_offset=0_8
               skip_z=0
               file_depth=side
               if (present(cache_prefix)) then
                  img_xyz=wrapped/nnt
                  tile=modulo(wrapped,nnt)
                  slot=rho_slot(tile(3))
                  if (nnt>1) then
                     if (pz==center_z-1 .and. tile_z>0) then
                        slot=5+modulo(tile_z-1,2)
                        skip_z=nsp-nsb
                        file_depth=nsb
                     elseif (pz==center_z+1 .and. tile_z==nnt-1) then
                        slot=4
                        file_depth=nsb
                     endif
                  endif
                  if (lo(3)-origin(3)<skip_z .or. hi(3)-origin(3)>=skip_z+file_depth) &
                     error stop 'ic_multi: density read outside cached buffer'
                  record_offset=int(tile(1)+nnt*tile(2),8)*side*side*file_depth
                  img=1+img_xyz(1)+nn*(img_xyz(2)+nn*img_xyz(3))
                  if (len(cache_prefix)==0) then
                     x1=tile(1)*side+lo(1)-origin(1)
                     x2=x1+hi(1)-lo(1)
                     y1=tile(2)*side+lo(2)-origin(2)
                     y2=y1+hi(2)-lo(2)
                     z1=lo(3)-origin(3)-skip_z
                     z2=hi(3)-origin(3)-skip_z
                     if (slot<=3) then
                        patch(lo(1)-lower(1):hi(1)-lower(1),lo(2)-lower(2):hi(2)-lower(2),lo(3)-lower(3):hi(3)-lower(3)) = &
                           rho_layers(x1:x2,y1:y2,z1:z2,slot)[img]
                     else
                        patch(lo(1)-lower(1):hi(1)-lower(1),lo(2)-lower(2):hi(2)-lower(2),lo(3)-lower(3):hi(3)-lower(3)) = &
                           rho_strips(x1:x2,y1:y2,z1:z2,slot-3)[img]
                     endif
                     cycle
                  endif
                  path=rho_cache_path(cache_prefix,img,slot)
               else
                  img=1+wrapped(1)+nn*(wrapped(2)+nn*wrapped(3))
                  path=image_noise_path(img)
               endif

               open(newunit=unit,file=path,access='stream',status='old',action='read')
               do z=lo(3),hi(3)
                  do y=lo(2),hi(2)
                     pos=1_8+4_8*(record_offset+lo(1)-origin(1)+ &
                         int(side,8)*(y-origin(2)+int(side,8)*(z-origin(3)-skip_z)))
                     read(unit,pos=pos) patch(lo(1)-lower(1):hi(1)-lower(1),y-lower(2),z-lower(3))
                  enddo
               enddo
               close(unit)
            enddo
         enddo
      enddo
   end subroutine read_fine_patch

   !> 2) 分层密度卷积算子：rho_core = rho_c(gx/2,gy/2,gz/2) + rho_ss - rho_cs
   pure real(4) function interp_ic_tf(kr_in, tf_tab, n) result(res)
      real(4), intent(in) :: kr_in, tf_tab(2, n)
      integer, intent(in) :: n
      integer :: i1, i2, ii
      real(4) :: x1, x2, y1, y2, xx, yy
      i1 = 1; i2 = n
      do while (i2 - i1 > 1)
         ii = (i1 + i2) / 2
         if (kr_in > tf_tab(1, ii)) then
            i1 = ii
         else
            i2 = ii
         endif
      enddo
      x1 = log(tf_tab(1, i1)); y1 = log(tf_tab(2, i1))
      x2 = log(tf_tab(1, i2)); y2 = log(tf_tab(2, i2))
      xx = log(kr_in)
      yy = y1 + (y2 - y1) * (xx - x1) / (x2 - x1)
      res = exp(yy)
   end function interp_ic_tf

   subroutine periodic_convolve_tf(patch, n, amp3, kfac)
      integer, intent(in) :: n
      real(4), intent(inout), target :: patch(0:n+1,0:n-1,0:n-1)
      real(4), intent(in) :: amp3, kfac
      complex, pointer, contiguous :: delta_k(:,:,:)
      real(4) :: tf(2,nk), kr, norm_factor
      integer(8) :: plan_fwd, plan_bwd
      integer :: i,j,k,k2(n),kr2

      tf(1,:)=real(pk_ic(1,:),4)
      tf(2,:)=sqrt(real(pk_ic(2,:),4)*amp3)
      ! 实数 patch 和复数半谱共用内存，第一维末尾留两个实数作 FFT padding。
      call c_f_pointer(c_loc(patch),delta_k,[n/2+1,n,n])
      call sfftw_plan_dft_r2c_3d(plan_fwd,n,n,n,patch,delta_k,FFTW_ESTIMATE)
      call sfftw_execute_dft_r2c(plan_fwd,patch,delta_k)
      call sfftw_destroy_plan(plan_fwd)

      do i=1,n
         k2(i)=(mod(i+n/2-1,n)-n/2)**2
      enddo
      !$omp parallel do collapse(3) private(i,j,k,kr2,kr)
      do k=1,n
         do j=1,n
            do i=1,n/2+1
               kr2=k2(i)+k2(j)+k2(k)
               if (kr2==0) then
                  delta_k(i,j,k)=0
               else
                  kr=kfac*sqrt(real(kr2,4))
                  delta_k(i,j,k)=delta_k(i,j,k)*interp_ic_tf(kr,tf,nk)
               endif
            enddo
         enddo
      enddo
      !$omp end parallel do

      call sfftw_plan_dft_c2r_3d(plan_bwd,n,n,n,delta_k,patch,FFTW_ESTIMATE)
      call sfftw_execute_dft_c2r(plan_bwd,delta_k,patch)
      call sfftw_destroy_plan(plan_bwd)

      norm_factor=1.0/real(n,4)**3
      !$omp parallel do collapse(3) private(i,j,k)
      do k=0,n-1
         do j=0,n-1
            do i=0,n-1
               patch(i,j,k)=patch(i,j,k)*norm_factor
            enddo
         enddo
      enddo
      !$omp end parallel do
   end subroutine periodic_convolve_tf

   subroutine compute_block_rho_core(patch_s, patch_c, rho_c_patch, rho_core)
      real(4), intent(inout) :: patch_s(0:nst+1,0:nst-1,0:nst-1), patch_c(0:nsc+1,0:nsc-1,0:nsc-1)
      real(4), intent(in) :: rho_c_patch(0:,0:,0:)
      real(4), intent(out) :: rho_core(0:nsp-1,0:nsp-1,0:nsp-1)
      integer :: ix, iy, iz

      call periodic_convolve_tf(patch_s, nst, real((1d0/dx_f)**3,4), 2.0*real(pi,4)/real(nst*dx_f,4))
      call periodic_convolve_tf(patch_c, nsc, real((1d0/dx_c)**3,4), 2.0*real(pi,4)/real(nsc*dx_c,4))

      do iz = 0, nsp - 1
         do iy = 0, nsp - 1
            do ix = 0, nsp - 1
               rho_core(ix, iy, iz) = rho_c_patch(ix / 2, iy / 2, iz / 2) + &
                                      patch_s(nsb + ix, nsb + iy, nsb + iz) - &
                                      patch_c(nbcb + ix / 2, nbcb + iy / 2, nbcb + iz / 2)
            enddo
         enddo
      enddo
   end subroutine compute_block_rho_core

   !> 3) 残差引力势算子：最优格林函数 + 局部零填充孤立残差
   subroutine init_workspace(ws, n)
      type(local_fft_workspace), intent(out) :: ws
      integer, intent(in) :: n
      ws%n = n
      allocate(ws%rho(n + 2, n, n), ws%green(n / 2 + 1, n, n))
      call c_f_pointer(c_loc(ws%rho), ws%ft, [n / 2 + 1, n, n])
      call sfftw_plan_dft_r2c_3d(ws%forward, n, n, n, ws%rho, ws%ft, 64)
      call sfftw_plan_dft_c2r_3d(ws%backward, n, n, n, ws%ft, ws%rho, 64)
   end subroutine init_workspace

   subroutine release_workspace(ws)
      type(local_fft_workspace), intent(inout) :: ws
      if (ws%forward /= 0) call sfftw_destroy_plan(ws%forward)
      if (ws%backward /= 0) call sfftw_destroy_plan(ws%backward)
      ws%forward = 0; ws%backward = 0
      nullify(ws%ft)
      if (associated(ws%rho)) deallocate(ws%rho)
      if (allocated(ws%green)) deallocate(ws%green)
   end subroutine release_workspace

   ! pencil_fft 的 x pencil 覆盖所有 kx，只存本 image 的 ky、kz 范围
   pure function coarse_mode(i,j,k) result(mode)
      integer, intent(in) :: i,j,k
      integer :: mode(3)

      mode(1)=i-1
      mode(2)=int(icx-1)*ncic_loc+j-1
      mode(3)=(nn*int(icz-1)+int(icy-1))*(ncic_loc/nn)+k-1
      mode(2:3)=mod(mode(2:3)+ncic/2,ncic)-ncic/2
   end function coarse_mode

   subroutine convolve_coarse_noise()
      use pencil_fft_c, only: delta_k => cxyz
      real(4) :: tf(2,nk), kfac, kr
      integer :: i,j,k,mode(3)

      tf(1,:)=real(pk_ic(1,:),4)
      tf(2,:)=sqrt(real(pk_ic(2,:),4)*real((real(ncic,8)/box)**3,4))
      kfac=2.0*real(pi,4)/box
      ! 正变换读粗噪声的物理区，反变换直接写粗密度。
      call pencil_fft_forward(noise_c(0:ncic_loc-1,0:ncic_loc-1,0:ncic_loc-1))
      !$omp parallel do collapse(3) private(i,j,k,mode,kr)
      do k=1,size(delta_k,3)
         do j=1,size(delta_k,2)
            do i=1,size(delta_k,1)
               mode=coarse_mode(i,j,k)
               if (all(mode==0)) then
                  delta_k(i,j,k)=0
               else
                  kr=kfac*sqrt(real(sum(mode**2),4))
                  delta_k(i,j,k)=delta_k(i,j,k)*interp_ic_tf(kr,tf,nk)
               endif
            enddo
         enddo
      enddo
      !$omp end parallel do
      call pencil_fft_backward(rho_c(0:ncic_loc-1,0:ncic_loc-1,0:ncic_loc-1))
   end subroutine convolve_coarse_noise

   subroutine solve_global_coarse_phi()
      use pencil_fft_c, only: phi_k => cxyz
      integer :: i,j,k,mode(3)

      ! phi_k 先存密度的 Fourier 系数，再原位乘格林函数得到粗势系数。
      call pencil_fft_forward(rho_c(0:ncic_loc-1,0:ncic_loc-1,0:ncic_loc-1))
      !$omp parallel do collapse(3) private(i,j,k,mode)
      do k=1,size(phi_k,3)
         do j=1,size(phi_k,2)
            do i=1,size(phi_k,1)
               mode=coarse_mode(i,j,k)
               phi_k(i,j,k)=phi_k(i,j,k)*real(green_projected(mode,ncic),4)
            enddo
         enddo
      enddo
      !$omp end parallel do
      call pencil_fft_backward(phi_c(0:ncic_loc-1,0:ncic_loc-1,0:ncic_loc-1))
   end subroutine solve_global_coarse_phi

   subroutine solve_block_phi(rho_f_patch, bx, by, bz, dsp_blk)
      real(4), intent(in) :: rho_f_patch(1:nst, 1:nst, 1:nst)
      integer, intent(in) :: bx, by, bz
      real(8), intent(out) :: dsp_blk(1:3, 1:nps, 1:nps, 1:nps)

      real(4), allocatable :: phi_c_loc(:,:,:), phi(:,:,:)
      real(8) :: gradphi_blk(3)
      integer :: x0(3), local_c(3), slot(3), l_idx(3), l_g(3), x, y, z, aa, bb, dd
      real(4) :: w_trilin(2, 3), w_g(2, 3), phi_res, phi_c_interp

      allocate(phi_c_loc(-1:nbc, -1:nbc, -1:nbc))
      allocate(phi(-1:nsp-1, -1:nsp-1, -1:nsp-1))
      x0 = [bx, by, bz] * nsp

      ! 局部粗势
      local_coarse_fft%rho = 0.0
      do z = 0, nsc - 1
         do y = 0, nsc - 1
            do x = 0, nsc - 1
               local_c = x0 / 2 - nbcb + [x, y, z]
               local_coarse_fft%rho(x + 1, y + 1, z + 1) = rho_c(local_c(1), local_c(2), local_c(3))
            enddo
         enddo
      enddo
      call sfftw_execute_dft_r2c(local_coarse_fft%forward, local_coarse_fft%rho, local_coarse_fft%ft)
      local_coarse_fft%ft = local_coarse_fft%ft * local_coarse_fft%green
      call sfftw_execute_dft_c2r(local_coarse_fft%backward, local_coarse_fft%ft, local_coarse_fft%rho)
      do z = -1, nbc
         do y = -1, nbc
            do x = -1, nbc
               slot = modulo([x, y, z] + nbcb, n_fft_c) + 1
               phi_c_loc(x, y, z) = local_coarse_fft%rho(slot(1), slot(2), slot(3)) / real(n_fft_c**3, 4)
            enddo
         enddo
      enddo

      ! 局部细势
      local_fine_fft%rho = 0.0
      local_fine_fft%rho(1:nst, 1:nst, 1:nst) = rho_f_patch
      call sfftw_execute_dft_r2c(local_fine_fft%forward, local_fine_fft%rho, local_fine_fft%ft)
      local_fine_fft%ft = local_fine_fft%ft * local_fine_fft%green
      call sfftw_execute_dft_c2r(local_fine_fft%backward, local_fine_fft%ft, local_fine_fft%rho)

      ! 合成势 = 全局粗势三线性插值 + (局部细势 - 局部粗势三线性插值)
      do z = -1, nsp - 1
         do y = -1, nsp - 1
            do x = -1, nsp - 1
               slot = modulo([x, y, z] + nsb, n_fft_f) + 1
               phi_res = local_fine_fft%rho(slot(1), slot(2), slot(3)) / real(n_fft_f**3, 4)
               call interpolation([x, y, z], l_idx, w_trilin)
               do dd = 0, 1
                  do bb = 0, 1
                     do aa = 0, 1
                        phi_res = phi_res - w_trilin(aa + 1, 1) * w_trilin(bb + 1, 2) * w_trilin(dd + 1, 3) * &
                                            phi_c_loc(l_idx(1) + aa, l_idx(2) + bb, l_idx(3) + dd)
                     enddo
                  enddo
               enddo

               call interpolation(x0 + [x, y, z], l_g, w_g)
               phi_c_interp = 0.0
               do dd = 0, 1
                  do bb = 0, 1
                     do aa = 0, 1
                        phi_c_interp = phi_c_interp + w_g(aa + 1, 1) * w_g(bb + 1, 2) * w_g(dd + 1, 3) * &
                                       phi_c(l_g(1) + aa, l_g(2) + bb, l_g(3) + dd)
                     enddo
                  enddo
               enddo
               phi(x, y, z) = phi_c_interp + phi_res
            enddo
         enddo
      enddo

      ! 8 节点加权梯度 -> 拉格朗日粒子位移
      do z = 0, nps - 1
         do y = 0, nps - 1
            do x = 0, nps - 1
               gradphi_blk = [sum(phi(2*x-1:2*x, 2*y-1:2*y, 2*z-1:2*z) * diff_x), &
                              sum(phi(2*x-1:2*x, 2*y-1:2*y, 2*z-1:2*z) * diff_y), &
                              sum(phi(2*x-1:2*x, 2*y-1:2*y, 2*z-1:2*z) * diff_z)]
               dsp_blk(:, x + 1, y + 1, z + 1) = -gradphi_blk / (8d0 * real(nic, 8) * pi * real(ratio_cs, 8))
            enddo
         enddo
      enddo
      deallocate(phi_c_loc, phi)
   end subroutine solve_block_phi

   pure subroutine interpolation(x, l_idx, w_trilin)
      integer, intent(in) :: x(3)
      integer, intent(out) :: l_idx(3)
      real(4), intent(out) :: w_trilin(2, 3)
      real(4) :: q(3)
      q = real(x, 4) / 2.0 - 0.25
      l_idx = floor(q)
      w_trilin(2, :) = q - real(l_idx, 4)
      w_trilin(1, :) = 1.0 - w_trilin(2, :)
   end subroutine interpolation

   pure real(8) function green_analytic(theta) result(res)
      real(8), intent(in) :: theta(3)
      real(8) :: sigma(3), gamma_vec(3), bvec(3), sum_b2, theta2

      res = 0d0
      if (maxval(abs(theta)) < 1d-14 .or. any(abs(theta) >= pi - 1d-12)) return
      sigma = sin(theta / 2d0); gamma_vec = cos(theta / 2d0)
      bvec = [sigma(1)*gamma_vec(2)*gamma_vec(3), &
              sigma(2)*gamma_vec(1)*gamma_vec(3), &
              sigma(3)*gamma_vec(1)*gamma_vec(2)]
      sum_b2 = sum(bvec**2); theta2 = sum(theta**2)
      if (sum_b2 > 1d-28 .and. theta2 > 1d-28) res = -2d0 * pi * sum(theta * bvec) / (theta2 * sum_b2)
   end function green_analytic

   pure real(8) function green_projected(mode_idx, n) result(res)
      integer, intent(in) :: mode_idx(3), n
      integer :: ax, ay, az
      real(8) :: coarse_theta(3), theta(3)

      res = 0d0
      if (all(mode_idx == 0)) return
      coarse_theta = 2d0 * pi * dble(mode_idx) / dble(n)
      do az = 0, 1
         do ay = 0, 1
            do ax = 0, 1
               theta = modulo(coarse_theta / 2d0 + pi * dble([ax, ay, az]) + pi, 2d0 * pi) - pi
               res = res + product(cos(theta / 2d0)**2) * green_analytic(theta)
            enddo
         enddo
      enddo
   end function green_projected


   subroutine init_green_kernel(ws, n_global, is_projected)
      type(local_fft_workspace), intent(inout) :: ws
      integer, intent(in) :: n_global
      logical, intent(in) :: is_projected
      real(8), allocatable :: cos_table(:,:), t1_work(:,:), t2_work(:,:), g_table(:,:,:)
      real(8) :: ak(0:n_global / 2), theta_vec(3), w_prod
      integer :: x, y, z, kx_m, ky_m, kz_m, dx, dy, dz

      allocate(cos_table(0:n_global / 2, 0:ws%n / 2))
      allocate(t1_work(0:ws%n / 2, 0:n_global / 2))
      allocate(t2_work(0:ws%n / 2, 0:ws%n / 2))
      allocate(g_table(0:ws%n / 2, 0:ws%n / 2, 0:ws%n / 2))
      g_table = 0d0

      do x = 0, ws%n / 2
         do kx_m = 0, n_global / 2
            cos_table(kx_m, x) = cos(2d0 * pi * dble(kx_m * x) / dble(n_global))
         enddo
      enddo

      ! 各 image 分担 kz 平面，每次只暂存一平面，最后归约所需的局部势核。
      do kz_m = int(image-1), n_global/2, num_images()
         !$omp parallel do private(ky_m, kx_m, theta_vec, w_prod, ak, x)
         do ky_m = 0, n_global / 2
            do kx_m = 0, n_global / 2
               w_prod = dble(merge(1, 2, kx_m == 0 .or. kx_m == n_global / 2) * &
                             merge(1, 2, ky_m == 0 .or. ky_m == n_global / 2) * &
                             merge(1, 2, kz_m == 0 .or. kz_m == n_global / 2))
               if (is_projected) then
                  ak(kx_m) = w_prod * dble(real(green_projected([kx_m, ky_m, kz_m], n_global), 4))
               else
                  theta_vec = 2d0 * pi * dble([kx_m, ky_m, kz_m]) / dble(n_global)
                  ak(kx_m) = w_prod * dble(real(green_analytic(theta_vec), 4))
               endif
            enddo
            do x = 0, ws%n / 2
               t1_work(x, ky_m) = sum(ak * cos_table(:, x))
            enddo
         enddo
         !$omp end parallel do

         do y = 0, ws%n / 2
            do x = 0, ws%n / 2
               t2_work(x, y) = sum(t1_work(x, :) * cos_table(:, y))
            enddo
         enddo
         do z = 0, ws%n / 2
            g_table(:,:,z) = g_table(:,:,z) + t2_work*cos_table(kz_m,z)
         enddo
      enddo
      call co_sum(g_table)
      g_table = g_table / dble(n_global)**3

      ws%rho = 0.0
      do dz = -ws%n / 2, ws%n / 2 - 1
         do dy = -ws%n / 2, ws%n / 2 - 1
            do dx = -ws%n / 2, ws%n / 2 - 1
               ws%rho(modulo(dx, ws%n) + 1, modulo(dy, ws%n) + 1, modulo(dz, ws%n) + 1) = &
                  real(g_table(abs(dx), abs(dy), abs(dz)), 4)
            enddo
         enddo
      enddo

      call sfftw_execute_dft_r2c(ws%forward, ws%rho, ws%ft)
      ws%green = ws%ft
      deallocate(cos_table, t1_work, t2_work, g_table)
   end subroutine init_green_kernel

   !> 4) I4 位移缓存读写、跨 image 位移缓冲区填充与 Tile 两遍调度
   subroutine store_block_dsp(lbx, lby, lbz, dsp_blk)
      integer, intent(in) :: lbx, lby, lbz
      real(8), intent(in) :: dsp_blk(1:3, 1:nps, 1:nps, 1:nps)
      integer :: xs, ys, zs, ic, ix, iy, iz
      real(8) :: dsp_lc(3), scaled
      integer(8) :: i64_val

      xs = lbx * nps + 1; ys = lby * nps + 1; zs = lbz * nps + 1
      do iz = 1, nps
         do iy = 1, nps
            do ix = 1, nps
               dsp_lc=dsp_blk(:,ix,iy,iz)
#ifdef IC_LIGHTCONE
               ! 按粒子原始位置缩放等时位移，再写入供分箱和打包共用的缓存。
               dsp_lc=dsp_lc*Dgrow_ratio(a_checkpoint, &
                  particle_lightcone_a(int([xs+ix-1,ys+iy-1,zs+iz-1],8)))
#endif
               do ic = 1, 3
                  if (abs(dsp_lc(ic)) > dsp_range/ratio_cs) &
                     error stop 'ic_multi: displacement exceeds dsp_range in standard cells'
                  scaled = dsp_lc(ic) * scale_to_int
                  i64_val = nint(scaled, 8)
                  if (abs(i64_val) > int(huge(0_4), 8)) stop 'ic_multi: I4 displacement out of range'
                  dsp_i4(ic, xs + ix - 1, ys + iy - 1, zs + iz - 1) = int(i64_val, 4)
               enddo
            enddo
         enddo
      enddo
   end subroutine store_block_dsp

   function get_dsp_real(iq_global) result(dsp_out)
      integer, intent(in) :: iq_global(3)
      real(8) :: dsp_out(3)
      integer :: g_idx(3), r_o(3), l_idx(3)
      integer(4) :: dsp_int(3)

      g_idx = modulo(iq_global, int(ng_global))
      r_o = g_idx / int(ng) + 1
      l_idx = modulo(g_idx, int(ng)) + 1
      if (all(r_o==[icx,icy,icz])) then
         dsp_int = dsp_i4(:, l_idx(1), l_idx(2), l_idx(3))
      else
         dsp_int = dsp_i4(:, l_idx(1), l_idx(2), l_idx(3))[r_o(1),r_o(2),r_o(3)]
      endif
      dsp_out = real(dsp_int, 8) * step_coarse
   end function get_dsp_real

   subroutine fetch_displacement_buffers()
      integer :: lx, ly, lz, orig(3)

      orig = [int(icx - 1), int(icy - 1), int(icz - 1)] * int(ng)
      allocate(buffer_z_lo(1:3, 1-npb:ng+npb, 1-npb:ng+npb, 1-npb:0))
      allocate(buffer_z_hi(1:3, 1-npb:ng+npb, 1-npb:ng+npb, ng+1:ng+npb))
      allocate(buffer_y_lo(1:3, 1-npb:ng+npb, 1-npb:0, 1:ng))
      allocate(buffer_y_hi(1:3, 1-npb:ng+npb, ng+1:ng+npb, 1:ng))
      allocate(buffer_x_lo(1:3, 1-npb:0, 1:ng, 1:ng))
      allocate(buffer_x_hi(1:3, ng+1:ng+npb, 1:ng, 1:ng))

      do lz = 1 - int(npb), 0
         do ly = 1 - int(npb), ng + int(npb)
            do lx = 1 - int(npb), ng + int(npb)
               buffer_z_lo(:, lx, ly, lz) = get_dsp_real(orig + [lx - 1, ly - 1, lz - 1])
            enddo
         enddo
      enddo
      do lz = ng + 1, ng + int(npb)
         do ly = 1 - int(npb), ng + int(npb)
            do lx = 1 - int(npb), ng + int(npb)
               buffer_z_hi(:, lx, ly, lz) = get_dsp_real(orig + [lx - 1, ly - 1, lz - 1])
            enddo
         enddo
      enddo
      do lz = 1, ng
         do ly = 1 - int(npb), 0
            do lx = 1 - int(npb), ng + int(npb)
               buffer_y_lo(:, lx, ly, lz) = get_dsp_real(orig + [lx - 1, ly - 1, lz - 1])
            enddo
         enddo
      enddo
      do lz = 1, ng
         do ly = ng + 1, ng + int(npb)
            do lx = 1 - int(npb), ng + int(npb)
               buffer_y_hi(:, lx, ly, lz) = get_dsp_real(orig + [lx - 1, ly - 1, lz - 1])
            enddo
         enddo
      enddo
      do lz = 1, ng
         do ly = 1, ng
            do lx = 1 - int(npb), 0
               buffer_x_lo(:, lx, ly, lz) = get_dsp_real(orig + [lx - 1, ly - 1, lz - 1])
            enddo
         enddo
      enddo
      do lz = 1, ng
         do ly = 1, ng
            do lx = ng + 1, ng + int(npb)
               buffer_x_hi(:, lx, ly, lz) = get_dsp_real(orig + [lx - 1, ly - 1, lz - 1])
            enddo
         enddo
      enddo
   end subroutine fetch_displacement_buffers

   function lookup_local_dsp(loc_in) result(dsp_out)
      integer(8), intent(in) :: loc_in(3)
      real(8) :: dsp_out(3)

      if (nn == 1) then
         dsp_out = real(dsp_i4(:, modulo(loc_in(1) - 1_8, ng) + 1_8, &
                                      modulo(loc_in(2) - 1_8, ng) + 1_8, &
                                      modulo(loc_in(3) - 1_8, ng) + 1_8), 8) * step_coarse
      elseif (all(loc_in >= 1_8 .and. loc_in <= ng)) then
         dsp_out = real(dsp_i4(:, loc_in(1), loc_in(2), loc_in(3)), 8) * step_coarse
      elseif (loc_in(3) < 1_8) then
         dsp_out = buffer_z_lo(:, loc_in(1), loc_in(2), loc_in(3))
      elseif (loc_in(3) > ng) then
         dsp_out = buffer_z_hi(:, loc_in(1), loc_in(2), loc_in(3))
      elseif (loc_in(2) < 1_8) then
         dsp_out = buffer_y_lo(:, loc_in(1), loc_in(2), loc_in(3))
      elseif (loc_in(2) > ng) then
         dsp_out = buffer_y_hi(:, loc_in(1), loc_in(2), loc_in(3))
      elseif (loc_in(1) < 1_8) then
         dsp_out = buffer_x_lo(:, loc_in(1), loc_in(2), loc_in(3))
      else
         dsp_out = buffer_x_hi(:, loc_in(1), loc_in(2), loc_in(3))
      endif
   end function lookup_local_dsp

   subroutine compute_max_displacement(dsp_max_out)
      real(8), intent(out) :: dsp_max_out(3)
      integer(4) :: local_max_i(3), dsp_max_i(3)
      integer :: img

      local_max_i(1) = maxval(abs(dsp_i4(1, :, :, :)))
      local_max_i(2) = maxval(abs(dsp_i4(2, :, :, :)))
      local_max_i(3) = maxval(abs(dsp_i4(3, :, :, :)))
      team_max_dsp_i4 = local_max_i
      sync all
      if (head) then
         dsp_max_i = team_max_dsp_i4
         do img = 2, num_images()
            dsp_max_i = max(dsp_max_i, team_max_dsp_i4(:)[img])
         enddo
         team_max_dsp_i4 = dsp_max_i
      endif
      sync all
      dsp_max_out = real(team_max_dsp_i4(:)[1], 8) * step_coarse
      sync all
   end subroutine compute_max_displacement

   subroutine write_rho_layer(tile_z, blk_start, cache_prefix, patch_s, patch_c, rho_core)
      integer, intent(in) :: tile_z, blk_start(3)
      character(*), intent(in) :: cache_prefix
      real(4), intent(out) :: patch_s(0:nst+1,0:nst-1,0:nst-1), patch_c(0:nsc+1,0:nsc-1,0:nsc-1)
      real(4), intent(out) :: rho_core(0:nsp-1,0:nsp-1,0:nsp-1)
      integer :: tile_x, tile_y, ox, oy, start_c(3), os_c(3), slot, unit, first_face, iz
      logical :: disk_cache, save_first_face

      disk_cache=len(cache_prefix)>0
      save_first_face=tile_z==0 .and. nnt>1
      slot=rho_slot(tile_z)
      if (disk_cache) then
         open(newunit=unit,file=rho_cache_path(cache_prefix,int(image),slot), &
              access='stream',status='old',action='write',position='rewind')
         if (save_first_face) open(newunit=first_face,file=rho_cache_path(cache_prefix,int(image),4), &
              access='stream',status='old',action='write',position='rewind')
      endif
      do tile_y=0,nnt-1
         do tile_x=0,nnt-1
            call read_fine_patch((blk_start+[tile_x,tile_y,tile_z])*nsp-nsb,patch_s(0:nst-1,:,:))
            call apply_box_muller(patch_s(0:nst-1,:,:),nst,nst,nst)
            start_c=[tile_x,tile_y,tile_z]*nbc
            os_c=start_c-nbcb
            patch_c(0:nsc-1,:,:)=noise_c(os_c(1):os_c(1)+nsc-1,os_c(2):os_c(2)+nsc-1,os_c(3):os_c(3)+nsc-1)
            call compute_block_rho_core(patch_s,patch_c, &
               rho_c(start_c(1):start_c(1)+nbc-1,start_c(2):start_c(2)+nbc-1,start_c(3):start_c(3)+nbc-1),rho_core)
            if (disk_cache) then
               do iz=0,nsp-1
                  write(unit) rho_core(:,:,iz)
                  if (save_first_face .and. iz<nsb) write(first_face) rho_core(:,:,iz)
               enddo
            else
               ox=tile_x*nsp
               oy=tile_y*nsp
               rho_layers(ox:ox+nsp-1,oy:oy+nsp-1,:,slot)=rho_core
               if (save_first_face) rho_strips(ox:ox+nsp-1,oy:oy+nsp-1,:,1)=rho_core(:,:,0:nsb-1)
            endif
         enddo
      enddo
      if (disk_cache) then
         close(unit)
         if (save_first_face) close(first_face)
      endif
   end subroutine write_rho_layer

   subroutine compute_tile_displacements(blk_start)
      integer, intent(in) :: blk_start(3)
      real(8), allocatable :: dsp_blk(:,:,:,:)
      real(4), allocatable :: tile_rho(:,:,:), patch_s(:,:,:), patch_c(:,:,:), rho_core(:,:,:)
      integer :: tile_x, tile_y, tile_z, tile_block_start(3), unit, upper_face, slot, ox, oy, iz
      integer :: env_status
      integer(8) :: cache_id
      character(4096) :: cache_dir
      character(24) :: cache_id_text
      character(:), allocatable :: cache_prefix
      logical :: disk_cache, save_upper_face

      if (head) then
         call get_environment_variable('IC_DENSITY_CACHE_DIR',cache_dir,status=env_status)
         if (env_status/=0 .and. env_status/=1) error stop 'ic_multi: cannot read IC_DENSITY_CACHE_DIR'
         call system_clock(cache_id)
      endif
      call co_broadcast(cache_dir,source_image=1)
      call co_broadcast(cache_id,source_image=1)
      disk_cache=len_trim(cache_dir)>0
      cache_prefix=''
      if (disk_cache) then
         write(cache_id_text,'(i0)') cache_id
         cache_prefix=trim(cache_dir)//'/ic-density-'//trim(cache_id_text)
         ! 创建独立的临时文件。1:3 为层，4 为首层下表面，5:6 交替保存上一层上表面。
         do slot=1,6
            open(newunit=unit,file=rho_cache_path(cache_prefix,int(image),slot), &
                 access='stream',status='new',action='write')
            close(unit)
         enddo
         if (head) print *, '  Fine density cache: disk, ',cache_prefix
      else
         allocate(rho_layers(0:ngic-1,0:ngic-1,0:nsp-1,min(3,nnt))[*])
         if (nnt>1) allocate(rho_strips(0:ngic-1,0:ngic-1,0:nsb-1,3)[*])
         if (head) print *, '  Fine density cache: memory'
      endif

      allocate(tile_rho(-nsb:nsp+nsb-1,-nsb:nsp+nsb-1,-nsb:nsp+nsb-1))
      allocate(patch_s(0:nst+1,0:nst-1,0:nst-1),patch_c(0:nsc+1,0:nsc-1,0:nsc-1))
      allocate(rho_core(0:nsp-1,0:nsp-1,0:nsp-1),dsp_blk(1:3,1:nps,1:nps,1:nps))

      ! 每块只细化一次。预备首尾层以满足首个 tile 层的周期密度边界。
      call write_rho_layer(0,blk_start,cache_prefix,patch_s,patch_c,rho_core)
      if (nnt>1) call write_rho_layer(nnt-1,blk_start,cache_prefix,patch_s,patch_c,rho_core)
      do tile_z=0,nnt-1
         if (tile_z+1<nnt-1) call write_rho_layer(tile_z+1,blk_start,cache_prefix,patch_s,patch_c,rho_core)
         sync all

         save_upper_face=tile_z<nnt-1
         slot=5+modulo(tile_z,2)
         if (disk_cache .and. save_upper_face) open(newunit=upper_face, &
            file=rho_cache_path(cache_prefix,int(image),slot),access='stream',status='old',action='write',position='rewind')

         do tile_y=0,nnt-1
            do tile_x=0,nnt-1
               tile_block_start=blk_start+[tile_x,tile_y,tile_z]
               call read_fine_patch(tile_block_start*nsp-nsb,tile_rho,cache_prefix,tile_z)
               if (save_upper_face) then
                  ! 下一层只需要这一层的上表面。
                  if (disk_cache) then
                     do iz=nsp-nsb,nsp-1
                        write(upper_face) tile_rho(0:nsp-1,0:nsp-1,iz)
                     enddo
                  else
                     ox=tile_x*nsp
                     oy=tile_y*nsp
                     rho_strips(ox:ox+nsp-1,oy:oy+nsp-1,:,slot-3)=tile_rho(0:nsp-1,0:nsp-1,nsp-nsb:nsp-1)
                  endif
               endif
               ! 本 tile 物理区和密度 buffer 已就绪，可以求残差势和位移。
               call solve_block_phi(tile_rho,tile_x,tile_y,tile_z,dsp_blk)
               call store_block_dsp(tile_x,tile_y,tile_z,dsp_blk)
            enddo
         enddo
         if (disk_cache .and. save_upper_face) close(upper_face)
         sync all ! 其他 image 读完旧层后才允许重用对应的槽
      enddo

      if (disk_cache) then
         do slot=1,6
            open(newunit=unit,file=rho_cache_path(cache_prefix,int(image),slot),access='stream',status='old')
            close(unit,status='delete')
         enddo
      else
         if (allocated(rho_strips)) deallocate(rho_strips)
         deallocate(rho_layers)
      endif
      deallocate(tile_rho,patch_s,patch_c,rho_core,dsp_blk)
   end subroutine compute_tile_displacements

#ifdef IC_LIGHTCONE
   !> 5) 可选光锥辅助函数（与 lightcone/utilities/ic.f90 一致）
   pure real(8) function eval_lightcone_a(px, py, pz)
      real(8), intent(in) :: px, py, pz
      real(8) :: xi, t_chi, t3
      xi = sqrt((px - observer_x)**2 + (py - observer_y)**2 + (pz - observer_z)**2)
      t_chi = find_t_from_chi(xi)
      t3 = t_chi + t_checkpoint
      eval_lightcone_a = find_a_from_t(t3)
   end function eval_lightcone_a

   pure real(8) function particle_lightcone_a(loc_in)
      integer(8), intent(in) :: loc_in(3)
      integer(8) :: iq_lc(3)
      real(8) :: q(3)

      iq_lc=modulo(([icx,icy,icz]-1)*ng+loc_in-1,ng_global)
      q=(real(iq_lc,8)+0.5d0)*grid2phys
      particle_lightcone_a=eval_lightcone_a(q(1),q(2),q(3))
   end function particle_lightcone_a

   subroutine write_a_grid_output()
      integer :: xs, ys, ye, zs, ze, ix, iy, iz
      real(4), allocatable :: a_row(:)
      real(4) :: a_sample(0:3), ag_min, ag_max
      real(8) :: px, py, pz

      xs = int(icx - 1) * int(ng)
      ys = int(icy - 1) * int(ng); ye = ys + int(ng) - 1
      zs = int(icz - 1) * int(ng); ze = zs + int(ng) - 1
      allocate(a_row(0:ng-1))
      ag_min = huge(1.0); ag_max = -huge(1.0)

      if (head) print*, '  write a_grid into file', output_name('a_grid')
      open(18, file=output_name('a_grid'), status='replace', access='stream')
      do iz = zs, ze
         pz = (dble(iz) + 0.5d0) * grid2phys
         do iy = ys, ye
            py = (dble(iy) + 0.5d0) * grid2phys
            !$omp parallel do default(shared) private(ix, px)
            do ix = 0, ng - 1
               px = (dble(xs + ix) + 0.5d0) * grid2phys
               a_row(ix) = real(eval_lightcone_a(px, py, pz), 4)
            enddo
            !$omp end parallel do
            ag_min = min(ag_min, minval(a_row)); ag_max = max(ag_max, maxval(a_row))
            if (head .and. iy == ys .and. iz == zs) a_sample = a_row(0:min(3_8, ng-1))
            write(18) a_row
         enddo
      enddo
      close(18)
      deallocate(a_row)
      if (head) print*, '  a_grid', a_sample, ag_max / sim%a, ag_min / sim%a
   end subroutine write_a_grid_output

   pure real(4) function Dgrow_ratio(a1, a2)
      real(8), intent(in) :: a1, a2
      real(4), parameter :: om = omega_m, ol = omega_l
      real(4) :: ga1, ga2, hsq1, hsq2, oma1, oma2, ola1, ola2

      hsq1 = om / a1**3 + (1 - om - ol) / a1**2 + ol
      oma1 = om / (a1**3 * hsq1); ola1 = ol / hsq1
      ga1 = 2.5 * oma1 / (oma1**(4./7) - ola1 + (1 + oma1 / 2) * (1 + ola1 / 70))

      hsq2 = om / a2**3 + (1 - om - ol) / a2**2 + ol
      oma2 = om / (a2**3 * hsq2); ola2 = ol / hsq2
      ga2 = 2.5 * oma2 / (oma2**(4./7) - ola2 + (1 + oma2 / 2) * (1 + ola2 / 70))

      Dgrow_ratio = (a2 * ga2) / (a1 * ga1)
   end function Dgrow_ratio

   pure real(4) function find_t_from_chi(chi_in)
      real(8), intent(in) :: chi_in
      real(8) :: chi1, chi2, t_lo, t_hi
      integer :: il, ir, imid
      il = 1; ir = int(istep_max)
      do while (ir - il > 1)
         imid = (il + ir) / 2
         if (s2chi(imid) > chi_in) then
            ir = imid
         else
            il = imid
         endif
      enddo
      chi1 = s2chi(il); chi2 = s2chi(il + 1); t_lo = stime(il); t_hi = stime(il + 1)
      if (chi2 > chi1) then
         find_t_from_chi = t_lo + (t_hi - t_lo) * (chi_in - chi1) / (chi2 - chi1)
      else
         find_t_from_chi = t_lo
      endif
   end function find_t_from_chi

   pure real(4) function find_a_from_t(t_in)
      real(8), intent(in) :: t_in
      real(8) :: a1, a2, t_lo, t_hi
      integer :: il
      il = int(max(1_8, min(istep_max - 1_8, floor(t_in / stime(2), kind=8) + 1_8)))
      t_lo = stime(il); t_hi = stime(il + 1); a1 = s2a(il); a2 = s2a(il + 1)
      find_a_from_t = a1 + (a2 - a1) / (t_hi - t_lo) * (t_in - t_lo)
   end function find_a_from_t

   pure real(4) function find_t_from_a(a_in)
      real(8), intent(in) :: a_in
      real(8) :: a1, a2, t_lo, t_hi
      integer :: il, ir, imid
      il = 1; ir = int(istep_max)
      do while (ir - il > 1)
         imid = (il + ir) / 2
         if (s2a(imid) < a_in) then
            ir = imid
         else
            il = imid
         endif
      enddo
      t_lo = stime(il); t_hi = stime(ir); a1 = s2a(il); a2 = s2a(ir)
      if (a2 < a1) then
         find_t_from_a = t_lo + (t_hi - t_lo) * (a_in - a1) / (a2 - a1)
      else
         find_t_from_a = t_lo
      endif
   end function find_t_from_a
#endif
end
