!=======================================================================
! pencil_fft —— 通信改为 MPI_ALLTOALLV 的版本
!
! 由现有 pencil_fft.f90 逐行派生：只替换六个转置子程序里
! if (.true.) 分支内部的「逐个伙伴 image 远端 GET」，
! 改为「本地打包 -> 一次 MPI_ALLTOALLV -> 本地拆包」。
!
! 未改动：模块名、子程序名与顺序、数组形状与布局、equivalence、
!         FFTW plan 参数、forward/backward 语句与 sync all 位置、
!         if (.false.) 历史分支、rho1/cyyxz/czzzxy 的 coarray 属性。
!
! 新增：use mpi；init_penfft_mpi（幂等初始化）；pen_rank；
!       create_penfft_plan 里的 mod(nw,nn) 检查。
!
! 编译：必须用 MPI 包装器，coarray 选项保留
!   mpiifort -O3 -fpp -qopenmp -coarray=distributed -mcmodel=large \
!            -I$(MKLROOT)/include/fftw -qmkl ...
!
! 【未验证】只做了索引置换的静态推导与值级等价模拟
! （nn=1/2、nw=2/4/8 上六个转置逐一对比通过），
! 未编译、未运行、未与现有版本数值对拍。合入前必须实测。
!
! 置换关系（R=接收方，S=发送方，(m1,m2,m3) 为 R 自身坐标）：
!   c2x : S=(i1,m1,m3) 的第 m2 个 z 切片 -> R 第 i1 槽
!   x2y : S=(i1,m2,m3) 的第 m1 个 x 段    -> R 第 i1 槽
!   y2z : S=(m1,i1,i2) 的第 (m2,m3) 块    -> R 第 (i1,i2) 槽
!   z2y : S=(m1,i1,i2) 的第 (m2,m3) 块    -> R 第 (i1,i2) 槽
!   y2x : S=(i1,m2,m3) 的第 m1 块         -> R 第 i1 槽
!   x2c : S=(m2,i1,m3) 的第 m1 块         -> R 第 i1 槽
! 注意 c2x 发送侧用 m2、x2c 发送侧用 m1，二者不同。
!=======================================================================
module pencil_fft
  use omp_lib 
  use parameters
  implicit none
  save
  ! 用 mpif.h 而非 use mpi：本机 ifort 2021.5.0 与 MPI 2021.3.0 的
  ! mpi.mod 版本不匹配，而 mpif.h 是纯文本头文件，没有这个问题。
  include 'mpif.h'

  integer(4),parameter :: NULL=0
  integer(8) planx,plany,planz,iplanx,iplany,iplanz
  real        rho1(nw,nw,nw)[nn,nn,*], rho1_copy(nw,nw,nw)
  complex     rho1k(nw/2,nw,nw)
  real        rxyz(nw_global+2  ,nw,npen)
  complex     cxyz(nw_global/2+1,nw,npen)
  !complex     cyyyxz(npen,nn,nn,nw/2+1,npen)
  complex     cyyxz(nw,     nn,nw/2+1,npen)[nn,nn,*]
  complex     czzzxy(npen,nn,nn,nw/2+1,npen)[nn,nn,*]
  !equivalence(cyyyxz,cyyxz,rho1,rho1k)
  !equivalence(cyyyxz,cyyxz)
  equivalence(rxyz,cxyz)
  equivalence(rho1_copy,rho1k)

   integer :: mpi_ready=0

  contains

  !----- 幂等的 MPI 初始化：coarray 运行时已 init 过就不再 init -----
  subroutine init_penfft_mpi
     implicit none
     integer :: ierr,commsize
     logical :: flag
     if (mpi_ready/=0) return
     call MPI_INITIALIZED(flag,ierr)
     if (.not.flag) call MPI_INIT(ierr)
     ! 本方案的核心前提：MPI 进程数必须等于 coarray image 数，
     ! 这样 pen_rank 给出的 1..nn**3 才能直接作为 MPI rank 使用。
     call MPI_COMM_SIZE(MPI_COMM_WORLD,commsize,ierr)
     if (commsize/=num_images()) error stop 'pencil_fft: MPI_COMM_WORLD size /= num_images()'
     mpi_ready=1
  end subroutine init_penfft_mpi

  !----- (i,j,k) -> 1-based image 号，与 geometry 的 m1=icx,m2=icy,m3=icz 一致 -----
  ! 形参用 integer(8)，与 parameters.f90 的 m1/m2/m3 以及 i1/i2 同 kind
  integer(8) function pen_rank(i,j,k)
     implicit none
     integer(8),intent(in) :: i,j,k
     integer(8) :: nn8
     nn8=int(nn,8)
     pen_rank=(k-1)*nn8*nn8+(j-1)*nn8+(i-1)+1
  endfunction

  subroutine pencil_fft_forward
    use omp_lib
    implicit none
    save
    !sync all
    call system_clock(ttt1,t_rate)
    call system_clock(tt1,t_rate)
    call c2x
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     c2x',real(tt2-tt1)/t_rate

    call system_clock(tt1,t_rate)    
    call sfftw_execute(planx)
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     xtran',real(tt2-tt1)/t_rate

    call system_clock(tt1,t_rate)
    call x2y
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     x2y',real(tt2-tt1)/t_rate

    call system_clock(tt1,t_rate)
    call sfftw_execute(plany)
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     ytran',real(tt2-tt1)/t_rate

    call system_clock(tt1,t_rate)
    call y2z
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     y2z',real(tt2-tt1)/t_rate

    call system_clock(tt1,t_rate)
    call sfftw_execute(planz)
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     ztran',real(tt2-tt1)/t_rate

    call system_clock(tt1,t_rate)
    call z2y
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     z2y',real(tt2-tt1)/t_rate
    
    call system_clock(tt1,t_rate)
    call y2x
    sync all; call system_clock(tt2,t_rate); if (head) print*,'     y2x',real(tt2-tt1)/t_rate
    sync all
    call system_clock(ttt2,t_rate); if (head) print*,'     pen_forward time',real(ttt2-ttt1)/t_rate
  endsubroutine

  subroutine pencil_fft_backward
    use omp_lib
    implicit none
    save
    sync all
    call x2y
    call y2z
    call sfftw_execute(iplanz)
    call z2y
    call sfftw_execute(iplany)
    call y2x
    call sfftw_execute(iplanx)
    call x2c
    rho1=rho1/nw_global/nw_global/nw_global
    sync all
  endsubroutine

  subroutine c2x
    use omp_lib
    implicit none
    save
    integer :: ierr,C
    integer(8) :: rank_s,rank_r
    integer :: sc(nn**3),sd(nn**3),rc(nn**3),rd(nn**3)
    complex,allocatable :: csol(:,:,:),crecv(:,:,:)
    integer(8) i1,islab

    ! Alltoallv 版：本地打包 -> 一次集合通信 -> 本地拆包
    ! 发送：第 b 个 z 切片 -> image (m2,b,m3)
    ! 接收：自 (a,m1,m3) 取它的第 m2 个 z 切片 -> 我的第 a 槽
    call init_penfft_mpi
    allocate(csol(nw/2,nw,nn),crecv(nw/2,nw,nn))
    C=(nw/2)*nw
    rho1_copy=rho1
    do islab=1,npen ! loop over cells in z, extract slabs
      csol=rho1k(:,:,islab::npen) ! nn slabs of rho1k packed by destination
      sc=0; sd=0; rc=0; rd=0
      do i1=1,nn ! send: my slot i1 goes to image (m2,i1,m3)
        rank_s=pen_rank(m2,i1,m3)
        sc(rank_s)=C
        sd(rank_s)=(i1-1)*C
      enddo
      do i1=1,nn ! recv: from image (i1,m1,m3), its slot m2
        rank_r=pen_rank(i1,m1,m3)
        rc(rank_r)=C
        rd(rank_r)=(i1-1)*C
      enddo
      sync all
      call MPI_ALLTOALLV(csol,sc,sd,MPI_COMPLEX,crecv,rc,rd,MPI_COMPLEX,MPI_COMM_WORLD,ierr)
      do i1=1,nn
        cxyz(nw*(i1-1)/2+1:nw*i1/2,:,islab)=crecv(:,:,i1)
      enddo
      sync all
    enddo
    deallocate(csol,crecv)

  endsubroutine

  subroutine x2y
    use omp_lib
    implicit none
    save
    integer :: ierr,C
    integer(8) :: rank_s,rank_r
    integer :: sc(nn**3),sd(nn**3),rc(nn**3),rd(nn**3)
    complex,allocatable :: csol(:,:,:),crecv(:,:,:)
    integer(8) i1,islab
    
    ! Alltoallv 版：本地打包 -> 一次集合通信 -> 本地拆包
    ! 发送：第 b 个 x 段转置 -> image (b,m2,m3)
    ! 接收：自 (a,m2,m3) 取它的第 m1 段 -> 我的第 a 槽
    call init_penfft_mpi
    allocate(csol(nw,nw/2+1,nn),crecv(nw,nw/2+1,nn))
    C=nw*(nw/2+1)
    do islab=1,npen ! loop over z
      do i1=1,nn ! loop over squares in x direction
        csol(:,:,i1)=transpose(cxyz(nw/2*(i1-1)+1:nw/2*i1+1,:,islab))
      enddo
      sc=0; sd=0; rc=0; rd=0
      do i1=1,nn
        rank_s=pen_rank(i1,m2,m3)
        sc(rank_s)=C
        sd(rank_s)=(i1-1)*C
      enddo
      do i1=1,nn
        rank_r=pen_rank(i1,m2,m3)
        rc(rank_r)=C
        rd(rank_r)=(i1-1)*C
      enddo
      sync all
      call MPI_ALLTOALLV(csol,sc,sd,MPI_COMPLEX,crecv,rc,rd,MPI_COMPLEX,MPI_COMM_WORLD,ierr)
      do i1=1,nn
        cyyxz(:,i1,:,islab)=crecv(:,:,i1)
      enddo
      sync all
    enddo
    deallocate(csol,crecv)

  endsubroutine

  subroutine y2z
    use omp_lib
    implicit none
    save
    integer :: ierr,C
    integer(8) :: rank_s,rank_r
    integer :: sc(nn**3),sd(nn**3),rc(nn**3),rd(nn**3)
    complex,allocatable :: csol(:,:,:,:),crecv(:,:,:,:)
    integer(8) i1,i2,islab
    
    ! Alltoallv 版：本地打包 -> 一次集合通信 -> 本地拆包
    ! 发送：第 (b1,b2) 块 -> image (m1,b1,b2)
    ! 接收：自 (m1,a1,a2) 取它的第 (m2,m3) 块 -> 我的第 (a1,a2) 槽
    call init_penfft_mpi
    allocate(csol(npen,npen,nn,nn),crecv(npen,npen,nn,nn))
    C=npen*npen
    do islab=1,nw/2+1 ! loop over slices in x direction
      do i2=1,nn
      do i1=1,nn
        csol(:,:,i1,i2)=transpose(cyyxz(npen*(i1-1)+1:npen*i1,i2,islab,:))
      enddo
      enddo
      sc=0; sd=0; rc=0; rd=0
      do i2=1,nn
      do i1=1,nn
        rank_s=pen_rank(m1,i1,i2)
        sc(rank_s)=C
        sd(rank_s)=((i2-1)*nn+(i1-1))*C
      enddo
      enddo
      do i2=1,nn
      do i1=1,nn
        rank_r=pen_rank(m1,i1,i2)
        rc(rank_r)=C
        rd(rank_r)=((i2-1)*nn+(i1-1))*C
      enddo
      enddo
      sync all
      call MPI_ALLTOALLV(csol,sc,sd,MPI_COMPLEX,crecv,rc,rd,MPI_COMPLEX,MPI_COMM_WORLD,ierr)
      do i2=1,nn
      do i1=1,nn
        czzzxy(:,i1,i2,islab,:)=crecv(:,:,i1,i2)
      enddo
      enddo
      sync all
    enddo
    deallocate(csol,crecv)
  endsubroutine

  subroutine z2y
    implicit none
    save
    integer :: ierr,C
    integer(8) :: rank_s,rank_r
    integer :: sc(nn**3),sd(nn**3),rc(nn**3),rd(nn**3)
    complex,allocatable :: csol(:,:,:,:),crecv(:,:,:,:)
    integer(8) i1,i2,islab
    ! Alltoallv 版：本地打包 -> 一次集合通信 -> 本地拆包
    ! 发送：第 (b1,b2) 块 -> image (m1,b1,b2)
    ! 接收：自 (m1,a1,a2) 取它的第 (m2,m3) 块 -> 我的第 (a1,a2) 槽
    call init_penfft_mpi
    allocate(csol(npen,npen,nn,nn),crecv(npen,npen,nn,nn))
    C=npen*npen
    do islab=1,nw/2+1 ! loop over slices in x direction
      do i2=1,nn
      do i1=1,nn
        csol(:,:,i1,i2)=transpose(czzzxy(:,i1,i2,islab,:))
      enddo
      enddo
      sc=0; sd=0; rc=0; rd=0
      do i2=1,nn
      do i1=1,nn
        rank_s=pen_rank(m1,i1,i2)
        sc(rank_s)=C
        sd(rank_s)=((i2-1)*nn+(i1-1))*C
      enddo
      enddo
      do i2=1,nn
      do i1=1,nn
        rank_r=pen_rank(m1,i1,i2)
        rc(rank_r)=C
        rd(rank_r)=((i2-1)*nn+(i1-1))*C
      enddo
      enddo
      sync all
      call MPI_ALLTOALLV(csol,sc,sd,MPI_COMPLEX,crecv,rc,rd,MPI_COMPLEX,MPI_COMM_WORLD,ierr)
      do i2=1,nn
      do i1=1,nn
        cyyxz(npen*(i1-1)+1:npen*i1,i2,islab,:)=crecv(:,:,i1,i2)
      enddo
      enddo
      sync all
    enddo
    deallocate(csol,crecv)

    sync all
  endsubroutine

  subroutine y2x
    implicit none
    save
    integer :: ierr,C
    integer(8) :: rank_s,rank_r
    integer :: sc(nn**3),sd(nn**3),rc(nn**3),rd(nn**3)
    complex,allocatable :: csol(:,:,:),crecv(:,:,:)
    integer(8) i1,islab
    ! Alltoallv 版：本地打包 -> 一次集合通信 -> 本地拆包
    ! 发送：第 b 块 -> image (b,m2,m3)
    ! 接收：自 (a,m2,m3) 取它的第 m1 块 -> 我的第 a 槽
    call init_penfft_mpi
    allocate(csol(nw/2+1,nw,nn),crecv(nw/2+1,nw,nn))
    C=(nw/2+1)*nw
    do islab=1,npen ! loop over z
      do i1=1,nn ! loop over squares in x direction
        csol(:,:,i1)=transpose(cyyxz(:,i1,:,islab))
      enddo
      sc=0; sd=0; rc=0; rd=0
      do i1=1,nn
        rank_s=pen_rank(i1,m2,m3)
        sc(rank_s)=C
        sd(rank_s)=(i1-1)*C
      enddo
      do i1=1,nn
        rank_r=pen_rank(i1,m2,m3)
        rc(rank_r)=C
        rd(rank_r)=(i1-1)*C
      enddo
      sync all
      call MPI_ALLTOALLV(csol,sc,sd,MPI_COMPLEX,crecv,rc,rd,MPI_COMPLEX,MPI_COMM_WORLD,ierr)
      do i1=1,nn
        cxyz(nw/2*(i1-1)+1:nw/2*i1+1,:,islab)=crecv(:,:,i1)
      enddo
      sync all
    enddo
    deallocate(csol,crecv)

  endsubroutine

  subroutine x2c
    implicit none
    save
    integer :: ierr,C
    integer(8) :: rank_s,rank_r
    integer :: sc(nn**3),sd(nn**3),rc(nn**3),rd(nn**3)
    real,allocatable :: rsol(:,:,:),rrecv(:,:,:)
    integer(8) i1,islab
    ! Alltoallv 版：本地打包 -> 一次集合通信 -> 本地拆包
    ! 发送：第 b 块 -> image (b,m1,m3)
    ! 接收：自 (m2,a,m3) 取它的第 m1 块 -> 我的第 a 槽
    ! 注意：发送侧用 m1，与 c2x 的 m2 不同，不要照搬
    call init_penfft_mpi
    allocate(rsol(nw,nw,nn),rrecv(nw,nw,nn))
    C=nw*nw
    do islab=1,npen
      do i1=1,nn
        rsol(:,:,i1)=rxyz(nw*(i1-1)+1:nw*i1,:,islab)
      enddo
      sc=0; sd=0; rc=0; rd=0
      do i1=1,nn
        rank_s=pen_rank(i1,m1,m3)
        sc(rank_s)=C
        sd(rank_s)=(i1-1)*C
      enddo
      do i1=1,nn
        rank_r=pen_rank(m2,i1,m3)
        rc(rank_r)=C
        rd(rank_r)=(i1-1)*C
      enddo
      sync all
      call MPI_ALLTOALLV(rsol,sc,sd,MPI_REAL,rrecv,rc,rd,MPI_REAL,MPI_COMM_WORLD,ierr)
      do i1=1,nn
        rho1(:,:,islab+(i1-1)*npen)=rrecv(:,:,i1)
      enddo
      sync all
    enddo
    deallocate(rsol,rrecv)

    sync all
  endsubroutine

  subroutine create_penfft_plan
    implicit none
    save
    include 'fftw3.f'
     if (mod(nw,int(nn,8))/=0) error stop 'pencil_fft: nw must be divisible by nn'
     call init_penfft_mpi
    call sfftw_plan_many_dft_r2c(planx,1,nw*nn,nw*npen,cxyz,NULL,1,nw*nn+2,cxyz,NULL,1,nw*nn/2+1,FFTW_MEASURE)
    call sfftw_plan_many_dft_c2r(iplanx,1,nw*nn,nw*npen,cxyz,NULL,1,nw*nn/2+1,cxyz,NULL,1,nw*nn+2,FFTW_MEASURE)
    call sfftw_plan_many_dft(plany,1,nw*nn,(nw/2+1)*npen,cyyxz,NULL,1,nw*nn,cyyxz,NULL,1,nw*nn,FFTW_FORWARD,FFTW_MEASURE)
    call sfftw_plan_many_dft(iplany,1,nw*nn,(nw/2+1)*npen,cyyxz,NULL,1,nw*nn,cyyxz,NULL,1,nw*nn,FFTW_BACKWARD,FFTW_MEASURE)
    call sfftw_plan_many_dft(planz,1,nw*nn,(nw/2+1)*npen,czzzxy,NULL,1,nw*nn,czzzxy,NULL,1,nw*nn,FFTW_FORWARD,FFTW_MEASURE)
    call sfftw_plan_many_dft(iplanz,1,nw*nn,(nw/2+1)*npen,czzzxy,NULL,1,nw*nn,czzzxy,NULL,1,nw*nn,FFTW_BACKWARD,FFTW_MEASURE)
    sync all
  endsubroutine

  subroutine destroy_penfft_plan
    implicit none
    save
    include 'fftw3.f'
    call sfftw_destroy_plan(planx)
    call sfftw_destroy_plan(iplanx)
    call sfftw_destroy_plan(plany)
    call sfftw_destroy_plan(iplany)
    call sfftw_destroy_plan(planz)
    call sfftw_destroy_plan(iplanz)
    sync all
  endsubroutine
endmodule
