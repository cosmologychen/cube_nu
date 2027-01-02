! 可变尺寸分布式 FFT（供分层粗网格与全局功率谱复用）。转置布局沿用 pencil_fft.f90。
! R4 用于粗势和功率谱，R8 用于粗密度卷积。
#ifdef IC_PENCIL_R8
module pencil_fft_c_r8
#define FFT_EXECUTE dfftw_execute
#define FFT_PLAN_R2C dfftw_plan_many_dft_r2c
#define FFT_PLAN_C2R dfftw_plan_many_dft_c2r
#define FFT_PLAN_DFT dfftw_plan_many_dft
#define FFT_DESTROY dfftw_destroy_plan
#else
module pencil_fft_c
#define FFT_EXECUTE sfftw_execute
#define FFT_PLAN_R2C sfftw_plan_many_dft_r2c
#define FFT_PLAN_C2R sfftw_plan_many_dft_c2r
#define FFT_PLAN_DFT sfftw_plan_many_dft
#define FFT_DESTROY sfftw_destroy_plan
#endif
  use parameters, only: nn,m1,m2,m3
  use, intrinsic :: iso_c_binding, only: c_float,c_double,c_loc,c_f_pointer
  implicit none
  private
  public :: cxyz,create_penfft_plan,destroy_penfft_plan,pencil_fft_forward,pencil_fft_backward

#ifdef IC_PENCIL_R8
  integer,parameter :: rk=c_double
#else
  integer,parameter :: rk=c_float
#endif
  integer,parameter :: fft_null=0
  integer :: nw_c,nw_global_c,npen_c
  integer(8) :: planx,plany,planz,iplanx,iplany,iplanz
  real(rk),pointer :: rxyz(:,:,:) => null()
  complex(rk),pointer,contiguous :: cxyz(:,:,:) => null()
  complex(rk),allocatable,target :: cxyz_local(:,:,:)
  complex(rk),allocatable :: cyyxz(:,:,:,:)[:,:,:],czzzxy(:,:,:,:,:)[:,:,:]

contains

  subroutine pencil_fft_forward(field)
    real(rk),intent(in) :: field(:,:,:)

    call c2x(field)
    call FFT_EXECUTE(planx)
    call x2y
    call FFT_EXECUTE(plany)
    call y2z
    call FFT_EXECUTE(planz)
    call z2y
    call y2x
    sync all
  end subroutine pencil_fft_forward

  subroutine pencil_fft_backward(field)
    real(rk),intent(out) :: field(:,:,:)

    call x2y
    call y2z
    call FFT_EXECUTE(iplanz)
    call z2y
    call FFT_EXECUTE(iplany)
    call y2x
    call FFT_EXECUTE(iplanx)
    call x2c(field)
    field=field/(real(nw_global_c,rk)**3)
    sync all
  end subroutine pencil_fft_backward

  subroutine c2x(field)
    real(rk),intent(in) :: field(:,:,:)
    integer i1,islab
    complex(rk),allocatable :: ctransfer(:,:,:)[:,:,:]
    complex(rk) recv_block(nw_c/2,nw_c)

    allocate(ctransfer(nw_c/2,nw_c,nn)[nn,nn,*])
    do islab=1,npen_c ! loop over cells in z, extract slabs
      ! 两个相邻实数按原版布局打包成一个复数用于转置
      ctransfer=cmplx(field(1:nw_c:2,:,islab::npen_c),field(2:nw_c:2,:,islab::npen_c),rk)
      sync all
      do i1=1,nn ! loop over parts in x, get slabs from each y node
        recv_block=ctransfer(:,:,m2)[i1,m1,m3]
        cxyz(nw_c*(i1-1)/2+1:nw_c*i1/2,:,islab)=recv_block
      enddo
      sync all
    enddo
    deallocate(ctransfer)
  end subroutine c2x

  subroutine x2y
    integer i1,islab
    complex(rk),allocatable :: ctransfer(:,:,:)[:,:,:]
    complex(rk) recv_block(nw_c,nw_c/2+1)

    allocate(ctransfer(nw_c,nw_c/2+1,nn)[nn,nn,*])
    do islab=1,npen_c ! loop over z
      do i1=1,nn ! loop over squares in x direction
        ctransfer(:,:,i1)=transpose(cxyz(nw_c/2*(i1-1)+1:nw_c/2*i1+1,:,islab))
      enddo
      sync all
      do i1=1,nn
        recv_block=ctransfer(:,:,m1)[i1,m2,m3]
        cyyxz(:,i1,:,islab)=recv_block
      enddo
      sync all
    enddo
    deallocate(ctransfer)
  end subroutine x2y

  subroutine y2z
    integer i1,i2,islab
    complex(rk),allocatable :: ctransfer(:,:,:,:)[:,:,:]
    complex(rk) recv_block(npen_c,npen_c)
    allocate(ctransfer(npen_c,npen_c,nn,nn)[nn,nn,*])

    do islab=1,nw_c/2+1 ! loop over slices in x direction
      do i2=1,nn
      do i1=1,nn
        ctransfer(:,:,i1,i2)=transpose(cyyxz(npen_c*(i1-1)+1:npen_c*i1,i2,islab,:))
      enddo
      enddo
      sync all
      do i2=1,nn
      do i1=1,nn
        recv_block=ctransfer(:,:,m2,m3)[m1,i1,i2]
        czzzxy(:,i1,i2,islab,:)=recv_block
      enddo
      enddo
      sync all
    enddo

    deallocate(ctransfer)
  end subroutine y2z

  subroutine z2y
    integer i1,i2,islab
    complex(rk),allocatable :: ctransfer(:,:,:,:)[:,:,:]
    complex(rk) recv_block(npen_c,npen_c)
    allocate(ctransfer(npen_c,npen_c,nn,nn)[nn,nn,*])
    do islab=1,nw_c/2+1 ! loop over slices in x direction
      do i2=1,nn
      do i1=1,nn
        ctransfer(:,:,i1,i2)=transpose(czzzxy(:,i1,i2,islab,:))
      enddo
      enddo
      sync all
      do i2=1,nn
      do i1=1,nn
        recv_block=ctransfer(:,:,m2,m3)[m1,i1,i2]
        cyyxz(npen_c*(i1-1)+1:npen_c*i1,i2,islab,:)=recv_block
      enddo
      enddo
      sync all
    enddo
    deallocate(ctransfer)

    sync all
  end subroutine z2y

  subroutine y2x
    integer i1,islab
    complex(rk),allocatable :: ctransfer(:,:,:)[:,:,:]
    complex(rk) recv_block(nw_c/2+1,nw_c)
    allocate(ctransfer(nw_c/2+1,nw_c,nn)[nn,nn,*])
    do islab=1,npen_c ! loop over z
      do i1=1,nn ! loop over squares in x direction
        ctransfer(:,:,i1)=transpose(cyyxz(:,i1,:,islab))
      enddo
      sync all
      do i1=1,nn
        recv_block=ctransfer(:,:,m1)[i1,m2,m3]
        cxyz(nw_c/2*(i1-1)+1:nw_c/2*i1+1,:,islab)=recv_block
      enddo
      sync all
    enddo
    deallocate(ctransfer)
  end subroutine y2x

  subroutine x2c(field)
    real(rk),intent(out) :: field(:,:,:)
    integer i1,islab
    real(rk),allocatable :: rtransfer(:,:,:)[:,:,:]
    real(rk) recv_block(nw_c,nw_c)
    allocate(rtransfer(nw_c,nw_c,nn)[nn,nn,*])
    do islab=1,npen_c
      do i1=1,nn
        rtransfer(:,:,i1)=rxyz(nw_c*(i1-1)+1:nw_c*i1,:,islab)
      enddo
      sync all
      do i1=1,nn
        recv_block=rtransfer(:,:,m1)[m2,i1,m3]
        field(:,:,islab+(i1-1)*npen_c)=recv_block
      enddo
      sync all
    enddo
    deallocate(rtransfer)

    sync all
  end subroutine x2c

  subroutine create_penfft_plan(n_loc, forward_only, work)
    integer,intent(in) :: n_loc
    logical,intent(in),optional :: forward_only
    complex(rk),pointer,contiguous,intent(in),optional :: work(:,:,:)
    logical :: need_inverse
    include 'fftw3.f'

    if (mod(n_loc,2)/=0 .or. mod(n_loc,nn)/=0) error stop 'pencil_fft_c: local grid must be even and divisible by nn'
    nw_c=n_loc
    nw_global_c=nw_c*nn
    npen_c=nw_c/nn
    need_inverse=.true.
    if (present(forward_only)) need_inverse=.not.forward_only
    if (present(work)) then
      if (associated(work)) then
        if (any(shape(work)/=[nw_global_c/2+1,nw_c,npen_c])) error stop 'pencil_fft_c: incorrect work shape'
        cxyz=>work
      endif
    endif
    if (.not.associated(cxyz)) then
      allocate(cxyz_local(nw_global_c/2+1,nw_c,npen_c))
      cxyz=>cxyz_local
    endif
    if (need_inverse) call c_f_pointer(c_loc(cxyz),rxyz,[nw_global_c+2,nw_c,npen_c])
    allocate(cyyxz(nw_c,nn,nw_c/2+1,npen_c)[nn,nn,*])
    allocate(czzzxy(npen_c,nn,nn,nw_c/2+1,npen_c)[nn,nn,*])
    call FFT_PLAN_R2C(planx,1,nw_global_c,nw_c*npen_c,cxyz,fft_null,1,nw_global_c+2, &
                      cxyz,fft_null,1,nw_global_c/2+1,FFTW_MEASURE)
    if (need_inverse) call FFT_PLAN_C2R(iplanx,1,nw_global_c,nw_c*npen_c,cxyz,fft_null,1,nw_global_c/2+1, &
                                        cxyz,fft_null,1,nw_global_c+2,FFTW_MEASURE)
    call FFT_PLAN_DFT(plany,1,nw_global_c,(nw_c/2+1)*npen_c,cyyxz,fft_null,1,nw_global_c, &
                      cyyxz,fft_null,1,nw_global_c,FFTW_FORWARD,FFTW_MEASURE)
    if (need_inverse) call FFT_PLAN_DFT(iplany,1,nw_global_c,(nw_c/2+1)*npen_c,cyyxz,fft_null,1,nw_global_c, &
                                        cyyxz,fft_null,1,nw_global_c,FFTW_BACKWARD,FFTW_MEASURE)
    call FFT_PLAN_DFT(planz,1,nw_global_c,(nw_c/2+1)*npen_c,czzzxy,fft_null,1,nw_global_c, &
                      czzzxy,fft_null,1,nw_global_c,FFTW_FORWARD,FFTW_MEASURE)
    if (need_inverse) call FFT_PLAN_DFT(iplanz,1,nw_global_c,(nw_c/2+1)*npen_c,czzzxy,fft_null,1,nw_global_c, &
                                        czzzxy,fft_null,1,nw_global_c,FFTW_BACKWARD,FFTW_MEASURE)
    sync all
  end subroutine create_penfft_plan

  subroutine destroy_penfft_plan
    call FFT_DESTROY(planx)
    call FFT_DESTROY(plany)
    call FFT_DESTROY(planz)
    if (associated(rxyz)) then
      call FFT_DESTROY(iplanx)
      call FFT_DESTROY(iplany)
      call FFT_DESTROY(iplanz)
      nullify(rxyz)
    endif
    deallocate(czzzxy,cyyxz)
    nullify(cxyz)
    if (allocated(cxyz_local)) deallocate(cxyz_local)
  end subroutine destroy_penfft_plan
end module
