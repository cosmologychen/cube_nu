module cubefft
  use, intrinsic :: iso_c_binding
  use parameters, only: nteam, nnest, ngt, nft, nfg, nfg_global, nn, Mass_nu, nt, nc, ndim
  use variables, only: xp_new, vp_new
#ifdef PID
  use variables, only: pid_new
#endif
  implicit none
  private
  public :: create_cubefft_plan, destroy_cubefft_plan, cubefft_views, cubefft_forward, cubefft_inverse, cubefft_borrow_words
  public :: borrow_power_density, borrow_power_fft, borrow_pm1, borrow_drift_views
  include 'fftw3.f03'

  integer, parameter :: first_stage=1
#ifdef CUDA
  integer, parameter :: last_stage=3
#else
  integer, parameter :: last_stage=5
#endif
  integer(c_int), parameter :: grid(first_stage:last_stage)=[integer(c_int) :: int(ngt,c_int),int(nft(2:last_stage),c_int)]
  integer(c_int), parameter :: plan_flags=FFTW_MEASURE
  ! Strides are multiples of 128 bytes relative to the FFTW allocation.
  integer(c_size_t), parameter :: side(first_stage:last_stage)=int(grid,c_size_t)
  integer(c_size_t), parameter :: stage_words(first_stage:last_stage)=2*(side/2+1)*side*side
  integer(c_size_t), parameter :: alignment_words=32
  integer(c_size_t) :: team_stride=0
  integer(c_size_t), parameter :: power_grid_words=(int(nfg,c_size_t)+2)**3
  integer(c_size_t), parameter :: power_fft_words=2*(int(nfg_global,c_size_t)/2+1)*nfg*(nfg/nn)
  integer(c_size_t), parameter :: pm1_words=max((int(nt,c_size_t)+4)**3,ndim*(int(nc,c_size_t)+2)**3)
  integer(c_size_t), parameter :: fixed_words=max(pm1_words, &
    merge(max(power_grid_words,power_fft_words),0_c_size_t,Mass_nu>0))
  type(c_ptr) :: arena=c_null_ptr
  real(c_float), pointer, contiguous :: storage(:)=>null()
  type(c_ptr) :: workspace(nteam)=c_null_ptr
  type(c_ptr) :: forward(nteam,first_stage:last_stage)=c_null_ptr
  type(c_ptr) :: inverse(nteam,first_stage:last_stage)=c_null_ptr

contains

  subroutine create_cubefft_plan
#ifndef macbook
    integer(c_int) status

    status=fftwf_init_threads()
    if (status==0) error stop 'Could not initialize FFTW threads'
    call fftwf_plan_with_nthreads(int(nnest,c_int))
#endif
    if (c_associated(arena)) return
    team_stride=shared_stride(minimum_stride(last_stage),nteam)
    call allocate_cubefft_plan(max(team_stride*nteam,fixed_words))
  end subroutine create_cubefft_plan

  ! Round the FFT footprint up, but round spare capacity down per team.
  function minimum_stride(level) result(stride)
    integer, intent(in) :: level
    integer(c_size_t) stride

    if (level<first_stage .or. level>last_stage) error stop 'Invalid PM level'
    stride=alignment_words*((maxval(stage_words(:level))+alignment_words-1)/alignment_words)
  end function minimum_stride

  pure function shared_stride(required,teams) result(stride)
    integer(c_size_t), intent(in) :: required
    integer, intent(in) :: teams
    integer(c_size_t) stride

    stride=max(required,alignment_words*((fixed_words/teams)/alignment_words))
  end function shared_stride

  subroutine allocate_cubefft_plan(arena_words)
    integer(c_size_t), intent(in) :: arena_words
    integer team, stage, n
    real(c_float), pointer, contiguous :: density(:,:,:)
    complex(c_float_complex), pointer, contiguous :: spectrum(:,:,:)

    arena=fftwf_alloc_real(arena_words)
    if (.not.c_associated(arena)) error stop 'Could not allocate PM and spectrum workspace'
    call c_f_pointer(arena,storage,[arena_words])
    do team=1,nteam
      workspace(team)=c_loc(storage(1+(team-1)*team_stride))
      do stage=first_stage,last_stage
        n=grid(stage)
        call cubefft_views(team,stage,density,spectrum)
        forward(team,stage)=fftwf_plan_dft_r2c_3d(n,n,n,density,spectrum,plan_flags)
        inverse(team,stage)=fftwf_plan_dft_c2r_3d(n,n,n,spectrum,density,plan_flags)
        if (.not.c_associated(forward(team,stage)) .or. .not.c_associated(inverse(team,stage))) &
          error stop 'Could not create local FFT plan'
      enddo
    enddo
  end subroutine allocate_cubefft_plan

  subroutine cubefft_borrow_words(team, required_words, words)
    integer, intent(in) :: team
    integer(c_size_t), intent(in) :: required_words
    real(c_float), pointer, contiguous, intent(out) :: words(:)

    ! This view is only valid while the owning team is outside its FFT phases.
    nullify(words)
    if (team<1 .or. team>nteam) return
    if (.not.c_associated(workspace(team))) return
    if (required_words>team_stride) return
    call c_f_pointer(workspace(team),words,[required_words])
  end subroutine cubefft_borrow_words

  subroutine cubefft_views(team,stage,density,spectrum)
    integer, intent(in) :: team,stage
    real(c_float), pointer, contiguous, intent(out) :: density(:,:,:)
    complex(c_float_complex), pointer, contiguous, intent(out) :: spectrum(:,:,:)
    integer n, half

    if (team<1 .or. team>nteam) error stop 'Invalid FFT team'
    if (stage<first_stage .or. stage>last_stage) error stop 'Invalid FFT stage'
    if (stage_words(stage)>team_stride) error stop 'FFT stage exceeds active team capacity'
    n=grid(stage)
    half=n/2+1
    call c_f_pointer(workspace(team),density,[2*half,n,n])
    call c_f_pointer(workspace(team),spectrum,[half,n,n])
  end subroutine cubefft_views

  subroutine cubefft_forward(team,stage,density,spectrum)
    integer, intent(in) :: team,stage
    real(c_float), pointer, contiguous, intent(in) :: density(:,:,:)
    complex(c_float_complex), pointer, contiguous, intent(in) :: spectrum(:,:,:)

    call fftwf_execute_dft_r2c(forward(team,stage),density,spectrum)
  end subroutine cubefft_forward

  subroutine cubefft_inverse(team,stage,spectrum,density)
    integer, intent(in) :: team,stage
    real(c_float), pointer, contiguous, intent(in) :: density(:,:,:)
    complex(c_float_complex), pointer, contiguous, intent(in) :: spectrum(:,:,:)

    call fftwf_execute_dft_c2r(inverse(team,stage),spectrum,density)
  end subroutine cubefft_inverse

  subroutine destroy_cubefft_plan
    integer team, stage

    do team=1,nteam
      do stage=first_stage,last_stage
        if (c_associated(forward(team,stage))) call fftwf_destroy_plan(forward(team,stage))
        if (c_associated(inverse(team,stage))) call fftwf_destroy_plan(inverse(team,stage))
        forward(team,stage)=c_null_ptr
        inverse(team,stage)=c_null_ptr
      enddo
      workspace(team)=c_null_ptr
    enddo
    call fftwf_free(arena)
    arena=c_null_ptr
    nullify(storage)
    team_stride=0
  end subroutine destroy_cubefft_plan

  ! Drift has exclusive access. Offsets are in real words, sizes in bytes.
  subroutine borrow_drift_views(slots,x_address,v_address,id_address)
    integer(8), intent(in) :: slots
    type(c_ptr), intent(out) :: x_address,v_address,id_address
    integer(c_size_t) x_bytes,v_bytes,v_offset,id_offset,required_words
#ifdef PID
    integer(c_size_t), parameter :: id_bytes=storage_size(pid_new)/8
#else
    integer(c_size_t), parameter :: id_bytes=0
#endif

    x_address=c_null_ptr
    v_address=c_null_ptr
    id_address=c_null_ptr
    if (.not.associated(storage)) return

    x_bytes=3_c_size_t*slots*(storage_size(xp_new)/8)
    v_bytes=3_c_size_t*slots*(storage_size(vp_new)/8)
    v_offset=aligned_words(x_bytes)
    if (id_bytes>0) then
      id_offset=v_offset+aligned_words(v_bytes)
      required_words=id_offset+(slots*id_bytes+3)/4
    else
      required_words=v_offset+(v_bytes+3)/4
    endif
    if (required_words>size(storage,kind=c_size_t)) return

    x_address=arena
    v_address=c_loc(storage(v_offset+1))
    if (id_bytes>0) id_address=c_loc(storage(id_offset+1))
  end subroutine borrow_drift_views

  pure function aligned_words(bytes) result(words)
    integer(c_size_t), intent(in) :: bytes
    integer(c_size_t), parameter :: alignment_bytes=4*alignment_words
    integer(c_size_t) words

    words=alignment_words*((bytes+alignment_bytes-1)/alignment_bytes)
  end function aligned_words

  subroutine borrow_pm1(required_words,words)
    integer(c_size_t), intent(in) :: required_words
    real(c_float), pointer, contiguous, intent(out) :: words(:)

    call borrow_arena_words(required_words,words)
  end subroutine borrow_pm1

  subroutine borrow_power_density(words)
    real(c_float), pointer, contiguous, intent(out) :: words(:)

    call borrow_arena_words(power_grid_words,words)
  end subroutine borrow_power_density

  subroutine borrow_power_fft(transform)
    complex(c_float_complex), pointer, contiguous, intent(out) :: transform(:,:,:)
    real(c_float), pointer, contiguous :: words(:)

    nullify(transform)
    call borrow_arena_words(power_fft_words,words)
    if (associated(words)) call c_f_pointer(c_loc(words(1)),transform,[nfg_global/2+1,nfg,nfg/nn])
  end subroutine borrow_power_fft

  subroutine borrow_arena_words(required_words,words)
    integer(c_size_t), intent(in) :: required_words
    real(c_float), pointer, contiguous, intent(out) :: words(:)

    ! Only phases with exclusive use of the arena can borrow across teams.
    nullify(words)
    if (.not.associated(storage)) return
    if (required_words<=size(storage,kind=c_size_t)) words=>storage(:required_words)
  end subroutine borrow_arena_words
end module cubefft
