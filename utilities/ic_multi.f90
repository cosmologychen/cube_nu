!! CUBE Multi-level Initial Conditions Generator (I4 + ZIPX + PID)
!! Single-file integration of D_tile_i_all production operators into utilities/ic.f90
!!
!! Compile-time options (compatible with utilities/Makefile & utilities/ic.f90):
!!   Required mainline flags : -DPID -DZIPX
!!   Default in this file    : USE_PKIC and READ_NOISE enabled (mirrors utilities/ic.f90:1-11)
!!   Disable default noise   : -DNO_READ_NOISE (auto-seed -> seed -> random_number -> noise -> Box-Muller)
!!   Seed replay             : -DREAD_SEED     (reads seed, runs random_number -> noise -> Box-Muller;
!!                                              suppresses default READ_NOISE; explicit -DREAD_SEED -DREAD_NOISE rejected)
!!   Uniform noise replay    : -DREAD_NOISE    (reads pre-Box-Muller [0,1) R4 noise_<img >.bin, streams Box-Muller)
!!   Spectrum length override: -DIC_MULTI_NK=800 (defaults to npbin from parameters.f90)
!!   Tiling overrides        : -DIC_MULTI_S=2 -DIC_MULTI_NB=... -DIC_MULTI_NBC=... -DIC_MULTI_NBCB=2
!!   Lightcone IC (disabled by default):
!!     -DIC_LIGHTCONE                 : Enable lightcone growth scaling, per-cell vfactor, and a_grid output
!!     -DIC_LC_OBSERVER_X/Y/Z         : Optional observer coordinates in Mpc/h (default box/2)
!!     -DIC_LC_AGRID_N                : Optional per-image a_grid resolution per axis (default ng, decoupled from ng)

#ifdef READ_SEED
#define IC_MULTI_HAS_EXPLICIT_READ_SEED
#endif
#ifdef READ_NOISE
#define IC_MULTI_HAS_EXPLICIT_READ_NOISE
#endif
#ifdef NO_READ_NOISE
#define IC_MULTI_HAS_NO_READ_NOISE
#endif
#ifdef NO_USE_PKIC
#define IC_MULTI_HAS_NO_USE_PKIC
#endif

#ifndef USE_PKIC
#ifndef NO_USE_PKIC
#define USE_PKIC
#endif
#endif

#ifndef READ_NOISE
#if !defined(NO_READ_NOISE) && !defined(READ_SEED)
#define READ_NOISE
#endif
#endif

#ifndef IC_MULTI_S
#define IC_MULTI_S 2
#endif

#ifndef IC_MULTI_NBCB
#define IC_MULTI_NBCB 2
#endif

#ifndef IC_MULTI_NK
#define IC_MULTI_NK npbin
#endif

program initial_conditions
   use omp_lib
   use, intrinsic :: iso_c_binding
   use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real32, real64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use parameters, only: opath, nupath, izipx, izipv, izipi, nn, ncore, box, ng, &
                         ratio_cs, nnt, np_nc, nic, ngic, body_centered_cubic, &
                         nc, nt, ng_global, nc_global, ncb, vbuf, pi, s8, h0, &
                         m_nu, Mass_nu, omega_nu, omega_m, omega_l, &
#ifdef ZIPX
                         x_resolution, &
#endif
#ifdef IC_LIGHTCONE
                         istep_max, &
#endif
                         image, rank, icx, icy, icz, head, z_checkpoint, &
                         t1, t2, ttt1, ttt2, t_rate, calculate_PK, npbin, &
                         sim_header, sim, print_header, geometry, image2str, &
                         output_dir, output_suffix, output_name
   implicit none

   include 'fftw3.f03'

   ! Compile-time macro flags captured for clean runtime rejection of invalid combinations
#ifdef IC_MULTI_HAS_EXPLICIT_READ_SEED
   logical, parameter :: flag_explicit_read_seed = .true.
#else
   logical, parameter :: flag_explicit_read_seed = .false.
#endif
#ifdef IC_MULTI_HAS_EXPLICIT_READ_NOISE
   logical, parameter :: flag_explicit_read_noise = .true.
#else
   logical, parameter :: flag_explicit_read_noise = .false.
#endif
#ifdef IC_MULTI_HAS_NO_READ_NOISE
   logical, parameter :: flag_no_read_noise = .true.
#else
   logical, parameter :: flag_no_read_noise = .false.
#endif
#ifdef IC_MULTI_HAS_NO_USE_PKIC
   logical, parameter :: flag_no_use_pkic = .true.
#else
   logical, parameter :: flag_no_use_pkic = .false.
#endif

   type :: b_workspace
      integer :: n = 0
      integer(8) :: forward = 0, backward = 0
      real(real32), pointer :: rho(:, :, :) => null()
      complex(real32), pointer :: ft(:, :, :) => null()
      complex(real32), allocatable :: green(:, :, :, :)
   end type b_workspace

   type :: noise_ring_buffer
      integer :: ring_depth = 0
      integer :: x_start = 0, x_end = 0
      integer :: y_start = 0, y_end = 0
      integer :: z_cached_min = 999999
      integer :: z_cached_max = -999999
      real(real32), allocatable :: ring(:, :, :)
   end type noise_ring_buffer

   ! Hierarchical geometry & tiling parameters (derived from mainline parameters + compile macros)
   integer, parameter :: s = IC_MULTI_S
   integer, parameter :: nbcb = IC_MULTI_NBCB
   integer, parameter :: nk = int(IC_MULTI_NK)
   integer, parameter :: n_buffer = 1
   real(real64), parameter :: pi_64 = pi
   real(real32), parameter :: pi_32 = real(pi, kind=real32)
#ifdef IC_LIGHTCONE
   real(real64), parameter :: grid2phys = real(box, real64) / real(ng_global, real64)
#ifdef IC_LC_OBSERVER_X
   real(real64), parameter :: observer_x = real(IC_LC_OBSERVER_X, real64)
#else
   real(real64), parameter :: observer_x = real(box, real64) / 2.0_real64
#endif
#ifdef IC_LC_OBSERVER_Y
   real(real64), parameter :: observer_y = real(IC_LC_OBSERVER_Y, real64)
#else
   real(real64), parameter :: observer_y = real(box, real64) / 2.0_real64
#endif
#ifdef IC_LC_OBSERVER_Z
   real(real64), parameter :: observer_z = real(IC_LC_OBSERVER_Z, real64)
#else
   real(real64), parameter :: observer_z = real(box, real64) / 2.0_real64
#endif
   integer :: n_agrid_local = 0, n_agrid_global = 0
   real(real64) :: dx_agrid = 0.0_real64
   real(real64) :: a_checkpoint_lc = 0.0_real64, t_checkpoint_lc = 0.0_real64
#endif

   integer :: nb, nbc
   integer :: N_f, ncic, np
   integer :: block_c, block_f, buffer_c, buffer_f
   integer :: ns, ns_c, n_fft_f, n_fft_c, np_block
   integer :: nn_i, nnt_i, nt_i, ncb_i, nc_i, nc_global_i
   integer :: np_nc_i, ng_local, np_local, npt_i, npb_i
   integer :: nb_local, blocks_per_tile
   real(real64) :: dx_f, dx_c

   ! Fixed I4 displacement cache (2^-24 IC fine cell = 2^-27 coarse cell for nic=2, ratio_cs=4)
   integer(int32), allocatable, save :: I_all_i4(:, :, :, :)[:]
   integer(int32), save :: team_max_i(3)[*]
   real(real64), save :: step_coarse = 2.0_real64**(-27)
   real(real64), save :: scale_to_i4 = 2.0_real64**27

   ! Frequency-domain RKF kernels & B FFT workspaces (decoupled global vs local lifetimes)
   complex(real64), allocatable, save :: w_cg(:, :, :)
   complex(real64), allocatable, save :: w_cs(:, :, :)
   complex(real64), allocatable, save :: w_ssp(:, :, :)
   type(b_workspace), save :: coarse_fft
   type(b_workspace), save :: fine_fft
   type(b_workspace), save :: local_coarse_fft

   real(real32), parameter :: diff_x(2, 2, 2) = reshape([-0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5], [2, 2, 2])
   real(real32), save :: diff_y(2, 2, 2)
   real(real32), save :: diff_z(2, 2, 2)
   logical, save :: diff_initialized = .false.

   ! Main program local variables
   real(real64), allocatable :: pk_table(:, :)
   real(real64), allocatable :: noise_c(:, :, :)
   real(real64), allocatable :: base(:, :, :)
   real(real32), allocatable :: density_c(:, :, :)
   real(real32), allocatable :: coarse_pot(:, :, :)
#ifdef IC_LIGHTCONE
   real(real64), allocatable :: stime(:), s2a(:), s2chi(:)
#endif
   integer :: my_rank, rx, ry, rz, rank_block_start(3), istat, cmdstat, u_z

   call system_clock(ttt1, t_rate)
   call validate_build_macros()
   call omp_set_num_threads(ncore)
   call geometry

   if (head .or. image == nn**3) print *, this_image(), '/', num_images()

   call validate_runtime_config()

   if (head) then
      call execute_command_line('mkdir -p "' // trim(opath) // '"', exitstat=istat, cmdstat=cmdstat)
      if (cmdstat /= 0 .or. istat /= 0) error stop 'ic_multi: failed to create opath root directory'
   end if
   sync all
   call execute_command_line('mkdir -p "' // trim(opath) // 'image' // image2str(image) // '"', &
                             exitstat=istat, cmdstat=cmdstat)
   if (cmdstat /= 0 .or. istat /= 0) error stop 'ic_multi: failed to create output image directory'
   sync all

   sim%cur_checkpoint = 1
   open(newunit=u_z, file='./z_checkpoint.txt', status='old', action='read', iostat=istat)
   if (istat /= 0) error stop 'ic_multi: cannot open ./z_checkpoint.txt'
   read(u_z, fmt='(f8.4)', iostat=istat) z_checkpoint(sim%cur_checkpoint)
   close(u_z)
   if (istat /= 0) error stop 'ic_multi: failed to read ./z_checkpoint.txt'
   if (.not. ieee_is_finite(z_checkpoint(sim%cur_checkpoint)) .or. z_checkpoint(sim%cur_checkpoint) < 0.0) then
      error stop 'ic_multi: invalid z_checkpoint value'
   end if
#ifdef IC_LIGHTCONE
   sim%z_i = z_checkpoint(sim%cur_checkpoint)
   sim%a = 1. / (1 + sim%z_i)
#endif

   if (head) then
      print *, ''
      print *, 'CUBE Multi-level IC run on', int(nn**3, 2), ' images x', int(ncore, 1), 'cores'
      print *, 'IC resolution: ngic =', int(ngic * nn, 2)
      print *, 'CUBE resolution: ng =', int(ng * nn, 2)
      print *, 'at redshift =', z_checkpoint(sim%cur_checkpoint)
      print *, 'To generate npglobal =', int(np_nc * ng / ratio_cs * nn, 2), '^3'
      print *, 'Box size', box
      print *, 'Tiling: s=', s, ' nb=', nb, ' nbc=', nbc, ' nbcb=', nbcb, ' nnt=', nnt_i
      print *, 'Displacement cache: I4 (step =', step_coarse, 'coarse cells), ZIPX + PID'
#ifdef IC_LIGHTCONE
      print *, 'Lightcone IC: enabled (observer =', observer_x, observer_y, observer_z, 'Mpc/h)'
#endif
      print *, 'output: ', opath
      print *, '-----------------------------------------'
   end if

   call preflight_io_checks()
   sync all

#ifdef IC_LIGHTCONE
   allocate(stime(istep_max), s2a(istep_max), s2chi(istep_max))
   call read_lightcone_history(stime, s2a, s2chi)
#endif

   istat = 0
   call sfftw_init_threads(istat)
   if (head) print *, '   sfftw_init_threads status', istat
   call sfftw_plan_with_nthreads(ncore)

   allocate(pk_table(2, nk))
   call read_spectrum_table(pk_table)

   ! ---------------------------------------------------------------------------
   ! 1. Noise / seed stage & streaming 8-subcell reduction -> noise_c (ncic^3)
   ! ---------------------------------------------------------------------------
   allocate(noise_c(0:ncic-1, 0:ncic-1, 0:ncic-1))
   call prepare_coarse_noise(noise_c)
   if (.not. all(ieee_is_finite(noise_c))) error stop 'ic_multi: nonfinite noise_c'

#ifdef IC_LIGHTCONE
   call validate_lightcone_coverage(stime, s2a, s2chi)
#endif

   ! ---------------------------------------------------------------------------
   ! 2. Global coarse RKF + global coarse B solver (decoupled lifetime)
   ! ---------------------------------------------------------------------------
   allocate(base(0:ncic-1, 0:ncic-1, 0:ncic-1))
   allocate(density_c(1:ncic, 1:ncic, 1:ncic))
   allocate(coarse_pot(1:ncic, 1:ncic, 1:ncic))

   if (this_image() == 1) then
      call init_global_rkf_kernel(pk_table)
      call k_s_cg(noise_c, base)
      call release_global_rkf_kernel()
      density_c = real(base, kind=real32)
#ifdef IC_LIGHTCONE
      call apply_lightcone_to_coarse_density(density_c, stime, s2a, s2chi)
#endif
      call init_global_coarse_b_solver()
      call solve_global_coarse_pot(density_c, coarse_pot)
      call release_global_coarse_b_solver()
   end if

   call co_broadcast(base, source_image=1)
   call co_broadcast(density_c, source_image=1)
   call co_broadcast(coarse_pot, source_image=1)
   if (.not. all(ieee_is_finite(base))) error stop 'ic_multi: nonfinite coarse base'
#ifdef IC_LIGHTCONE
   if (.not. all(ieee_is_finite(density_c))) error stop 'ic_multi: nonfinite coarse density'
#endif
   if (.not. all(ieee_is_finite(coarse_pot))) error stop 'ic_multi: nonfinite coarse_pot'

   ! ---------------------------------------------------------------------------
   ! 3. I4 displacement cache + two-pass tile RKF/B solver
   ! ---------------------------------------------------------------------------
   my_rank = this_image() - 1
   rx = mod(my_rank, nn_i)
   ry = mod(my_rank / nn_i, nn_i)
   rz = my_rank / (nn_i * nn_i)
   rank_block_start = [rx, ry, rz] * nb_local

   call init_i_all_i4()
   call init_local_rkf_kernels(pk_table)
   call init_local_block_b_solvers()

#ifdef IC_LIGHTCONE
   call execute_tile_twopass(noise_c, base, density_c, coarse_pot, rx, ry, rank_block_start, stime, s2a, s2chi)
#else
   call execute_tile_twopass(noise_c, base, density_c, coarse_pot, rx, ry, rank_block_start)
#endif

   call release_local_block_b_solvers()
   call release_local_rkf_kernels()
   deallocate(noise_c, base, density_c, coarse_pot, pk_table)
   sync all

   ! ---------------------------------------------------------------------------
   ! 4. Original CUBE ZIPX + PID + R4 velocity particle packing (five-piece ABI)
   ! ---------------------------------------------------------------------------
#ifdef IC_LIGHTCONE
   call execute_particle_packing(rx, ry, rz, stime, s2a, s2chi)
   deallocate(stime, s2a, s2chi)
#else
   call execute_particle_packing(rx, ry, rz)
#endif

   call release_i_all_i4()
   sync all

   call system_clock(ttt2, t_rate)
   if (head) print *, 'total elapsed time =', real(ttt2 - ttt1) / t_rate, 'secs'
   if (head) print *, 'initial condition done'

contains

   subroutine validate_build_macros()
#ifndef ZIPX
      error stop 'ic_multi: requires -DZIPX'
#endif
#ifndef PID
      error stop 'ic_multi: requires -DPID'
#endif
#ifdef READ_K_HALF
      error stop 'ic_multi: -DREAD_K_HALF is unsupported'
#endif
#ifdef WRITE_K_HALF
      error stop 'ic_multi: -DWRITE_K_HALF is unsupported'
#endif
#ifdef macbook
      error stop 'ic_multi: -Dmacbook is unsupported'
#endif
      if (flag_no_use_pkic) error stop 'ic_multi: non-USE_PKIC transfer function mode is unsupported'
      if (flag_explicit_read_seed .and. flag_explicit_read_noise) then
         error stop 'ic_multi: dual input READ_SEED + READ_NOISE is forbidden'
      end if
      if (flag_no_read_noise .and. flag_explicit_read_noise) then
         error stop 'ic_multi: conflicting NO_READ_NOISE and READ_NOISE'
      end if
   end subroutine validate_build_macros

   subroutine validate_runtime_config()
      integer(int64) :: nf64

      if (num_images() /= nn**3) error stop 'ic_multi: num_images() /= nn**3'
      if (body_centered_cubic) error stop 'ic_multi: body_centered_cubic is unsupported'
      if (izipx /= 2) error stop 'ic_multi: requires izipx == 2'
      if (izipv /= 2) error stop 'ic_multi: requires izipv == 2'
      if (izipi /= 8) error stop 'ic_multi: requires izipi == 8'
      if (nic /= 2) error stop 'ic_multi: only nic == 2 is verified/supported'
      if (ratio_cs /= 4 .or. np_nc /= 4) error stop 'ic_multi: only ratio_cs == 4 and np_nc == 4 are verified/supported'
      if (ncb < 0) error stop 'ic_multi: ncb must be nonnegative'
      if (s /= 2) error stop 'ic_multi: only s == 2 is verified/supported'
      if (ng <= 0 .or. nn <= 0 .or. nnt <= 0 .or. ncore <= 0 .or. box <= 0.0) then
         error stop 'ic_multi: invalid nonpositive configuration parameter'
      end if
      if (omega_m <= 0.0) error stop 'ic_multi: invalid omega_m'
      if (mod(ng, int(ratio_cs, int64) * int(nnt, int64)) /= 0) then
         error stop 'ic_multi: ng must be divisible by ratio_cs * nnt'
      end if
      if (mod(ngic, 2) /= 0) error stop 'ic_multi: ngic must be even'
      if (nk < 2) error stop 'ic_multi: nk must be >= 2'

      nn_i = nn
      nnt_i = nnt
      nt_i = int(nt)
      ncb_i = int(ncb)
      nc_i = int(nc)
      nc_global_i = int(nc_global)
      np_nc_i = int(np_nc)
      ng_local = int(ng)
      np_local = ng_local * np_nc_i / ratio_cs
      npt_i = nt_i * np_nc_i
      if (npt_i /= np_local / nnt_i) error stop 'ic_multi: geometry mismatch npt /= np_local / nnt'
      npb_i = n_buffer * np_nc_i

      nf64 = int(ng_global, int64) * int(nic, int64)
      if (nf64 > int(huge(0), int64)) error stop 'ic_multi: N_f exceeds default integer range'
      N_f = int(nf64)
      if (mod(N_f, s) /= 0) error stop 'ic_multi: N_f must be divisible by s'
      ncic = N_f / s
      np = int(ng_global) * np_nc_i / ratio_cs

#if defined(IC_MULTI_NB) && defined(IC_MULTI_NBC)
      nb = IC_MULTI_NB
      nbc = IC_MULTI_NBC
      if (nb <= 0 .or. nbc <= 0 .or. nb * nbc /= ncic) then
         error stop 'ic_multi: IC_MULTI_NB * IC_MULTI_NBC must equal ncic'
      end if
#elif defined(IC_MULTI_NBC)
      nbc = IC_MULTI_NBC
      if (nbc <= 0 .or. mod(ncic, nbc) /= 0) error stop 'ic_multi: IC_MULTI_NBC must divide ncic'
      nb = ncic / nbc
#elif defined(IC_MULTI_NB)
      nb = IC_MULTI_NB
      if (nb <= 0 .or. mod(ncic, nb) /= 0) error stop 'ic_multi: IC_MULTI_NB must divide ncic'
      nbc = ncic / nb
#else
      nb = nn_i * nnt_i
      if (mod(ncic, nb) /= 0) error stop 'ic_multi: default nb (=nn*nnt) must divide ncic'
      nbc = ncic / nb
#endif

      if (nb <= 0 .or. nbc <= 0) error stop 'ic_multi: invalid nb or nbc'
      if (mod(nb, nn_i) /= 0) error stop 'ic_multi: nb must be divisible by nn'
      if (mod(nbc, 2) /= 0) error stop 'ic_multi: nbc must be even'
      if (nbcb < 1 .or. nbcb > nbc / 2) error stop 'ic_multi: nbcb out of valid range [1, nbc/2]'
      nb_local = nb / nn_i
      if (mod(nb_local, nnt_i) /= 0) error stop 'ic_multi: nb_local must be divisible by nnt'
      blocks_per_tile = nb_local / nnt_i

      block_c = nbc
      block_f = s * nbc
      buffer_c = nbcb
      buffer_f = s * nbcb
      ns = block_f + 2 * buffer_f
      ns_c = block_c + 2 * buffer_c
      n_fft_f = 2 * (block_f + buffer_f)
      n_fft_c = 2 * (block_c + buffer_c)
      if (max(ncic, n_fft_f, n_fft_c) > 1290) error stop 'ic_multi: B FFT volume exceeds int32 range'

      if (mod(block_f, ratio_cs * nic / np_nc_i) /= 0) error stop 'ic_multi: invalid np_block divisibility'
      np_block = block_f / (ratio_cs * nic / np_nc_i)
      dx_f = real(box, real64) / real(N_f, real64)
      dx_c = real(box, real64) / real(ncic, real64)

      step_coarse = (2.0_real64**(-24)) / real(nic * ratio_cs, real64)
      scale_to_i4 = 1.0_real64 / step_coarse

#ifdef IC_LIGHTCONE
      if (istep_max < 2_int64 .or. istep_max > int(huge(0), int64)) then
         error stop 'ic_multi: invalid istep_max for IC_LIGHTCONE'
      end if
      if (ncic /= ng_global) error stop 'ic_multi: IC_LIGHTCONE requires ncic == ng_global'
      if (.not. ieee_is_finite(observer_x) .or. .not. ieee_is_finite(observer_y) .or. &
          .not. ieee_is_finite(observer_z)) then
         error stop 'ic_multi: nonfinite lightcone observer coordinate'
      end if
#ifdef IC_LC_AGRID_N
      n_agrid_local = IC_LC_AGRID_N
#else
      n_agrid_local = ng_local
#endif
      if (n_agrid_local <= 0) error stop 'ic_multi: invalid IC_LC_AGRID_N (must be > 0)'
      if (int(nn_i, int64) * int(n_agrid_local, int64) > int(huge(0), int64)) then
         error stop 'ic_multi: global a_grid dimension exceeds int32 range'
      end if
      n_agrid_global = nn_i * n_agrid_local
      dx_agrid = real(box, real64) / real(n_agrid_global, real64)
#endif
   end subroutine validate_runtime_config

   subroutine preflight_io_checks()
      integer(int64) :: fsize, expected_svz, expected_svr
      logical :: exists

      inquire(file=output_name('xp'), exist=exists)
      if (exists) error stop 'ic_multi: output xp file already exists (no-overwrite check)'
      inquire(file=output_name('vp'), exist=exists)
      if (exists) error stop 'ic_multi: output vp file already exists (no-overwrite check)'
      inquire(file=output_name('np'), exist=exists)
      if (exists) error stop 'ic_multi: output np file already exists (no-overwrite check)'
      inquire(file=output_name('id'), exist=exists)
      if (exists) error stop 'ic_multi: output id file already exists (no-overwrite check)'
      inquire(file=output_name('info'), exist=exists)
      if (exists) error stop 'ic_multi: output info file already exists (no-overwrite check)'
#ifdef IC_LIGHTCONE
      inquire(file=output_name('a_grid'), exist=exists)
      if (exists) error stop 'ic_multi: output a_grid file already exists (no-overwrite check)'
      inquire(file=nupath//'s_a_tau_H.txt', exist=exists)
      if (.not. exists) error stop 'ic_multi: missing lightcone expansion history s_a_tau_H.txt'
#endif

      expected_svz = 500_int64 * 2_int64 * 4_int64
      expected_svr = 100_int64 * 2_int64 * 4_int64
      inquire(file='./velocity_conversion/sigmav_z.bin', exist=exists, size=fsize)
      if (.not. exists .or. fsize /= expected_svz) then
         error stop 'ic_multi: missing or invalid ./velocity_conversion/sigmav_z.bin'
      end if
      inquire(file='./velocity_conversion/sigmav_r.bin', exist=exists, size=fsize)
      if (.not. exists .or. fsize /= expected_svr) then
         error stop 'ic_multi: missing or invalid ./velocity_conversion/sigmav_r.bin'
      end if
   end subroutine preflight_io_checks

   subroutine read_spectrum_table(pk_tab)
      real(real64), intent(out) :: pk_tab(2, nk)
      integer :: u, ios

      if (head) print *, '    read Pk_ic from ' // nupath // 'IC/Pcb_ic.txt (nk =', nk, ')'
      open(newunit=u, file=nupath//'IC/Pcb_ic.txt', status='old', action='read', form='formatted', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot open Pcb_ic.txt'
      read(u, *, iostat=ios) pk_tab
      if (ios /= 0) error stop 'ic_multi: failed to read Pcb_ic.txt (check nk vs file length)'
      close(u)

      if (.not. all(ieee_is_finite(pk_tab))) error stop 'ic_multi: Pcb_ic.txt contains nonfinite values'
      if (any(pk_tab <= 0.0_real64)) error stop 'ic_multi: Pcb_ic.txt must satisfy k > 0 and P > 0'
      if (any(pk_tab(1, 2:nk) <= pk_tab(1, 1:nk-1))) error stop 'ic_multi: Pcb_ic.txt k must be strictly increasing'
   end subroutine read_spectrum_table

   pure function image_noise_path(img_id) result(fpath)
      integer, intent(in) :: img_id
      character(:), allocatable :: fpath
      character(:), allocatable :: s_img
      s_img = image2str(int(img_id, int64))
      fpath = opath // 'image' // s_img // '/noise_' // s_img // '.bin'
   end function image_noise_path

   subroutine apply_box_muller_plane(plane, nx, ny)
      integer, intent(in) :: nx, ny
      real(real32), intent(inout) :: plane(1:nx, 1:ny)
      integer :: i, j
      real(real32) :: temp_theta, temp_r

      !$omp parallel do default(shared) private(j, i, temp_theta, temp_r)
      do j = 1, ny
         do i = 1, nx, 2
            temp_theta = 2 * pi * plane(i, j)
            temp_r = sqrt(-2 * log(1 - plane(i + 1, j)))
            plane(i, j) = temp_r * cos(temp_theta)
            plane(i + 1, j) = temp_r * sin(temp_theta)
         end do
      end do
      !$omp end parallel do
   end subroutine apply_box_muller_plane

   subroutine apply_box_muller_3d(arr, nx, ny, nz)
      integer, intent(in) :: nx, ny, nz
      real(real32), intent(inout) :: arr(1:nx, 1:ny, 1:nz)
      integer :: i, j, k
      real(real32) :: temp_theta, temp_r

      !$omp parallel do default(shared) private(k, j, i, temp_theta, temp_r)
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx, 2
               temp_theta = 2 * pi * arr(i, j, k)
               temp_r = sqrt(-2 * log(1 - arr(i + 1, j, k)))
               arr(i, j, k) = temp_r * cos(temp_theta)
               arr(i + 1, j, k) = temp_r * sin(temp_theta)
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine apply_box_muller_3d

   subroutine assemble_coarse_noise_from_local(noise_c_local, ncic_loc, noise_c_global)
      integer, intent(in) :: ncic_loc
      real(real64), intent(in) :: noise_c_local(0:ncic_loc-1, 0:ncic_loc-1, 0:ncic_loc-1)
      real(real64), intent(out) :: noise_c_global(0:ncic-1, 0:ncic-1, 0:ncic-1)

      real(real64), allocatable :: blk_co(:, :, :)[:]
      integer :: img, r_img, r_x, r_y, r_z, xs, xe, ys, ye, zs, ze

      if (nn_i == 1) then
         noise_c_global = noise_c_local
         return
      end if

      allocate(blk_co(0:ncic_loc-1, 0:ncic_loc-1, 0:ncic_loc-1)[*])
      blk_co = noise_c_local
      sync all

      if (this_image() == 1) then
         do img = 1, num_images()
            r_img = img - 1
            r_x = mod(r_img, nn_i)
            r_y = mod(r_img / nn_i, nn_i)
            r_z = r_img / (nn_i * nn_i)
            xs = r_x * ncic_loc
            xe = (r_x + 1) * ncic_loc - 1
            ys = r_y * ncic_loc
            ye = (r_y + 1) * ncic_loc - 1
            zs = r_z * ncic_loc
            ze = (r_z + 1) * ncic_loc - 1
            if (img == 1) then
               noise_c_global(xs:xe, ys:ye, zs:ze) = blk_co
            else
               noise_c_global(xs:xe, ys:ye, zs:ze) = blk_co(:, :, :)[img]
            end if
         end do
      end if
      call co_broadcast(noise_c_global, source_image=1)
      sync all
      deallocate(blk_co)
   end subroutine assemble_coarse_noise_from_local

   subroutine prepare_coarse_noise(noise_c_out)
      real(real64), intent(out) :: noise_c_out(0:ncic-1, 0:ncic-1, 0:ncic-1)

      integer :: ncic_loc, u, ios, kc, i, j, k
      integer(4) :: seedsize
      integer(4), allocatable :: iseed(:)
      integer(int64) :: idx_i, time64, fsize, expected_bytes
      integer(int64) :: offset_bytes
      real(real32), allocatable :: slice_pair(:, :, :), noise_local(:, :, :)
      real(real64), allocatable :: noise_c_local(:, :, :)
      logical :: exists
      character(:), allocatable :: path_n, path_s

      ncic_loc = ngic / 2
      expected_bytes = int(ngic, int64)**3 * 4_int64
      allocate(noise_c_local(0:ncic_loc-1, 0:ncic_loc-1, 0:ncic_loc-1))

#ifdef READ_NOISE
      ! Normal READ_NOISE mode: reads pre-Box-Muller uniform [0,1) R4 noise and streams Box-Muller
      path_n = output_dir() // 'noise' // output_suffix()
      inquire(file=path_n, exist=exists, size=fsize)
      if (.not. exists .or. fsize /= expected_bytes) then
         error stop 'ic_multi: uniform noise file missing or byte size mismatch'
      end if
      sync all

      if (head) print *, ''
      if (head) print *, 'Reading uniform noise (streaming Box-Muller)'
      allocate(slice_pair(0:ngic-1, 0:ngic-1, 0:1))
      open(newunit=u, file=path_n, access='stream', form='unformatted', status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot open uniform noise file'

      do kc = 0, ncic_loc - 1
         offset_bytes = 1_int64 + 4_int64 * int(2 * kc, int64) * int(ngic, int64)**2
         read(u, pos=offset_bytes, iostat=ios) slice_pair
         if (ios /= 0) error stop 'ic_multi: failed reading uniform noise plane pair'
         if (.not. all(ieee_is_finite(slice_pair))) error stop 'ic_multi: nonfinite value in uniform noise'
         if (any(slice_pair < 0.0_real32 .or. slice_pair >= 1.0_real32)) then
            error stop 'ic_multi: uniform noise out of [0, 1) (check if Gaussian field was passed to READ_NOISE)'
         end if
         if (kc == 0 .and. (head .or. this_image() == num_images())) then
            print *, '  READ IN NOISE MAP:', slice_pair(0, 0, 0), slice_pair(ngic-1, ngic-1, 1)
         end if

         call apply_box_muller_plane(slice_pair(:, :, 0), ngic, ngic)
         call apply_box_muller_plane(slice_pair(:, :, 1), ngic, ngic)

         !$omp parallel do collapse(2) private(i, j)
         do j = 0, ncic_loc - 1
            do i = 0, ncic_loc - 1
               noise_c_local(i, j, kc) = sqrt(8.0_real64) * 0.125_real64 * ( &
                  real(slice_pair(2 * i,     2 * j,     0), real64) + &
                  real(slice_pair(2 * i + 1, 2 * j,     0), real64) + &
                  real(slice_pair(2 * i,     2 * j + 1, 0), real64) + &
                  real(slice_pair(2 * i + 1, 2 * j + 1, 0), real64) + &
                  real(slice_pair(2 * i,     2 * j,     1), real64) + &
                  real(slice_pair(2 * i + 1, 2 * j,     1), real64) + &
                  real(slice_pair(2 * i,     2 * j + 1, 1), real64) + &
                  real(slice_pair(2 * i + 1, 2 * j + 1, 1), real64) )
            end do
         end do
         !$omp end parallel do
      end do
      close(u)
      deallocate(slice_pair)

      call assemble_coarse_noise_from_local(noise_c_local, ncic_loc, noise_c_out)
      deallocate(noise_c_local)
      return

#else
      ! RNG generation branch (NO_READ_NOISE or READ_SEED): preserves utilities/ic.f90:234-299 order & precision
      if (head) print *, ''
      if (head) print *, 'Generating random noise'
      call random_seed(size=seedsize)
      if (head) print *, '  min seedsize =', seedsize
      seedsize = max(seedsize, 12)
      allocate(iseed(seedsize))

      path_s = output_dir() // 'seed' // output_suffix()
#ifdef READ_SEED
      if (head) print *, '  Read seed from ', path_s
      inquire(file=path_s, exist=exists, size=fsize)
      if (.not. exists .or. fsize /= int(seedsize, int64) * 4_int64) then
         error stop 'ic_multi: seed file missing or byte size mismatch'
      end if
      open(newunit=u, file=path_s, status='old', action='read', access='stream', form='unformatted', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot open seed file'
      read(u, iostat=ios) iseed
      close(u)
      if (ios /= 0) error stop 'ic_multi: failed reading seed file'
      call random_seed(put=iseed)
      if (head) print *, 'iseed', iseed
#else
      call system_clock(time64)
      do idx_i = 1, seedsize
         iseed(idx_i) = lcg(time64) + image * 137
      end do
      call random_seed(put=iseed)
      open(newunit=u, file=path_s, status='replace', action='write', access='stream', form='unformatted', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot create seed file'
      write(u, iostat=ios) iseed
      close(u)
      if (ios /= 0) error stop 'ic_multi: failed writing seed file'
#endif
      deallocate(iseed)
      sync all

      allocate(noise_local(1:ngic, 1:ngic, 1:ngic))
      call random_number(noise_local)
      if (.not. all(ieee_is_finite(noise_local))) error stop 'ic_multi: random_number produced nonfinite value'
      if (any(noise_local < 0.0_real32 .or. noise_local >= 1.0_real32)) then
         error stop 'ic_multi: random_number produced value outside [0, 1)'
      end if

      path_n = output_dir() // 'noise' // output_suffix()
      open(newunit=u, file=path_n, status='replace', action='write', access='stream', form='unformatted', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot create noise file'
      write(u, iostat=ios) noise_local
      close(u)
      if (ios /= 0) error stop 'ic_multi: failed writing noise file'
      if (head .or. this_image() == num_images()) print *, '  noise', int(image, 1), noise_local(1:2, 1, 1)
      sync all

      if (head) print *, '  Box-Muller transform'
      call system_clock(t1, t_rate)
      call apply_box_muller_3d(noise_local, ngic, ngic, ngic)
      sync all
      if (.not. all(ieee_is_finite(noise_local))) error stop 'ic_multi: Box-Muller produced nonfinite value'

      call system_clock(t2, t_rate)
      if (head) print *, '  elapsed time =', real(t2 - t1) / t_rate, 'secs'

      !$omp parallel do collapse(3) private(i, j, k)
      do k = 0, ncic_loc - 1
         do j = 0, ncic_loc - 1
            do i = 0, ncic_loc - 1
               noise_c_local(i, j, k) = sqrt(8.0_real64) * 0.125_real64 * ( &
                  real(noise_local(2 * i + 1, 2 * j + 1, 2 * k + 1), real64) + &
                  real(noise_local(2 * i + 2, 2 * j + 1, 2 * k + 1), real64) + &
                  real(noise_local(2 * i + 1, 2 * j + 2, 2 * k + 1), real64) + &
                  real(noise_local(2 * i + 2, 2 * j + 2, 2 * k + 1), real64) + &
                  real(noise_local(2 * i + 1, 2 * j + 1, 2 * k + 2), real64) + &
                  real(noise_local(2 * i + 2, 2 * j + 1, 2 * k + 2), real64) + &
                  real(noise_local(2 * i + 1, 2 * j + 2, 2 * k + 2), real64) + &
                  real(noise_local(2 * i + 2, 2 * j + 2, 2 * k + 2), real64) )
            end do
         end do
      end do
      !$omp end parallel do

      ! Release full-image RNG array before allocating global/local solver & I4 caches
      deallocate(noise_local)
      call assemble_coarse_noise_from_local(noise_c_local, ncic_loc, noise_c_out)
      deallocate(noise_c_local)
      return
#endif
   end subroutine prepare_coarse_noise

   function lcg(s_in)
      integer(4) :: lcg
      integer(int64), intent(inout) :: s_in
      if (s_in == 0) then
         s_in = 104729
      else
         s_in = mod(s_in, 4294967296_int64)
      end if
      s_in = mod(s_in * 279470273_int64, 4294967291_int64)
      lcg = int(mod(s_in, int(huge(0), int64)), kind(0))
   end function lcg

   ! ===========================================================================
   ! RKF Slab Operators (exact D_tile_i_all/rkf_slab_d.f90 precision & order)
   ! ===========================================================================
   subroutine init_global_rkf_kernel(pk_tab)
      real(real64), intent(in) :: pk_tab(2, nk)
      real(real32) :: amp3, kfac
      amp3 = real((real(ncic, real64) / real(box, real64))**3, kind=real32)
      kfac = 2.0_real32 * pi_32 / real(box, kind=real32)
      call sample_kernel_w(pk_tab, ncic, amp3, kfac, w_cg)
   end subroutine init_global_rkf_kernel

   subroutine release_global_rkf_kernel()
      if (allocated(w_cg)) deallocate(w_cg)
   end subroutine release_global_rkf_kernel

   subroutine init_local_rkf_kernels(pk_tab)
      real(real64), intent(in) :: pk_tab(2, nk)
      real(real32) :: amp3, kfac

      amp3 = real((1.0_real64 / dx_c)**3, kind=real32)
      kfac = 2.0_real32 * pi_32 / real(real(ns_c, real64) * dx_c, kind=real32)
      call sample_kernel_w(pk_tab, ns_c, amp3, kfac, w_cs)

      amp3 = real((1.0_real64 / dx_f)**3, kind=real32)
      kfac = 2.0_real32 * pi_32 / real(real(ns, real64) * dx_f, kind=real32)
      call sample_kernel_w(pk_tab, ns, amp3, kfac, w_ssp)
   end subroutine init_local_rkf_kernels

   subroutine release_local_rkf_kernels()
      if (allocated(w_cs)) deallocate(w_cs)
      if (allocated(w_ssp)) deallocate(w_ssp)
   end subroutine release_local_rkf_kernels

   subroutine k_s_cg(noise_c_in, base_out)
      real(real64), intent(in) :: noise_c_in(0:ncic-1, 0:ncic-1, 0:ncic-1)
      real(real64), intent(out) :: base_out(0:ncic-1, 0:ncic-1, 0:ncic-1)
      call periodic_convolve_w(w_cg, noise_c_in, base_out, ncic)
   end subroutine k_s_cg

   subroutine k_s_cs(patch_c, v_cp)
      real(real64), intent(in) :: patch_c(0:ns_c-1, 0:ns_c-1, 0:ns_c-1)
      real(real64), intent(out) :: v_cp(0:ns_c-1, 0:ns_c-1, 0:ns_c-1)
      call periodic_convolve_w(w_cs, patch_c, v_cp, ns_c)
   end subroutine k_s_cs

   subroutine k_s_ssp(patch_s, v_s)
      real(real64), intent(in) :: patch_s(0:ns-1, 0:ns-1, 0:ns-1)
      real(real64), intent(out) :: v_s(0:ns-1, 0:ns-1, 0:ns-1)
      call periodic_convolve_w(w_ssp, patch_s, v_s, ns)
   end subroutine k_s_ssp

   pure real(real64) function p0_at(c_arr, ix, iy, iz) result(val)
      real(real64), intent(in) :: c_arr(0:, 0:, 0:)
      integer, intent(in) :: ix, iy, iz
      integer :: n_c
      n_c = size(c_arr, 1)
      val = c_arr(modulo(ix / 2, n_c), modulo(iy / 2, n_c), modulo(iz / 2, n_c))
   end function p0_at

   subroutine compute_block_rkf_core(patch_s, patch_c, base_in, ot, core_out)
      real(real64), intent(in) :: patch_s(0:ns-1, 0:ns-1, 0:ns-1)
      real(real64), intent(in) :: patch_c(0:ns_c-1, 0:ns_c-1, 0:ns_c-1)
      real(real64), intent(in) :: base_in(0:ncic-1, 0:ncic-1, 0:ncic-1)
      integer, intent(in) :: ot(3)
      real(real64), intent(out) :: core_out(0:block_f-1, 0:block_f-1, 0:block_f-1)

      real(real64), allocatable :: v_s(:, :, :), v_cp(:, :, :)
      integer :: i, j, k, gx, gy, gz

      allocate(v_s(0:ns-1, 0:ns-1, 0:ns-1), v_cp(0:ns_c-1, 0:ns_c-1, 0:ns_c-1))
      call k_s_ssp(patch_s, v_s)
      call k_s_cs(patch_c, v_cp)

      do k = 0, block_f - 1
         gz = modulo(ot(3) + k, N_f)
         do j = 0, block_f - 1
            gy = modulo(ot(2) + j, N_f)
            do i = 0, block_f - 1
               gx = modulo(ot(1) + i, N_f)
               core_out(i, j, k) = p0_at(base_in, gx, gy, gz) + &
                                   v_s(buffer_f + i, buffer_f + j, buffer_f + k) - &
                                   v_cp(buffer_c + i / 2, buffer_c + j / 2, buffer_c + k / 2)
            end do
         end do
      end do
      deallocate(v_s, v_cp)
   end subroutine compute_block_rkf_core

   subroutine sample_kernel_w(pk_tab, n, amp3, kfac, w_k)
      real(real64), intent(in) :: pk_tab(2, nk)
      integer, intent(in) :: n
      real(real32), intent(in) :: amp3, kfac
      complex(real64), allocatable, intent(out) :: w_k(:, :, :)

      real(real32) :: tf(2, nk)
      integer :: i, j, k, kx_idx, ky_idx, kz_idx
      real(real32) :: kr_f

      tf(1, :) = real(pk_tab(1, :), kind=real32)
      tf(2, :) = real(pk_tab(2, :), kind=real32)
      if (any(tf(1, :) <= 0.0_real32) .or. any(tf(2, :) <= 0.0_real32)) then
         error stop 'ic_multi: spectrum table must satisfy k > 0 and P > 0 in real32'
      end if
      if (any(tf(1, 2:nk) <= tf(1, 1:nk-1))) then
         error stop 'ic_multi: spectrum k must remain strictly increasing in real32'
      end if
      tf(2, :) = sqrt(tf(2, :) * amp3)
      if (.not. all(ieee_is_finite(tf))) error stop 'ic_multi: nonfinite scaled spectrum'

      if (allocated(w_k)) deallocate(w_k)
      allocate(w_k(0:n-1, 0:n-1, 0:n-1))

      !$omp parallel do default(shared) private(i, j, k, kx_idx, ky_idx, kz_idx, kr_f) collapse(3)
      do k = 0, n - 1
         do j = 0, n - 1
            do i = 0, n - 1
               kx_idx = merge(i, i - n, i <= n / 2)
               ky_idx = merge(j, j - n, j <= n / 2)
               kz_idx = merge(k, k - n, k <= n / 2)

               if (kx_idx == 0 .and. ky_idx == 0 .and. kz_idx == 0) then
                  w_k(i, j, k) = (0.0_real64, 0.0_real64)
               else
                  kr_f = kfac * sqrt(real(kx_idx**2 + ky_idx**2 + kz_idx**2, kind=real32))
                  w_k(i, j, k) = cmplx(real(interp_p_local(kr_f, tf, nk), kind=real64), &
                                       0.0_real64, kind=real64)
               end if
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine sample_kernel_w

   pure real(real32) function interp_p_local(kr, tf, n) result(res)
      real(real32), intent(in) :: kr
      integer, intent(in) :: n
      real(real32), intent(in) :: tf(2, n)
      integer :: i1, i2, ii
      real(real32) :: x1, x2, y1, y2, xx, yy

      i1 = 1
      i2 = n
      do while (i2 - i1 > 1)
         ii = (i1 + i2) / 2
         if (kr > tf(1, ii)) then
            i1 = ii
         else
            i2 = ii
         end if
      end do
      x1 = log(tf(1, i1))
      y1 = log(tf(2, i1))
      x2 = log(tf(1, i2))
      y2 = log(tf(2, i2))
      xx = log(kr)
      yy = y1 + (y2 - y1) * (xx - x1) / (x2 - x1)
      res = exp(yy)
   end function interp_p_local

   subroutine periodic_convolve_w(w_k, u_arr, v_arr, n)
      complex(real64), intent(in) :: w_k(0:n-1, 0:n-1, 0:n-1)
      real(real64), intent(in) :: u_arr(0:n-1, 0:n-1, 0:n-1)
      real(real64), intent(out) :: v_arr(0:n-1, 0:n-1, 0:n-1)
      integer, intent(in) :: n

      complex(real64), allocatable :: wu(:, :, :)
      real(real64) :: norm_factor
      type(C_PTR) :: plan_fwd, plan_bwd
      integer :: i, j, k

      allocate(wu(0:n-1, 0:n-1, 0:n-1))
      !$omp parallel do default(shared) private(i, j, k) collapse(3)
      do k = 0, n - 1
         do j = 0, n - 1
            do i = 0, n - 1
               wu(i, j, k) = cmplx(u_arr(i, j, k), 0.0_real64, kind=real64)
            end do
         end do
      end do
      !$omp end parallel do

      plan_fwd = fftw_plan_dft_3d(n, n, n, wu, wu, FFTW_FORWARD, FFTW_ESTIMATE)
      call fftw_execute_dft(plan_fwd, wu, wu)
      call fftw_destroy_plan(plan_fwd)

      !$omp parallel do default(shared) private(i, j, k) collapse(3)
      do k = 0, n - 1
         do j = 0, n - 1
            do i = 0, n - 1
               wu(i, j, k) = wu(i, j, k) * w_k(i, j, k)
            end do
         end do
      end do
      !$omp end parallel do

      plan_bwd = fftw_plan_dft_3d(n, n, n, wu, wu, FFTW_BACKWARD, FFTW_ESTIMATE)
      call fftw_execute_dft(plan_bwd, wu, wu)
      call fftw_destroy_plan(plan_bwd)

      norm_factor = 1.0_real64 / (real(n, kind=real64)**3)
      !$omp parallel do default(shared) private(i, j, k) collapse(3)
      do k = 0, n - 1
         do j = 0, n - 1
            do i = 0, n - 1
               v_arr(i, j, k) = real(wu(i, j, k), kind=real64) * norm_factor
            end do
         end do
      end do
      !$omp end parallel do

      deallocate(wu)
   end subroutine periodic_convolve_w

   ! ===========================================================================
   ! B Residual Potential & Displacement Operators (exact D_tile_i_all/b_residual_d.f90)
   ! ===========================================================================
   subroutine init_workspace(w_ws, n, nkernel)
      type(b_workspace), intent(out) :: w_ws
      integer, intent(in) :: n, nkernel
      w_ws%n = n
      allocate(w_ws%rho(n + 2, n, n), w_ws%green(n / 2 + 1, n, n, nkernel))
      call c_f_pointer(c_loc(w_ws%rho), w_ws%ft, [n / 2 + 1, n, n])
      call sfftw_plan_dft_r2c_3d(w_ws%forward, n, n, n, w_ws%rho, w_ws%ft, 64)
      call sfftw_plan_dft_c2r_3d(w_ws%backward, n, n, n, w_ws%ft, w_ws%rho, 64)
      if (w_ws%forward == 0 .or. w_ws%backward == 0) error stop 'ic_multi: local FFT plan failed'
   end subroutine init_workspace

   subroutine release_workspace(w_ws)
      type(b_workspace), intent(inout) :: w_ws
      if (w_ws%forward /= 0) call sfftw_destroy_plan(w_ws%forward)
      if (w_ws%backward /= 0) call sfftw_destroy_plan(w_ws%backward)
      w_ws%forward = 0
      w_ws%backward = 0
      nullify(w_ws%ft)
      if (associated(w_ws%rho)) deallocate(w_ws%rho)
      if (allocated(w_ws%green)) deallocate(w_ws%green)
   end subroutine release_workspace

   subroutine init_global_coarse_b_solver()
      call init_workspace(coarse_fft, ncic, 1)
      call fill_projected_kernel(coarse_fft%green(:, :, :, 1), ncic)
   end subroutine init_global_coarse_b_solver

   subroutine release_global_coarse_b_solver()
      call release_workspace(coarse_fft)
   end subroutine release_global_coarse_b_solver

   subroutine init_local_block_b_solvers()
      if (.not. diff_initialized) then
         diff_y(:, 1, :) = -0.5_real32; diff_y(:, 2, :) = 0.5_real32
         diff_z(:, :, 1) = -0.5_real32; diff_z(:, :, 2) = 0.5_real32
         diff_initialized = .true.
      end if

      call init_workspace(fine_fft, n_fft_f, 1)
      call init_workspace(local_coarse_fft, n_fft_c, 1)

      call fill_periodic_kernel(fine_fft, N_f, .false.)
      call fill_periodic_kernel(local_coarse_fft, ncic, .true.)
   end subroutine init_local_block_b_solvers

   subroutine release_local_block_b_solvers()
      call release_workspace(local_coarse_fft)
      call release_workspace(fine_fft)
   end subroutine release_local_block_b_solvers

   subroutine solve_global_coarse_pot(density_c_in, coarse_pot_out)
      real(real32), intent(in) :: density_c_in(1:ncic, 1:ncic, 1:ncic)
      real(real32), intent(out) :: coarse_pot_out(1:ncic, 1:ncic, 1:ncic)

      coarse_fft%rho = 0.0_real32
      coarse_fft%rho(1:ncic, 1:ncic, 1:ncic) = density_c_in
      call sfftw_execute_dft_r2c(coarse_fft%forward, coarse_fft%rho, coarse_fft%ft)
      coarse_fft%ft = coarse_fft%ft * coarse_fft%green(:, :, :, 1)
      call sfftw_execute_dft_c2r(coarse_fft%backward, coarse_fft%ft, coarse_fft%rho)
      coarse_pot_out = coarse_fft%rho(1:ncic, 1:ncic, 1:ncic) / real(ncic**3, real32)
   end subroutine solve_global_coarse_pot

   subroutine solve_block_b(patch_density_f, density_c_in, coarse_pot_in, bx, by, bz, delta_q_blk)
      real(real32), intent(in) :: patch_density_f(1:ns, 1:ns, 1:ns)
      real(real32), intent(in) :: density_c_in(1:ncic, 1:ncic, 1:ncic)
      real(real32), intent(in) :: coarse_pot_in(1:ncic, 1:ncic, 1:ncic)
      integer, intent(in) :: bx, by, bz
      real(real64), intent(out) :: delta_q_blk(1:3, 1:np_block, 1:np_block, 1:np_block)

      real(real32), allocatable :: coarse_patch(:, :, :), patch(:, :, :)
      real(real64) :: gradphi(3)
      integer :: x0(3), global_pos(3), global_c(3), slot(3), l_idx(3), l_g(3)
      real(real32) :: w_trilin(2, 3), w_g(2, 3), val, v0_g
      integer :: x, y, z, aa, bb, dd

      allocate(coarse_patch(-1:block_c, -1:block_c, -1:block_c))
      allocate(patch(-1:block_f-1, -1:block_f-1, -1:block_f-1))
      x0 = [bx, by, bz] * block_f

      ! 1. Local coarse FFT
      local_coarse_fft%rho = 0.0_real32
      do z = 0, ns_c - 1
         do y = 0, ns_c - 1
            do x = 0, ns_c - 1
               global_c = modulo(x0 / 2 - buffer_c + [x, y, z], ncic) + 1
               local_coarse_fft%rho(x + 1, y + 1, z + 1) = density_c_in(global_c(1), global_c(2), global_c(3))
            end do
         end do
      end do
      call sfftw_execute_dft_r2c(local_coarse_fft%forward, local_coarse_fft%rho, local_coarse_fft%ft)
      local_coarse_fft%ft = local_coarse_fft%ft * local_coarse_fft%green(:, :, :, 1)
      call sfftw_execute_dft_c2r(local_coarse_fft%backward, local_coarse_fft%ft, local_coarse_fft%rho)

      do z = -1, block_c
         do y = -1, block_c
            do x = -1, block_c
               slot = modulo([x, y, z] + buffer_c, n_fft_c) + 1
               coarse_patch(x, y, z) = local_coarse_fft%rho(slot(1), slot(2), slot(3)) / real(n_fft_c**3, real32)
            end do
         end do
      end do

      ! 2. Local fine FFT
      fine_fft%rho = 0.0_real32
      do z = 0, ns - 1
         do y = 0, ns - 1
            do x = 0, ns - 1
               fine_fft%rho(x + 1, y + 1, z + 1) = patch_density_f(x + 1, y + 1, z + 1)
            end do
         end do
      end do
      call sfftw_execute_dft_r2c(fine_fft%forward, fine_fft%rho, fine_fft%ft)
      fine_fft%ft = fine_fft%ft * fine_fft%green(:, :, :, 1)
      call sfftw_execute_dft_c2r(fine_fft%backward, fine_fft%ft, fine_fft%rho)

      ! 3. Extract residual & add trilinearly interpolated global coarse potential
      do z = -1, block_f - 1
         do y = -1, block_f - 1
            do x = -1, block_f - 1
               slot = modulo([x, y, z] + buffer_f, n_fft_f) + 1
               val = fine_fft%rho(slot(1), slot(2), slot(3)) / real(n_fft_f**3, real32)
               call interpolation([x, y, z], l_idx, w_trilin)
               do dd = 0, 1
                  do bb = 0, 1
                     do aa = 0, 1
                        val = val - w_trilin(aa + 1, 1) * w_trilin(bb + 1, 2) * w_trilin(dd + 1, 3) * &
                                    coarse_patch(l_idx(1) + aa, l_idx(2) + bb, l_idx(3) + dd)
                     end do
                  end do
               end do

               global_pos = modulo(x0 + [x, y, z], N_f)
               call interpolation(global_pos, l_g, w_g)
               v0_g = 0.0_real32
               do dd = 0, 1
                  do bb = 0, 1
                     do aa = 0, 1
                        v0_g = v0_g + w_g(aa + 1, 1) * w_g(bb + 1, 2) * w_g(dd + 1, 3) * &
                               coarse_pot_in(modulo(l_g(1) + aa, ncic) + 1, &
                                             modulo(l_g(2) + bb, ncic) + 1, &
                                             modulo(l_g(3) + dd, ncic) + 1)
                     end do
                  end do
               end do
               patch(x, y, z) = v0_g + val
            end do
         end do
      end do

      ! 4. Particle displacement gradient sampling
      do z = 0, np_block - 1
         do y = 0, np_block - 1
            do x = 0, np_block - 1
               gradphi = [sum(patch(2 * x - 1 : 2 * x, 2 * y - 1 : 2 * y, 2 * z - 1 : 2 * z) * diff_x), &
                          sum(patch(2 * x - 1 : 2 * x, 2 * y - 1 : 2 * y, 2 * z - 1 : 2 * z) * diff_y), &
                          sum(patch(2 * x - 1 : 2 * x, 2 * y - 1 : 2 * y, 2 * z - 1 : 2 * z) * diff_z)]
               delta_q_blk(:, x + 1, y + 1, z + 1) = -gradphi / (8.0_real64 * real(nic, real64) * pi_64 * real(ratio_cs, real64))
            end do
         end do
      end do
      deallocate(coarse_patch, patch)
   end subroutine solve_block_b

   pure subroutine interpolation(x, l_idx, w_trilin)
      integer, intent(in) :: x(3)
      integer, intent(out) :: l_idx(3)
      real(real32), intent(out) :: w_trilin(2, 3)
      real(real32) :: q(3)

      q = real(x, real32) / 2.0_real32 - 0.25_real32
      l_idx = floor(q)
      w_trilin(2, :) = q - real(l_idx, real32)
      w_trilin(1, :) = 1.0_real32 - w_trilin(2, :)
   end subroutine interpolation

   pure real(real64) function k_analytic(theta) result(res)
      real(real64), intent(in) :: theta(3)
      real(real64) :: sigma(3), gamma_vec(3), bvec(3), sum_b2, theta2

      res = 0.0_real64
      if (maxval(abs(theta)) < 1.0d-14) return
      if (any(abs(theta) >= pi_64 - 1.0d-12)) return

      sigma = sin(theta / 2.0d0)
      gamma_vec = cos(theta / 2.0d0)
      bvec(1) = sigma(1) * gamma_vec(2) * gamma_vec(3)
      bvec(2) = sigma(2) * gamma_vec(1) * gamma_vec(3)
      bvec(3) = sigma(3) * gamma_vec(1) * gamma_vec(2)
      sum_b2 = sum(bvec**2)
      theta2 = sum(theta**2)
      if (sum_b2 > 1.0d-28 .and. theta2 > 1.0d-28) then
         res = -2.0d0 * pi_64 * sum(theta * bvec) / (theta2 * sum_b2)
      end if
   end function k_analytic

   pure real(real64) function k_projected(mode_idx, n) result(res)
      integer, intent(in) :: mode_idx(3), n
      integer :: ax, ay, az
      real(real64) :: coarse_theta(3), theta(3), w_proj

      res = 0.0_real64
      if (all(mode_idx == 0)) return
      coarse_theta = 2.0d0 * pi_64 * dble(mode_idx) / dble(n)
      do az = 0, 1
         do ay = 0, 1
            do ax = 0, 1
               theta = modulo(coarse_theta / 2.0d0 + pi_64 * dble([ax, ay, az]) + pi_64, 2.0d0 * pi_64) - pi_64
               w_proj = product(cos(theta / 2.0d0)**2)
               res = res + w_proj * k_analytic(theta)
            end do
         end do
      end do
   end function k_projected

   subroutine fill_projected_kernel(green, n)
      integer, intent(in) :: n
      complex(real32), intent(out) :: green(n / 2 + 1, n, n)
      integer :: ii, jj, kk, mode_idx(3)

      do kk = 1, n
         do jj = 1, n
            do ii = 1, n / 2 + 1
               mode_idx = [ii - 1, modulo(jj - 1 + n / 2, n) - n / 2, modulo(kk - 1 + n / 2, n) - n / 2]
               if (all(mode_idx == 0)) then
                  green(ii, jj, kk) = (0.0_real32, 0.0_real32)
               else
                  green(ii, jj, kk) = cmplx(real(k_projected(mode_idx, n), kind=real32), 0.0_real32)
               end if
            end do
         end do
      end do
      green(1, 1, 1) = (0.0_real32, 0.0_real32)
   end subroutine fill_projected_kernel

   subroutine fill_periodic_kernel(w_ws, n_global, is_projected)
      type(b_workspace), intent(inout) :: w_ws
      integer, intent(in) :: n_global
      logical, intent(in) :: is_projected

      real(real64), allocatable :: cos_table(:, :), t1(:, :, :), t2(:, :, :), g_table(:, :, :)
      real(real64) :: ak(0:n_global / 2), theta_vec(3), w_prod
      integer :: x, y, z, kx, ky, kz, dx, dy, dz

      allocate(cos_table(0:n_global / 2, 0:w_ws%n / 2))
      allocate(t1(0:w_ws%n / 2, 0:n_global / 2, 0:n_global / 2))
      allocate(t2(0:w_ws%n / 2, 0:w_ws%n / 2, 0:n_global / 2))
      allocate(g_table(0:w_ws%n / 2, 0:w_ws%n / 2, 0:w_ws%n / 2))

      do x = 0, w_ws%n / 2
         do kx = 0, n_global / 2
            cos_table(kx, x) = cos(2.0d0 * pi_64 * dble(kx * x) / dble(n_global))
         end do
      end do

      !$omp parallel do collapse(2) private(kz, ky, kx, theta_vec, w_prod, ak, x)
      do kz = 0, n_global / 2
         do ky = 0, n_global / 2
            do kx = 0, n_global / 2
               w_prod = dble(merge(1, 2, kx == 0 .or. kx == n_global / 2) * &
                             merge(1, 2, ky == 0 .or. ky == n_global / 2) * &
                             merge(1, 2, kz == 0 .or. kz == n_global / 2))
               if (is_projected) then
                  ak(kx) = w_prod * dble(real(k_projected([kx, ky, kz], n_global), kind=real32))
               else
                  theta_vec = 2.0d0 * pi_64 * dble([kx, ky, kz]) / dble(n_global)
                  ak(kx) = w_prod * dble(real(k_analytic(theta_vec), kind=real32))
               end if
            end do
            do x = 0, w_ws%n / 2
               t1(x, ky, kz) = sum(ak * cos_table(:, x))
            end do
         end do
      end do
      !$omp end parallel do

      do kz = 0, n_global / 2
         do y = 0, w_ws%n / 2
            do x = 0, w_ws%n / 2
               t2(x, y, kz) = sum(t1(x, :, kz) * cos_table(:, y))
            end do
         end do
      end do

      do z = 0, w_ws%n / 2
         do y = 0, w_ws%n / 2
            do x = 0, w_ws%n / 2
               g_table(x, y, z) = sum(t2(x, y, :) * cos_table(:, z)) / dble(n_global)**3
            end do
         end do
      end do

      w_ws%rho = 0.0_real32
      do dz = -w_ws%n / 2, w_ws%n / 2 - 1
         do dy = -w_ws%n / 2, w_ws%n / 2 - 1
            do dx = -w_ws%n / 2, w_ws%n / 2 - 1
               w_ws%rho(modulo(dx, w_ws%n) + 1, modulo(dy, w_ws%n) + 1, modulo(dz, w_ws%n) + 1) = &
                  real(g_table(abs(dx), abs(dy), abs(dz)), kind=real32)
            end do
         end do
      end do

      call sfftw_execute_dft_r2c(w_ws%forward, w_ws%rho, w_ws%ft)
      w_ws%green(:, :, :, 1) = w_ws%ft
      deallocate(cos_table, t1, t2, g_table)
   end subroutine fill_periodic_kernel

   ! ===========================================================================
   ! Streaming Ring Buffer (reads uniform noise + per-plane Box-Muller, or isolated Gaussian)
   ! ===========================================================================
   subroutine init_ring_buffer(win, rx_in, ry_in)
      type(noise_ring_buffer), intent(inout) :: win
      integer, intent(in) :: rx_in, ry_in
      integer :: bx_min_need, bx_max_need, by_min_need, by_max_need

      win%z_cached_min = 999999
      win%z_cached_max = -999999
      win%ring_depth = (blocks_per_tile + 2) * block_f + 2 * buffer_f

      if (nn_i == 1) then
         win%x_start = 0
         win%x_end   = N_f - 1
         win%y_start = 0
         win%y_end   = N_f - 1
      else
         bx_min_need = rx_in * nb_local - 1
         bx_max_need = (rx_in + 1) * nb_local
         by_min_need = ry_in * nb_local - 1
         by_max_need = (ry_in + 1) * nb_local

         win%x_start = bx_min_need * block_f - buffer_f
         win%x_end   = (bx_max_need + 1) * block_f + buffer_f - 1
         win%y_start = by_min_need * block_f - buffer_f
         win%y_end   = (by_max_need + 1) * block_f + buffer_f - 1
      end if

      if (allocated(win%ring)) deallocate(win%ring)
      allocate(win%ring(win%x_start : win%x_end, &
                        win%y_start : win%y_end, &
                        0 : win%ring_depth - 1))
   end subroutine init_ring_buffer

   subroutine update_ring_for_tile_layer(win, bz_req_min, bz_req_max)
      type(noise_ring_buffer), intent(inout) :: win
      integer, intent(in) :: bz_req_min, bz_req_max

      integer :: req_z_min, req_z_max
      integer :: u, ios, z, z_phys, slot
      integer :: x, y, gx, gy, rx_src, ry_src, rz_src, lz, src_img
      integer(int64) :: offset_bytes
      real(real32), allocatable :: plane_transfer(:, :)
      logical :: need_tile_xy
      character(:), allocatable :: src_file

      req_z_min = bz_req_min * block_f - buffer_f
      req_z_max = (bz_req_max + 1) * block_f + buffer_f - 1

      if (req_z_max - req_z_min + 1 > win%ring_depth) then
         error stop 'ic_multi: ring_depth insufficient for tile layer'
      end if

      if (req_z_min >= win%z_cached_min .and. req_z_max <= win%z_cached_max) return

      allocate(plane_transfer(0:ngic-1, 0:ngic-1))

      if (nn_i == 1) then
         src_file = image_noise_path(1)
         open(newunit=u, file=src_file, access='stream', form='unformatted', status='old', action='read', iostat=ios)
         if (ios /= 0) error stop 'ic_multi: cannot open noise file for ring buffer'

         do z = req_z_min, req_z_max
            if (z >= win%z_cached_min .and. z <= win%z_cached_max) cycle

            slot = modulo(z, win%ring_depth)
            z_phys = modulo(z, N_f)
            offset_bytes = 1_int64 + 4_int64 * int(z_phys, int64) * int(ngic, int64)**2
            read(u, pos=offset_bytes, iostat=ios) plane_transfer
            if (ios /= 0) error stop 'ic_multi: failed reading ring buffer plane'
            if (.not. all(ieee_is_finite(plane_transfer))) error stop 'ic_multi: nonfinite value in ring plane'
            if (any(plane_transfer < 0.0_real32 .or. plane_transfer >= 1.0_real32)) then
               error stop 'ic_multi: uniform noise out of [0, 1) in ring plane'
            end if
            call apply_box_muller_plane(plane_transfer, ngic, ngic)
            win%ring(:, :, slot) = plane_transfer
         end do
         close(u)
      else
         do z = req_z_min, req_z_max
            if (z >= win%z_cached_min .and. z <= win%z_cached_max) cycle

            slot = modulo(z, win%ring_depth)
            z_phys = modulo(z, N_f)
            rz_src = z_phys / ngic
            lz = modulo(z_phys, ngic)
            offset_bytes = 1_int64 + 4_int64 * int(lz, int64) * int(ngic, int64)**2
            do ry_src = 0, nn_i - 1
               need_tile_xy = .false.
               do y = win%y_start, win%y_end
                  if (modulo(y, N_f) / ngic == ry_src) then
                     need_tile_xy = .true.
                     exit
                  end if
               end do
               if (.not. need_tile_xy) cycle

               do rx_src = 0, nn_i - 1
                  need_tile_xy = .false.
                  do x = win%x_start, win%x_end
                     if (modulo(x, N_f) / ngic == rx_src) then
                        need_tile_xy = .true.
                        exit
                     end if
                  end do
                  if (.not. need_tile_xy) cycle

                  src_img = rx_src + nn_i * ry_src + nn_i * nn_i * rz_src + 1
                  src_file = image_noise_path(src_img)
                  open(newunit=u, file=src_file, access='stream', form='unformatted', status='old', action='read', iostat=ios)
                  if (ios /= 0) error stop 'ic_multi: cannot open neighbor noise file for ring buffer'
                  read(u, pos=offset_bytes, iostat=ios) plane_transfer
                  close(u)
                  if (ios /= 0) error stop 'ic_multi: failed reading neighbor ring plane'
                  if (.not. all(ieee_is_finite(plane_transfer))) error stop 'ic_multi: nonfinite value in neighbor ring plane'
                  if (any(plane_transfer < 0.0_real32 .or. plane_transfer >= 1.0_real32)) then
                     error stop 'ic_multi: uniform noise out of [0, 1) in neighbor ring plane'
                  end if
                  call apply_box_muller_plane(plane_transfer, ngic, ngic)

                  do y = win%y_start, win%y_end
                     gy = modulo(y, N_f)
                     if (gy / ngic /= ry_src) cycle
                     gy = modulo(gy, ngic)
                     do x = win%x_start, win%x_end
                        gx = modulo(x, N_f)
                        if (gx / ngic /= rx_src) cycle
                        gx = modulo(gx, ngic)
                        win%ring(x, y, slot) = plane_transfer(gx, gy)
                     end do
                  end do
               end do
            end do
         end do
      end if

      deallocate(plane_transfer)
      win%z_cached_min = req_z_min
      win%z_cached_max = req_z_max
   end subroutine update_ring_for_tile_layer

   subroutine extract_block_patch_s(win, k_bx, k_by, k_bz, patch_s)
      type(noise_ring_buffer), intent(in) :: win
      integer, intent(in) :: k_bx, k_by, k_bz
      real(real64), intent(out) :: patch_s(0:ns-1, 0:ns-1, 0:ns-1)

      integer :: os_unwrapped(3)
      integer :: i, j, k, z_unwrapped, slot, x_idx, y_idx

      os_unwrapped = [k_bx, k_by, k_bz] * block_f - buffer_f
      if (os_unwrapped(3) < win%z_cached_min .or. os_unwrapped(3) + ns - 1 > win%z_cached_max) then
         error stop 'ic_multi: block outside current ring buffer z coverage'
      end if

      !$omp parallel do collapse(3) private(i, j, k, z_unwrapped, slot, x_idx, y_idx)
      do k = 0, ns - 1
         do j = 0, ns - 1
            do i = 0, ns - 1
               z_unwrapped = os_unwrapped(3) + k
               slot = modulo(z_unwrapped, win%ring_depth)

               if (nn_i == 1) then
                  x_idx = modulo(os_unwrapped(1) + i, N_f)
                  y_idx = modulo(os_unwrapped(2) + j, N_f)
               else
                  x_idx = os_unwrapped(1) + i
                  y_idx = os_unwrapped(2) + j
                  if (x_idx < win%x_start .or. x_idx > win%x_end .or. &
                      y_idx < win%y_start .or. y_idx > win%y_end) then
                     error stop 'ic_multi: nn>1 x/y outside local ring cross-section'
                  end if
               end if

               patch_s(i, j, k) = real(win%ring(x_idx, y_idx, slot), kind=real64)
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine extract_block_patch_s

   subroutine release_ring_buffer(win)
      type(noise_ring_buffer), intent(inout) :: win
      if (allocated(win%ring)) deallocate(win%ring)
      win%ring_depth = 0
      win%z_cached_min = 999999
      win%z_cached_max = -999999
   end subroutine release_ring_buffer

   ! ===========================================================================
   ! I4 Displacement Cache & Quantization Protection (exact D_tile_i_all/i_all_storage.f90)
   ! ===========================================================================
   subroutine init_i_all_i4()
      if (allocated(I_all_i4)) deallocate(I_all_i4)
      allocate(I_all_i4(1:3, 1:np_local, 1:np_local, 1:np_local)[*])
      I_all_i4 = 0_int32
   end subroutine init_i_all_i4

   subroutine release_i_all_i4()
      if (allocated(I_all_i4)) deallocate(I_all_i4)
   end subroutine release_i_all_i4

   subroutine store_block_delta_q(lbx, lby, lbz, delta_q_blk)
      integer, intent(in) :: lbx, lby, lbz
      real(real64), intent(in) :: delta_q_blk(1:3, 1:np_block, 1:np_block, 1:np_block)

      integer :: xs, ys, zs, ic, i, j, k
      real(real64) :: v, scaled
      integer(int64) :: i64_val
      real(real64), parameter :: max_scaled_i4 = real(huge(0_int32), real64) + 0.5_real64

      xs = lbx * np_block + 1
      ys = lby * np_block + 1
      zs = lbz * np_block + 1

      do k = 1, np_block
         do j = 1, np_block
            do i = 1, np_block
               do ic = 1, 3
                  v = delta_q_blk(ic, i, j, k)
                  if (.not. ieee_is_finite(v)) then
                     error stop 'ic_multi: nonfinite value in delta_q'
                  end if
                  scaled = v * scale_to_i4
                  if (abs(scaled) > max_scaled_i4) then
                     error stop 'ic_multi: displacement exceeds I4 range before nint'
                  end if
                  i64_val = nint(scaled, kind=int64)
                  if (i64_val > int(huge(0_int32), int64) .or. i64_val < -int(huge(0_int32), int64)) then
                     error stop 'ic_multi: I4 displacement out of symmetric [-huge, huge] range'
                  end if
                  I_all_i4(ic, xs + i - 1, ys + j - 1, zs + k - 1) = int(i64_val, kind=int32)
               end do
            end do
         end do
      end do
   end subroutine store_block_delta_q

   function get_delta_q_real(iq_global) result(dsp)
      integer, intent(in) :: iq_global(3)
      real(real64) :: dsp(3)

      integer :: gx, gy, gz, rx_o, ry_o, rz_o, target_img, lx, ly, lz
      integer(int32) :: dsp_i4(3)

      gx = modulo(iq_global(1), np)
      gy = modulo(iq_global(2), np)
      gz = modulo(iq_global(3), np)

      rx_o = gx / np_local
      ry_o = gy / np_local
      rz_o = gz / np_local
      target_img = rx_o + nn_i * ry_o + (nn_i * nn_i) * rz_o + 1

      lx = modulo(gx, np_local) + 1
      ly = modulo(gy, np_local) + 1
      lz = modulo(gz, np_local) + 1

      if (target_img == this_image()) then
         dsp_i4 = I_all_i4(:, lx, ly, lz)
      else
         dsp_i4(1) = I_all_i4(1, lx, ly, lz)[target_img]
         dsp_i4(2) = I_all_i4(2, lx, ly, lz)[target_img]
         dsp_i4(3) = I_all_i4(3, lx, ly, lz)[target_img]
      end if
      dsp = real(dsp_i4, kind=real64) * step_coarse
   end function get_delta_q_real

   subroutine compute_max_displacement(dsp_max)
      real(real64), intent(out) :: dsp_max(3)
      integer(int32) :: local_max_i(3), dsp_max_i(3)
      integer :: img

      local_max_i(1) = maxval(abs(I_all_i4(1, :, :, :)))
      local_max_i(2) = maxval(abs(I_all_i4(2, :, :, :)))
      local_max_i(3) = maxval(abs(I_all_i4(3, :, :, :)))

      team_max_i = local_max_i
      sync all

      if (this_image() == 1) then
         dsp_max_i = team_max_i
         do img = 2, num_images()
            dsp_max_i(1) = max(dsp_max_i(1), team_max_i(1)[img])
            dsp_max_i(2) = max(dsp_max_i(2), team_max_i(2)[img])
            dsp_max_i(3) = max(dsp_max_i(3), team_max_i(3)[img])
         end do
         team_max_i = dsp_max_i
      end if
      sync all

      dsp_max(1) = real(team_max_i(1)[1], kind=real64) * step_coarse
      dsp_max(2) = real(team_max_i(2)[1], kind=real64) * step_coarse
      dsp_max(3) = real(team_max_i(3)[1], kind=real64) * step_coarse
      sync all
   end subroutine compute_max_displacement

   ! ===========================================================================
   ! Tile Two-Pass Scheduler (exact D_tile_i_all/tile_manager.f90)
   ! ===========================================================================
#ifdef IC_LIGHTCONE
   subroutine execute_tile_twopass(noise_c_in, base_in, density_c_in, coarse_pot_in, rx_in, ry_in, rank_blk_start, &
                                   stime_in, s2a_in, s2chi_in)
#else
   subroutine execute_tile_twopass(noise_c_in, base_in, density_c_in, coarse_pot_in, rx_in, ry_in, rank_blk_start)
#endif
      real(real64), intent(in) :: noise_c_in(0:ncic-1, 0:ncic-1, 0:ncic-1), base_in(0:ncic-1, 0:ncic-1, 0:ncic-1)
      real(real32), intent(in) :: density_c_in(1:ncic, 1:ncic, 1:ncic), coarse_pot_in(1:ncic, 1:ncic, 1:ncic)
      integer, intent(in) :: rx_in, ry_in, rank_blk_start(3)
#ifdef IC_LIGHTCONE
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)
      integer :: ic, jc, kc
      real(real64) :: dr_val
#endif

      type(noise_ring_buffer) :: win
      real(real64), allocatable :: patch_s(:, :, :), patch_c(:, :, :), core(:, :, :)
      real(real32), allocatable :: tile_density(:, :, :), patch_f(:, :, :)
      real(real64), allocatable :: delta_q_blk(:, :, :, :)
      integer :: itx, ity, itz, tile_f, tile_block_start(3), bz_start, bz_end
      integer :: bx, by, bz, owner(3), ot(3), os_c(3), shift(3), lo(3), hi(3)
      integer :: i, j, k, gx, gy, gz

      call init_ring_buffer(win, rx_in, ry_in)
      tile_f = blocks_per_tile * block_f
      allocate(tile_density(-buffer_f:tile_f+buffer_f-1, -buffer_f:tile_f+buffer_f-1, -buffer_f:tile_f+buffer_f-1))
      allocate(patch_s(0:ns-1, 0:ns-1, 0:ns-1), patch_c(0:ns_c-1, 0:ns_c-1, 0:ns_c-1))
      allocate(core(0:block_f-1, 0:block_f-1, 0:block_f-1))
      allocate(patch_f(1:ns, 1:ns, 1:ns))
      allocate(delta_q_blk(1:3, 1:np_block, 1:np_block, 1:np_block))

      do itz = 0, nnt_i - 1
         bz_start = rank_blk_start(3) + itz * blocks_per_tile
         bz_end = bz_start + blocks_per_tile - 1
         call update_ring_for_tile_layer(win, bz_start - 1, bz_end + 1)
         do ity = 0, nnt_i - 1
            do itx = 0, nnt_i - 1
               tile_block_start = rank_blk_start + [itx, ity, itz] * blocks_per_tile

               ! Pass 1: gather owner-block RKF cores into tile + halo density window
               do bz = -1, blocks_per_tile
                  do by = -1, blocks_per_tile
                     do bx = -1, blocks_per_tile
                        owner = tile_block_start + [bx, by, bz]
                        call extract_block_patch_s(win, owner(1), owner(2), owner(3), patch_s)
                        ot = modulo(owner, nb) * block_f
                        os_c = ot / 2 - buffer_c
                        do k = 0, ns_c - 1
                           gz = modulo(os_c(3) + k, ncic)
                           do j = 0, ns_c - 1
                              gy = modulo(os_c(2) + j, ncic)
                              do i = 0, ns_c - 1
                                 gx = modulo(os_c(1) + i, ncic)
                                 patch_c(i, j, k) = noise_c_in(gx, gy, gz)
                              end do
                           end do
                        end do
                        call compute_block_rkf_core(patch_s, patch_c, base_in, ot, core)
                        if (.not. all(ieee_is_finite(core))) error stop 'ic_multi: nonfinite RKF core'

                        shift = [bx, by, bz] * block_f
                        lo = max(shift, -buffer_f)
                        hi = min(shift + block_f - 1, tile_f + buffer_f - 1)
                        do k = lo(3), hi(3)
                           do j = lo(2), hi(2)
                              tile_density(lo(1):hi(1), j, k) = &
                                 real(core(lo(1)-shift(1):hi(1)-shift(1), j-shift(2), k-shift(3)), real32)
                           end do
                        end do
                     end do
                  end do
               end do

#ifdef IC_LIGHTCONE
               ! Scale tile fine density (interior + periodic halo) after R4 conversion, before B solve
               !$omp parallel do collapse(3) default(shared) private(ic, jc, kc, gx, gy, gz, dr_val)
               do kc = -buffer_c, tile_f / 2 + buffer_c - 1
                  do jc = -buffer_c, tile_f / 2 + buffer_c - 1
                     do ic = -buffer_c, tile_f / 2 + buffer_c - 1
                        gx = modulo(tile_block_start(1) * block_c + ic, ncic)
                        gy = modulo(tile_block_start(2) * block_c + jc, ncic)
                        gz = modulo(tile_block_start(3) * block_c + kc, ncic)
                        dr_val = real(eval_lightcone_d_ratio_r4(gx, gy, gz, stime_in, s2a_in, s2chi_in), real64)
                        tile_density(2*ic:2*ic+1, 2*jc:2*jc+1, 2*kc:2*kc+1) = &
                           tile_density(2*ic:2*ic+1, 2*jc:2*jc+1, 2*kc:2*kc+1) * dr_val
                     end do
                  end do
               end do
               !$omp end parallel do
#endif

               ! Pass 2: local B potential residual & I4 displacement quantization
               do bz = 0, blocks_per_tile - 1
                  do by = 0, blocks_per_tile - 1
                     do bx = 0, blocks_per_tile - 1
                        lo = [bx, by, bz] * block_f - buffer_f
                        hi = lo + ns - 1
                        patch_f = tile_density(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3))
                        owner = tile_block_start + [bx, by, bz]
                        call solve_block_b(patch_f, density_c_in, coarse_pot_in, owner(1), owner(2), owner(3), delta_q_blk)
                        if (.not. all(ieee_is_finite(delta_q_blk))) error stop 'ic_multi: nonfinite delta_q'
                        owner = owner - rank_blk_start
                        call store_block_delta_q(owner(1), owner(2), owner(3), delta_q_blk)
                     end do
                  end do
               end do
            end do
         end do
      end do

      call release_ring_buffer(win)
      deallocate(tile_density, patch_s, patch_c, core, patch_f, delta_q_blk)
   end subroutine execute_tile_twopass

   ! ===========================================================================
   ! Particle Packing & Header ABI (exact D_tile_i_all/particle_packer.f90)
   ! ===========================================================================
#ifdef IC_LIGHTCONE
   subroutine execute_particle_packing(rx_in, ry_in, rz_in, stime_in, s2a_in, s2chi_in)
#else
   subroutine execute_particle_packing(rx_in, ry_in, rz_in)
#endif
      integer, intent(in) :: rx_in, ry_in, rz_in
#ifdef IC_LIGHTCONE
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)
      real(real32) :: vf_cell
      real(real64) :: px, py, pz
#endif

      real(real32) :: vf, vmax(3), svz(500, 2), svr(100, 2)
      real(real64) :: dsp_max(3), xq(3), dsp(3), sigma_vf, sigma_vc
      integer :: nlayer, ilayer, i, j, k, itx, ity, itz, g(3), tile_origin(3), iq_halo(3), img
      integer :: u, ios, u_xp, u_vp, u_np, u_id, u_info
      integer(int64) :: idx, npmax, nptot, ng64, iq_pid(3)
      integer, allocatable :: rhoce(:, :, :)
      integer(int8), allocatable :: rholocal(:, :, :)
      integer(int64), allocatable :: idx_ex_r(:, :), pp_l(:, :), pp_r(:, :), ppe_l(:, :), ppe_r(:, :), pid(:)
#ifdef ZIPX
      integer(izipx), allocatable :: xp(:, :)
#else
      integer(2), allocatable :: xp(:, :)
#endif
      real(real32), allocatable :: vp(:, :)
      real(real64), allocatable :: halo_z_lo(:, :, :, :), halo_z_hi(:, :, :, :)
      real(real64), allocatable :: halo_y_lo(:, :, :, :), halo_y_hi(:, :, :, :)
      real(real64), allocatable :: halo_x_lo(:, :, :, :), halo_x_hi(:, :, :, :)
      integer :: loc(3), lx, ly, lz

      sim%z_i = z_checkpoint(sim%cur_checkpoint)
      sim%a = 1. / (1 + sim%z_i)
      vf = vfactor(sim%a)
      call compute_max_displacement(dsp_max)
      if (maxval(dsp_max) >= real(npb_i, real64) / np_nc) then
         error stop 'ic_multi: displacement exceeds candidate halo'
      end if
      vmax = real(dsp_max * ratio_cs * vf, real32)
      sim%dt_vmax = 9999.
      if (maxval(vmax) > 0.) sim%dt_vmax = vbuf * 16. / maxval(vmax)
      sim%vz_max = vmax(3)
      nlayer = 2 * ceiling(dsp_max(3) * np_nc) + 3

      sim%nplocal = 0; sim%npglobal = 0
      sim%izipx = izipx; sim%izipv = izipv; sim%image = image
      sim%nn = nn; sim%nnt = nnt; sim%nt = nt; sim%ncell = nt * nnt; sim%ncb = ncb
      sim%timestep = 0; sim%cur_checkpoint = 1; sim%cur_halofind = 1
      sim%cur_powerpoint = 1; sim%calculate_PK = calculate_PK; sim%cic_iapm = 0
      sim%t = 0.; sim%tau = 0.
      sim%dt_pm1 = 9999.; sim%dt_pm2 = 9999.; sim%dt_pm3 = 9999.; sim%dt_pp = 9999.
      sim%box = box; sim%h0 = h0; sim%s8 = s8
      sim%omega_m = omega_m; sim%omega_l = omega_l; sim%omega_nu = omega_nu
      sim%Mass_nu = real(Mass_nu); sim%m_nu = real(m_nu)
      sim%vsim2phys = (150. / sim%a) * sim%box * sqrt(omega_m) / ng_global

      open(newunit=u, file='./velocity_conversion/sigmav_z.bin', access='stream', status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot open ./velocity_conversion/sigmav_z.bin'
      read(u, iostat=ios) svz
      close(u)
      if (ios /= 0 .or. .not. all(ieee_is_finite(svz))) error stop 'ic_multi: invalid sigmav_z.bin'

      open(newunit=u, file='./velocity_conversion/sigmav_r.bin', access='stream', status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: cannot open ./velocity_conversion/sigmav_r.bin'
      read(u, iostat=ios) svr
      close(u)
      if (ios /= 0 .or. .not. all(ieee_is_finite(svr))) error stop 'ic_multi: invalid sigmav_r.bin'

      sigma_vf = interp_sigmav(sim%a, sim%box / ng_global, svz, svr)
      sigma_vc = interp_sigmav(sim%a, sim%box / nc_global, svz, svr)
      sim%sigma_vres = sqrt(sigma_vf**2 - sigma_vc**2)
      sim%sigma_vi = sim%sigma_vres / sim%vsim2phys / sqrt(3.)
      if (.not. ieee_is_finite(sim%sigma_vi)) error stop 'ic_multi: invalid velocity-dispersion tables'

      if (head) then
         print *, ''
         print *, 'Read velocity dispersion prediction'
         print *, 'sigma_vf(a=', sim%a, ', r=', box / ng_global, 'Mpc/h)=', real(sigma_vf, 4), 'km/s'
         print *, 'sigma_vc(a=', sim%a, ', r=', box / nc_global, 'Mpc/h)=', real(sigma_vc, 4), 'km/s'
         print *, 'sigma_vres=', real(sim%sigma_vres, 4), 'km/s'
         print *, 'sigma_vi =', real(sim%sigma_vi, 4), '(simulation unit)'
      end if

      open(newunit=u_xp, file=output_name('xp'), access='stream', status='new', action='write', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: xp output conflict or open error'
      open(newunit=u_vp, file=output_name('vp'), access='stream', status='new', action='write', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: vp output conflict or open error'
      open(newunit=u_np, file=output_name('np'), access='stream', status='new', action='write', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: np output conflict or open error'
      open(newunit=u_id, file=output_name('id'), access='stream', status='new', action='write', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: id output conflict or open error'

      npmax = 2_int64 * int(npt_i + 2 * npb_i, int64)**3
      allocate(rhoce(1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i))
      allocate(rholocal(1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i))
      allocate(idx_ex_r(1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i))
      allocate(pp_l(nt_i, nt_i), pp_r(nt_i, nt_i), ppe_l(nt_i, nt_i), ppe_r(nt_i, nt_i))
      allocate(xp(3, npmax), vp(3, npmax), pid(npmax))
      ng64 = ng_global

      if (nn_i > 1) then
         allocate(halo_z_lo(1:3, 1-npb_i:np_local+npb_i, 1-npb_i:np_local+npb_i, 1-npb_i:0))
         allocate(halo_z_hi(1:3, 1-npb_i:np_local+npb_i, 1-npb_i:np_local+npb_i, np_local+1:np_local+npb_i))
         allocate(halo_y_lo(1:3, 1-npb_i:np_local+npb_i, 1-npb_i:0, 1:np_local))
         allocate(halo_y_hi(1:3, 1-npb_i:np_local+npb_i, np_local+1:np_local+npb_i, 1:np_local))
         allocate(halo_x_lo(1:3, 1-npb_i:0, 1:np_local, 1:np_local))
         allocate(halo_x_hi(1:3, np_local+1:np_local+npb_i, 1:np_local, 1:np_local))

         do lz = 1 - npb_i, 0
            do ly = 1 - npb_i, np_local + npb_i
               do lx = 1 - npb_i, np_local + npb_i
                  iq_halo = [rx_in, ry_in, rz_in] * np_local + [lx - 1, ly - 1, lz - 1]
                  halo_z_lo(:, lx, ly, lz) = get_delta_q_real(iq_halo)
               end do
            end do
         end do
         do lz = np_local + 1, np_local + npb_i
            do ly = 1 - npb_i, np_local + npb_i
               do lx = 1 - npb_i, np_local + npb_i
                  iq_halo = [rx_in, ry_in, rz_in] * np_local + [lx - 1, ly - 1, lz - 1]
                  halo_z_hi(:, lx, ly, lz) = get_delta_q_real(iq_halo)
               end do
            end do
         end do
         do lz = 1, np_local
            do ly = 1 - npb_i, 0
               do lx = 1 - npb_i, np_local + npb_i
                  iq_halo = [rx_in, ry_in, rz_in] * np_local + [lx - 1, ly - 1, lz - 1]
                  halo_y_lo(:, lx, ly, lz) = get_delta_q_real(iq_halo)
               end do
            end do
         end do
         do lz = 1, np_local
            do ly = np_local + 1, np_local + npb_i
               do lx = 1 - npb_i, np_local + npb_i
                  iq_halo = [rx_in, ry_in, rz_in] * np_local + [lx - 1, ly - 1, lz - 1]
                  halo_y_hi(:, lx, ly, lz) = get_delta_q_real(iq_halo)
               end do
            end do
         end do
         do lz = 1, np_local
            do ly = 1, np_local
               do lx = 1 - npb_i, 0
                  iq_halo = [rx_in, ry_in, rz_in] * np_local + [lx - 1, ly - 1, lz - 1]
                  halo_x_lo(:, lx, ly, lz) = get_delta_q_real(iq_halo)
               end do
            end do
         end do
         do lz = 1, np_local
            do ly = 1, np_local
               do lx = np_local + 1, np_local + npb_i
                  iq_halo = [rx_in, ry_in, rz_in] * np_local + [lx - 1, ly - 1, lz - 1]
                  halo_x_hi(:, lx, ly, lz) = get_delta_q_real(iq_halo)
               end do
            end do
         end do
         sync all
      end if

      do itz = 1, nnt_i
         do ity = 1, nnt_i
            do itx = 1, nnt_i
               tile_origin = ([rx_in, ry_in, rz_in] * nnt_i + [itx - 1, ity - 1, itz - 1]) * npt_i
               rhoce = 0; rholocal = 0
               do ilayer = 0, nlayer - 1
                  !$omp parallel do default(shared) num_threads(ncore) schedule(dynamic,1) private(k,j,i,xq,dsp,g,loc)
                  do k = 1 - npb_i + ilayer, npt_i + npb_i, nlayer
                     do j = 1 - npb_i, npt_i + npb_i
                        do i = 1 - npb_i, npt_i + npb_i
                           xq = ([i, j, k] - 1d0) / np_nc + (0.5d0 / nic) / ratio_cs
                           loc = [itx - 1, ity - 1, itz - 1] * npt_i + [i, j, k]
                           if (nn_i == 1) then
                              dsp = real(I_all_i4(:, modulo(loc(1) - 1, np_local) + 1, &
                                                     modulo(loc(2) - 1, np_local) + 1, &
                                                     modulo(loc(3) - 1, np_local) + 1), kind=real64) * step_coarse
                           else
                              if (loc(1) >= 1 .and. loc(1) <= np_local .and. &
                                  loc(2) >= 1 .and. loc(2) <= np_local .and. &
                                  loc(3) >= 1 .and. loc(3) <= np_local) then
                                 dsp = real(I_all_i4(:, loc(1), loc(2), loc(3)), kind=real64) * step_coarse
                              else if (loc(3) < 1) then
                                 dsp = halo_z_lo(:, loc(1), loc(2), loc(3))
                              else if (loc(3) > np_local) then
                                 dsp = halo_z_hi(:, loc(1), loc(2), loc(3))
                              else if (loc(2) < 1) then
                                 dsp = halo_y_lo(:, loc(1), loc(2), loc(3))
                              else if (loc(2) > np_local) then
                                 dsp = halo_y_hi(:, loc(1), loc(2), loc(3))
                              else if (loc(1) < 1) then
                                 dsp = halo_x_lo(:, loc(1), loc(2), loc(3))
                              else
                                 dsp = halo_x_hi(:, loc(1), loc(2), loc(3))
                              end if
                           end if
                           g = ceiling(xq + dsp)
                           if (any(g < 1 - 2 * ncb_i) .or. any(g > nt_i + 2 * ncb_i)) then
                              error stop 'ic_multi: landing index outside tile'
                           end if
                           rhoce(g(1), g(2), g(3)) = rhoce(g(1), g(2), g(3)) + 1
                        end do
                     end do
                  end do
                  !$omp end parallel do
               end do
               if (maxval(rhoce) > huge(0_int8)) error stop 'ic_multi: cell count exceeds I1 packing counter'
               call spine_tile(rhoce, idx_ex_r, pp_l, pp_r, ppe_l, ppe_r)

               do ilayer = 0, nlayer - 1
#ifdef IC_LIGHTCONE
                  !$omp parallel do default(shared) num_threads(ncore) schedule(dynamic,1) &
                  !$omp& private(k,j,i,xq,dsp,g,idx,iq_pid,loc,vf_cell,px,py,pz)
#else
                  !$omp parallel do default(shared) num_threads(ncore) schedule(dynamic,1) private(k,j,i,xq,dsp,g,idx,iq_pid,loc)
#endif
                  do k = 1 - npb_i + ilayer, npt_i + npb_i, nlayer
                     do j = 1 - npb_i, npt_i + npb_i
                        do i = 1 - npb_i, npt_i + npb_i
                           loc = [itx - 1, ity - 1, itz - 1] * npt_i + [i, j, k]
                           if (nn_i == 1) then
                              dsp = real(I_all_i4(:, modulo(loc(1) - 1, np_local) + 1, &
                                                     modulo(loc(2) - 1, np_local) + 1, &
                                                     modulo(loc(3) - 1, np_local) + 1), kind=real64) * step_coarse
                           else
                              if (loc(1) >= 1 .and. loc(1) <= np_local .and. &
                                  loc(2) >= 1 .and. loc(2) <= np_local .and. &
                                  loc(3) >= 1 .and. loc(3) <= np_local) then
                                 dsp = real(I_all_i4(:, loc(1), loc(2), loc(3)), kind=real64) * step_coarse
                              else if (loc(3) < 1) then
                                 dsp = halo_z_lo(:, loc(1), loc(2), loc(3))
                              else if (loc(3) > np_local) then
                                 dsp = halo_z_hi(:, loc(1), loc(2), loc(3))
                              else if (loc(2) < 1) then
                                 dsp = halo_y_lo(:, loc(1), loc(2), loc(3))
                              else if (loc(2) > np_local) then
                                 dsp = halo_y_hi(:, loc(1), loc(2), loc(3))
                              else if (loc(1) < 1) then
                                 dsp = halo_x_lo(:, loc(1), loc(2), loc(3))
                              else
                                 dsp = halo_x_hi(:, loc(1), loc(2), loc(3))
                              end if
                           end if
                           xq = ([i, j, k] - 1d0) / np_nc + (0.5d0 / nic) / ratio_cs + dsp
                           g = ceiling(xq)
                           rholocal(g(1), g(2), g(3)) = rholocal(g(1), g(2), g(3)) + 1_int8
                           idx = idx_ex_r(g(2), g(3)) - sum(rhoce(g(1):, g(2), g(3))) + rholocal(g(1), g(2), g(3))
                           if (idx < 1 .or. idx > npmax) error stop 'ic_multi: particle index outside tile workspace'
#ifdef ZIPX
                           xp(:, idx) = floor(xq / x_resolution, kind=int64)
#else
                           error stop 'ic_multi: requires -DZIPX'
#endif
#ifdef IC_LIGHTCONE
                           iq_pid = modulo(int(tile_origin, int64) + int([i - 1, j - 1, k - 1], int64), ng64)
                           px = (dble(iq_pid(1)) + 0.5d0) * grid2phys
                           py = (dble(iq_pid(2)) + 0.5d0) * grid2phys
                           pz = (dble(iq_pid(3)) + 0.5d0) * grid2phys
                           vf_cell = vfactor(eval_lightcone_a_r4(px, py, pz, stime_in, s2a_in, s2chi_in))
                           vp(:, idx) = dsp * ratio_cs * vf_cell
#else
                           vp(:, idx) = dsp * ratio_cs * vf
                           iq_pid = modulo(int(tile_origin, int64) + int([i - 1, j - 1, k - 1], int64), ng64)
#endif
                           pid(idx) = iq_pid(1) + ng64 * iq_pid(2) + ng64**2 * iq_pid(3) + 1_int64
                        end do
                     end do
                  end do
                  !$omp end parallel do
               end do

               do k = 1, nt_i
                  do j = 1, nt_i
                     if (pp_l(j, k) < 1 .or. ppe_l(j, k) < 1) error stop 'ic_multi: invalid spine_tile indices'
                     xp(:, pp_l(j, k):pp_r(j, k)) = xp(:, ppe_l(j, k):ppe_r(j, k))
                     vp(:, pp_l(j, k):pp_r(j, k)) = vp(:, ppe_l(j, k):ppe_r(j, k))
                     pid(pp_l(j, k):pp_r(j, k)) = pid(ppe_l(j, k):ppe_r(j, k))
                  end do
               end do

               if (pp_r(nt_i, nt_i) > 0) then
                  if (minval(pid(1:pp_r(nt_i, nt_i))) < 1) error stop 'ic_multi: nonpositive PID detected'
               end if
               write(u_xp) xp(:, 1:pp_r(nt_i, nt_i))
               write(u_vp) vp(:, 1:pp_r(nt_i, nt_i))
               write(u_np) rhoce(1:nt_i, 1:nt_i, 1:nt_i)
               write(u_id) pid(1:pp_r(nt_i, nt_i))
               sim%nplocal = sim%nplocal + pp_r(nt_i, nt_i)
            end do
         end do
      end do

      close(u_xp); close(u_vp); close(u_np); close(u_id)
      if (allocated(halo_z_lo)) deallocate(halo_z_lo)
      if (allocated(halo_z_hi)) deallocate(halo_z_hi)
      if (allocated(halo_y_lo)) deallocate(halo_y_lo)
      if (allocated(halo_y_hi)) deallocate(halo_y_hi)
      if (allocated(halo_x_lo)) deallocate(halo_x_lo)
      if (allocated(halo_x_hi)) deallocate(halo_x_hi)
      deallocate(rhoce, rholocal, idx_ex_r, pp_l, pp_r, ppe_l, ppe_r, xp, vp, pid)
#ifdef IC_LIGHTCONE
      call write_a_grid_output(rx_in, ry_in, rz_in, stime_in, s2a_in, s2chi_in)
#endif

      sync all
      if (head .or. this_image() == num_images()) print *, 'image', image, ', nplocal', sim%nplocal
      if (this_image() == 1) then
         nptot = 0
         do img = 1, num_images()
            nptot = nptot + sim[img]%nplocal
         end do
         if (nptot /= ng64**3) error stop 'ic_multi: global particle count mismatch'
         sim%npglobal = nptot
      end if
      sync all
      sim%npglobal = sim[1]%npglobal
      sim%mass_p_cdm = real(ng64**3, real64) / sim%npglobal
      if (head) print *, 'npglobal =', sim%npglobal
      if (head) print *, 'sim%mass_p_cdm =', sim%mass_p_cdm
      sync all

      call print_header(sim)

      open(newunit=u_info, file=output_name('info'), access='stream', status='new', action='write', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: info output conflict or open error'
      write(u_info, iostat=ios) sim
      close(u_info)
      if (ios /= 0) error stop 'ic_multi: failed writing info output'
      sync all
   end subroutine execute_particle_packing

   real(real32) function vfactor(a)
      real(real32), intent(in) :: a
      real(real32) :: H, km, lm
      lm = omega_l / omega_m
      km = (1 - omega_m - omega_l) / omega_m
      H = 2 / (3 * sqrt(a**3)) * sqrt(1 + a * km + a**3 * lm)
      vfactor = a**2 * H
   end function vfactor

   real(real32) function interp_sigmav(aa, rr, svz, svr)
      real(real32), intent(in) :: aa, rr, svz(500, 2), svr(100, 2)
      integer(int64) :: ii, i1, i2
      real(real32) :: term_z, term_r
      i1 = 1; i2 = 500
      do while (i2 - i1 > 1)
         ii = (i1 + i2) / 2
         if (aa > svz(ii, 1)) then
            i1 = ii
         else
            i2 = ii
         end if
      end do
      term_z = svz(i1, 2) + (svz(i2, 2) - svz(i1, 2)) * (aa - svz(i1, 1)) / (svz(i2, 1) - svz(i1, 1))
      i1 = 1; i2 = 100
      do while (i2 - i1 > 1)
         ii = (i1 + i2) / 2
         if (rr > svz(ii, 1)) then
            i1 = ii
         else
            i2 = ii
         end if
      end do
      term_r = svr(i1, 2) + (svr(i2, 2) - svr(i1, 2)) * (rr - svr(i1, 1)) / (svr(i2, 1) - svr(i1, 1))
      interp_sigmav = term_z * term_r
   end function interp_sigmav

   subroutine spine_tile(rhoce, idx_ex_r, pp_l, pp_r, ppe_l, ppe_r)
      integer, intent(in) :: rhoce(1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i)
      integer(int64), intent(out) :: idx_ex_r(1-2*ncb_i:nt_i+2*ncb_i, 1-2*ncb_i:nt_i+2*ncb_i)
      integer(int64), intent(out) :: pp_l(nt_i, nt_i), pp_r(nt_i, nt_i), ppe_l(nt_i, nt_i), ppe_r(nt_i, nt_i)
      integer(int64) :: nsum, np_phy
      integer :: igz, igy

      nsum = 0
      do igz = 1 - 2 * ncb_i, nt_i + 2 * ncb_i
         do igy = 1 - 2 * ncb_i, nt_i + 2 * ncb_i
            nsum = nsum + sum(rhoce(:, igy, igz))
            idx_ex_r(igy, igz) = nsum
         end do
      end do
      !$omp parallel do default(shared) private(igz, igy)
      do igz = 1, nt_i
         do igy = 1, nt_i
            ppe_r(igy, igz) = idx_ex_r(igy, igz) - sum(rhoce(nt_i+1:, igy, igz))
         end do
      end do
      !$omp end parallel do
      nsum = 0
      do igz = 1, nt_i
         do igy = 1, nt_i
            pp_l(igy, igz) = nsum + 1
            np_phy = sum(rhoce(1:nt_i, igy, igz))
            nsum = nsum + np_phy
            pp_r(igy, igz) = nsum
            ppe_l(igy, igz) = ppe_r(igy, igz) - np_phy + 1
         end do
      end do
   end subroutine spine_tile

#ifdef IC_LIGHTCONE
   ! ===========================================================================
   ! Lightcone IC Operators (aligned with multi_level_ic/ic_lightcone.f90)
   ! ===========================================================================
   subroutine read_lightcone_history(stime_out, s2a_out, s2chi_out)
      real(real64), intent(out) :: stime_out(istep_max), s2a_out(istep_max), s2chi_out(istep_max)

      real(real64), allocatable :: s2tau_tmp(:)
      real(real64) :: a_chk, history_h_scalar
      integer :: n_step, u, ios

      n_step = int(istep_max)
      if (this_image() == 1) then
         allocate(s2tau_tmp(n_step))
         if (head) print *, 'Reading lightcone expansion history from ' // nupath // 's_a_tau_H.txt'
         open(newunit=u, file=nupath//'s_a_tau_H.txt', status='old', action='read', form='formatted', iostat=ios)
         if (ios /= 0) error stop 'ic_multi: cannot open s_a_tau_H.txt'
         read(u, *, iostat=ios) stime_out
         if (ios /= 0) error stop 'ic_multi: failed reading row 1 (t) of s_a_tau_H.txt'
         read(u, *, iostat=ios) s2a_out
         if (ios /= 0) error stop 'ic_multi: failed reading row 2 (a) of s_a_tau_H.txt'
         read(u, *, iostat=ios) s2tau_tmp
         if (ios /= 0) error stop 'ic_multi: failed reading row 3 (tau) of s_a_tau_H.txt'
         read(u, *, iostat=ios) s2chi_out
         if (ios /= 0) error stop 'ic_multi: failed reading row 4 (chi) of s_a_tau_H.txt'
         read(u, *, iostat=ios) history_h_scalar
         if (ios /= 0) error stop 'ic_multi: s_a_tau_H.txt must contain 5 rows [t,a,tau,chi,H]'
         close(u)

         if (.not. all(ieee_is_finite(stime_out)) .or. .not. all(ieee_is_finite(s2a_out)) .or. &
             .not. all(ieee_is_finite(s2tau_tmp)) .or. .not. all(ieee_is_finite(s2chi_out)) .or. &
             .not. ieee_is_finite(history_h_scalar)) then
            error stop 'ic_multi: s_a_tau_H.txt contains nonfinite values'
         end if
         if (stime_out(1) /= 0.0_real64 .or. stime_out(2) >= 0.0_real64) then
            error stop 'ic_multi: invalid stime origin or step in s_a_tau_H.txt'
         end if
         if (any(stime_out(2:n_step) >= stime_out(1:n_step-1))) then
            error stop 'ic_multi: stime in s_a_tau_H.txt must be strictly decreasing'
         end if
         if (any(s2a_out <= 0.0_real64)) then
            error stop 'ic_multi: s2a in s_a_tau_H.txt must be positive'
         end if
         if (any(s2a_out(2:n_step) > s2a_out(1:n_step-1))) then
            error stop 'ic_multi: s2a in s_a_tau_H.txt must be non-increasing'
         end if
         if (any(s2chi_out < 0.0_real64)) then
            error stop 'ic_multi: s2chi in s_a_tau_H.txt must be nonnegative'
         end if
         if (any(s2chi_out(2:n_step) < s2chi_out(1:n_step-1))) then
            error stop 'ic_multi: s2chi in s_a_tau_H.txt must be non-decreasing'
         end if
         a_chk = real(sim%a, real64)
         if (a_chk > s2a_out(1) .or. a_chk < s2a_out(n_step)) then
            error stop 'ic_multi: checkpoint a is outside s_a_tau_H.txt range'
         end if
         if (head) then
            print *, '  Loaded expansion history'
            print *, '  a   range:', s2a_out(1:3), s2a_out(n_step)
            print *, '  chi range:', s2chi_out(1:3), s2chi_out(n_step)
         end if
         deallocate(s2tau_tmp)
      end if

      call co_broadcast(stime_out, source_image=1)
      call co_broadcast(s2a_out, source_image=1)
      call co_broadcast(s2chi_out, source_image=1)
   end subroutine read_lightcone_history

   pure subroutine grid_xi_bounds(n_pts, dx_pts, xi_min_out, xi_max_out)
      integer, intent(in) :: n_pts
      real(real64), intent(in) :: dx_pts
      real(real64), intent(out) :: xi_min_out, xi_max_out

      real(real64) :: dxmin, dymin, dzmin, dxmax, dymax, dzmax
      integer :: i0, i1

      dxmax = max(abs(0.5d0 * dx_pts - observer_x), abs((dble(n_pts) - 0.5d0) * dx_pts - observer_x))
      dymax = max(abs(0.5d0 * dx_pts - observer_y), abs((dble(n_pts) - 0.5d0) * dx_pts - observer_y))
      dzmax = max(abs(0.5d0 * dx_pts - observer_z), abs((dble(n_pts) - 0.5d0) * dx_pts - observer_z))

      i0 = max(0, min(n_pts - 1, int(floor(observer_x / dx_pts - 0.5d0))))
      i1 = min(n_pts - 1, i0 + 1)
      dxmin = min(abs((dble(i0) + 0.5d0) * dx_pts - observer_x), abs((dble(i1) + 0.5d0) * dx_pts - observer_x))

      i0 = max(0, min(n_pts - 1, int(floor(observer_y / dx_pts - 0.5d0))))
      i1 = min(n_pts - 1, i0 + 1)
      dymin = min(abs((dble(i0) + 0.5d0) * dx_pts - observer_y), abs((dble(i1) + 0.5d0) * dx_pts - observer_y))

      i0 = max(0, min(n_pts - 1, int(floor(observer_z / dx_pts - 0.5d0))))
      i1 = min(n_pts - 1, i0 + 1)
      dzmin = min(abs((dble(i0) + 0.5d0) * dx_pts - observer_z), abs((dble(i1) + 0.5d0) * dx_pts - observer_z))

      xi_min_out = sqrt(dxmin**2 + dymin**2 + dzmin**2)
      xi_max_out = sqrt(dxmax**2 + dymax**2 + dzmax**2)
   end subroutine grid_xi_bounds

   subroutine validate_lightcone_coverage(stime_in, s2a_in, s2chi_in)
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)

      real(real64) :: xi_min_c, xi_max_c, xi_min_a, xi_max_a, xi_min_all, xi_max_all
      real(real64) :: t_chi_min, t_chi_max, t3_min, t3_max, a_min_64, a_max_64, d_min_64, d_max_64
      real(real32) :: vf_min, vf_max
      integer :: n_step

      n_step = int(istep_max)
      a_checkpoint_lc = real(sim%a, real64)
      t_checkpoint_lc = find_t_from_a(a_checkpoint_lc, stime_in, s2a_in)
      if (.not. ieee_is_finite(t_checkpoint_lc)) error stop 'ic_multi: nonfinite t_checkpoint'

      call grid_xi_bounds(ncic, grid2phys, xi_min_c, xi_max_c)
      call grid_xi_bounds(n_agrid_global, dx_agrid, xi_min_a, xi_max_a)
      xi_min_all = min(xi_min_c, xi_min_a)
      xi_max_all = max(xi_max_c, xi_max_a)

      if (.not. ieee_is_finite(xi_min_all) .or. .not. ieee_is_finite(xi_max_all) .or. &
          xi_min_all < s2chi_in(1) .or. xi_max_all > s2chi_in(n_step)) then
         if (head) then
            print *, '  ERROR: lightcone lookup out of chi coverage:'
            print *, '    xi range    =', xi_min_all, xi_max_all, ' Mpc/h'
            print *, '    s2chi range =', minval(s2chi_in), maxval(s2chi_in), ' Mpc/h'
         end if
         sync all
         error stop 'ic_multi: lightcone lookup out of coverage or nonfinite'
      end if

      t_chi_min = find_t_from_chi(xi_max_all, stime_in, s2chi_in)
      t_chi_max = find_t_from_chi(xi_min_all, stime_in, s2chi_in)
      t3_min = t_chi_min + t_checkpoint_lc
      t3_max = t_chi_max + t_checkpoint_lc
      a_min_64 = find_a_from_t(t3_min, stime_in, s2a_in)
      a_max_64 = find_a_from_t(t3_max, stime_in, s2a_in)

      if (.not. ieee_is_finite(t_chi_min) .or. .not. ieee_is_finite(t_chi_max) .or. &
          .not. ieee_is_finite(t3_min) .or. .not. ieee_is_finite(t3_max) .or. &
          .not. ieee_is_finite(a_min_64) .or. .not. ieee_is_finite(a_max_64)) then
         error stop 'ic_multi: lightcone lookup out of coverage or nonfinite'
      end if
      if (a_min_64 <= 0.0_real64 .or. a_max_64 > sim%a) then
         error stop 'ic_multi: lightcone lookup out of coverage or nonfinite'
      end if
      if (t3_min <= stime_in(n_step)) then
         if (head) then
            print *, '  WARNING: lightcone t3 falls below tabulated range (t_min =', stime_in(n_step), ')'
         end if
         sync all
         error stop 'ic_multi: lightcone t3 falls below tabulated expansion history'
      end if

      d_min_64 = Dgrow_ratio(a_checkpoint_lc, a_min_64)
      d_max_64 = Dgrow_ratio(a_checkpoint_lc, a_max_64)
      vf_min = vfactor(real(a_min_64, real32))
      vf_max = vfactor(real(a_max_64, real32))
      if (.not. ieee_is_finite(d_min_64) .or. .not. ieee_is_finite(d_max_64) .or. &
          d_min_64 <= 0.0_real64 .or. d_max_64 <= 0.0_real64 .or. &
          .not. ieee_is_finite(vf_min) .or. .not. ieee_is_finite(vf_max)) then
         error stop 'ic_multi: lightcone lookup out of coverage or nonfinite'
      end if

      if (head) then
         print *, ''
         print *, 'Validating lightcone scale-factor and growth-ratio coverage (on-the-fly, 0 3D arrays)...'
         print *, '  Checkpoint: a =', a_checkpoint_lc, ', t =', t_checkpoint_lc
         print *, '  Maximum chi (box) =', xi_max_all, ' Mpc/h'
         print *, '  a_lc bounds:', real(a_min_64, real32), real(a_max_64, real32), ' (a =', a_checkpoint_lc, ')'
         print *, '  D_ratio bounds:', real(d_min_64, real32), real(d_max_64, real32)
         print *, '  a_grid per-image resolution:', n_agrid_local, '^3 (global', n_agrid_global, '^3)'
      end if
   end subroutine validate_lightcone_coverage

   pure real(real32) function eval_lightcone_a_r4(px, py, pz, stime_in, s2a_in, s2chi_in)
      real(real64), intent(in) :: px, py, pz
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)

      real(real64) :: xi, t_chi, t3, a2_lc

      xi = sqrt((px - observer_x)**2 + (py - observer_y)**2 + (pz - observer_z)**2)
      t_chi = find_t_from_chi(xi, stime_in, s2chi_in)
      t3 = t_chi + t_checkpoint_lc
      a2_lc = find_a_from_t(t3, stime_in, s2a_in)
      eval_lightcone_a_r4 = real(a2_lc, real32)
   end function eval_lightcone_a_r4

   pure real(real32) function eval_lightcone_d_ratio_r4(gx, gy, gz, stime_in, s2a_in, s2chi_in)
      integer, intent(in) :: gx, gy, gz
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)

      real(real64) :: px, py, pz, xi, t_chi, t3, a2_lc

      px = (dble(gx) + 0.5d0) * grid2phys
      py = (dble(gy) + 0.5d0) * grid2phys
      pz = (dble(gz) + 0.5d0) * grid2phys
      xi = sqrt((px - observer_x)**2 + (py - observer_y)**2 + (pz - observer_z)**2)
      t_chi = find_t_from_chi(xi, stime_in, s2chi_in)
      t3 = t_chi + t_checkpoint_lc
      a2_lc = find_a_from_t(t3, stime_in, s2a_in)
      eval_lightcone_d_ratio_r4 = real(Dgrow_ratio(a_checkpoint_lc, a2_lc), real32)
   end function eval_lightcone_d_ratio_r4

   subroutine apply_lightcone_to_coarse_density(dens_c, stime_in, s2a_in, s2chi_in)
      real(real32), intent(inout) :: dens_c(1:ncic, 1:ncic, 1:ncic)
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)
      integer :: i, j, k

      !$omp parallel do collapse(3) default(shared) private(i, j, k)
      do k = 1, ncic
         do j = 1, ncic
            do i = 1, ncic
               dens_c(i, j, k) = dens_c(i, j, k) * &
                  real(eval_lightcone_d_ratio_r4(i - 1, j - 1, k - 1, stime_in, s2a_in, s2chi_in), real64)
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine apply_lightcone_to_coarse_density

   subroutine write_a_grid_output(rx_in, ry_in, rz_in, stime_in, s2a_in, s2chi_in)
      integer, intent(in) :: rx_in, ry_in, rz_in
      real(real64), intent(in) :: stime_in(istep_max), s2a_in(istep_max), s2chi_in(istep_max)

      integer :: u_ag, ios, xs, ys, ye, zs, ze, i, j, k, n_sample
      real(real32), allocatable :: a_row(:)
      real(real32) :: a_sample(0:3), ag_min, ag_max
      real(real64) :: px, py, pz

      xs = rx_in * n_agrid_local
      ys = ry_in * n_agrid_local
      ye = ys + n_agrid_local - 1
      zs = rz_in * n_agrid_local
      ze = zs + n_agrid_local - 1

      allocate(a_row(0:n_agrid_local-1))
      ag_min = huge(1.0_real32)
      ag_max = -huge(1.0_real32)
      n_sample = min(4, n_agrid_local)

      if (head) print *, '  write a_grid into file', output_name('a_grid')
      open(newunit=u_ag, file=output_name('a_grid'), access='stream', form='unformatted', &
           status='new', action='write', iostat=ios)
      if (ios /= 0) error stop 'ic_multi: a_grid output conflict or open error'
      do k = zs, ze
         pz = (dble(k) + 0.5d0) * dx_agrid
         do j = ys, ye
            py = (dble(j) + 0.5d0) * dx_agrid
            !$omp parallel do default(shared) private(i, px)
            do i = 0, n_agrid_local - 1
               px = (dble(xs + i) + 0.5d0) * dx_agrid
               a_row(i) = eval_lightcone_a_r4(px, py, pz, stime_in, s2a_in, s2chi_in)
            end do
            !$omp end parallel do
            ag_min = min(ag_min, minval(a_row))
            ag_max = max(ag_max, maxval(a_row))
            if (head .and. j == ys .and. k == zs) then
               a_sample(0:n_sample-1) = a_row(0:n_sample-1)
            end if
            write(u_ag, iostat=ios) a_row
            if (ios /= 0) error stop 'ic_multi: failed writing a_grid output'
         end do
      end do
      close(u_ag, iostat=ios)
      if (ios /= 0) error stop 'ic_multi: failed closing a_grid output'
      deallocate(a_row)

      if (head) then
         print *, '  a_grid', a_sample(0:n_sample-1), ag_max / sim%a, ag_min / sim%a
         print *, '  a_grid saved to', output_name('a_grid')
      end if
   end subroutine write_a_grid_output

   pure real(real32) function Dgrow_ratio(a1, a2)
      real(real64), intent(in) :: a1, a2
      real(real32), parameter :: om = omega_m
      real(real32), parameter :: ol = omega_l
      real(real32) :: ga1, ga2, hsq1, hsq2, oma1, oma2, ola1, ola2

      hsq1 = om / a1**3 + (1 - om - ol) / a1**2 + ol
      oma1 = om / (a1**3 * hsq1)
      ola1 = ol / hsq1
      ga1 = 2.5 * oma1 / (oma1**(4. / 7) - ola1 + (1 + oma1 / 2) * (1 + ola1 / 70))

      hsq2 = om / a2**3 + (1 - om - ol) / a2**2 + ol
      oma2 = om / (a2**3 * hsq2)
      ola2 = ol / hsq2
      ga2 = 2.5 * oma2 / (oma2**(4. / 7) - ola2 + (1 + oma2 / 2) * (1 + ola2 / 70))

      Dgrow_ratio = (a2 * ga2) / (a1 * ga1)
   end function Dgrow_ratio

   pure real(real32) function find_t_from_chi(chi_in, stime_in, s2chi_in)
      real(real64), intent(in) :: chi_in, stime_in(istep_max), s2chi_in(istep_max)
      real(real64) :: chi1, chi2, t_lo, t_hi
      integer :: il, ir, imid

      il = 1
      ir = int(istep_max)
      do while (ir - il > 1)
         imid = (il + ir) / 2
         if (s2chi_in(imid) > chi_in) then
            ir = imid
         else
            il = imid
         end if
      end do

      chi1 = s2chi_in(il)
      chi2 = s2chi_in(il + 1)
      t_lo = stime_in(il)
      t_hi = stime_in(il + 1)

      if (chi2 > chi1) then
         find_t_from_chi = t_lo + (t_hi - t_lo) * (chi_in - chi1) / (chi2 - chi1)
      else
         find_t_from_chi = t_lo
      end if
   end function find_t_from_chi

   pure real(real32) function find_a_from_t(t_in, stime_in, s2a_in)
      real(real64), intent(in) :: t_in, stime_in(istep_max), s2a_in(istep_max)
      real(real64) :: a1, a2, t_step, t_lo, t_hi
      integer :: il

      t_step = stime_in(2)
      il = int(max(1_int64, min(istep_max - 1_int64, floor(t_in / t_step, kind=int64) + 1_int64)))

      t_lo = stime_in(il)
      t_hi = stime_in(il + 1)
      a1 = s2a_in(il)
      a2 = s2a_in(il + 1)

      find_a_from_t = a1 + (a2 - a1) / (t_hi - t_lo) * (t_in - t_lo)
   end function find_a_from_t

   pure real(real32) function find_t_from_a(a_in, stime_in, s2a_in)
      real(real64), intent(in) :: a_in, stime_in(istep_max), s2a_in(istep_max)
      real(real64) :: a1, a2, t_lo, t_hi
      integer :: il, ir, imid

      il = 1
      ir = int(istep_max)
      do while (ir - il > 1)
         imid = (il + ir) / 2
         if (s2a_in(imid) < a_in) then
            ir = imid
         else
            il = imid
         end if
      end do

      t_lo = stime_in(il)
      t_hi = stime_in(ir)
      a1 = s2a_in(il)
      a2 = s2a_in(ir)

      if (a2 < a1) then
         find_t_from_a = t_lo + (t_hi - t_lo) * (a_in - a1) / (a2 - a1)
      else
         find_t_from_a = t_lo
      end if
   end function find_t_from_a
#endif

end program initial_conditions
