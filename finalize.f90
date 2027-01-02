subroutine finalize
  use variables
  use cubefft
  use pencil_fft
  use power_nu
  implicit none
#ifdef CUDA
  interface
    subroutine c_pm3_fft_finalize() bind(C, name='c_pm3_fft_finalize')
    end subroutine c_pm3_fft_finalize
    subroutine c_gpu_velocity_finalize() bind(C, name='c_gpu_velocity_finalize')
    end subroutine c_gpu_velocity_finalize
  end interface
#endif
  save
  include 'fftw3.f'
  istep = istep+1
  a_step(istep)=1
  call destroy_cubefft_plan
  call destroy_penfft_plan
#ifdef CUDA
  call c_pm3_fft_finalize()
  call c_gpu_velocity_finalize()
#endif
  
  if (Mass_nu > 0) then
    call get_tf_cb2matter
    deallocate(Gk1,Gk2,Gk3_2,Gk3_4,Gk3_6,Gk3_8)!,Gk3_12)!,Gk3_16)
  endif
  deallocate(xp,vp,rhoc)
  call free_drift_buffers()
#ifdef PID
  deallocate(pid)
#endif
  if (head) then
   open(101,file=output_name('tcat'),status='replace',access='stream')
   write(101) int(sim%timestep,kind=4), tcat(:,:sim%timestep)
   close(101)
  endif
endsubroutine
