subroutine checkpoint
   use omp_lib
   use variables
   implicit none
   save

   character(100) fn10,fn11,fn12,fn13,fn14,fn15,fn16,fn17,fn18,fn19

#ifdef PID
   integer(pid_disk_kind) id_range(2)
#endif
   if (head) print*, 'checkpoint'

   fn10=output_name('info')
   fn11=output_name('xp')
   fn12=output_name('vp')
   fn13=output_name('np')
   fn14=output_name('vc')
   fn15=output_name('id')

   sim%vsim2phys=(1.5/sim%a)*box*100.*sqrt(omega_m)/ng_global
   sim%sigma_vi=sigma_vi
   !$omp parallelsections default(shared)
   !$omp section
   open(10,file=fn10,status='replace',access='stream'); write(10) sim; close(10)
   !$omp section
   open(11,file=fn11,status='replace',access='stream'); write(11) xp(:,:sim%nplocal); close(11)
   !$omp section
   open(12,file=fn12,status='replace',access='stream'); write(12) vp(:,:sim%nplocal); close(12)
   !$omp section
   open(13,file=fn13,status='replace',access='stream'); write(13) rhoc(1:nt,1:nt,1:nt,:,:,:); close(13)
!!  !$omp section
!!  open(14,file=fn14,status='replace',access='stream'); write(14) vfield(:,1:nt,1:nt,1:nt,:,:,:); close(14)
# ifdef PID
   !$omp section
   open(15,file=fn15,status='replace',access='stream')
   call write_particle_ids(15,sim%nplocal,id_range)
   close(15)
   if (head) print*, 'check PID range: ',id_range
   if (id_range(1)<1) then
      print*, 'pid are not all positive'
   endif
# endif
   !$omp endparallelsections
   !nu
   if (Mass_nu > 0) then
      open(16,file=output_name('steps'),status='replace',access='stream')
      write(16) sPk_step
      !  write(16) z_powerpoint
      write(16) Pk_cb_check
      write(16) a_step
      write(16) tau_step
      write(16) sf_step
      write(16) kh_lin
      write(16) sq_Pk_nu_ic
      close(16)
      if (head) then
         print*,'save s_f:',sf_step(sim%timestep-1),sim%timestep
         print*,'save Pk:',sPk_step(1:4,sim%timestep-1),sPk_step(1:4,sim%timestep-2)
         print*,'save Pk_check:',Pk_cb_check(1:4,sim%cur_powerpoint-1)
         print*,'save a,tau:',a_step(sim%timestep-4:sim%timestep),tau_step(sim%timestep-4:sim%timestep)
      endif
   endif
   if (this_image()==1 .or. this_image()==num_images()) print*,'  image',this_image(),'wrote',sim%nplocal,'CDM particles'
   sync all
endsubroutine
