module pencil_fft_global
   use, intrinsic :: iso_c_binding, only: c_float_complex
   use cubefft, only: borrow_power_fft
   use parameters, only: nfg,nfg_global
   use pencil_fft_c, only: cxyz_global => cxyz, create_penfft_plan, destroy_penfft_plan, pencil_fft_forward
   implicit none
   private
   public :: rho1_global,cxyz_global,create_penfft_plan_global,pencil_fft_forward_global,destroy_penfft_plan_global

   real,allocatable :: rho1_global(:,:,:)[:,:,:]

contains

   subroutine create_penfft_plan_global
      complex(c_float_complex),pointer,contiguous :: work(:,:,:)
      call borrow_power_fft(work)
      call create_penfft_plan(int(nfg),forward_only=.true.,work=work)
   end subroutine create_penfft_plan_global

   subroutine pencil_fft_forward_global
      call pencil_fft_forward(rho1_global)
      ! 功率谱使用归一化后的正变换系数。
      cxyz_global=cxyz_global/nfg_global/nfg_global/nfg_global
   end subroutine pencil_fft_forward_global

   subroutine destroy_penfft_plan_global
      call destroy_penfft_plan
      deallocate(rho1_global)
   end subroutine destroy_penfft_plan_global

end module pencil_fft_global
