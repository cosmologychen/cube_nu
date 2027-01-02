subroutine buffer_grid
   use omp_lib
   use variables
   implicit none
   save
   call tic(3)
! #ifdef ZIPX
   call buffer_np
! #endif
   !call buffer_vc
   call redistribute_cdm
   call toc(3)
endsubroutine

! #ifdef ZIPX
subroutine buffer_np
   use omp_lib
   use variables
   implicit none
   save
   integer,allocatable :: sbuf_x(:,:,:,:,:)[:,:,:]
   integer,allocatable :: sbuf_y(:,:,:,:,:)[:,:,:]
   integer,allocatable :: sbuf_z(:,:,:,:,:)[:,:,:]
   integer :: rbuf_x(ncb,nte,nte,nnt,nnt)
   integer :: rbuf_y(nte,ncb,nte,nnt,nnt)
   integer :: rbuf_z(nte,nte,ncb,nnt,nnt)

   call tic(7)
   if (head) then
      print*, 'buffer_np'
   endif
   sync all

   ! x-direction buffer exchange with contiguous packing
   allocate(sbuf_x(ncb,nte,nte,nnt,nnt)[nn,nn,*])
   sync all
   sbuf_x = rhoc(nt-ncb+1:nt,:,:,nnt,:,:)
   sync all
   rbuf_x = sbuf_x(:,:,:,:,:)[inx,icy,icz]
   rhoc(:0,:,:,1,:,:) = rbuf_x
   sync all
   sbuf_x = rhoc(1:ncb,:,:,1,:,:)
   sync all
   rbuf_x = sbuf_x(:,:,:,:,:)[ipx,icy,icz]
   rhoc(nt+1:,:,:,nnt,:,:) = rbuf_x
   sync all
   deallocate(sbuf_x)

   rhoc(:0,:,:,2:,:,:)=rhoc(nt-ncb+1:nt,:,:,:nnt-1,:,:)
   rhoc(nt+1:,:,:,:nnt-1,:,:)=rhoc(1:ncb,:,:,2:,:,:)
   sync all

   ! y-direction buffer exchange with contiguous packing
   allocate(sbuf_y(nte,ncb,nte,nnt,nnt)[nn,nn,*])
   sync all
   sbuf_y = rhoc(:,nt-ncb+1:nt,:,:,nnt,:)
   sync all
   rbuf_y = sbuf_y(:,:,:,:,:)[icx,iny,icz]
   rhoc(:,:0,:,:,1,:) = rbuf_y
   sync all
   sbuf_y = rhoc(:,1:ncb,:,:,1,:)
   sync all
   rbuf_y = sbuf_y(:,:,:,:,:)[icx,ipy,icz]
   rhoc(:,nt+1:,:,:,nnt,:) = rbuf_y
   sync all
   deallocate(sbuf_y)

   rhoc(:,:0,:,:,2:,:)=rhoc(:,nt-ncb+1:nt,:,:,:nnt-1,:)
   rhoc(:,nt+1:,:,:,:nnt-1,:)=rhoc(:,1:ncb,:,:,2:,:)
   sync all

   ! z-direction buffer exchange with contiguous packing
   allocate(sbuf_z(nte,nte,ncb,nnt,nnt)[nn,nn,*])
   sync all
   sbuf_z = rhoc(:,:,nt-ncb+1:nt,:,:,nnt)
   sync all
   rbuf_z = sbuf_z(:,:,:,:,:)[icx,icy,inz]
   rhoc(:,:,:0,:,:,1) = rbuf_z
   sync all
   sbuf_z = rhoc(:,:,1:ncb,:,:,1)
   sync all
   rbuf_z = sbuf_z(:,:,:,:,:)[icx,icy,ipz]
   rhoc(:,:,nt+1:,:,:,nnt) = rbuf_z
   sync all
   deallocate(sbuf_z)

   rhoc(:,:,:0,:,:,2:)=rhoc(:,:,nt-ncb+1:nt,:,:,:nnt-1)
   rhoc(:,:,nt+1:,:,:,:nnt-1)=rhoc(:,:,1:ncb,:,:,2:)
   sync all
   call toc(7)
endsubroutine
! #endif

#ifdef ZIPV
subroutine buffer_vc
   use variables
   implicit none
   save
   call tic(8)
   if (head) print*, 'buffer_vc'
   sync all
   vfield(:,:0,:,:,1,:,:)=vfield(:,nt-ncb+1:nt,:,:,nnt,:,:)[inx,icy,icz]
   vfield(:,:0,:,:,2:,:,:)=vfield(:,nt-ncb+1:nt,:,:,:nnt-1,:,:)
   sync all
   vfield(:,nt+1:,:,:,nnt,:,:)=vfield(:,1:ncb,:,:,1,:,:)[ipx,icy,icz]
   vfield(:,nt+1:,:,:,:nnt-1,:,:)=vfield(:,1:ncb,:,:,2:,:,:)
   sync all
   vfield(:,:,:0,:,:,1,:)=vfield(:,:,nt-ncb+1:nt,:,:,nnt,:)[icx,iny,icz]
   vfield(:,:,:0,:,:,2:,:)=vfield(:,:,nt-ncb+1:nt,:,:,1:nnt-1,:)
   sync all
   vfield(:,:,nt+1:,:,:,nnt,:)=vfield(:,:,1:ncb,:,:,1,:)[icx,ipy,icz]
   vfield(:,:,nt+1:,:,:,:nnt-1,:)=vfield(:,:,1:ncb,:,1:,2:,:)
   sync all
   vfield(:,:,:,:0,:,:,1)=vfield(:,:,:,nt-ncb+1:nt,:,:,nnt)[icx,icy,inz]
   vfield(:,:,:,:0,:,:,2:)=vfield(:,:,:,nt-ncb+1:nt,:,:,:nnt-1)
   sync all
   vfield(:,:,:,nt+1:,:,:,nnt)=vfield(:,:,:,1:ncb,:,:,1)[icx,icy,ipz]
   vfield(:,:,:,nt+1:,:,:,:nnt-1)=vfield(:,:,:,1:ncb,:,:,2:)
   sync all
   call toc(8)
endsubroutine
#endif

subroutine redistribute_cdm
   use omp_lib
   use variables
   implicit none
   save
   integer(8),parameter :: unit8=1
   integer(8) checkxp0,checkxp1,checkpid0,checkpid1
   integer i,iy,iz,tx,ty,tz
   integer(8) expanded,slot,seg_len,src0,dst0
   call tic(9)
   if (head) then
      print*,''
      print*, 'redistribute_cdm'
      call system_clock(t1,t_rate)
   endif
   ! check

! #ifdef ZIPX
   expanded=sum(rhoc*unit8)
   if (expanded>np_image_max) then
      print *, 'image', this_image(), 'physical', sim%nplocal, 'with halo', expanded, 'capacity', np_image_max
      error stop 'particle redistribution exceeds image capacity'
   endif
   overhead_image=expanded/real(np_image_max,8)
! #else
!    overhead_image=sim%nplocal/real(np_image_max,8)
! #endif
   sync all
   if (head) then
      do i=2,nn**3
         overhead_image=max(overhead_image,overhead_image[i])
      enddo
   endif
   sync all
   overhead_image=overhead_image[1]
   sync all
   if (head) then
      print*, '  image overhead',overhead_image*100,'% full'
      print*, '  consumed image_buffer =',overhead_image*image_buffer,'/',image_buffer
      tcat(51,istep)=overhead_image*image_buffer
   endif
   sync all

   if (overhead_image>1d0) then
      print*, '  error: too many particles in this image+buffer'
! #ifdef ZIPX
      print*, '  ',sum(rhoc*unit8),np_image_max
! #else
!       print*, '  ',sim%nplocal,np_image_max
! #endif
      print*, '  on',this_image()
      print*, '  please set image_buffer larger'
      error stop
   endif

   ! Single-pass backward in-place expansion; buffer gaps and expanded+1: tail
   ! may retain stale values and are overwritten by buffer_x / buffer_v for valid halo slots.
   !checkxp0=sum(xp*unit8)
   !checkpid0=sum(pid)
   call spine_image(rhoc,idx_b_l,idx_b_r,ppl0,pplr,pprl,ppr0,ppl,ppr)
   !$omp parallel sections default(shared) private(tz,ty,tx,iz,iy,seg_len,dst0,src0,slot)
   !$omp section
   do tz=nnt,1,-1
      do ty=nnt,1,-1
         do tx=nnt,1,-1
            do iz=nt,1,-1
               do iy=nt,1,-1
                  seg_len=ppr(iy,iz,tx,ty,tz)-ppl(iy,iz,tx,ty,tz)
                  dst0=ppl0(iy,iz,tx,ty,tz)
                  src0=ppl(iy,iz,tx,ty,tz)
                  if (seg_len<=0_8 .or. dst0==src0) cycle
                  do slot=seg_len,1_8,-1_8
                     xp(:,dst0+slot)=xp(:,src0+slot)
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp section
   do tz=nnt,1,-1
      do ty=nnt,1,-1
         do tx=nnt,1,-1
            do iz=nt,1,-1
               do iy=nt,1,-1
                  seg_len=ppr(iy,iz,tx,ty,tz)-ppl(iy,iz,tx,ty,tz)
                  dst0=ppl0(iy,iz,tx,ty,tz)
                  src0=ppl(iy,iz,tx,ty,tz)
                  if (seg_len<=0_8 .or. dst0==src0) cycle
                  do slot=seg_len,1_8,-1_8
                     vp(:,dst0+slot)=vp(:,src0+slot)
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
# ifdef PID
   !$omp section
   do tz=nnt,1,-1
      do ty=nnt,1,-1
         do tx=nnt,1,-1
            do iz=nt,1,-1
               do iy=nt,1,-1
                  seg_len=ppr(iy,iz,tx,ty,tz)-ppl(iy,iz,tx,ty,tz)
                  dst0=ppl0(iy,iz,tx,ty,tz)
                  src0=ppl(iy,iz,tx,ty,tz)
                  if (seg_len<=0_8 .or. dst0==src0) cycle
                  do slot=seg_len,1_8,-1_8
                     pid(dst0+slot)=pid(src0+slot)
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
# endif
   !$omp end parallel sections
   !checkxp1=sum(xp*unit8)
   !checkpid1=sum(pid)
   !if (checkxp0/=checkxp1) then
   !  print*, '  error in shifting xp back',image,checkxp0,checkxp1
   !  stop
   !endif
   !if (checkpid0/=checkpid1) then
   !  print*, '  error in shifting pid back',image,checkxp0,checkxp1
   !  stop
   !endif
   if (head) then
      call system_clock(t2,t_rate)
      print*, '  elapsed time =',real(t2-t1)/t_rate,'secs'
      print*, ''
   endif
   sync all
   call toc(9)
endsubroutine
