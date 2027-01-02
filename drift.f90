subroutine drift
   use, intrinsic :: iso_c_binding, only: c_associated, c_f_pointer, c_ptr
   use cubefft, only: borrow_drift_views
#ifdef PID
   use variables, x_store=>xp_new, v_store=>vp_new, id_store=>pid_new
#else
   use variables, x_store=>xp_new, v_store=>vp_new
#endif
   implicit none


   integer,parameter :: width=16
   integer i,j,k,ilayer,nlayer,bitval(width),lane(8,0:255)
   integer(8) nphysical,tile_stored
   integer(8) idx,np_prev,npcheck,ip,nsrc,idx_ex_r(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb)
   integer(8),allocatable :: idx_base(:,:,:)
   integer(4),allocatable :: rhoce(:,:,:),rholocal(:,:,:)
   integer(8),dimension(nt,nt) :: pp_l,pp_r,ppe_l,ppe_r
   integer(4) vbits,zbits
   real(4) vz_peak
   logical safe_layers
   real(8) sum_c,sum_r,sum_s
   !real,allocatable :: vfield_new(:,:,:,:)
#ifdef ZIPX
   integer(izipx),pointer,contiguous :: xp_new(:,:)
#else
   real(4),pointer,contiguous :: xp_new(:,:)
#endif
#ifdef ZIPV
   integer(izipv),pointer,contiguous :: vp_new(:,:)
#else
   real(4),pointer,contiguous :: vp_new(:,:)
#endif
#ifdef PID
   type(pid_slot),pointer,contiguous :: pid_new(:)
#endif

   if (head) print*,'drift'
   call tic(2)
   call system_clock(t1,t_rate)
   !allocate(vfield_new(3,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb))
   allocate(rhoce(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb))
   allocate(rholocal(1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb,1-2*ncb:nt+2*ncb))
   allocate(idx_base(1:nt,1:nt,1:nt))
   dt_mid=(dt_old+dt)/2
   if (head) print*,'  dt_mid =',dt_mid
   overhead_tile=0
   np_prev=0

   nlayer=2*ceiling(dt_mid*sim%vz_max/ratio_cs)+2
   ! 有效扩展粒子含 buffer。IEEE R4 清除符号位后可直接按整数比较绝对值及非有限量。
   nsrc=idx_b_r(nt+ncb,nt+ncb,nnt,nnt,nnt)
   vbits=0; zbits=0
   !$omp parallel do simd reduction(max:vbits,zbits)
   do ip=1,nsrc
      vbits=max(vbits,ibclr(transfer(vp(1,ip),0),31),ibclr(transfer(vp(2,ip),0),31))
      zbits=max(zbits,ibclr(transfer(vp(3,ip),0),31))
   enddo
   !$omp end parallel do simd
   if (max(vbits,zbits)>=int(z'7f800000')) error stop 'nonfinite velocity before drift'
   vz_peak=transfer(zbits,0.0)
   ! 同层两个源 k 面的目标范围必须不相交。保留原层序以保持格内粒子顺序。
   safe_layers=2*ceiling(abs(dt_mid)*vz_peak/ratio_cs)<nlayer
   print *, 'DRIFT_SCAN image=',image,' vz_peak=',vz_peak,' nlayer=',nlayer,' parallel=',safe_layers

   ! 每个字节中的置位下标按源顺序排列。低 8 路始终先于高 8 路写回。
   do i=1,width
      bitval(i)=ishft(1,i-1)
   enddo
   do i=0,255
      k=0
      do j=1,8
         if (.not.btest(i,j-1)) cycle
         k=k+1
         lane(k,i)=j
      enddo
   enddo

   do itz=1,nnt ! loop over tile
      do ity=1,nnt
         do itx=1,nnt
            sync all
            !if (head) print*,'itx,ity,itz'; sync all
            rhoce=0
            rholocal=0
            ! for empty coarse cells, use previous-step vfield
            !vfield_new=0
            !vfield_new(:,1-ncb:nt+ncb,1-ncb:nt+ncb,1-ncb:nt+ncb)=vfield(:,:,:,:,itx,ity,itz)*weight_v
            sync all
            !if (head) print*,'    density loop'; sync all
            nphysical=0
            do ilayer=0,nlayer-1
               !$omp paralleldo default(shared) schedule(dynamic) private(k,j) if(safe_layers) reduction(+:nphysical)
               do k=1-ncb+ilayer,nt+ncb,nlayer
                  do j=1-ncb,nt+ncb
                     call drift_row(j,k,.false.,nphysical)
                  enddo
               enddo
               !$omp endparalleldo
            enddo ! ilayer
            sync all
            

            call spine_tile(rhoce,idx_ex_r,pp_l,pp_r,ppe_l,ppe_r)
            if (nphysical/=pp_r(nt,nt)) error stop 'drift physical count mismatch'
            overhead_tile=max(overhead_tile,idx_ex_r(nt+2*ncb,nt+2*ncb)/real(np_tile_max))

            if (pp_r(nt,nt)>np_image_max-np_prev) then
               print *, 'image', this_image(), 'tile', itx, ity, itz, 'required', np_prev+pp_r(nt,nt), 'capacity', np_image_max
               error stop 'particle drift exceeds image capacity'
            endif
            call prepare_tile()
            ! 仅对物理目标格做逆向前缀和，halo 到达只计数不暂存。
            do k=1,nt
               do j=1,nt
                  idx=pp_r(j,k)
                  do i=nt,1,-1
                     idx=idx-rhoce(i,j,k)
                     idx_base(i,j,k)=idx
                  enddo
               enddo
            enddo
            do ilayer=0,nlayer-1
               !$omp paralleldo default(shared) schedule(dynamic) private(k,j) if(safe_layers)
               do k=1-ncb+ilayer,nt+ncb,nlayer
                  do j=1-ncb,nt+ncb
                     call drift_row(j,k,.true.)
                  enddo
               enddo
               !$omp endparalleldo
            enddo ! ilayer
            sync all

            if (sum(abs(rholocal-rhoce))/=0) then
               print*,'  warning: density different'
               print*,maxloc(abs(rholocal-rhoce))
               error stop
            endif
#   ifdef PID
            if (tile_stored>0 .and. any(pid_is_zero(pid_new(:tile_stored)))) error stop 'found 0 in pid_new'
#   endif


            ! delete particles
            sync all
            !if (head) print*,'    delete_particle loop'; sync all
            !$omp paralleldo default(shared) schedule(dynamic)&
            !$omp& private(k,j)
            do k=1,nt
               do j=1,nt
                  if (ppe_l(j,k)>ppe_r(j,k)) cycle
                  xp(:,np_prev+pp_l(j,k):np_prev+pp_r(j,k))=xp_new(:,ppe_l(j,k):ppe_r(j,k))
                  vp(:,np_prev+pp_l(j,k):np_prev+pp_r(j,k))=vp_new(:,ppe_l(j,k):ppe_r(j,k))
#     ifdef PID
                  pid(np_prev+pp_l(j,k):np_prev+pp_r(j,k))=pid_new(ppe_l(j,k):ppe_r(j,k))
                  if (any(pid_is_zero(pid_new(ppe_l(j,k):ppe_r(j,k))))) then
                     print*,'found 0 in delete'
                     print*,itx,ity,itz
                     print*,k,j
                     print*,ppe_l(j,k),ppe_r(j,k)
                     print*,pid_new(ppe_l(j,k):ppe_r(j,k))
                     error stop
                  endif
#     endif
               enddo
            enddo
            !$omp endparalleldo
            call release_tile()
            np_prev=np_prev+pp_r(nt,nt)
            ! update rhoc
            rhoc(:,:,:,itx,ity,itz)=0
            rhoc(1:nt,1:nt,1:nt,itx,ity,itz)=rhoce(1:nt,1:nt,1:nt)
            !vfield(:,:,:,:,itx,ity,itz)=0
            !vfield(:,1:nt,1:nt,1:nt,itx,ity,itz)=vfield_new(:,1:nt,1:nt,1:nt)
         enddo
      enddo
   enddo ! end looping over tiles
   call free_drift_buffers()
   sim%nplocal=np_prev
# ifdef PID
   if (sim%nplocal>0 .and. invalid_particle_ids(sim%nplocal)) then
      call report_invalid_ids(sim%nplocal)
      error stop
   endif
# endif
   !sim%nplocal=sum(rhoc(1:nt,1:nt,1:nt,:,:,:))
   !print*, iright,sum(rhoc(1:nt,1:nt,1:nt,:,:,:))
   !error stop
   sync all

   ! calculate std of the velocity field
   !cum=cumsum6(rhoc)
   call spine_image(rhoc,idx_b_l,idx_b_r,ppl0,pplr,pprl,ppr0,ppl,ppr)
   
   if (head) then
      do i=1,nn**3
         overhead_tile=max(overhead_tile,overhead_tile[i])
      enddo
   endif
   sync all
   overhead_tile=overhead_tile[1]
   sync all

   if (head) then
      print*, '  tile overhead',overhead_tile*100,'% full'
      print*, '  consumed tile_buffer =',overhead_tile*tile_buffer,'/',tile_buffer
      tcat(52,istep)=overhead_tile*tile_buffer
      print*, '  clean buffer of rhoc'
   endif

   if (head) then
      npcheck=0
      do i=1,nn**3
         npcheck=npcheck+sim[i]%nplocal
      enddo
      print*, '  npcheck,npglobal=', npcheck,sim%npglobal
      call system_clock(t2,t_rate)
      print*, '  elapsed time =',real(t2-t1)/t_rate,'secs'
      print*, ''
   endif
   deallocate(rhoce,rholocal,idx_base)
   call toc(2)
   sync all

contains

   subroutine prepare_tile()
      tile_stored=pp_r(nt,nt)
      ppe_l=pp_l
      ppe_r=pp_r
      call acquire_tile(max(1_8,tile_stored))
#ifdef PID
      pid_new=empty_pid
#endif
   end subroutine prepare_tile

   subroutine acquire_tile(slots)
      integer(8), intent(in) :: slots
      type(c_ptr) x_address,v_address,id_address

      call borrow_drift_views(slots,x_address,v_address,id_address)
      if (.not.c_associated(x_address)) then
         call reserve_drift_buffers(slots)
         call bind_tile_buffers(slots)
         return
      endif
      call c_f_pointer(x_address,xp_new,[3_8,slots])
      call c_f_pointer(v_address,vp_new,[3_8,slots])
#ifdef PID
      call c_f_pointer(id_address,pid_new,[slots])
#endif
   end subroutine acquire_tile

   subroutine bind_tile_buffers(slots)
      integer(8), intent(in) :: slots

      xp_new=>x_store(:,:slots)
      vp_new=>v_store(:,:slots)
#ifdef PID
      pid_new=>id_store(:slots)
#endif
   end subroutine bind_tile_buffers

   subroutine release_tile()
      nullify(xp_new,vp_new)
#ifdef PID
      nullify(pid_new)
#endif
   end subroutine release_tile

   recursive subroutine drift_row(j0,k0,place,physical_count)
      integer,intent(in) :: j0,k0
      logical,intent(in) :: place
      integer(8),optional,intent(inout) :: physical_count
      integer src(3),tile(3),i0,q,b,d,l0,np,n,nhit,tx,ty,tz,inside,bad
      integer mask,lower,upper,nlow,pick(width),ngroup
      integer hx(width),hy(width),hz(width),counts(width)
      integer gx(width),gy(width),gz(width)
      integer(8) base,first,dest
      real(8) s(width,3),x,lo,hi
      logical stay,hit
#ifdef ZIPX
      integer(izipx) xnext(3,width)
      integer(4) code(width),step
      real(4) move4
      real(8) move8,frac
#else
      real(4) xnext(3,width)
#endif
      tile=[itx,ity,itz]
      base=idx_b_l(j0,k0,itx,ity,itz)
      do i0=1-ncb,nt+ncb
         np=rhoc(i0,j0,k0,itx,ity,itz)
         src=[i0,j0,k0]
         do l0=1,np,width
            n=min(width,np-l0+1)
            first=base+l0-1
            ! 每路处理一个粒子。先做 R4 乘除，再把位移提升到 R8。
            do d=1,3
               !$omp simd private(x)
               do q=1,n
#ifdef ZIPX
                  x=(src(d)-1d0)+(iand(int(xp(d,first+q),4),65535)+0.5d0)*x_resolution
#else
                  x=xp(d,first+q)/ratio_cs-(tile(d)-1)*nt
#endif
                  s(q,d)=x+real((dt_mid*vp(d,first+q))/ratio_cs,8)
               enddo
            enddo
            ! ceiling(s) 落在 [a,b] 当且仅当 a-1 < s <= b。合法 buffer 也参与重排。
            if (.not.place) then
               inside=0; bad=0
               !$omp simd private(lo,hi) reduction(+:inside,bad)
               do q=1,n
                  lo=min(s(q,1),s(q,2),s(q,3))
                  hi=max(s(q,1),s(q,2),s(q,3))
                  inside=inside+merge(1,0,lo>0d0.and.hi<=nt)
                  bad=bad+merge(0,1,lo>-2*ncb.and.hi<=nt+2*ncb)
               enddo
               if (bad/=0) then
                  print *, 'particle out of range',image,tile,src,first+1,first+n,bad
                  error stop
               endif
               physical_count=physical_count+inside
            endif
            stay=.true.
            !$omp simd reduction(.and.:stay)
            do q=1,n
               stay=stay.and.s(q,1)>i0-1.and.s(q,1)<=i0.and.s(q,2)>j0-1.and.s(q,2)<=j0 &
                        .and.s(q,3)>k0-1.and.s(q,3)<=k0
            enddo
            if (stay) then
               if (.not.place) then
                  rhoce(i0,j0,k0)=rhoce(i0,j0,k0)+n
                  cycle
               endif
               gx(1)=i0; gy(1)=j0; gz(1)=k0
            else
               !$omp simd
               do q=1,n
                  gx(q)=ceiling(s(q,1)); gy(q)=ceiling(s(q,2)); gz(q)=ceiling(s(q,3))
               enddo
            endif

            if (place) then
               do d=1,3
#ifdef ZIPX
                  ! 等价于 NINT，先截断再按余数判半，恰好半整数时远离零。
                  !$omp simd private(move4,move8,step,frac)
                  do q=1,n
                     move4=dt_mid*vp(d,first+q)
                     move8=real(move4,8)/(x_resolution*ratio_cs)
                     step=int(move8,4)
                     frac=move8-real(step,8)
                     step=step+merge(1,0,frac>=0.5d0)-merge(1,0,frac<=-0.5d0)
                     code(q)=int(xp(d,first+q),4)+step
                  enddo
                  !$omp simd
                  do q=1,n
                     xnext(d,q)=int(ieor(iand(code(q),65535),32768)-32768,izipx)
                  enddo
#else
                  !$omp simd
                  do q=1,n
                     xnext(d,q)=xp(d,first+q)+real((dt_mid*vp(d,first+q))/ratio_cs,8)*ratio_cs
                  enddo
#endif
               enddo
            endif
            ! 同一目标只更新一次计数或写游标。命中的粒子按源顺序写入。
            ngroup=0
            do b=1,n
               if (gx(b)==-2*ncb) cycle
               tx=gx(b); ty=gy(b); tz=gz(b)
               if (stay) then
                  nhit=n
               else
                  nhit=0; mask=0
                  !$omp simd private(hit) reduction(+:nhit,mask)
                  do q=b,n
                     hit=gx(q)==tx.and.gy(q)==ty.and.gz(q)==tz
                     if (hit) gx(q)=-2*ncb
                     nhit=nhit+merge(1,0,hit)
                     mask=mask+merge(bitval(q),0,hit)
                  enddo
               endif
               if (.not.place) then
                  ngroup=ngroup+1
                  hx(ngroup)=tx; hy(ngroup)=ty; hz(ngroup)=tz
                  counts(ngroup)=nhit
               else
                  if (tx<1 .or. tx>nt .or. ty<1 .or. ty>nt .or. tz<1 .or. tz>nt) then
                     rholocal(tx,ty,tz)=rholocal(tx,ty,tz)+nhit
                  else
                     dest=idx_base(tx,ty,tz)+rholocal(tx,ty,tz)
                     rholocal(tx,ty,tz)=rholocal(tx,ty,tz)+nhit
                     if (nhit==n) then
                        do d=1,3
                           !$omp simd
                           do q=1,n
                              xp_new(d,dest+q)=xnext(d,q)
                           enddo
                        enddo
                        vp_new(:,dest+1:dest+n)=vp(:,first+1:first+n)
#ifdef PID
                        pid_new(dest+1:dest+n)=pid(first+1:first+n)
#endif
                     else
                        lower=iand(mask,255); upper=shiftr(mask,8)
                        nlow=popcnt(lower)
                        pick(:nlow)=lane(:nlow,lower)
                        pick(nlow+1:nhit)=8+lane(:nhit-nlow,upper)
                        do d=1,3
                           !$omp simd
                           do q=1,nhit
                              xp_new(d,dest+q)=xnext(d,pick(q))
                              vp_new(d,dest+q)=vp(d,first+pick(q))
                           enddo
                        enddo
#ifdef PID
                        !$omp simd
                        do q=1,nhit
                           pid_new(dest+q)=pid(first+pick(q))
                        enddo
#endif
                     endif
                  endif
               endif
               if (nhit==n) exit
            enddo
            ! 已经合并了全部重复目标，各组写入不同的扩展格。
            if (.not.place) then
               !$omp simd private(tx,ty,tz)
               do q=1,ngroup
                  tx=hx(q); ty=hy(q); tz=hz(q)
                  rhoce(tx,ty,tz)=rhoce(tx,ty,tz)+counts(q)
               enddo
            endif
         enddo
         base=base+np
      enddo
   endsubroutine drift_row
endsubroutine drift
