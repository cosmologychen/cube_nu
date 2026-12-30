   ! ip(1:m) 为本批有效源槽，1<=m<=w。把交错的 XYZ 拆成三个连续向量。
   subroutine simd_zipx(w,m,ip,frac)
      integer,intent(in) :: w,m
      integer(8),intent(in) :: ip(w)
      real(8),intent(out) :: frac(w,3)
      integer,parameter :: mask_x=int(-2*ishift-1)
      real(8),parameter :: half_bin=rshift+ishift
      integer q,d
      do d=1,3
         !$omp simd
         do q=1,m
            frac(q,d)=(dble(iand(int(xp(d,ip(q))),mask_x))+half_bin)*x_resolution
         enddo
         !$omp end simd
         if (m<w) frac(m+1:w,d)=frac(m,d)
      enddo
   end subroutine

   subroutine simd_load_v(w,m,ip,vel)
      integer,intent(in) :: w,m
      integer(8),intent(in) :: ip(w)
      real(4),intent(out) :: vel(w,3)
      integer q,d
      do d=1,3
         !$omp simd
         do q=1,m
            vel(q,d)=vp(d,ip(q))
         enddo
         !$omp end simd
         if (m<w) vel(m+1:w,d)=vel(m,d)
      enddo
   end subroutine

   ! 有效槽互异。只写回有效粒子，尾部填充不参与散写。
   subroutine simd_store_v(w,m,ip,vel)
      integer,intent(in) :: w,m
      integer(8),intent(in) :: ip(w)
      real(4),intent(in) :: vel(w,3)
      integer q
      !$omp simd
      do q=1,m
         vp(1,ip(q))=vel(q,1)
         vp(2,ip(q))=vel(q,2)
         vp(3,ip(q))=vel(q,3)
      enddo
      !$omp end simd
   end subroutine
