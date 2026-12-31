subroutine Green_3D(Gk,nglobal,n1,n2,n3,kshift,apm_soft,apm_range,gridsize)
  use omp_lib
  use parameters
  implicit none
  integer(8) nglobal,n1,n2,n3
  real apm_soft,apm_range,gridsize,Gk(n1,n2,n3)
  integer k1,k2,k3,i1,i2,i3,kshift
  real(8) fftspace(nglobal),kvec(ndim),u2n_2,Dvec(ndim),u2n,ur_cn(ndim),kvec_n(ndim)
  real(8) Uk2_n,kmag_n,y,S_soft,S_range,Rvec_n(ndim)
  ! S(y)=12*y**(-4)*(2-2*cos(y)-y*sin(y)) 的 R8 三点二次表
  integer,parameter :: s_lut_n=15999
  real(8),parameter :: s_lut_y0=0.05d0, s_lut_dy=0.025d0
  real(8),save :: s_lut(s_lut_n)
  logical,save :: s_lut_ready=.false.
  real(8),save :: s_lut_build_time=0d0
  real(8) :: s_lut_t0, s_lut_y
  integer :: s_lut_i
  if (head) then
    call system_clock(t1,t_rate)
    print*,'  Green_3D'
    print*,'    mesh =',int(nglobal,kind=2)
    print*,'    n1,n2,n3 =',int(n1,kind=2),int(n2,kind=2),int(n3,kind=2)
    print*,'    apm_soft, apm_range =',apm_soft,apm_range
    print*,'    gridsize =',gridsize
    print*,'    n_int =',int(n_int,kind=2)
    print*,'    kshift =',kshift
  endif
  sync all

  if (.not.s_lut_ready) then
     s_lut_t0=omp_get_wtime()
     do s_lut_i=1,s_lut_n
        s_lut_y=s_lut_y0+real(s_lut_i-1,8)*s_lut_dy
        s_lut(s_lut_i)=S_exact(s_lut_y)
     enddo
     s_lut_build_time=omp_get_wtime()-s_lut_t0
     s_lut_ready=.true.
     if (head) print '(A,ES14.6,A)','  GREEN_LUT build time =',s_lut_build_time,' secs'
  endif
  fftspace=2*pi*(1./nglobal)*(mod([(k1,k1=1,nglobal)]+nglobal/2-1,nglobal)-nglobal/2)
  !$omp paralleldo default(shared) schedule(dynamic)&
  !$omp& private(k3,k2,k1,kvec,u2n_2,Dvec,u2n,ur_cn,i3,i2,i1,kvec_n,kmag_n,Uk2_n)&
  !$omp& private(y,S_soft,S_range,Rvec_n)
  do k3=1,n3
  do k2=1,n2
  do k1=1,n1
    kvec(1)=fftspace(k1)
    kvec(2)=fftspace(k2+kshift*n2*(icx-1))
    kvec(3)=fftspace(k3+kshift*n3*((icz-1)*nn+icy-1))
    !if (k1*k2*k3==1 .and. kshift==1) then
    !  print*, icx,icy,icz,k1,k2+kshift*n2*(icx-1), k3+kshift*n3*((icz-1)*nn+icy-1), kvec
    !endif
    u2n_2=product(1-sin(kvec/2)**2+(2./15)*sin(kvec/2)**4)
    Dvec=alpha*sin(kvec)+(1-alpha)*sin(2*kvec)/2
    !u2n=0
    ur_cn=0
    do i3=-n_int,n_int
    do i2=-n_int,n_int
    do i1=-n_int,n_int
      kvec_n=kvec+2*pi*[i1,i2,i3]
      kmag_n=norm2(kvec_n)
      Uk2_n=product(merge(1d0,sin(kvec_n/2)/(kvec_n/2),kvec_n==0))**(2*p+2)
      !u2n=u2n+Uk2_n
      y=apm_soft*kmag_n/2
      if (kmag_n==0) then
        S_soft=1
      else
        S_soft=S_lut_eval(y)
      endif
      if (apm_range==0) then
        S_range=0
      elseif (kmag_n==0) then
        S_range=1
      else
        y=apm_range*kmag_n/2
        S_range=S_lut_eval(y)
      endif
      Rvec_n=kvec_n*(S_soft**2-S_range**2)/kmag_n**2
      ur_cn=ur_cn+Uk2_n*Rvec_n
    enddo
    enddo
    enddo
    u2n=product(1-sin(kvec/2)**2+(2./15)*sin(kvec/2)**4);
    Gk(k1,k2,k3)=4*pi*sum(Dvec*ur_cn)/sum(Dvec**2)/u2n**2/gridsize**(ndim-1)
  enddo
  enddo
  enddo
  !$omp endparalleldo
  Gk(::nglobal/2,::nglobal/2,::nglobal/2)=0;
  sync all

  if (head) then
    call system_clock(t2,t_rate)
    print*,'    elapsed time =',real(t2-t1)/t_rate,'secs';
    print*,''
  endif
  sync all

contains

  pure real(8) function S_exact(y)
    implicit none
    real(8),intent(in) :: y
    S_exact=12*(y**-4)*(2-2*cos(y)-y*sin(y))
  endfunction S_exact

  real(8) function S_lut_eval(y)
    implicit none
    real(8),intent(in) :: y
    real(8) :: t, x, w0, w1, w2
    integer :: k
    if (y<s_lut_y0 .or. y>400.0d0) then
       S_lut_eval=S_exact(y)
       return
    endif
    t=(y-s_lut_y0)/s_lut_dy
    k=nint(t)+1
    if (k<2) k=2
    if (k>s_lut_n-1) k=s_lut_n-1
    x=t-dble(k-1)
    w0=0.5d0*x*(x-1d0)
    w1=1d0-x*x
    w2=0.5d0*x*(x+1d0)
    S_lut_eval=w0*s_lut(k-1)+w1*s_lut(k)+w2*s_lut(k+1)
  endfunction S_lut_eval

endsubroutine

subroutine Green_3D_iso(Gk,nglobal,n1,n2,n3,apm_soft,apm_range,gridsize)
  use omp_lib
  use parameters
  implicit none
  integer(8) nglobal,n1,n2,n3
  real apm_soft,apm_range,gridsize
  real Gk(n1,n2,n3)
  integer k1,k2,k3,i1,i2,i3
  real(8) fftspace(nglobal),kvec(ndim),u2n_2,Dvec(ndim),u2n,ur_cn(ndim),kvec_n(ndim)
  real(8) Uk2_n,kmag_n,y,S_soft,S_range,Rvec_n(ndim)

  if (head) then
    call system_clock(t1,t_rate)
    print*,'  Initialize Green''s function'
    print*,'    mesh =',int(nglobal,kind=2)
    print*,'    n1,n2,n3 =',int(n1,kind=2),int(n2,kind=2),int(n3,kind=2)
    print*,'    apm_soft, apm_range =',apm_soft,apm_range
    print*,'    gridsize =',gridsize
    print*,'    n_int =',int(n_int,kind=2)
  endif

  fftspace=2*pi*(1./nglobal)*(mod([(k1,k1=1,nglobal)]+nglobal/2-1,nglobal)-nglobal/2)
  !$omp paralleldo default(shared) schedule(dynamic)&
  !$omp& private(k3,k2,k1,kvec,u2n_2,Dvec,u2n,ur_cn,i3,i2,i1,kvec_n,kmag_n,Uk2_n)&
  !$omp& private(y,S_soft,S_range,Rvec_n)
  do k3=1,n3
  do k2=1,n2
  do k1=1,n1
    kvec=[fftspace(k1),fftspace(k2),fftspace(k3)]
    u2n_2=product(1-sin(kvec/2)**2+(2./15)*sin(kvec/2)**4)
    Dvec=alpha*sin(kvec)+(1-alpha)*sin(2*kvec)/2
    !u2n=0
    ur_cn=0
    do i3=-n_int,n_int
    do i2=-n_int,n_int
    do i1=-n_int,n_int
      kvec_n=kvec+2*pi*[i1,i2,i3]
      kmag_n=norm2(kvec_n)
      Uk2_n=product(merge(1d0,sin(kvec_n/2)/(kvec_n/2),kvec_n==0))**(2*p+2)
      !u2n=u2n+Uk2_n
      y=apm_soft*kmag_n/2
      if (kmag_n==0) then
        S_soft=1
      else
        S_soft=12*(y**-4)*(2-2*cos(y)-y*sin(y))
      endif
      if (apm_range==0) then
        S_range=0
      elseif (kmag_n==0) then
        S_range=1
      else
        y=apm_range*kmag_n/2
        S_range=12*(y**-4)*(2-2*cos(y)-y*sin(y))
      endif
      Rvec_n=kvec_n*(S_soft**2-S_range**2)/kmag_n**2
      Rvec_n=Rvec_n*(kmag_n*nglobal/2-sin(kmag_n*nglobal/2))/(kmag_n*nglobal/2);
      ur_cn=ur_cn+Uk2_n*Rvec_n
    enddo
    enddo
    enddo
    u2n=product(1-sin(kvec/2)**2+(2./15)*sin(kvec/2)**4);
    Gk(k1,k2,k3)=4*pi*sum(Dvec*ur_cn)/sum(Dvec**2)/u2n**2/gridsize**(ndim-1)
  enddo
  enddo
  enddo
  !$omp endparalleldo
  Gk(::nglobal/2,::nglobal/2,::nglobal/2)=0;
  sync all

  if (head) then
    call system_clock(t2,t_rate)
    print*,'    elapsed time =',real(t2-t1)/t_rate,'secs';
    print*,''
  endif
  sync all
endsubroutine
