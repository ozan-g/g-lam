! C shims for the 2026-11-27 solver survey (benchmark only; sources in baselines/survey/,
! not redistributed). mu = 1 canonical units. direction: +1 follows r1 x r2.
module fwrap_survey
   use iso_c_binding
   use confluentcontour, only: contour_one
   use lambert_api, only: initialize_lambert, solve_lambert
   use exact_mod_fast, only: exactsolution
   implicit none
contains
   subroutine c_ccs_one(r1,r2,tof,dir,nrev,branch,v1,v2,status) bind(C,name='c_ccs_one')
      real(c_double),intent(in)::r1(3),r2(3)
      real(c_double),value::tof
      integer(c_int),value::dir,nrev,branch
      real(c_double),intent(out)::v1(3),v2(3)
      integer(c_int),intent(out)::status
      integer::s,half
      call contour_one(r1,r2,tof,int(dir),v1,v2,s,half,int(nrev),int(branch))
      status=s
      if(half<0.and.s==0)status=-99
   end subroutine
   subroutine c_ccs_init() bind(C,name='c_ccs_init')
      call initialize_lambert()
   end subroutine
   subroutine c_ccs_api(r1,r2,tof,dir,nrev,branch,v1,v2,status) bind(C,name='c_ccs_api')
      real(c_double),intent(in)::r1(3),r2(3)
      real(c_double),value::tof
      integer(c_int),value::dir,nrev,branch
      real(c_double),intent(out)::v1(3),v2(3)
      integer(c_int),intent(out)::status
      integer::s
      call solve_lambert(r1,r2,tof,1.0_c_double,int(dir),int(nrev),int(branch),v1,v2,s)
      status=s
   end subroutine
   subroutine c_exact(r1,r2,tof,v1,v2) bind(C,name='c_exact')
      real(c_double),intent(in)::r1(3),r2(3)
      real(c_double),value::tof
      real(c_double),intent(out)::v1(3),v2(3)
      real(c_double)::a(3,1),b(3,1),t(1),w1(3,1),w2(3,1),h(3)
      a(:,1)=r1;b(:,1)=r2;t(1)=tof;h=[0.0_c_double,0.0_c_double,1.0_c_double]
      call exactsolution(a,b,t,1.0_c_double,h,w1,w2,1)
      v1=w1(:,1);v2=w2(:,1)
   end subroutine
end module
