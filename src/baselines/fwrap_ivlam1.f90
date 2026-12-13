! C wrappers for ivLam v1.06 (Russell 2019), zero-rev, built into its own binary
! (its module names clash with ivLam2).
module fwrap1
    use iso_c_binding
    implicit none
contains
    integer(c_int) function c_ivlam1_init(path, n) bind(C, name="c_ivlam1_init")
        character(kind=c_char), intent(in) :: path(*)
        integer(c_int), value :: n
        character(len=:), allocatable :: p
        integer :: i, info
        allocate(character(len=n) :: p)
        do i = 1, n
            p(i:i) = path(i)
        end do
        call ivLam_initialize(0, p, info)
        c_ivlam1_init = info
    end function
    subroutine c_ivlam1_zerorev(r1, r2, tof, direction, v1, v2, info) bind(C, name="c_ivlam1_zerorev")
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: direction
        real(c_double), intent(out) :: v1(3), v2(3)
        integer(c_int), intent(out) :: info
        integer :: ihalf
        call ivLam_zeroRev(r1, r2, tof, direction, v1, v2, info, ihalf)
    end subroutine
end module fwrap1
