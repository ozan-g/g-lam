! C-callable wrappers around the Fortran baseline solvers (ivLam2, and the
! Fortran Astrodynamics Toolkit's Gooding / Izzo / Arora-Russell ports).
! All wrappers solve the zero-revolution, prograde (counter-clockwise about +z) problem
! unless an N is given.
module fwrap
    use iso_c_binding
    implicit none
contains

    integer(c_int) function c_ivlam_init(path, n) bind(C, name="c_ivlam_init")
        character(kind=c_char), intent(in) :: path(*)
        integer(c_int), value :: n
        character(len=:), allocatable :: p
        integer :: i, info
        allocate(character(len=n) :: p)
        do i = 1, n
            p(i:i) = path(i)
        end do
        call ivLam_initialize(-1, p, info)
        c_ivlam_init = info
    end function

    ! direction: 1 if 0<theta<pi, -1 if pi<theta<2pi (ivLam convention)
    subroutine c_ivlam_singlen(r1, r2, tof, direction, ntilde, v1, v2, info) bind(C, name="c_ivlam_singlen")
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: direction, ntilde
        real(c_double), intent(out) :: v1(3), v2(3)
        integer(c_int), intent(out) :: info
        real(c_double) :: v1b(3), v2b(3)
        integer :: ihalf
        call ivLam_singleN(r1, r2, tof, direction, ntilde, .false., v1, v2, v1b, v2b, info, ihalf)
    end subroutine

    subroutine c_fat_izzo(r1, r2, tof, long_way, v1, v2, ok) bind(C, name="c_fat_izzo")
        use lambert_module, only: solve_lambert_izzo
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: long_way
        real(c_double), intent(out) :: v1(3), v2(3)
        integer(c_int), intent(out) :: ok
        real(c_double), allocatable :: va(:,:), vb(:,:)
        logical :: st
        call solve_lambert_izzo(r1, r2, tof, 1.0d0, long_way /= 0, 0, va, vb, st)
        ok = merge(1, 0, st)
        if (st) then
            v1 = va(:,1); v2 = vb(:,1)
        end if
    end subroutine

    subroutine c_fat_gooding(r1, r2, tof, long_way, v1, v2, ok) bind(C, name="c_fat_gooding")
        use lambert_module, only: solve_lambert_gooding
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: long_way
        real(c_double), intent(out) :: v1(3), v2(3)
        integer(c_int), intent(out) :: ok
        real(c_double), allocatable :: va(:,:), vb(:,:)
        logical :: st
        call solve_lambert_gooding(r1, r2, tof, 1.0d0, long_way /= 0, 0, va, vb, st)
        ok = merge(1, 0, st)
        if (st) then
            v1 = va(:,1); v2 = vb(:,1)
        end if
    end subroutine

    subroutine c_fat_arora(r1, r2, tof, long_way, v1, v2) bind(C, name="c_fat_arora")
        use lambert_module, only: solve_lambert_arorarussell
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: long_way
        real(c_double), intent(out) :: v1(3), v2(3)
        call solve_lambert_arorarussell(r1, r2, tof, 1.0d0, 1.0d0, 0, long_way /= 0, .true., 1.0d-14, 100, v1, v2)
    end subroutine

    ! Multi-rev: the two solutions for exactly M revolutions. ok = 1 if they exist.
    ! (The toolkit routines compute all revolutions 0..M internally.)
    subroutine c_fat_izzo_m(r1, r2, tof, long_way, m, v1a, v2a, v1b, v2b, ok) bind(C, name="c_fat_izzo_m")
        use lambert_module, only: solve_lambert_izzo
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: long_way, m
        real(c_double), intent(out) :: v1a(3), v2a(3), v1b(3), v2b(3)
        integer(c_int), intent(out) :: ok
        real(c_double), allocatable :: va(:,:), vb(:,:)
        logical :: st
        call solve_lambert_izzo(r1, r2, tof, 1.0d0, long_way /= 0, m, va, vb, st)
        ok = 0
        if (st .and. size(va, 2) >= 2*m + 1) then
            v1a = va(:, 2*m); v2a = vb(:, 2*m); v1b = va(:, 2*m+1); v2b = vb(:, 2*m+1); ok = 1
        end if
    end subroutine

    subroutine c_fat_gooding_m(r1, r2, tof, long_way, m, v1a, v2a, v1b, v2b, ok) bind(C, name="c_fat_gooding_m")
        use lambert_module, only: solve_lambert_gooding
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: long_way, m
        real(c_double), intent(out) :: v1a(3), v2a(3), v1b(3), v2b(3)
        integer(c_int), intent(out) :: ok
        real(c_double), allocatable :: va(:,:), vb(:,:)
        logical :: st
        call solve_lambert_gooding(r1, r2, tof, 1.0d0, long_way /= 0, m, va, vb, st)
        ok = 0
        if (st .and. size(va, 2) >= 2*m + 1) then
            v1a = va(:, 2*m); v2a = vb(:, 2*m); v1b = va(:, 2*m+1); v2b = vb(:, 2*m+1); ok = 1
        end if
    end subroutine

    ! ivLam2, both solutions for |N| = m: A = long-period (Ntilde = +m), B = short-period
    subroutine c_ivlam_both(r1, r2, tof, direction, m, v1a, v2a, v1b, v2b, info) bind(C, name="c_ivlam_both")
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: direction, m
        real(c_double), intent(out) :: v1a(3), v2a(3), v1b(3), v2b(3)
        integer(c_int), intent(out) :: info
        integer :: ihalf
        call ivLam_singleN(r1, r2, tof, direction, m, .true., v1a, v2a, v1b, v2b, info, ihalf)
    end subroutine

    ! ivLam2 velocities with exact first (and optionally second) order sensitivities.
    ! dz(7,6): d z_j / d y_i stored as dz(i, j);  d2z(7,7,6).
    subroutine c_ivlam_derivs(r1, r2, tof, direction, ntilde, second, v1, v2, dz, d2z, info) bind(C, name="c_ivlam_derivs")
        real(c_double), intent(in) :: r1(3), r2(3)
        real(c_double), value :: tof
        integer(c_int), value :: direction, ntilde, second
        real(c_double), intent(out) :: v1(3), v2(3), dz(7,6), d2z(7,7,6)
        integer(c_int), intent(out) :: info
        integer :: ihalf
        call ivLam_NtildeWithDerivs(r1, r2, tof, direction, ntilde, v1, v2, info, ihalf, second /= 0, dz, d2z)
    end subroutine

end module fwrap
