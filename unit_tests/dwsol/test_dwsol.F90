!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

! Weights of the dynamically weighted state averaging in src/pcm_util/dwsol.F90
! (DWSol_wgt, DWSol_func): they must sum to 1 and decrease with the energy
! distance |dE| = |E(DWRoot) - E(i)| from the target root (DWTYpe = -1, 1), or
! follow Glover's DWS spline (DWTYpe = 0). The analytic derivatives (DWSol_dfunc,
! and the weight-response terms of DWSol_Der) are checked here against central
! finite differences; finite differences appear only in this test.

module test_dwsol_mod

use fruit
use DWSol, only: DWSCF, DWSolv, DWSol_der, DWSol_dfunc, DWSol_func, DWSol_wgt, nRoots, W_SOLV
use Definitions, only: wp

implicit none
private
public :: test_dwtype_m1_sech2, test_dwtype_1_boltzmann, test_dwtype_0_glover_spline, test_dwsol_derivatives

integer, parameter :: n = 5
real(kind=wp), parameter :: ener(n) = [-1.0_wp, -0.98_wp, -0.95_wp, -0.9_wp, -0.8_wp]

contains

! DWTYpe = -1, dynamically weighted MCSCF of Deskevich, Nesbitt and Werner,
! J. Chem. Phys. 120, 7281 (2004): weights proportional to sech^2(dE/zeta).
! The branch used to compute cosh^2, which grows with |dE|.
subroutine test_dwtype_m1_sech2()

  real(kind=wp), parameter :: zeta = 0.05_wp
  real(kind=wp) :: w(n), ref(n), e_far(n)
  integer :: i, j

  nRoots = n
  DWSCF%do_DW = .true.
  DWSCF%DWType = -1
  DWSCF%DWZeta = zeta

  ! target = lowest root: the weights fall with the root number
  DWSCF%DWRoot = 1
  call DWSol_wgt(1,ener,w)
  call assert_equals(1.0_wp,sum(w),1.0e-12_wp,'DWTYpe=-1: weights sum to 1')
  call assert_true(all(w(1:n-1) > w(2:n)),'DWTYpe=-1: weights decrease with dE')
  do i=1,n
    ref(i) = 1.0_wp/cosh((ener(1)-ener(i))/zeta)**2
  end do
  ref(:) = ref(:)/sum(ref)
  call assert_equals(ref,w,n,1.0e-12_wp,'DWTYpe=-1: weights proportional to sech^2(dE/zeta)')

  ! target in the middle: the weights decrease with |dE| on both sides,
  ! and equal |dE| (roots 1 and 4, 0.05 hartree) gives equal weights
  DWSCF%DWRoot = 3
  call DWSol_wgt(1,ener,w)
  call assert_equals(1.0_wp,sum(w),1.0e-12_wp,'DWTYpe=-1: weights sum to 1 (target root 3)')
  do i=1,n
    do j=1,n
      if (abs(ener(i)-ener(3)) < abs(ener(j)-ener(3))-1.0e-12_wp) &
        call assert_true(w(i) > w(j),'DWTYpe=-1: weight decreases with |dE| (target root 3)')
    end do
  end do
  call assert_equals(w(1),w(4),1.0e-14_wp,'DWTYpe=-1: equal |dE|, equal weights')

  ! a root far away (|dE/zeta| = 2e4, where cosh^2 overflows) gets zero weight, not NaN
  e_far(:) = ener(:)
  e_far(n) = 1.0e3_wp
  DWSCF%DWRoot = 1
  call DWSol_wgt(1,e_far,w)
  call assert_true(all(w == w),'DWTYpe=-1: no NaN for a distant root')
  call assert_equals(1.0_wp,sum(w),1.0e-12_wp,'DWTYpe=-1: weights sum to 1 (distant root)')
  call assert_equals(0.0_wp,w(n),1.0e-300_wp,'DWTYpe=-1: distant root has zero weight')

end subroutine test_dwtype_m1_sech2

! DWTYpe = 1 (Boltzmann factor, the type in use): exp(-zeta*dE^2), normalized
subroutine test_dwtype_1_boltzmann()

  real(kind=wp), parameter :: zeta = 50.0_wp
  real(kind=wp) :: w(n), ref(n)
  integer :: i

  nRoots = n
  DWSCF%do_DW = .true.
  DWSCF%DWType = 1
  DWSCF%DWZeta = zeta
  DWSCF%DWRoot = 1
  call DWSol_wgt(1,ener,w)
  call assert_equals(1.0_wp,sum(w),1.0e-12_wp,'DWTYpe=1: weights sum to 1')
  call assert_true(all(w(1:n-1) > w(2:n)),'DWTYpe=1: weights decrease with dE')
  do i=1,n
    ref(i) = exp(-zeta*(ener(1)-ener(i))**2)
  end do
  ref(:) = ref(:)/sum(ref)
  call assert_equals(ref,w,n,1.0e-12_wp,'DWTYpe=1: weights proportional to exp(-zeta*dE^2)')

end subroutine test_dwtype_1_boltzmann

! DWTYpe = 0, DWS weights of Glover, J. Chem. Phys. 141, 171102 (2014), Eq. (3), with the target
! root as L: equal weights for the target and the roots below it, the cubic spline
! 1 - 3u^2 + 2u^3, u = (E_i - E_target)/zeta, above it, and zero beyond zeta. The branch used to
! taper the roots below the target and to give 1/nRoots to the others (a jump at the target).
subroutine test_dwtype_0_glover_spline()

  real(kind=wp), parameter :: zeta = 0.1_wp
  real(kind=wp) :: w(n), ref(n), uu, f0, fm
  integer :: i

  nRoots = n
  DWSCF%do_DW = .true.
  DWSCF%DWType = 0
  DWSCF%DWZeta = zeta

  ! the function itself: 1 at and below the target, continuous at the target and at zeta
  call assert_equals(1.0_wp,DWSol_func(0.0_wp,DWSCF),1.0e-15_wp,'DWTYpe=0: f = 1 at the target')
  call assert_equals(1.0_wp,DWSol_func(0.3_wp,DWSCF),1.0e-15_wp,'DWTYpe=0: f = 1 for a root below the target')
  f0 = DWSol_func(-1.0e-9_wp,DWSCF)
  call assert_equals(1.0_wp,f0,1.0e-12_wp,'DWTYpe=0: f is continuous at the target')
  call assert_equals(0.5_wp,DWSol_func(-0.5_wp*zeta,DWSCF),1.0e-15_wp,'DWTYpe=0: f = 1/2 at zeta/2 above the target')
  fm = DWSol_func(-zeta*(1.0_wp-1.0e-9_wp),DWSCF)
  call assert_equals(0.0_wp,fm,1.0e-12_wp,'DWTYpe=0: f is continuous at zeta')
  call assert_equals(0.0_wp,DWSol_func(-2.0_wp*zeta,DWSCF),0.0_wp,'DWTYpe=0: f = 0 beyond zeta')

  ! target root 2: roots 1 and 2 equal, roots 3 and 4 tapered (0.03 and 0.08 above), root 5 zero
  DWSCF%DWRoot = 2
  call DWSol_wgt(1,ener,w)
  call assert_equals(1.0_wp,sum(w),1.0e-12_wp,'DWTYpe=0: weights sum to 1')
  call assert_equals(w(1),w(2),1.0e-15_wp,'DWTYpe=0: target and lower root have equal weights')
  call assert_true((w(2) > w(3)) .and. (w(3) > w(4)) .and. (w(4) > 0.0_wp),'DWTYpe=0: weights taper above the target')
  call assert_equals(0.0_wp,w(5),0.0_wp,'DWTYpe=0: root beyond zeta has zero weight')
  do i=1,n
    if (ener(i) <= ener(2)) then
      ref(i) = 1.0_wp
    else
      uu = (ener(i)-ener(2))/zeta
      ref(i) = max(0.0_wp,1.0_wp-3.0_wp*uu**2+2.0_wp*uu**3)
      if (uu >= 1.0_wp) ref(i) = 0.0_wp
    end if
  end do
  ref(:) = ref(:)/sum(ref)
  call assert_equals(ref,w,n,1.0e-12_wp,'DWTYpe=0: weights of Glover, Eq. (3)')

end subroutine test_dwtype_0_glover_spline

! Analytic derivatives against central finite differences (test only):
! - DWSol_dfunc = d DWSol_func / dx for the three types;
! - the weight-response terms of DWSol_Der (DW solvation, mode 2): with F(E) = sum_j D_j w_j(E),
!   DERHII(k) = -dF/dE_k (the sign convention of the DWTYpe = 1 terms, used in MCLR).
subroutine test_dwsol_derivatives()

  real(kind=wp), parameter :: h = 1.0e-6_wp
  integer, parameter :: ntype = 3, types(ntype) = [-1, 0, 1]
  real(kind=wp), parameter :: zetas(ntype) = [0.05_wp, 0.1_wp, 50.0_wp]
  real(kind=wp), parameter :: xs(6) = [-0.07_wp, -0.03_wp, -0.004_wp, 0.004_wp, 0.03_wp, 0.07_wp]
  real(kind=wp), parameter :: dom(n) = [0.3_wp, -1.2_wp, 0.7_wp, 2.0_wp, -0.4_wp]
  real(kind=wp) :: der(n), e1(n), fd, fp, fm, wp1(n), wm1(n), err
  character(len=60) :: msg
  integer :: it, i, k

  nRoots = n
  if (.not. allocated(W_SOLV)) allocate(W_SOLV(n))
  do it=1,ntype
    DWSolv%do_DW = .true.
    DWSolv%DWType = types(it)
    DWSolv%DWZeta = zetas(it)
    DWSolv%DWRoot = 2

    err = 0.0_wp
    do i=1,size(xs)
      fd = (DWSol_func(xs(i)+h,DWSolv)-DWSol_func(xs(i)-h,DWSolv))/(2.0_wp*h)
      err = max(err,abs(fd-DWSol_dfunc(xs(i),DWSolv)))
    end do
    write(msg,'(A,I0,A)') 'DWTYpe=',types(it),': dDWSol_func/dx analytic = finite differences'
    call assert_true(err < 1.0e-7_wp,trim(msg))

    call DWSol_wgt(2,ener)
    call DWSol_der(2,dom,der,ener)
    err = 0.0_wp
    do k=1,n
      e1(:) = ener(:)
      e1(k) = ener(k)+h
      call DWSol_wgt(2,e1)
      wp1(:) = W_SOLV(:)
      e1(k) = ener(k)-h
      call DWSol_wgt(2,e1)
      wm1(:) = W_SOLV(:)
      fp = sum(dom(:)*wp1(:))
      fm = sum(dom(:)*wm1(:))
      fd = (fp-fm)/(2.0_wp*h)
      err = max(err,abs(der(k)+fd))
    end do
    write(msg,'(A,I0,A)') 'DWTYpe=',types(it),': weight response of DWSol_Der = -dF/dE'
    call assert_true(err < 1.0e-6_wp,trim(msg))
    call DWSol_wgt(2,ener)
  end do
  deallocate(W_SOLV)

end subroutine test_dwsol_derivatives

end module test_dwsol_mod

program test_dwsol

use fruit
use test_dwsol_mod

implicit none
integer :: failed_count

call init_fruit()
call inimem()

call test_driver()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

contains

subroutine test_driver()
  call run_test_case(test_dwtype_m1_sech2,'test_dwtype_m1_sech2')
  call run_test_case(test_dwtype_1_boltzmann,'test_dwtype_1_boltzmann')
  call run_test_case(test_dwtype_0_glover_spline,'test_dwtype_0_glover_spline')
  call run_test_case(test_dwsol_derivatives,'test_dwsol_derivatives')
end subroutine test_driver

end program test_dwsol
