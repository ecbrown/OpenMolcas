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
! distance |dE| = |E(DWRoot) - E(i)| from the target root.

module test_dwsol_mod

use fruit
use DWSol, only: DWSCF, DWSol_wgt, nRoots
use Definitions, only: wp

implicit none
private
public :: test_dwtype_m1_sech2, test_dwtype_1_boltzmann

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
end subroutine test_driver

end program test_dwsol
