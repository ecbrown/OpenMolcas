!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 2026, Eric C. Brown                                    *
!***********************************************************************
! What the one-electron operator holds beside the nuclear attraction, for
! the AIM bridge and the wavefunction exporters: an effective core
! potential, pseudopotential or model potential, with or without core
! electrons, or an embedding fragment.  libaim does not partition such a
! potential, so no basin interaction energy may be computed from the state.
!***********************************************************************

module aim_potential

use Basis_Info, only: Basis_Info_Free, Basis_Info_Get, dbsc, nCnttp
use Isotopes, only: MaxAtomNum, PTab
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter, public :: AIM_POTENTIAL_NONE = 0, AIM_POTENTIAL_ECP = 1, AIM_POTENTIAL_FRAGMENT = 2

public :: aim_potential_atoms, aim_potential_write

contains

! The result is the kind of potential in the operator (above).  atom_ecp(i) is true where atom i, at coords(:,i),
! carries an ECP, pseudopotential or model potential.  The basis-set data are read from the run file where the
! calling program has not loaded them, and freed again.
function aim_potential_atoms(nAtom,coords,atom_ecp) result(potential)

  integer(kind=iwp), intent(in) :: nAtom
  real(kind=wp), intent(in) :: coords(3,nAtom)
  logical(kind=iwp), intent(out), optional :: atom_ecp(nAtom)
  integer(kind=iwp) :: potential

  integer(kind=iwp) :: i, iAtom, iOp, iOper(0:7), j, nSym
  logical(kind=iwp) :: loaded
  real(kind=wp) :: image(3)

  loaded = nCnttp == 0
  if (loaded) call Basis_Info_Get()
  call Get_iScalar('NSYM',nSym)
  call Get_iArray('Symmetry operations',iOper,nSym)

  potential = AIM_POTENTIAL_NONE
  if (present(atom_ecp)) atom_ecp(:) = .false.
  do i=1,nCnttp
    if (dbsc(i)%Aux) cycle
    if ((dbsc(i)%Frag .or. (dbsc(i)%nFragType > 0)) .and. (potential == AIM_POTENTIAL_NONE)) potential = AIM_POTENTIAL_FRAGMENT
    if (.not. dbsc(i)%ECP) cycle
    potential = AIM_POTENTIAL_ECP
    if (.not. present(atom_ecp)) cycle
    ! every image of the unique centres under the symmetry operations (sign changes of x, y and z)
    do j=1,dbsc(i)%nCntr
      do iOp=0,nSym-1
        image(:) = dbsc(i)%Coor(:,j)
        if (btest(iOper(iOp),0)) image(1) = -image(1)
        if (btest(iOper(iOp),1)) image(2) = -image(2)
        if (btest(iOper(iOp),2)) image(3) = -image(3)
        do iAtom=1,nAtom
          if (maxval(abs(coords(:,iAtom)-image(:))) < 1.0e-6_wp) atom_ecp(iAtom) = .true.
        end do
      end do
    end do
  end do

  if (loaded) call Basis_Info_Free()

end function aim_potential_atoms

! For a WFX file of a state in such an operator: the pair density is declared unavailable, so that no reader computes
! a basin interaction energy, and <AIM Potential Family> names the potential (lines "index kind family potential Z
! charge"), so that the reader learns why.  Nothing is written for an operator with the nuclear attraction alone.
subroutine aim_potential_write(lu,nAtom,atnums,charges,coords)

  integer(kind=iwp), intent(in) :: lu, nAtom, atnums(nAtom)
  real(kind=wp), intent(in) :: charges(nAtom), coords(3,nAtom)

  integer(kind=iwp) :: i, potential, z
  character(len=2) :: symbol
  character(len=24) :: family
  logical(kind=iwp), allocatable :: atom_ecp(:)

  call mma_allocate(atom_ecp,nAtom,Label='aim_ecp')
  potential = aim_potential_atoms(nAtom,coords,atom_ecp)

  if (potential /= AIM_POTENTIAL_NONE) then
    write(lu,'(A)') '<AIM Pair Density Unavailable>'
    write(lu,'(A)') ' 1'
    write(lu,'(A)') '</AIM Pair Density Unavailable>'
  end if
  if (potential == AIM_POTENTIAL_ECP) then
    write(lu,'(A)') '<AIM Potential Family>'
    do i=1,nAtom
      z = max(0_iwp,min(MaxAtomNum,atnums(i)))
      symbol = adjustl(PTab(z))
      if (atom_ecp(i)) then
        family = 'SGP-ECP ECP'
      else if (charges(i) == 0.0_wp) then
        family = 'GHOST none'
      else
        family = 'ALL ALLELECTRON'
      end if
      write(lu,'(1X,I0,1X,A,1X,A,2(1X,F9.4))') i, trim(symbol), trim(family), real(z,kind=wp), charges(i)
    end do
    write(lu,'(A)') '</AIM Potential Family>'
  end if

  call mma_deallocate(atom_ecp)

end subroutine aim_potential_write

end module aim_potential
