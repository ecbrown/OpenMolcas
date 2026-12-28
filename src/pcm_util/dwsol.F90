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
! Copyright (C) 2025, Yoshio Nishimoto                                 *
!***********************************************************************
!
! Dynamically weighted solvation (reaction field)
!
! Could be used for dynamically weighted MCSCF (DW-MCSCF), and this was an initial plan...
! The density matrix used for generating the reaction field is constructed by a weighted averaged
! of state-specific density matrices. The weight is determined with the electronic energy and
! distribution function. This is similar to the well-known DW-MCSCF.
!
! The weight of root i is w_i = f(E_a - E_i) / sum_k f(E_a - E_k), with a the target (RF) root and
! f the distribution function selected with DWTYpe (DWSol_func; its derivative is DWSol_dfunc):
!   DWTYpe =  1: f(x) = exp(-zeta x^2), the Boltzmann (Gaussian) factor; zeta in 1/hartree^2.
!   DWTYpe = -1: f(x) = sech^2(x/zeta), DW-MCSCF of Deskevich, Nesbitt and Werner, J. Chem. Phys. 120,
!                7281 (2004), as written by Glover, J. Chem. Phys. 141, 171102 (2014), Eq. (2);
!                zeta (beta) in hartree.
!   DWTYpe =  0: Glover's DWS weights, Eq. (3) of the same paper, with the target root as the highest
!                of the equally weighted roots (L): f = 1 for the target and the roots below it, a cubic
!                spline 1 - 3u^2 + 2u^3, u = (E_i - E_a)/zeta, for the roots above it, and 0 beyond
!                zeta (alpha, in hartree).
! The weight derivatives with respect to the energies (DWSol_Der) are included for all three types.
! Note also that the electronic Hessian of the weight function is ignored.
!
! (hidden) options in &GATEWAY RF-Input
!
! DWSOlvation
!   DWZeta in the code. This regulates the distribution function.
! FIXRfroot
!   Generate fixed weight reaction fields; it is not a dynamically weighted, of course.
!   This is the only option written in the manual among the three.
! DWTYpe
!   Specifies the distribution function (see DWSol_func): -1, 0 or 1 (the default).

module DWSol

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three, Four, Six, Half
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp) :: IPCMROOT = 0, nRoots = 0

real(kind=wp), allocatable :: W_SOLV(:)

type type_DW
  logical(kind=iwp) :: do_DW = .false.
  integer(kind=iwp) :: DWType = -99
  integer(kind=iwp) :: DWRoot = 0
  real(kind=wp) :: DWZeta = Zero
end type type_DW

!! DWSolv: dynamically weighted solvation
!! DWSCF : dynamically weighted MCSCF
type(type_DW), target :: DWSCF, DWSolv

public :: DWSCF_final, DWSCF_init, DWSol_der, DWSol_DWRO, DWSol_final, DWSol_fixed, DWSol_init, DWSol_pos, DWSol_root, DWSol_wgt, &
          DWSolv, W_SOLV
! used by unit_tests/dwsol
public :: DWSCF, DWSol_dfunc, DWSol_func, nRoots

contains

!-----------------------------------------------------------------------

! should be called somewhere in RASSCF or MCLR after nRoots and
! IPCMROOT are determined
subroutine DWSol_init(IPCMROOT_,IROOT_,nRoots_,NonEq_)

  use rctfld_module, only: iSLPar, rSlPar
  use input_mclr, only: Weight_MCLR => Weight
  use rasscf_global, only: Weight_RASSCF => Weight
  use UnixInfo, only: ProgName

  integer(kind=iwp), intent(in) :: IPCMROOT_, nRoots_, IROOT_(nRoots_)
  logical(kind=iwp), intent(in) :: NonEq_
  integer(kind=iwp) :: i, istate, jstate, mData
  real(kind=wp) :: wgt
  logical(kind=iwp) :: Found

  nRoots = nRoots_

  DWSolv%DWType = ISlPar(17)
  !DWSolv%DWRoot = IPCMROOT
  DWSolv%DWZeta = RSlPar(53)

  if (NonEq_) DWSolv%DWZeta = Zero

  call mma_allocate(W_SOLV,nRoots,Label='W_SOLV')
  W_SOLV(:) = Zero

  call qpg_dArray('SolventWeight',Found,mData)
  if (Found .and. (mData /= 0)) then
    if (mData /= nRoots) call warningMessage(1,'The number of roots specified by FIXRFROOT/DWROOT and CIROOT may be inconsistent.')
    call Get_dArray('SolventWeight',W_SOLV,min(mData,nRoots))
    DWSolv%DWZeta = -12345.0_wp
  else
    if (DWSolv%DWZeta == Zero) then
      ! single-root reaction field
      if (IPCMROOT_ <= 0) then
        if (ProgName(1:6) == 'rasscf') W_SOLV(1:nRoots) = Weight_RASSCF(1:nRoots)
        if (ProgName(1:4) == 'mclr') W_SOLV(1:nRoots) = Weight_MCLR(1:nRoots)
      end if
    else if (DWSolv%DWZeta < Zero) then
      ! fixed-averaged reaction field
      call DWSol_fixed(istate,jstate)
      do i=1,nRoots
        if ((i == istate) .or. (i == jstate)) then
          wgt = Half
        else
          wgt = Zero
        end if
        W_SOLV(i) = wgt
      end do
    else if (DWSolv%DWZeta > Zero) then
      ! dynamically weighted reaction field
      DWSolv%do_DW = .true.
    end if
  end if

  ! define DWRoot here
  call DWSol_root(IPCMROOT_,IROOT_)

end subroutine DWSol_init

!-----------------------------------------------------------------------

subroutine DWSol_root(IPCMROOT_,IROOT_)

  integer(kind=iwp), intent(in) :: IPCMROOT_, IROOT_(nRoots)

  ! Update the RF root to be followed when root flipping occurs
  ! Additionally, update W_SOLV

  IPCMROOT = IPCMROOT_
  DWSolv%DWRoot = DWSol_pos(IPCMROOT,IROOT_)
  if ((DWSolv%DWRoot == 0) .and. (IPCMROOT > 0)) then
    write(u6,*) 'The root of the reaction field must be included in CIROOT (with zero weight if necessary)'
    call Abend()
  end if
  if ((DWSolv%DWZeta == Zero) .and. (IPCMROOT > 0)) then
    W_SOLV(:) = Zero
    if (DWSolv%DWRoot > 0) W_SOLV(DWSolv%DWRoot) = One
  end if

end subroutine DWSol_root

!-----------------------------------------------------------------------

function DWSol_pos(IR,IROOT_)

  integer(kind=iwp) :: DWSol_pos
  integer(kind=iwp), intent(in) :: IR, IROOT_(nRoots)
  integer(kind=iwp) :: i

  DWSol_pos = 0
  do i=1,nRoots
    if (IROOT_(i) == IR) DWSol_pos = i
  end do

end function DWSol_pos

!-----------------------------------------------------------------------

! should be called somewhere in RASSCF or MCLR after nRoots and
! IPCMROOT are determined
subroutine DWSCF_init(mode,nRoots_)

  integer(kind=iwp), intent(in) :: mode, nRoots_
  integer(kind=iwp) :: idum
  real(kind=wp) :: rdum

  nRoots = nRoots_

  if (mode == 1) then
    !! call from RASSCF, nothing is done
  else if (mode == 2) then
    !! call from MCLR, read from RunFile(?)
    call Get_iScalar('DWTypeSCF',idum)
    call Get_dScalar('DWZetaSCF',rdum)
    DWSCF%DWRoot = ibits(idum,16,16)
    DWSCF%DWType = ibits(idum,0,16)
    DWSCF%DWZeta = rdum
  end if

  DWSCF%do_DW = .false.
  if (DWSCF%DWROOT /= 0) then
    write(u6,*) 'DW-MCSCF is enabled'
    DWSCF%do_DW = .true.
    if (DWSCF%DWType == -99) then
      write(u6,*) 'DWTYpe has not been specified.'
      write(u6,*) 'The default value DWTYpe = 0 will be used.'
      DWSCF%DWType = 0
    end if
    if (DWSCF%DWZeta == Zero) then
      select case (DWSCF%DWType)
        case (-1,0,1)
          DWSCF%DWZeta = One
      end select
    end if
  end if

end subroutine DWSCF_init

!-----------------------------------------------------------------------

subroutine DWSol_DWRO(LuInput,nRoots_,i_all)

  integer(kind=iwp), intent(in) :: LuInput, i_all
  integer(kind=iwp), intent(inout) :: nRoots_
  integer(kind=iwp) :: i, iError, iSum
  character(len=180) :: KWord
  integer(kind=iwp), allocatable :: IROOT(:), Temp1(:)
  real(kind=wp), allocatable :: W_local(:)
  !integer(kind=iwp), external :: nToken
  character(len=180), external :: Get_Ln

  ! Determine the roots to be used for solvation by reading RFROOT
  !
  !i_all = 0
  !call Get_I1(1,nRoots_)
  !call Get_I1(2,lRoots_) !! this is not used
  !if (nToken(KWord_) > 3) call Get_I1(3,i_all)

  call mma_allocate(W_local,nRoots_,Label='W_local')
  call mma_allocate(IROOT,nRoots_,Label='IROOT')

  W_local(1:nRoots_) = Zero
  IROOT(1:nRoots_) = 0

  if (i_all == 1) then
    do i=1,nRoots_
      iroot(i) = i
      W_local(i) = One/real(nRoots_,kind=wp)
    end do
  else
    KWord = Get_Ln(LuInput)
    read(KWord,*,iostat=iError) (IROOT(I),I=1,nRoots_)
    if (iError /= 0) call Error(iError)
    if (nRoots_ == 1) then
      W_local(1) = One
    else
      KWord = Get_Ln(LuInput)

      call mma_allocate(Temp1,nRoots_,Label='Temp1')
      read(KWord,*,iostat=iError) (Temp1(I),I=1,nRoots_)
      if (iError /= 0) call Error(iError)

      iSum = 0
      do i=1,nRoots_
        iSum = iSum+Temp1(i)
      end do
      do i=1,nRoots_
        if (Temp1(i) == 0) then
          W_local(i) = Zero
        else
          W_local(i) = real(Temp1(i),kind=wp)/real(iSum,kind=wp)
        end if
      end do
      call mma_deallocate(Temp1)
    end if
  end if

  call Put_dArray('SolventWeight',W_local,nRoots_)

  ! Set IPCMROOT
  if (i_all == 1) then
    nRoots_ = 0
  else
    nRoots_ = maxloc(W_local(1:nRoots_),1)
  end if

  call mma_deallocate(W_local)
  call mma_deallocate(IROOT)

  contains

  subroutine Error(rc)

    integer(kind=iwp), intent(in) :: rc

    if (rc > 0) then
      write(u6,*) 'DWSol_DWRO: Error while reading input'
    else
      write(u6,*) 'DWSol_DWRORdInp: Premature end of input file'
    end if
    write(u6,'(A,A)') 'Last command:',KWord
    call Abend()

  end subroutine Error

end subroutine DWSol_DWRO

!-----------------------------------------------------------------------

subroutine DWSol_final()

  call mma_deallocate(W_SOLV)

end subroutine DWSol_final

!-----------------------------------------------------------------------

subroutine DWSCF_final()

  integer(kind=iwp) :: idum
  real(kind=wp) :: rdum

  if (DWSCF%do_DW) then
    !! Save some parameters for MCLR
    idum = DWSCF%DWType
    call mvbits(DWSCF%DWRoot,0,16,idum,16)
    rdum = DWSCF%DWZeta
  else
    idum = 0
    rdum = Zero
  end if

  call Put_iScalar('DWTypeSCF',idum)
  call Put_dScalar('DWZetaSCF',rdum)

end subroutine DWSCF_final

!-----------------------------------------------------------------------

subroutine DWSol_wgt(mode,ENER,weight)

# include "intent.fh"

  integer(kind=iwp), intent(in) :: mode
  real(kind=wp), intent(in) :: ENER(*)
  real(kind=wp), intent(_OUT_), optional :: weight(*)
  integer(kind=iwp) :: i
  real(kind=wp) :: Ealpha, Ebeta, Egamma, wgt, Wtot, xi_ab, xi_ag
  real(kind=wp), allocatable :: W_local(:)
  type(type_DW), pointer :: DWlocal

  select case (mode)
    case (1)
      !! DW-MCSCF
      DWlocal => DWSCF
    case (2)
      !! DW solvation
      DWlocal => DWSolv
    !case (3)
    !  !! DW CASPT2?
    case default
      nullify(DWlocal)
  end select

  if (DWlocal%DWZeta <= Zero) return

  !! dynamical weighting
  call mma_allocate(W_local,nRoots,Label='W_local')

  !! Normalization
  Wtot = Zero
  Ealpha = ENER(DWlocal%DWRoot)
  do i=1,nRoots
    Egamma = ENER(i)
    xi_ag = Ealpha-Egamma
    wgt = DWSol_func(xi_ag,DWlocal)
    Wtot = Wtot+wgt
  end do

  W_local(:) = Zero
  do i=1,nRoots
    Ebeta = ENER(i)
    xi_ab = Ealpha-Ebeta
    wgt = DWSol_func(xi_ab,DWlocal)
    W_local(i) = wgt/Wtot
  end do

  select case (mode)
    case (1)
      weight(1:nRoots) = W_local(1:nRoots)
    case (2)
      W_SOLV(1:nRoots) = W_local(1:nRoots)
  end select

  call mma_deallocate(W_local)

end subroutine DWSol_wgt

!-----------------------------------------------------------------------

function DWSol_func(xx,DWlocal)

  real(kind=wp) :: DWSol_func
  !! xx = E(target) - E(i)
  real(kind=wp), intent(in) :: xx
  type(type_DW), intent(in) :: DWlocal
  real(kind=wp) :: tt, uu

  DWSol_func = Zero
  select case (DWlocal%DWType)
    case (-1)
      !! the oldest (?) DW-CASSCF (J. Chem. Phys. 120, 7281 (2004)
      !! weight sech^2(xx/DWZeta), which decreases with |xx| (it was cosh^2, which grows),
      !! written as 4t/(1+t)^2 with t = exp(-2|xx/DWZeta|) so that it cannot overflow
      tt = exp(-Two*abs(xx/DWlocal%DWZeta))
      DWSol_func = Four*tt/(One+tt)**2
    case (0)
      !! DWS-CASSCF: J. Chem. Phys. 141, 171102 (2014), Eq. (3), with the target root as the
      !! highest of the equally weighted roots: 1 for the target and the roots below it, the cubic
      !! spline taper for the roots above it (continuous, with zero slope, at both ends), 0 beyond
      !! DWZeta. It tapered the roots below the target instead, and gave 1/nRoots to the target and
      !! the roots above it, which made the weight jump at the target.
      if (xx >= Zero) then
        DWSol_func = One
      else
        uu = -xx/DWlocal%DWZeta
        if (uu < One) then
          DWSol_func = One-Three*uu**2+Two*uu**3
        else
          DWSol_func = Zero
        end if
      end if
    case (1)
      !! Boltzmann factor (XDW-CASPT2 with DWType = 1)
      DWSol_func = exp(-DWlocal%DWZeta*xx**2)
    case default
      write(u6,*) 'Unrecognized DWType in DWSol...'
      call abend()
  end select

end function DWSol_func

!-----------------------------------------------------------------------

! derivative d DWSol_func(xx) / d xx (analytic)
function DWSol_dfunc(xx,DWlocal)

  real(kind=wp) :: DWSol_dfunc
  real(kind=wp), intent(in) :: xx
  type(type_DW), intent(in) :: DWlocal
  real(kind=wp) :: tt, uu

  DWSol_dfunc = Zero
  select case (DWlocal%DWType)
    case (-1)
      !! -(2/zeta) sech^2(y) tanh(y), y = xx/zeta, with sech^2 = 4t/(1+t)^2 and
      !! |tanh| = (1-t)/(1+t), t = exp(-2|y|)
      tt = exp(-Two*abs(xx/DWlocal%DWZeta))
      DWSol_dfunc = -Two/DWlocal%DWZeta*Four*tt/(One+tt)**2*sign((One-tt)/(One+tt),xx)
    case (0)
      if (xx < Zero) then
        uu = -xx/DWlocal%DWZeta
        if (uu < One) DWSol_dfunc = Six*uu*(One-uu)/DWlocal%DWZeta
      end if
    case (1)
      DWSol_dfunc = -Two*DWlocal%DWZeta*xx*exp(-DWlocal%DWZeta*xx**2)
    case default
      write(u6,*) 'Unrecognized DWType in DWSol...'
      call abend()
  end select

end function DWSol_dfunc

!-----------------------------------------------------------------------

subroutine DWSol_fixed(istate,jstate)

  integer(kind=iwp), intent(out) :: istate, jstate
  integer(kind=iwp) :: DWZetaInt

  DWZetaInt = int(DWSolv%DWZeta,kind=iwp)
  if (real(DWZetaInt,kind=wp) /= DWSolv%DWZeta) DWZetaInt = 0
  select case (DWZetaInt)
    case (-2)
      istate = 1
      jstate = 2
    case (-6)
      istate = 2
      jstate = 3
    case (-12)
      istate = 3
      jstate = 4
    case (-20)
      istate = 4
      jstate = 5
    case (-30)
      istate = 5
      jstate = 6
    case (-42)
      istate = 6
      jstate = 7
    case (-56)
      istate = 7
      jstate = 8
    case (-72)
      istate = 8
      jstate = 9
    case (-90)
      istate = 9
      jstate = 10
    case default
      write(u6,*) 'Unrecognized negative DWZeta ...'
      istate = 0
      jstate = 0
  end select

end subroutine DWSol_fixed

!-----------------------------------------------------------------------

subroutine DWSol_der(mode,DEROMG,DERHII,ENER,weight)

  integer(kind=iwp), intent(in) :: mode
  real(kind=wp), intent(in) :: DEROMG(:), ENER(:)
  !! partial derivative (pseudo-density, more precisely) of H_{II}
  real(kind=wp), intent(inout) :: DERHII(:)
  real(kind=wp), intent(in), optional :: weight(1:nRoots)
  integer(kind=iwp) :: i, j, k
  real(kind=wp) :: Ealpha, Ebeta, Egamma, Scal, Wtot
  type(type_DW), pointer :: DWlocal
  real(kind=wp), allocatable :: W_local(:), dF_local(:)
  select case (mode)
    case (1)
      !! DW-MCSCF
      DWlocal => DWSCF
    case (2)
      !! DW solvation
      DWlocal => DWSolv
    case default
      nullify(DWlocal)
  end select

  DERHII(1:nRoots) = Zero
  if (DWlocal%DWZeta <= Zero) return

  call mma_allocate(W_local,nRoots,Label='W_local')

  select case (mode)
    case (1)
      !! DW-MCSCF
      W_local(1:nRoots) = weight(1:nRoots)
    case (2)
      !! DW solvation
      W_local(1:nRoots) = W_SOLV(1:nRoots)
  end select

  i = DWlocal%DWRoot
  Ealpha = ENER(i)

  if (DWlocal%DWType == 1) then
    do j=1,nRoots
      Ebeta = ENER(j)
      Scal = -Two*DWlocal%DWZeta*W_local(j)*(Ealpha-Ebeta)*DEROMG(j)
      DERHII(i) = DERHII(i)-Scal
      DERHII(j) = DERHII(j)+Scal

      do k=1,nRoots
        Egamma = ENER(k)
        Scal = Two*DWlocal%DWZeta*W_local(j)*W_local(k)*(Ealpha-Egamma)*DEROMG(j)
        DERHII(i) = DERHII(i)-Scal
        DERHII(k) = DERHII(k)+Scal
      end do
    end do
  else
    !! The same two terms for any distribution function f (DWTYpe = -1 and 0; they were missing):
    !! with x_j = E_a - E_j, w_j = f(x_j)/W and W = sum_k f(x_k),
    !! d w_j / d x_k = (f'(x_j) delta_jk - w_j f'(x_k))/W; for DWTYpe = 1, f'(x)/W = -2 zeta x w.
    call mma_allocate(dF_local,nRoots,Label='dF_local')
    Wtot = Zero
    do k=1,nRoots
      Wtot = Wtot+DWSol_func(Ealpha-ENER(k),DWlocal)
      dF_local(k) = DWSol_dfunc(Ealpha-ENER(k),DWlocal)
    end do
    do j=1,nRoots
      Scal = dF_local(j)/Wtot*DEROMG(j)
      DERHII(i) = DERHII(i)-Scal
      DERHII(j) = DERHII(j)+Scal

      do k=1,nRoots
        Scal = -W_local(j)*dF_local(k)/Wtot*DEROMG(j)
        DERHII(i) = DERHII(i)-Scal
        DERHII(k) = DERHII(k)+Scal
      end do
    end do
    call mma_deallocate(dF_local)
  end if

  call mma_deallocate(W_local)

end subroutine DWSol_Der

end module DWSol
