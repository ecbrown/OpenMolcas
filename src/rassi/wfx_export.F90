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
! Native PGA-WFX-2.0 Expanded Wavefunction Exporter for OpenMolcas RASSI
! Supports multi-spin RASSCF + RASSI (<S1|O|S1>, <S1|O|S2>, Wigner-Eckart
! <S_i|O|T_j>, AMFI spin-orbit) + MCLR Z-vector relaxed 1-RDMs.
!***********************************************************************

module wfx_export

use Definitions, only: wp, iwp, u6
use Constants, only: Zero, One, Two, Three, Four, Half, Quart, Pi, TwoP34
use blas_wrappers, only: dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate
use Index_Functions, only: C_Ind3, iTri, nTri_Elem, nTri_Elem1
use Molcas, only: LenIn, MxOrb, MxRoot, MxSym
use RASDim, only: MxTit
use Symmetry_Info, only: nIrrep, Mul
use rassi_data, only: NBASF, NTDMZZ
use rassi_aux, only: iDisk_TDM
use rassi_global_arrays, only: JBNUM, LROOT
use Cntrl, only: EMIN, ICOMP, IDCMO, IFAIM, IFSO, IFWFX, IRREP, ISTAT, iTOC15, JBNAME, LuIph, LuTDM, &
                 MLTPLT, NJOB, NPROP, NSTATE, PNAME, PTYPE
use OneDat, only: sNoNuc, sNoOri
use wigner_util, only: dclebs
use aim_potential, only: aim_potential_write
#ifdef _AIM_DIRECT_
use aim_molcas_bridge, only: run_molcas_aim_in_memory
use aim_potential, only: AIM_POTENTIAL_ECP, AIM_POTENTIAL_FRAGMENT, aim_potential_atoms
#endif
#ifdef _HDF5_
use mh5, only: mh5_close_file, mh5_fetch_dset, mh5_is_hdf5, mh5_open_file_r
#endif

implicit none
private
public :: Export_RASSI_WFX

! Canonical Keith 1..84 (s..i) -> (lx, ly, lz) table
integer(kind=iwp), parameter :: WFX_LXYZ(3,84) = reshape([ &
  ! 1: s
  0,0,0, &
  ! 2..4: p
  1,0,0, 0,1,0, 0,0,1, &
  ! 5..10: d (axis-first)
  2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1, &
  ! 11..20: f (axis-first)
  3,0,0, 0,3,0, 0,0,3, 2,1,0, 2,0,1, 0,2,1, 1,2,0, 1,0,2, 0,1,2, 1,1,1, &
  ! 21..35: g (axis-first)
  4,0,0, 0,4,0, 0,0,4, 3,1,0, 3,0,1, 1,3,0, 0,3,1, 1,0,3, 0,1,3, 2,2,0, 2,0,2, 0,2,2, 2,1,1, 1,2,1, 1,1,2, &
  ! 36..56: h (Keith reverse-lexicographic: lx = 0..5, ly = 0..5-lx, lz = 5-lx-ly)
  0,0,5, 0,1,4, 0,2,3, 0,3,2, 0,4,1, 0,5,0, &
  1,0,4, 1,1,3, 1,2,2, 1,3,1, 1,4,0, &
  2,0,3, 2,1,2, 2,2,1, 2,3,0, &
  3,0,2, 3,1,1, 3,2,0, &
  4,0,1, 4,1,0, &
  5,0,0, &
  ! 57..84: i (Keith reverse-lexicographic: lx = 0..6, ly = 0..6-lx, lz = 6-lx-ly)
  0,0,6, 0,1,5, 0,2,4, 0,3,3, 0,4,2, 0,5,1, 0,6,0, &
  1,0,5, 1,1,4, 1,2,3, 1,3,2, 1,4,1, 1,5,0, &
  2,0,4, 2,1,3, 2,2,2, 2,3,1, 2,4,0, &
  3,0,3, 3,1,2, 3,2,1, 3,3,0, &
  4,0,2, 4,1,1, 4,2,0, &
  5,0,1, 5,1,0, &
  6,0,0 &
], [3, 84])

character(len=2), parameter :: ELEM_SYM(0:36) = [ &
  'Bq','H ','He','Li','Be','B ','C ','N ','O ','F ','Ne', &
  'Na','Mg','Al','Si','P ','S ','Cl','Ar','K ','Ca','Sc', &
  'Ti','V ','Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge', &
  'As','Se','Br','Kr']

interface mm_wfx
  module procedure rmm22_wfx, rmm21_wfx
end interface mm_wfx

contains

function rmm22_wfx(A, B) result(C)
  real(kind=wp), intent(in) :: A(:,:), B(:,:)
  real(kind=wp) :: C(size(A, 1), size(B, 2))
  integer(kind=iwp) :: m, n, k
  m = size(A, 1)
  k = size(A, 2)
  n = size(B, 2)
  C(:,:) = Zero
  if ((m > 0) .and. (n > 0) .and. (k > 0)) then
    call dgemm_('N', 'N', m, n, k, One, A, m, B, k, Zero, C, m)
  end if
end function rmm22_wfx

function rmm21_wfx(A, x) result(y)
  real(kind=wp), intent(in) :: A(:,:), x(:)
  real(kind=wp) :: y(size(A, 1))
  integer(kind=iwp) :: m, n
  m = size(A, 1)
  n = size(A, 2)
  y(:) = Zero
  if ((m > 0) .and. (n > 0)) then
    call dgemv_('N', m, n, One, A, m, x, 1_iwp, Zero, y, 1_iwp)
  end if
end function rmm21_wfx

pure function wfx_type_code(lx, ly, lz) result(tcode)
  integer(kind=iwp), intent(in) :: lx, ly, lz
  integer(kind=iwp) :: tcode, ltot, k
  tcode = 0
  if ((lx < 0) .or. (ly < 0) .or. (lz < 0)) return
  ltot = lx + ly + lz
  if (ltot <= 4) then
    do k=1,35
      if ((WFX_LXYZ(1,k) == lx) .and. &
          (WFX_LXYZ(2,k) == ly) .and. &
          (WFX_LXYZ(3,k) == lz)) then
        tcode = k
        return
      end if
    end do
  else if (ltot == 5) then
    tcode = 36 + (lx * (13 - lx)) / 2 + ly
  else if (ltot == 6) then
    tcode = 57 + (lx * (15 - lx)) / 2 + ly
  else
    tcode = 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly
  end if
end function wfx_type_code

pure function dblfac_wfx(n) result(res)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp) :: res
  integer(kind=iwp) :: k
  res = One
  if (n <= 1) return
  do k=n,2,-2
    res = res * real(k, kind=wp)
  end do
end function dblfac_wfx

pure function binom_wfx(n, k) result(res)
  integer(kind=iwp), intent(in) :: n, k
  real(kind=wp) :: res
  integer(kind=iwp) :: i
  if ((k < 0) .or. (k > n)) then
    res = Zero
    return
  end if
  res = One
  do i=1,min(k, n-k)
    res = res * real(n-i+1, kind=wp) / real(i, kind=wp)
  end do
end function binom_wfx

pure function ov1d_wfx(la, lb, xa, xb, a, b) result(val)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp) :: val, p, px, dxa, dxb, pref, tot, ca, cb
  integer(kind=iwp) :: ia, ib, k
  p = a + b
  px = (a*xa + b*xb) / p
  dxa = px - xa
  dxb = px - xb
  pref = exp(-a*b*(xa - xb)**2 / p) * sqrt(Pi / p)
  tot = Zero
  do ia=0,la
    ca = binom_wfx(la, ia) * (dxa**(la - ia))
    do ib=0,lb
      if (mod(ia + ib, 2_iwp) == 0) then
        cb = binom_wfx(lb, ib) * (dxb**(lb - ib))
        k = (ia + ib) / 2
        tot = tot + ca * cb * dblfac_wfx(2*k - 1) / ((Two * p)**k)
      end if
    end do
  end do
  val = pref * tot
end function ov1d_wfx

pure function kin1d_wfx(la, lb, xa, xb, a, b) result(val)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp) :: val
  ! -1/2 < (x-xa)^la e^{-a(x-xa)^2} | d^2/dx^2 | (x-xb)^lb e^{-b(x-xb)^2} >
  val = b * real(2*lb + 1, kind=wp) * ov1d_wfx(la, lb, xa, xb, a, b) &
      - Two * (b**2) * ov1d_wfx(la, lb + 2, xa, xb, a, b)
  if (lb >= 2) then
    val = val - Half * real(lb*(lb - 1), kind=wp) * ov1d_wfx(la, lb - 2, xa, xb, a, b)
  end if
end function kin1d_wfx

subroutine build_real_spherical_wfx(lTarget, cspf, P_out)
  integer(kind=iwp), intent(in) :: lTarget
  logical(kind=iwp), intent(in) :: cspf
  real(kind=wp), intent(out) :: P_out(28, -6:6)
  real(kind=wp) :: P0(28), P1(28), Pcur(28, -6:6)
  integer(kind=iwp) :: n, n1, n0, ix, iy, iz, m, mp, mm, ijx, ijy, ijz, jx, jy, jz, nt, k
  real(kind=wp) :: f1, f2, fact, c0, cm, rmax, tmp, df, t

  P_out(:,:) = Zero
  P0(:) = Zero
  P1(:) = Zero
  do n=0,lTarget
    nt = nTri_Elem1(n)
    Pcur(:,:) = Zero
    if (n == 0) then
      Pcur(1, 0) = One
    else
      f1 = real(2*n - 1, kind=wp) / real(n, kind=wp)
      n1 = n - 1
      do ix=n1,0,-1
        do iy=n1-ix,0,-1
          iz = n1 - ix - iy
          Pcur(C_Ind3(ix, iy, iz+1), 0) = Pcur(C_Ind3(ix, iy, iz+1), 0) + f1 * P1(C_Ind3(ix, iy, iz))
        end do
      end do
      if (n >= 2) then
        f2 = real(n - 1, kind=wp) / real(n, kind=wp)
        n0 = n - 2
        do ix=n0,0,-1
          do iy=n0-ix,0,-1
            iz = n0 - ix - iy
            Pcur(C_Ind3(ix+2, iy, iz), 0) = Pcur(C_Ind3(ix+2, iy, iz), 0) - f2 * P0(C_Ind3(ix, iy, iz))
            Pcur(C_Ind3(ix, iy+2, iz), 0) = Pcur(C_Ind3(ix, iy+2, iz), 0) - f2 * P0(C_Ind3(ix, iy, iz))
            Pcur(C_Ind3(ix, iy, iz+2), 0) = Pcur(C_Ind3(ix, iy, iz+2), 0) - f2 * P0(C_Ind3(ix, iy, iz))
          end do
        end do
      end if
    end if

    do m=0,n-1
      mp = m + 1
      mm = -(m + 1)
      fact = One / (Two * sqrt(real(n*(n + 1) - m*(m - 1), kind=wp)))
      do ix=n,0,-1
        do iy=n-ix,0,-1
          iz = n - ix - iy
          c0 = Pcur(C_Ind3(ix, iy, iz), m)
          cm = Zero
          if (m /= 0) cm = Pcur(C_Ind3(ix, iy, iz), -m)
          if (iz >= 1) Pcur(C_Ind3(ix+1, iy, iz-1), mp) = Pcur(C_Ind3(ix+1, iy, iz-1), mp) + fact*real(iz, kind=wp)*c0
          if (ix >= 1) Pcur(C_Ind3(ix-1, iy, iz+1), mp) = Pcur(C_Ind3(ix-1, iy, iz+1), mp) - fact*real(ix, kind=wp)*c0
          if (m /= 0) then
            if (iz >= 1) Pcur(C_Ind3(ix, iy+1, iz-1), mp) = Pcur(C_Ind3(ix, iy+1, iz-1), mp) - fact*real(iz, kind=wp)*cm
            if (iy >= 1) Pcur(C_Ind3(ix, iy-1, iz+1), mp) = Pcur(C_Ind3(ix, iy-1, iz+1), mp) + fact*real(iy, kind=wp)*cm
          end if
          if (iz >= 1) Pcur(C_Ind3(ix, iy+1, iz-1), mm) = Pcur(C_Ind3(ix, iy+1, iz-1), mm) + fact*real(iz, kind=wp)*c0
          if (iy >= 1) Pcur(C_Ind3(ix, iy-1, iz+1), mm) = Pcur(C_Ind3(ix, iy-1, iz+1), mm) - fact*real(iy, kind=wp)*c0
          if (m /= 0) then
            if (iz >= 1) Pcur(C_Ind3(ix+1, iy, iz-1), mm) = Pcur(C_Ind3(ix+1, iy, iz-1), mm) + fact*real(iz, kind=wp)*cm
            if (ix >= 1) Pcur(C_Ind3(ix-1, iy, iz+1), mm) = Pcur(C_Ind3(ix-1, iy, iz+1), mm) - fact*real(ix, kind=wp)*cm
          end if
        end do
      end do
      if (cspf .and. (mod(m + 1, 2_iwp) /= 0)) then
        Pcur(1:nt, mp) = -Pcur(1:nt, mp)
        Pcur(1:nt, mm) = -Pcur(1:nt, mm)
      end if
    end do
    P0(:) = P1(:)
    P1(:) = Pcur(:, 0)
  end do

  nt = nTri_Elem1(lTarget)
  do m=-lTarget,lTarget
    rmax = maxval(abs(Pcur(1:nt, m)))
    do k=1,nt
      if (abs(Pcur(k, m)) < 1.0e-12_wp * rmax) Pcur(k, m) = Zero
    end do
    tmp = Zero
    do ijx=2*lTarget,0,-2
      do ijy=2*lTarget-ijx,0,-2
        ijz = 2*lTarget - ijx - ijy
        df = dblfac_wfx(ijx - 1) * dblfac_wfx(ijy - 1) * dblfac_wfx(ijz - 1)
        t = Zero
        do ix=min(lTarget, ijx), max(0_iwp, ijx - lTarget), -1
          jx = ijx - ix
          do iy=min(lTarget - ix, ijy), max(0_iwp, ijy - lTarget + jx), -1
            jy = ijy - iy
            iz = lTarget - ix - iy
            jz = lTarget - jx - jy
            t = t + Pcur(C_Ind3(ix, iy, iz), m) * Pcur(C_Ind3(jx, jy, jz), m)
          end do
        end do
        tmp = tmp + df * t
      end do
    end do
    if (tmp > Zero) P_out(1:nt, m) = Pcur(1:nt, m) / sqrt(tmp)
  end do
end subroutine build_real_spherical_wfx

subroutine unpack_sym_tdm_wfx(flat_tdm, iSy12, nSym, nBas, nbast, full_ao)
  real(kind=wp), intent(in) :: flat_tdm(*)
  integer(kind=iwp), intent(in) :: iSy12, nSym, nBas(nSym), nbast
  real(kind=wp), intent(out) :: full_ao(nbast, nbast)
  integer(kind=iwp) :: off_sym(8), iSym1, iSym2, nb1, nb2, pos, r, c

  full_ao(:,:) = Zero
  off_sym(1) = 0
  do iSym1=1,nSym-1
    off_sym(iSym1+1) = off_sym(iSym1) + nBas(iSym1)
  end do
  pos = 0
  do iSym1=1,nSym
    iSym2 = Mul(iSy12, iSym1)
    nb1 = nBas(iSym1)
    nb2 = nBas(iSym2)
    if (nb1 * nb2 > 0) then
      do c=1,nb2
        do r=1,nb1
          pos = pos + 1
          full_ao(off_sym(iSym1) + r, off_sym(iSym2) + c) = flat_tdm(pos)
        end do
      end do
    end if
  end do
end subroutine unpack_sym_tdm_wfx

subroutine Transpose_TDM_wfx(TDM, Symmetry, nSym, nBas)
  real(kind=wp), intent(inout) :: TDM(*)
  integer(kind=iwp), intent(in) :: Symmetry, nSym, nBas(nSym)
  integer(kind=iwp) :: i, iBlock(0:8), iSym1, iSym2, j, nTot
  real(kind=wp), allocatable :: Tmp(:)

  nTot = 0
  iBlock(0) = 0
  do iSym1=1,nSym
    iSym2 = Mul(Symmetry, iSym1)
    nTot = nTot + nBas(iSym1)*nBas(iSym2)
    iBlock(iSym1) = nTot
  end do
  call mma_allocate(Tmp, nTot, Label='TmpWFX')
  Tmp(:) = TDM(1:nTot)
  do iSym1=1,nSym
    iSym2 = Mul(Symmetry, iSym1)
    do i=1,nBas(iSym2)
      do j=1,nBas(iSym1)
        TDM(iBlock(iSym2-1)+(j-1)*nBas(iSym2)+i) = Tmp(iBlock(iSym1-1)+(i-1)*nBas(iSym1)+j)
      end do
    end do
  end do
  call mma_deallocate(Tmp)
end subroutine Transpose_TDM_wfx

pure function p2_val_wfx(P, PA, t0, u0, v0, x0) result(val)
  real(kind=wp), intent(in) :: P(*), PA(*)
  integer(kind=iwp), intent(in) :: t0, u0, v0, x0
  real(kind=wp) :: val
  integer(kind=iwp) :: a, b, c, d, tmp, tuvx
  a = t0
  b = u0
  c = v0
  d = x0
  if (a < b) then
    tmp = a; a = b; b = tmp
    tmp = c; c = d; d = tmp
  end if
  if (iTri(a, b) < iTri(max(c, d), min(c, d))) then
    tmp = a; a = c; c = tmp
    tmp = b; b = d; d = tmp
    if (a < b) then
      tmp = a; a = b; b = tmp
      tmp = c; c = d; d = tmp
    end if
  end if
  tuvx = iTri(iTri(a, b), iTri(max(c, d), min(c, d)))
  if (c == d) then
    val = Two * P(tuvx)
  else if (c > d) then
    val = P(tuvx) + PA(tuvx)
  else
    val = P(tuvx) - PA(tuvx)
  end if
end function p2_val_wfx

subroutine load_state1_active_2rdm_wfx(nSym, nBas, nbast, EigVec, D_ci_mo1, &
                                       has_act_2rdm, nAct_out, act_idx_1based, p2_act_flat)
  integer(kind=iwp), intent(in) :: nSym, nBas(nSym), nbast
  real(kind=wp), intent(in) :: EigVec(NSTATE, NSTATE), D_ci_mo1(nbast, nbast)
  logical(kind=iwp), intent(out) :: has_act_2rdm
  integer(kind=iwp), intent(out) :: nAct_out
  integer(kind=iwp), allocatable, intent(out) :: act_idx_1based(:)
  real(kind=wp), allocatable, intent(out) :: p2_act_flat(:)

  integer(kind=iwp) :: k_dom, iRoot_job, iad, jdisk, toc15_loc(30)
  integer(kind=iwp) :: nacte_l, mplet_l, nsym_l, lsym_l, nconf_l, lrot_l, nroot_l, nhol1_l, nele3_l, ipt2_l
  integer(kind=iwp) :: nfro_l(MxSym), nish_l(MxSym), nash_l(MxSym), ndel_l(MxSym), nbas_l(MxSym)
  integer(kind=iwp) :: nrs1_l(MxSym), nrs2_l(MxSym), nrs3_l(MxSym), iroot_l(MxRoot)
  integer(kind=iwp) :: nacpar_l, nacpr2_l, isym, a, u, v, r, s, k, ioff_mo, cur_act(8)
  real(kind=wp) :: enuc_dum, rdum(1), err_d1
  character(len=LenIn+8), allocatable :: bname_l(:)
  character(len=2) :: head_l(72)
  character(len=4) :: title_l(18, MxTit)
  real(kind=wp), allocatable :: wgt_l(:), Dtmp(:), DStmp(:), Ptmp(:), PAtmp(:), p2_sym(:,:,:,:)
  integer(kind=iwp), allocatable :: L2O(:)

  has_act_2rdm = .false.
  nAct_out = 0
  call mma_allocate(act_idx_1based, 1_iwp, Label='wfx_ai0')
  call mma_allocate(p2_act_flat, 1_iwp, Label='wfx_p20')
  act_idx_1based(1) = 1_iwp
  p2_act_flat(1) = Zero

  if (NSTATE < 1) return
  k_dom = maxloc(abs(EigVec(1:NSTATE, 1)), dim=1)
  if (abs(EigVec(k_dom, 1))**2 < (One - 1.0e-10_wp)) return
  if (JBNUM(k_dom) /= 1_iwp) return
#ifdef _HDF5_
  if (mh5_is_hdf5(JBNAME(1))) return
#endif

  call DANAME(LuIph, JBNAME(1))
  iad = 0
  call IDAFILE(LuIph, 2, toc15_loc, 30, iad)
  if (IDCMO(1) /= toc15_loc(2)) then
    call DACLOS(LuIph)
    return
  end if

  call mma_allocate(bname_l, MxOrb, Label='wfx_bnl')
  call mma_allocate(wgt_l, MxRoot, Label='wfx_wgl')
  iad = toc15_loc(1)
  call WR_RASSCF_Info(LuIph, 2, iad, nacte_l, mplet_l, nsym_l, lsym_l, nfro_l, nish_l, nash_l, ndel_l, nbas_l, MxSym, &
                      bname_l, (LenIn+8)*MxOrb, nconf_l, head_l, 2*72, title_l, 4*MxTit*18, enuc_dum, &
                      lrot_l, nroot_l, iroot_l, MxRoot, nrs1_l, nrs2_l, nrs3_l, nhol1_l, nele3_l, ipt2_l, wgt_l)
  call mma_deallocate(wgt_l)
  call mma_deallocate(bname_l)

  nAct_out = sum(nash_l(1:nSym))
  iRoot_job = LROOT(k_dom)
  if (iRoot_job <= 0) iRoot_job = k_dom - ISTAT(1) + 1
  if ((nsym_l /= nSym) .or. (nAct_out <= 0) .or. (iRoot_job < 1) .or. (iRoot_job > lrot_l)) then
    nAct_out = 0
    call DACLOS(LuIph)
    return
  end if

  nacpar_l = nTri_Elem(nAct_out)
  nacpr2_l = nTri_Elem(nacpar_l)
  call mma_allocate(Dtmp, nacpar_l, Label='wfx_dtp')
  call mma_allocate(DStmp, nacpar_l, Label='wfx_dst')
  call mma_allocate(Ptmp, max(1_iwp, nacpr2_l), Label='wfx_ptp')
  call mma_allocate(PAtmp, max(1_iwp, nacpr2_l), Label='wfx_pat')
  Ptmp(:) = Zero
  PAtmp(:) = Zero

  jdisk = toc15_loc(3)
  do k=1,iRoot_job-1
    call DDAFILE(LuIph, 0, rdum, nacpar_l, jdisk)
    call DDAFILE(LuIph, 0, rdum, nacpar_l, jdisk)
    call DDAFILE(LuIph, 0, rdum, nacpr2_l, jdisk)
    call DDAFILE(LuIph, 0, rdum, nacpr2_l, jdisk)
  end do
  call DDAFILE(LuIph, 2, Dtmp, nacpar_l, jdisk)
  call DDAFILE(LuIph, 2, DStmp, nacpar_l, jdisk)
  call DDAFILE(LuIph, 2, Ptmp, nacpr2_l, jdisk)
  call DDAFILE(LuIph, 2, PAtmp, nacpr2_l, jdisk)
  call DACLOS(LuIph)

  call mma_deallocate(act_idx_1based)
  call mma_allocate(act_idx_1based, nAct_out, Label='wfx_aci')
  call mma_allocate(L2O, nAct_out, Label='wfx_l2o')

  u = 0
  ioff_mo = 0
  do isym=1,nSym
    do a=1,nash_l(isym)
      u = u + 1
      act_idx_1based(u) = ioff_mo + nfro_l(isym) + nish_l(isym) + a
    end do
    ioff_mo = ioff_mo + nBas(isym)
  end do

  cur_act(:) = 0
  do isym=2,nSym
    cur_act(isym) = cur_act(isym-1) + nash_l(isym-1)
  end do
  k = 0
  do isym=1,nSym
    do a=1,nrs1_l(isym)
      k = k + 1
      cur_act(isym) = cur_act(isym) + 1
      L2O(k) = cur_act(isym)
    end do
  end do
  do isym=1,nSym
    do a=1,nrs2_l(isym)
      k = k + 1
      cur_act(isym) = cur_act(isym) + 1
      L2O(k) = cur_act(isym)
    end do
  end do
  do isym=1,nSym
    do a=1,nrs3_l(isym)
      k = k + 1
      cur_act(isym) = cur_act(isym) + 1
      L2O(k) = cur_act(isym)
    end do
  end do

  if (k == nAct_out) then
    err_d1 = Zero
    do u=1,nAct_out
      do v=1,nAct_out
        err_d1 = max(err_d1, abs(Dtmp(iTri(u, v)) - D_ci_mo1(act_idx_1based(L2O(u)), act_idx_1based(L2O(v)))))
      end do
    end do
    if (err_d1 < 1.0e-7_wp) then
      call mma_allocate(p2_sym, nAct_out, nAct_out, nAct_out, nAct_out, Label='wfx_p2s')
      do s=1,nAct_out
        do r=1,nAct_out
          do v=1,nAct_out
            do u=1,nAct_out
              p2_sym(L2O(u), L2O(v), L2O(r), L2O(s)) = p2_val_wfx(Ptmp, PAtmp, u, v, r, s)
            end do
          end do
        end do
      end do
      call mma_deallocate(p2_act_flat)
      call mma_allocate(p2_act_flat, nAct_out*nAct_out*nAct_out*nAct_out, Label='wfx_p2f')
      k = 0
      do u=1,nAct_out
        do v=1,nAct_out
          do r=1,nAct_out
            do s=1,nAct_out
              k = k + 1
              p2_act_flat(k) = p2_sym(u, v, r, s)
            end do
          end do
        end do
      end do
      call mma_deallocate(p2_sym)
      has_act_2rdm = .true.
    end if
  end if

  if (.not. has_act_2rdm) nAct_out = 0
  call mma_deallocate(L2O)
  call mma_deallocate(PAtmp)
  call mma_deallocate(Ptmp)
  call mma_deallocate(DStmp)
  call mma_deallocate(Dtmp)
end subroutine load_state1_active_2rdm_wfx

subroutine write_wfx_stream(lu, nNuc, atnums, charges, coords, nPrim_wfx, prim_cnt, prim_typ, prim_exp, &
                            nbast, C_prim, no_cnt, C_prim_no, no_occ, no_ene, nElec, nAlpha, nBeta, net_chg, &
                            mult1, E1, virial1, efield, bfield, efg, nState, st_mult, st_irrep, st_weight, &
                            ENERGY, st_label, D_ci_mo, has_rlx, D_rlx_mo, has_spin, D_spin_mo, &
                            has_act_2rdm, nAct_2rdm, act_idx_2rdm, p2_act_flat, &
                            has_tdm, TDM_mo, has_wetdm, WETDM_mo, has_dip, EDIP, has_vel, VELDIP, &
                            has_ang, ANGMOM, has_amfi, AMFI)
  integer(kind=iwp), intent(in) :: lu, nNuc, atnums(nNuc), nPrim_wfx, prim_cnt(nPrim_wfx), prim_typ(nPrim_wfx)
  integer(kind=iwp), intent(in) :: nbast, no_cnt, nElec, nAlpha, nBeta, mult1, nState, nAct_2rdm, act_idx_2rdm(*)
  integer(kind=iwp), intent(in) :: st_mult(nState), st_irrep(nState)
  logical(kind=iwp), intent(in) :: has_rlx(nState), has_spin(nState), has_act_2rdm, has_tdm(nState,nState), has_wetdm(nState,nState)
  logical(kind=iwp), intent(in) :: has_dip, has_vel, has_ang, has_amfi
  real(kind=wp), intent(in) :: charges(nNuc), coords(3,nNuc), prim_exp(nPrim_wfx), p2_act_flat(*)
  real(kind=wp), intent(in) :: C_prim(nPrim_wfx, nbast), C_prim_no(nPrim_wfx, no_cnt), no_occ(no_cnt), no_ene(no_cnt)
  real(kind=wp), intent(in) :: net_chg, E1, virial1, efield(3), bfield(3), efg(6)
  real(kind=wp), intent(in) :: st_weight(nState), ENERGY(nState)
  character(len=12), intent(in) :: st_label(nState)
  real(kind=wp), intent(in) :: D_ci_mo(nbast,nbast,nState), D_rlx_mo(nbast,nbast,nState), D_spin_mo(nbast,nbast,nState)
  real(kind=wp), intent(in) :: TDM_mo(nbast,nbast,nState,nState), WETDM_mo(nbast,nbast,nState,nState)
  real(kind=wp), intent(in) :: EDIP(3,nState,nState), VELDIP(3,nState,nState), ANGMOM(3,nState,nState), AMFI(3,nState,nState)

  integer(kind=iwp) :: i, j, p, q, k, znum
  real(kind=wp) :: v3(3), fnrm, inv_sqrt3
  real(kind=wp), allocatable :: rowbuf(:)
  character(len=16) :: nname

  inv_sqrt3 = One / sqrt(Three)
  call mma_allocate(rowbuf, nbast*nbast, Label='rowbuf')

  write(lu,'(A)') '<Title>'
  write(lu,'(A)') ' OpenMolcas Multi-Spin RASSCF/RASSI/MCLR Expanded Wavefunction (PGA-WFX-2.0)'
  write(lu,'(A)') '</Title>'
  write(lu,'(A)') '<Keywords>'
  write(lu,'(A)') ' GTO'
  write(lu,'(A)') '</Keywords>'
  write(lu,'(A)') '<Number of Nuclei>'
  write(lu,'(1X,I0)') nNuc
  write(lu,'(A)') '</Number of Nuclei>'
  write(lu,'(A)') '<Number of Occupied Molecular Orbitals>'
  write(lu,'(1X,I0)') no_cnt
  write(lu,'(A)') '</Number of Occupied Molecular Orbitals>'
  write(lu,'(A)') '<Number of Perturbations>'
  write(lu,'(A)') ' 0'
  write(lu,'(A)') '</Number of Perturbations>'
  write(lu,'(A)') '<Net Charge>'
  write(lu,'(1X,ES23.15E3)') net_chg
  write(lu,'(A)') '</Net Charge>'
  write(lu,'(A)') '<Number of Electrons>'
  write(lu,'(1X,I0)') nElec
  write(lu,'(A)') '</Number of Electrons>'
  write(lu,'(A)') '<Number of Alpha Electrons>'
  write(lu,'(1X,I0)') nAlpha
  write(lu,'(A)') '</Number of Alpha Electrons>'
  write(lu,'(A)') '<Number of Beta Electrons>'
  write(lu,'(1X,I0)') nBeta
  write(lu,'(A)') '</Number of Beta Electrons>'
  write(lu,'(A)') '<Electronic Spin Multiplicity>'
  write(lu,'(1X,I0)') mult1
  write(lu,'(A)') '</Electronic Spin Multiplicity>'
  write(lu,'(A)') '<Model>'
  write(lu,'(A)') ' SA-RASSCF/RASSI (OpenMolcas)'
  write(lu,'(A)') '</Model>'

  write(lu,'(A)') '<Nuclear Names>'
  do i=1,nNuc
    znum = max(0_iwp, min(36_iwp, atnums(i)))
    write(nname,'(A,I0)') trim(ELEM_SYM(znum)), i
    write(lu,'(1X,A)') trim(nname)
  end do
  write(lu,'(A)') '</Nuclear Names>'

  write(lu,'(A)') '<Atomic Numbers>'
  do i=1,nNuc
    write(lu,'(1X,I0)') atnums(i)
  end do
  write(lu,'(A)') '</Atomic Numbers>'

  write(lu,'(A)') '<Nuclear Charges>'
  do i=1,nNuc
    write(lu,'(1X,ES23.15E3)') charges(i)
  end do
  write(lu,'(A)') '</Nuclear Charges>'

  write(lu,'(A)') '<Nuclear Cartesian Coordinates>'
  do i=1,nNuc
    write(lu,'(3(1X,ES23.15E3))') coords(1,i), coords(2,i), coords(3,i)
  end do
  write(lu,'(A)') '</Nuclear Cartesian Coordinates>'

  write(lu,'(A)') '<Number of Primitives>'
  write(lu,'(1X,I0)') nPrim_wfx
  write(lu,'(A)') '</Number of Primitives>'

  write(lu,'(A)') '<Primitive Centers>'
  write(lu,'(5(1X,I8))') (prim_cnt(k), k=1,nPrim_wfx)
  write(lu,'(A)') '</Primitive Centers>'

  write(lu,'(A)') '<Primitive Types>'
  write(lu,'(5(1X,I8))') (prim_typ(k), k=1,nPrim_wfx)
  write(lu,'(A)') '</Primitive Types>'

  write(lu,'(A)') '<Primitive Exponents>'
  write(lu,'(5(1X,ES23.15E3))') (prim_exp(k), k=1,nPrim_wfx)
  write(lu,'(A)') '</Primitive Exponents>'

  write(lu,'(A)') '<Molecular Orbital Occupation Numbers>'
  write(lu,'(5(1X,ES23.15E3))') (no_occ(p), p=1,no_cnt)
  write(lu,'(A)') '</Molecular Orbital Occupation Numbers>'

  write(lu,'(A)') '<Molecular Orbital Energies>'
  write(lu,'(5(1X,ES23.15E3))') (no_ene(p), p=1,no_cnt)
  write(lu,'(A)') '</Molecular Orbital Energies>'

  write(lu,'(A)') '<Molecular Orbital Spin Types>'
  do p=1,no_cnt
    write(lu,'(A)') ' Alpha and Beta'
  end do
  write(lu,'(A)') '</Molecular Orbital Spin Types>'

  write(lu,'(A)') '<Molecular Orbital Primitive Coefficients>'
  do p=1,no_cnt
    write(lu,'(A)') '<MO Number>'
    write(lu,'(1X,I0)') p
    write(lu,'(A)') '</MO Number>'
    write(lu,'(5(1X,ES23.15E3))') (C_prim_no(k,p), k=1,nPrim_wfx)
  end do
  write(lu,'(A)') '</Molecular Orbital Primitive Coefficients>'

  write(lu,'(A)') '<Energy = T + Vne + Vee + Vnn>'
  write(lu,'(1X,ES23.15E3)') E1
  write(lu,'(A)') '</Energy = T + Vne + Vee + Vnn>'

  write(lu,'(A)') '<Virial Ratio (-V/T)>'
  write(lu,'(1X,ES23.15E3)') virial1
  write(lu,'(A)') '</Virial Ratio (-V/T)>'

  ! ==================== AIM-WFX-3.0 / PGA-WFX-2.0 EXTENDED TAGS ====================
  write(lu,'(A)') '<AIM Extended WFX Version>'
  write(lu,'(A)') ' AIM-WFX-3.0 OPENMOLCAS'
  write(lu,'(A)') '</AIM Extended WFX Version>'

  write(lu,'(A)') '<PGA Extended WFX Version>'
  write(lu,'(A)') ' PGA-WFX-2.0 OPENMOLCAS'
  write(lu,'(A)') '</PGA Extended WFX Version>'

  write(lu,'(A)') '<Primitive Exponents Lx Ly Lz>'
  do k=1,nPrim_wfx
    write(lu,'(3(1X,I4))') WFX_LXYZ(1, prim_typ(k)), WFX_LXYZ(2, prim_typ(k)), WFX_LXYZ(3, prim_typ(k))
  end do
  write(lu,'(A)') '</Primitive Exponents Lx Ly Lz>'

  write(lu,'(A)') '<Field Sign Convention>'
  write(lu,'(A)') ' FieldSignConvention: H_int = -mu.E'
  write(lu,'(A)') '</Field Sign Convention>'

  call aim_potential_write(lu,nNuc,atnums,charges,coords)

  write(lu,'(A)') '<Extended MO Count>'
  write(lu,'(1X,I0)') nbast
  write(lu,'(A)') '</Extended MO Count>'

  write(lu,'(A)') '<Extended MO Primitive Coefficients>'
  do p=1,nbast
    write(lu,'(A)') '<MO Number>'
    write(lu,'(1X,I0)') p
    write(lu,'(A)') '</MO Number>'
    write(lu,'(5(1X,ES23.15E3))') (C_prim(k,p), k=1,nPrim_wfx)
  end do
  write(lu,'(A)') '</Extended MO Primitive Coefficients>'

  write(lu,'(A)') '<External Electromagnetic Fields>'
  write(lu,'(3(1X,ES23.15E3))') efield(1), efield(2), efield(3)
  write(lu,'(3(1X,ES23.15E3))') bfield(1), bfield(2), bfield(3)
  write(lu,'(6(1X,ES23.15E3))') efg(1), efg(2), efg(3), efg(4), efg(5), efg(6)
  write(lu,'(A)') '</External Electromagnetic Fields>'

  write(lu,'(A)') '<State Ensemble Metadata>'
  write(lu,'(1X,I0)') nState
  do i=1,nState
    write(lu,'(1X,I4,2X,I4,2X,I4,2X,ES23.15E3,2X,ES23.15E3,2X,A)') &
      i, st_mult(i), st_irrep(i), st_weight(i), ENERGY(i), trim(st_label(i))
  end do
  write(lu,'(A)') '</State Ensemble Metadata>'

  write(lu,'(A)') '<State Specific 1-RDMs>'
  do i=1,nState
    write(lu,'(A)') '<RDM Block>'
    write(lu,'(1X,I0,2X,A)') i, 'CI_UNRELAXED'
    k = 0
    do p=1,nbast
      do q=1,nbast
        k = k + 1
        rowbuf(k) = D_ci_mo(p, q, i)
      end do
    end do
    write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,nbast*nbast)
    write(lu,'(A)') '</RDM Block>'

    if (has_rlx(i)) then
      write(lu,'(A)') '<RDM Block>'
      write(lu,'(1X,I0,2X,A)') i, 'ZVEC_RELAXED'
      k = 0
      do p=1,nbast
        do q=1,nbast
          k = k + 1
          rowbuf(k) = D_rlx_mo(p, q, i)
        end do
      end do
      write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,nbast*nbast)
      write(lu,'(A)') '</RDM Block>'
    end if

    if (has_spin(i)) then
      write(lu,'(A)') '<RDM Block>'
      write(lu,'(1X,I0,2X,A)') i, 'SPIN_DENSITY'
      k = 0
      do p=1,nbast
        do q=1,nbast
          k = k + 1
          rowbuf(k) = D_spin_mo(p, q, i)
        end do
      end do
      write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,nbast*nbast)
      write(lu,'(A)') '</RDM Block>'
    end if
  end do
  write(lu,'(A)') '</State Specific 1-RDMs>'

  if (has_act_2rdm .and. (nAct_2rdm > 0)) then
    write(lu,'(A)') '<Active 2-RDMs>'
    write(lu,'(1X,I0)') nAct_2rdm
    write(lu,'(10(1X,I6))') (act_idx_2rdm(k), k=1,nAct_2rdm)
    write(lu,'(A)') '<2RDM Block>'
    write(lu,'(1X,I0)') 1_iwp
    write(lu,'(5(1X,ES23.15E3))') (p2_act_flat(k), k=1,nAct_2rdm*nAct_2rdm*nAct_2rdm*nAct_2rdm)
    write(lu,'(A)') '</2RDM Block>'
    write(lu,'(A)') '</Active 2-RDMs>'
  end if

  write(lu,'(A)') '<Transition 1-RDMs>'
  do i=1,nState
    do j=i+1,nState
      if (has_tdm(i,j)) then
        write(lu,'(A)') '<TDM Block>'
        write(lu,'(1X,I0,2X,I0,2X,I0)') i, j, st_mult(i)
        k = 0
        do p=1,nbast
          do q=1,nbast
            k = k + 1
            rowbuf(k) = TDM_mo(p, q, i, j)
          end do
        end do
        write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,nbast*nbast)
        write(lu,'(A)') '</TDM Block>'
      end if
    end do
  end do
  write(lu,'(A)') '</Transition 1-RDMs>'

  write(lu,'(A)') '<Spin Transition WE-1-RDMs>'
  do i=1,nState
    do j=i+1,nState
      if (has_wetdm(i,j)) then
        write(lu,'(A)') '<WETDM Block>'
        write(lu,'(1X,I0,2X,I0,2X,I0,2X,I0)') i, j, st_mult(i), st_mult(j)
        k = 0
        do p=1,nbast
          do q=1,nbast
            k = k + 1
            rowbuf(k) = WETDM_mo(p, q, i, j)
          end do
        end do
        write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,nbast*nbast)
        write(lu,'(A)') '</WETDM Block>'
      end if
    end do
  end do
  write(lu,'(A)') '</Spin Transition WE-1-RDMs>'

  write(lu,'(A)') '<State Interaction Matrix Elements>'
  do i=1,nState
    do j=i,nState
      if (has_dip .and. (st_mult(i) == st_mult(j))) then
        v3(:) = EDIP(:, i, j)
        fnrm = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)
        if ((i == j) .or. (fnrm > 1.0e-14_wp)) then
          write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'DIPLEN', v3(1), v3(2), v3(3), fnrm
        end if
      end if
      if (has_vel .and. (i /= j) .and. (st_mult(i) == st_mult(j))) then
        v3(:) = VELDIP(:, i, j)
        fnrm = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)
        if (fnrm > 1.0e-14_wp) then
          write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'DIPVEL', v3(1), v3(2), v3(3), fnrm
        end if
      end if
      if (has_ang .and. (i /= j) .and. (st_mult(i) == st_mult(j))) then
        v3(:) = ANGMOM(:, i, j)
        fnrm = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)
        if (fnrm > 1.0e-14_wp) then
          write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'ANGMOM', v3(1), v3(2), v3(3), fnrm
        end if
      end if
      if (has_amfi .and. (abs(st_mult(i) - st_mult(j)) <= 2) .and. ((st_mult(i) + st_mult(j)) > 2)) then
        v3(:) = AMFI(:, i, j) * inv_sqrt3
        fnrm = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)
        if ((abs(st_mult(i) - st_mult(j)) == 2) .or. (fnrm > 1.0e-14_wp)) then
          write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'SPNORB_EFF', v3(1), v3(2), v3(3), fnrm
        end if
      end if
    end do
  end do
  write(lu,'(A)') '</State Interaction Matrix Elements>'
  write(lu,'(A)') '<End of WFX File>'

  call mma_deallocate(rowbuf)
end subroutine write_wfx_stream

subroutine Export_RASSI_WFX(PROP, ENERGY, EigVec, OVLP, NSS, USOR, USOI, SOENE)
  real(kind=wp), intent(in) :: PROP(NSTATE,NSTATE,NPROP), ENERGY(NSTATE), EigVec(NSTATE,NSTATE), OVLP(NSTATE,NSTATE)
  integer(kind=iwp), intent(in) :: NSS
  real(kind=wp), intent(in) :: USOR(NSS,NSS), USOI(NSS,NSS), SOENE(NSS)

  integer(kind=iwp) :: nSym, nBas(8), nbast, nbast1, nbast2, nNuc, mCentr, nPrim_rad, max_cart_prim, nPrim_wfx
  integer(kind=iwp) :: i, j, k, l, p, q, isym, iOff1, iOff2, iRc, iOpt, iCmpOne, iSyLbl, iad, idisk
  integer(kind=iwp) :: cid, ibas, ltag, mtag, lang, mpl, lyz, lx, ly, lz, tcode, key_match
  integer(kind=iwp) :: kp, a, b, iState, jState, job1, job2, iSym1, iSym2, iSy12, iEmpty, iGo
  integer(kind=iwp) :: mult1, nElec, nAlpha, nBeta, no_cnt, mult_cnt(20), nEF, nRlx, iRlx, iRootJob
  integer(kind=iwp) :: iProp, nAct_2rdm
#ifdef _AIM_WFX_
  integer(kind=iwp) :: lu_wfx, lu_ext, iostat_wfx
  logical(kind=iwp) :: is_error
#endif
#ifdef _HDF5_
  integer(kind=iwp) :: refwfn_id
#endif
  logical(kind=iwp) :: cspf, found_ef, found_rlx, found_orbe, isZero(3), has_dip, has_vel, has_ang, has_amfi, has_act_2rdm
  real(kind=wp) :: f1, f2, ncon, pwr, pro_ab, sum_ab, crad, wang, weight, err_ovlp, T1_kin, virial1, net_chg
  real(kind=wp) :: S1_sp, S2_sp, ms_ref, fact_we, cg_we, scale_we, efield(3), bfield(3), efg(6)
  character(len=512) :: ext_wfx_path
#ifdef _AIM_DIRECT_
  character(len=32) :: aim_st_lbl
  integer(kind=iwp), allocatable :: prim_lxyz(:,:)
  integer(kind=iwp) :: potential
#endif
  character(len=8) :: Label

  integer(kind=iwp), allocatable :: atnums(:), bf_ids(:,:), prim_ids(:,:), qm_map(:), prim_cnt(:), prim_typ(:)
  integer(kind=iwp), allocatable :: st_mult(:), st_irrep(:), rlx_meta(:,:), act_idx_2rdm(:)
  logical(kind=iwp), allocatable :: prim_done(:), has_rlx(:), has_spin(:), has_tdm(:,:), has_wetdm(:,:)
  character(len=12), allocatable :: st_label(:)
  real(kind=wp), allocatable :: charges(:), coords(:,:), sm(:,:), prims(:,:), prim_norm(:), prim_exp(:)
  real(kind=wp), allocatable :: T_prim_desym(:,:), ref_buf(:), C_so(:,:), C_desym(:,:), C_prim(:,:)
  real(kind=wp), allocatable :: sao_tri(:), S_ao(:,:), SC_ref(:,:), S_prim(:,:), Tkin_prim(:,:), S_mo(:,:), Tkin_mo(:,:)
  real(kind=wp), allocatable :: TDMZZ(:), TSDMZZ(:), WDMZZ(:), TDMIJ(:), TSDMIJ(:), WDMIJ(:), D_ao(:,:), D_mo(:,:)
  real(kind=wp), allocatable :: D_ci_mo(:,:,:), D_rlx_mo(:,:,:), D_spin_mo(:,:,:), TDM_mo(:,:,:,:), WETDM_mo(:,:,:,:)
  real(kind=wp), allocatable :: rlx_dao(:,:), tri_d1(:), U_no(:,:), no_occ(:), no_ene(:), orb_ene(:), C_prim_no(:,:)
  real(kind=wp), allocatable :: EDIP(:,:,:), VELDIP(:,:,:), ANGMOM(:,:,:), AMFI(:,:,:), st_weight(:), E_tot(:), p2_act_flat(:)
  real(kind=wp) :: P_sph(28, -6:6, 0:6), exps_sh(256), cffs_sh(256), srad_sh(256,256)
  integer(kind=iwp) :: idx_sh(256)
  integer(kind=iwp), external :: IsFreeUnit

  ! Silence unused intent(in) if SO not active
  if (.false.) write(u6,*) OVLP(1,1), NSS, USOR(1,1), USOI(1,1), SOENE(1)

  nSym = nIrrep
  nBas(1:nSym) = NBASF(1:nSym)
  nbast = sum(nBas(1:nSym))
  nbast1 = 0
  nbast2 = 0
  do isym=1,nSym
    nbast1 = nbast1 + nTri_Elem(nBas(isym))
    nbast2 = nbast2 + nBas(isym)**2
  end do

  call Get_iScalar('LP_nCenter', mCentr)
  if (nSym > 1) then
    nNuc = mCentr
    call mma_allocate(atnums, nNuc, Label='wfx_atn')
    call mma_allocate(charges, nNuc, Label='wfx_chg')
    call mma_allocate(coords, 3, nNuc, Label='wfx_crd')
    call mma_allocate(bf_ids, 4, nbast, Label='wfx_bfid')
    call mma_allocate(sm, nbast, nbast, Label='wfx_sm')
    call Get_iArray('LP_A', atnums, nNuc)
    call Get_dArray('LP_Q', charges, nNuc)
    call Get_dArray('LP_Coor', coords, 3*nNuc)
    call Get_iArray('Desym Basis IDs', bf_ids, 4*nbast)
    call Get_dArray('SM', sm, nbast*nbast)
  else
    call Get_iScalar('Unique centers', nNuc)
    call mma_allocate(atnums, nNuc, Label='wfx_atn')
    call mma_allocate(charges, nNuc, Label='wfx_chg')
    call mma_allocate(coords, 3, nNuc, Label='wfx_crd')
    call mma_allocate(bf_ids, 4, nbast, Label='wfx_bfid')
    call mma_allocate(sm, nbast, nbast, Label='wfx_sm')
    call Get_iArray('Un_cen Charge', atnums, nNuc)
    call Get_dArray('Un_cen Effective Charge', charges, nNuc)
    call Get_dArray('Un_cen Coordinates', coords, 3*nNuc)
    call Get_iArray('Basis IDs', bf_ids, 4*nbast)
    sm(:,:) = Zero
    do i=1,nbast
      sm(i,i) = One
    end do
  end if

  ! Read radial primitives & normalize shells via exact Seward Nrmlz
  call Get_iScalar('nPrim', nPrim_rad)
  call mma_allocate(prim_ids, 3, nPrim_rad, Label='wfx_pid')
  call mma_allocate(prims, 2, nPrim_rad, Label='wfx_prm')
  call mma_allocate(prim_norm, nPrim_rad, Label='wfx_pnrm')
  call Get_iArray('primitive ids', prim_ids, 3*nPrim_rad)
  call Get_dArray('primitives', prims, 2*nPrim_rad)

  call mma_allocate(qm_map, mCentr, Label='wfx_qmm')
  call Get_iArray('IsMM Atoms', qm_map, mCentr)
  j = 0
  do i=1,mCentr
    if (qm_map(i) == 0) then
      j = j + 1
      qm_map(j) = i
    end if
  end do
  if (j < mCentr) then
    do i=1,nPrim_rad
      prim_ids(1,i) = qm_map(prim_ids(1,i))
    end do
  end if
  call mma_deallocate(qm_map)

  call mma_allocate(prim_done, nPrim_rad, Label='wfx_pdn')
  prim_done(:) = .false.
  prim_norm(:) = Zero
  do i=1,nPrim_rad
    if (prim_done(i)) cycle
    cid = prim_ids(1,i)
    lang = prim_ids(2,i)
    ibas = prim_ids(3,i)
    kp = 0
    do j=i,nPrim_rad
      if ((prim_ids(1,j) == cid) .and. (prim_ids(2,j) == lang) .and. (prim_ids(3,j) == ibas)) then
        kp = kp + 1
        idx_sh(kp) = j
        exps_sh(kp) = prims(1,j)
        cffs_sh(kp) = prims(2,j)
      end if
    end do
    pwr = real(lang, kind=wp) + 1.5_wp
    do a=1,kp
      srad_sh(a,a) = One
      do b=1,a-1
        pro_ab = sqrt(exps_sh(a) * exps_sh(b))
        sum_ab = Half * (exps_sh(a) + exps_sh(b))
        srad_sh(a,b) = (pro_ab / sum_ab)**pwr
        srad_sh(b,a) = srad_sh(a,b)
      end do
    end do
    ncon = Zero
    do a=1,kp
      do b=1,kp
        ncon = ncon + cffs_sh(a) * srad_sh(a,b) * cffs_sh(b)
      end do
    end do
    ncon = One / sqrt(max(ncon, 1.0e-30_wp))
    do a=1,kp
      prim_norm(idx_sh(a)) = cffs_sh(a) * ncon * TwoP34 * (Four * exps_sh(a))**(real(2*lang + 3, kind=wp) * Quart)
      prim_done(idx_sh(a)) = .true.
    end do
  end do
  call mma_deallocate(prim_done)

  cspf = .false.
  call Get_lScalar('CSPF', cspf)
  do l=0,6
    call build_real_spherical_wfx(l, cspf, P_sph(:,:,l))
  end do

  ! Build deduplicated Cartesian primitive list (1..nPrim_wfx) and T_prim_desym
  max_cart_prim = 28 * nPrim_rad
  call mma_allocate(prim_cnt, max_cart_prim, Label='wfx_pcnt')
  call mma_allocate(prim_typ, max_cart_prim, Label='wfx_ptyp')
  call mma_allocate(prim_exp, max_cart_prim, Label='wfx_pexp')
  call mma_allocate(T_prim_desym, max_cart_prim, nbast, Label='wfx_Tpd')
  T_prim_desym(:,:) = Zero
  nPrim_wfx = 0

  do i=1,nbast
    cid = bf_ids(1,i)
    ibas = bf_ids(2,i)
    ltag = bf_ids(3,i)
    mtag = bf_ids(4,i)
    lang = abs(ltag)
    if (lang > 6) then
      write(u6,*) 'Export_RASSI_WFX: angular momentum > i (l > 6) not supported in Keith WFX Types 1..84'
      call Abend()
    end if
    do j=1,nPrim_rad
      if ((prim_ids(1,j) == cid) .and. (prim_ids(2,j) == lang) .and. (prim_ids(3,j) == ibas)) then
        crad = prim_norm(j)
        if (ltag >= 0) then
          do lx=lang,0,-1
            do ly=lang-lx,0,-1
              lz = lang - lx - ly
              wang = P_sph(C_Ind3(lx, ly, lz), mtag, lang)
              if (abs(wang) > Zero) then
                tcode = wfx_type_code(lx, ly, lz)
                weight = crad * wang
                key_match = 0
                do k=1,nPrim_wfx
                  if ((prim_cnt(k) == cid) .and. (prim_typ(k) == tcode) .and. &
                      (abs(prim_exp(k) - prims(1,j)) <= 1.0e-11_wp * max(One, prims(1,j)))) then
                    key_match = k
                    exit
                  end if
                end do
                if (key_match == 0) then
                  nPrim_wfx = nPrim_wfx + 1
                  prim_cnt(nPrim_wfx) = cid
                  prim_typ(nPrim_wfx) = tcode
                  prim_exp(nPrim_wfx) = prims(1,j)
                  key_match = nPrim_wfx
                end if
                T_prim_desym(key_match, i) = T_prim_desym(key_match, i) + weight
              end if
            end do
          end do
        else
          mpl = mtag + lang
          lyz = int((sqrt(real(8*mpl + 1, kind=wp)) - One) / Two + 1.0e-9_wp, kind=iwp)
          lz = mpl - lyz*(lyz + 1)/2
          ly = lyz - lz
          lx = lang - lyz
          tcode = wfx_type_code(lx, ly, lz)
          key_match = 0
          do k=1,nPrim_wfx
            if ((prim_cnt(k) == cid) .and. (prim_typ(k) == tcode) .and. &
                (abs(prim_exp(k) - prims(1,j)) <= 1.0e-11_wp * max(One, prims(1,j)))) then
              key_match = k
              exit
            end if
          end do
          if (key_match == 0) then
            nPrim_wfx = nPrim_wfx + 1
            prim_cnt(nPrim_wfx) = cid
            prim_typ(nPrim_wfx) = tcode
            prim_exp(nPrim_wfx) = prims(1,j)
            key_match = nPrim_wfx
          end if
          T_prim_desym(key_match, i) = T_prim_desym(key_match, i) + crad
        end if
      end if
    end do
  end do

  ! Reference full orthonormal MO basis C_so from JBNAME(1)
  call mma_allocate(ref_buf, nbast2, Label='wfx_rbuf')
  ref_buf(:) = Zero
#ifdef _HDF5_
  if (mh5_is_hdf5(JBNAME(1))) then
    refwfn_id = mh5_open_file_r(JBNAME(1))
    call mh5_fetch_dset(refwfn_id, 'MO_VECTORS', ref_buf)
    call mh5_close_file(refwfn_id)
  else
#endif
    call DANAME(LuIph, JBNAME(1))
    iad = 0
    call IDAFILE(LuIph, 2, iTOC15, 30, iad)
    idisk = IDCMO(1)
    call DDAFILE(LuIph, 2, ref_buf, nbast2, idisk)
    call DACLOS(LuIph)
#ifdef _HDF5_
  end if
#endif

  call mma_allocate(C_so, nbast, nbast, Label='wfx_Cso')
  C_so(:,:) = Zero
  iOff1 = 0
  iOff2 = 0
  do isym=1,nSym
    k = nBas(isym)
    if (k > 0) then
      do q=1,k
        do p=1,k
          C_so(iOff1+p, iOff1+q) = ref_buf(iOff2 + (q-1)*k + p)
        end do
      end do
      iOff1 = iOff1 + k
      iOff2 = iOff2 + k*k
    end if
  end do
  call mma_deallocate(ref_buf)

  call mma_allocate(C_desym, nbast, nbast, Label='wfx_Cds')
  call mma_allocate(C_prim, nPrim_wfx, nbast, Label='wfx_Cpr')
  C_desym(:,:) = mm_wfx(sm, C_so)
  C_prim(:,:) = mm_wfx(T_prim_desym(1:nPrim_wfx, 1:nbast), C_desym)

  ! Read AO overlap matrix from ONEINT
  call mma_allocate(sao_tri, nbast1 + 8, Label='wfx_stri')
  sao_tri(:) = Zero
  call mma_allocate(S_ao, nbast, nbast, Label='wfx_Sao')
  S_ao(:,:) = Zero
  iRc = -1
  iOpt = ibset(ibset(0, sNoOri), sNoNuc)
  iCmpOne = 1
  iSyLbl = 1
  Label = 'Mltpl  0'
  call RdOne(iRc, iOpt, Label, iCmpOne, sao_tri, iSyLbl)
  iOff1 = 0
  iOff2 = 0
  do isym=1,nSym
    k = nBas(isym)
    if (k > 0) then
      do p=1,k
        do q=1,p
          S_ao(iOff1+p, iOff1+q) = sao_tri(iOff2 + p*(p-1)/2 + q)
          S_ao(iOff1+q, iOff1+p) = S_ao(iOff1+p, iOff1+q)
        end do
      end do
      iOff1 = iOff1 + k
      iOff2 = iOff2 + nTri_Elem(k)
    end if
  end do
  call mma_deallocate(sao_tri)

  call mma_allocate(SC_ref, nbast, nbast, Label='wfx_SC')
  SC_ref(:,:) = mm_wfx(S_ao, C_so)

  ! Analytical primitive overlap & kinetic energy matrices
  call mma_allocate(S_prim, nPrim_wfx, nPrim_wfx, Label='wfx_Spr')
  call mma_allocate(Tkin_prim, nPrim_wfx, nPrim_wfx, Label='wfx_Tpr')
  do i=1,nPrim_wfx
    cid = prim_cnt(i)
    lx = WFX_LXYZ(1, prim_typ(i))
    ly = WFX_LXYZ(2, prim_typ(i))
    lz = WFX_LXYZ(3, prim_typ(i))
    do j=1,i
      k = prim_cnt(j)
      p = WFX_LXYZ(1, prim_typ(j))
      q = WFX_LXYZ(2, prim_typ(j))
      l = WFX_LXYZ(3, prim_typ(j))
      f1 = ov1d_wfx(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j))
      f2 = ov1d_wfx(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j))
      wang = ov1d_wfx(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j))
      S_prim(i,j) = f1 * f2 * wang
      S_prim(j,i) = S_prim(i,j)
      Tkin_prim(i,j) = kin1d_wfx(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j)) * f2 * wang &
                     + f1 * kin1d_wfx(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j)) * wang &
                     + f1 * f2 * kin1d_wfx(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j))
      Tkin_prim(j,i) = Tkin_prim(i,j)
    end do
  end do

  call mma_allocate(S_mo, nbast, nbast, Label='wfx_Smo')
  call mma_allocate(Tkin_mo, nbast, nbast, Label='wfx_Tmo')
  S_mo(:,:) = mm_wfx(transpose(C_prim), mm_wfx(S_prim, C_prim))
  Tkin_mo(:,:) = mm_wfx(transpose(C_prim), mm_wfx(Tkin_prim, C_prim))
  err_ovlp = Zero
  do p=1,nbast
    do q=1,nbast
      if (p == q) then
        err_ovlp = max(err_ovlp, abs(S_mo(p,q) - One))
      else
        err_ovlp = max(err_ovlp, abs(S_mo(p,q)))
      end if
    end do
  end do
  write(u6,'(1X,A,I0,A,I0,A,ES12.4)') 'PGA-WFX-2.0: Unfolded ', nPrim_wfx, ' Cartesian primitives, ', &
    nbast, ' MOs, max|<phi_p|phi_q> - delta_pq| = ', err_ovlp

  ! State metadata
  call mma_allocate(st_mult, NSTATE, Label='wfx_smul')
  call mma_allocate(st_irrep, NSTATE, Label='wfx_sirr')
  call mma_allocate(st_weight, NSTATE, Label='wfx_swgt')
  call mma_allocate(st_label, NSTATE, Label='wfx_slbl')
  mult_cnt(:) = 0
  do i=1,NSTATE
    st_mult(i) = MLTPLT(JBNUM(i))
    st_irrep(i) = IRREP(JBNUM(i))
    st_weight(i) = One / real(NSTATE, kind=wp)
    k = min(20_iwp, max(1_iwp, st_mult(i)))
    mult_cnt(k) = mult_cnt(k) + 1
    select case (st_mult(i))
      case (1)
        write(st_label(i),'(A,I0)') 'S', mult_cnt(k)
      case (2)
        write(st_label(i),'(A,I0)') 'D', mult_cnt(k)
      case (3)
        write(st_label(i),'(A,I0)') 'T', mult_cnt(k)
      case (4)
        write(st_label(i),'(A,I0)') 'Q', mult_cnt(k)
      case default
        write(st_label(i),'(I0,A,I0)') st_mult(i), 'M', mult_cnt(k)
    end select
  end do

  ! Reconstruct all SF eigenstate 1-RDMs, Spin-RDMs, TDMs, and WE-TDMs in common C_so MO basis
  call mma_allocate(D_ci_mo, nbast, nbast, NSTATE, Label='wfx_Dci')
  call mma_allocate(D_rlx_mo, nbast, nbast, NSTATE, Label='wfx_Drlx')
  call mma_allocate(D_spin_mo, nbast, nbast, NSTATE, Label='wfx_Dspn')
  call mma_allocate(TDM_mo, nbast, nbast, NSTATE, NSTATE, Label='wfx_TDM')
  call mma_allocate(WETDM_mo, nbast, nbast, NSTATE, NSTATE, Label='wfx_WDM')
  call mma_allocate(has_rlx, NSTATE, Label='wfx_hrlx')
  call mma_allocate(has_spin, NSTATE, Label='wfx_hspn')
  call mma_allocate(has_tdm, NSTATE, NSTATE, Label='wfx_htdm')
  call mma_allocate(has_wetdm, NSTATE, NSTATE, Label='wfx_hwtd')
  D_ci_mo(:,:,:) = Zero
  D_rlx_mo(:,:,:) = Zero
  D_spin_mo(:,:,:) = Zero
  TDM_mo(:,:,:,:) = Zero
  WETDM_mo(:,:,:,:) = Zero
  has_rlx(:) = .false.
  has_spin(:) = .false.
  has_tdm(:,:) = .false.
  has_wetdm(:,:) = .false.

  call mma_allocate(TDMZZ, nTDMZZ, Label='wfx_tzz')
  call mma_allocate(TSDMZZ, nTDMZZ, Label='wfx_tszz')
  call mma_allocate(WDMZZ, nTDMZZ, Label='wfx_wzz')
  call mma_allocate(TDMIJ, nTDMZZ, Label='wfx_tij')
  call mma_allocate(TSDMIJ, nTDMZZ, Label='wfx_tsij')
  call mma_allocate(WDMIJ, nTDMZZ, Label='wfx_wij')
  call mma_allocate(D_ao, nbast, nbast, Label='wfx_Dao')
  call mma_allocate(D_mo, nbast, nbast, Label='wfx_Dmo')

  do iState=1,NSTATE
    do jState=1,iState
      TDMIJ(:) = Zero
      TSDMIJ(:) = Zero
      WDMIJ(:) = Zero
      isZero = [.true., .true., .true.]
      iSy12 = 1
      do k=1,NSTATE
        job1 = JBNUM(k)
        iSym1 = IRREP(job1)
        do l=1,k
          f1 = EigVec(k, iState) * EigVec(l, jState)
          f2 = EigVec(l, iState) * EigVec(k, jState)
          if (max(abs(f1), abs(f2)) < 1.0e-14_wp) cycle
          job2 = JBNUM(l)
          iSym2 = IRREP(job2)
          iSy12 = Mul(iSym1, iSym2)
          idisk = iDisk_TDM(k, l, 1)
          iEmpty = iDisk_TDM(k, l, 2)
          iOpt = 2
          iGo = ibset(ibset(0, 0), 1)
          if (IFSO .or. (st_mult(iState) /= st_mult(jState))) iGo = ibset(iGo, 2)
          call dens2file(TDMZZ, TSDMZZ, WDMZZ, nTDMZZ, LuTDM, idisk, iEmpty, iOpt, iGo, k, l)
          if (btest(iEmpty, 0)) then
            isZero(1) = .false.
            if (abs(f1) >= 1.0e-14_wp) TDMIJ(:) = TDMIJ(:) + f1 * TDMZZ(:)
            if ((k /= l) .and. (abs(f2) >= 1.0e-14_wp)) then
              call Transpose_TDM_wfx(TDMZZ, iSy12, nSym, nBas)
              TDMIJ(:) = TDMIJ(:) + f2 * TDMZZ(:)
            end if
          end if
          if (btest(iEmpty, 1)) then
            isZero(2) = .false.
            if (abs(f1) >= 1.0e-14_wp) TSDMIJ(:) = TSDMIJ(:) + f1 * TSDMZZ(:)
            if ((k /= l) .and. (abs(f2) >= 1.0e-14_wp)) then
              call Transpose_TDM_wfx(TSDMZZ, iSy12, nSym, nBas)
              TSDMIJ(:) = TSDMIJ(:) + f2 * TSDMZZ(:)
            end if
          end if
          if (btest(iEmpty, 2)) then
            isZero(3) = .false.
            if (abs(f1) >= 1.0e-14_wp) WDMIJ(:) = WDMIJ(:) + f1 * WDMZZ(:)
            if ((k /= l) .and. (abs(f2) >= 1.0e-14_wp)) then
              call Transpose_TDM_wfx(WDMZZ, iSy12, nSym, nBas)
              WDMIJ(:) = WDMIJ(:) + f2 * WDMZZ(:)
            end if
          end if
        end do
      end do

      iSy12 = Mul(st_irrep(iState), st_irrep(jState))
      if (.not. isZero(1)) then
        call unpack_sym_tdm_wfx(TDMIJ, iSy12, nSym, nBas, nbast, D_ao)
        D_mo(:,:) = mm_wfx(transpose(SC_ref), mm_wfx(D_ao, SC_ref))
        if (iState == jState) then
          D_ci_mo(:,:,iState) = Half * (D_mo + transpose(D_mo))
        else if (st_mult(iState) == st_mult(jState)) then
          if (maxval(abs(D_mo)) > 1.0e-14_wp) then
            ! Store <jState | E_pq | iState> for jState < iState
            TDM_mo(:,:,jState,iState) = transpose(D_mo)
            has_tdm(jState,iState) = .true.
          end if
        end if
      end if

      if ((iState == jState) .and. (.not. isZero(2)) .and. (st_mult(iState) > 1)) then
        call unpack_sym_tdm_wfx(TSDMIJ, iSy12, nSym, nBas, nbast, D_ao)
        D_mo(:,:) = mm_wfx(transpose(SC_ref), mm_wfx(D_ao, SC_ref))
        D_spin_mo(:,:,iState) = Half * (D_mo + transpose(D_mo))
        has_spin(iState) = .true.
      end if

      if ((iState /= jState) .and. (.not. isZero(3)) .and. (abs(st_mult(iState) - st_mult(jState)) == 2)) then
        call unpack_sym_tdm_wfx(WDMIJ, iSy12, nSym, nBas, nbast, D_ao)
        D_mo(:,:) = mm_wfx(transpose(SC_ref), mm_wfx(D_ao, SC_ref))
        S1_sp = Half * real(st_mult(iState) - 1, kind=wp)
        S2_sp = Half * real(st_mult(jState) - 1, kind=wp)
        ms_ref = Zero
        if (mod(st_mult(iState) - 1, 2_iwp) /= 0) ms_ref = Half
        fact_we = One / sqrt(real(st_mult(iState), kind=wp))
        if (st_mult(iState) == st_mult(jState) - 2) fact_we = -fact_we
        cg_we = fact_we * dclebs(S2_sp, One, S1_sp, ms_ref, Zero, ms_ref)
        scale_we = -sqrt(Two) * cg_we
        if (maxval(abs(scale_we * D_mo)) > 1.0e-14_wp) then
          ! Store <jState, M_S=0 | (a^+_{pa} a_{qa} - a^+_{pb} a_{qb})/sqrt(2) | iState, M_S=0> for jState < iState
          WETDM_mo(:,:,jState,iState) = scale_we * transpose(D_mo)
          has_wetdm(jState,iState) = .true.
        end if
      end if
    end do
  end do

  ! Check MCLR Z-vector relaxed 1-RDMs on RunFile
  call Qpg_iScalar('MCLR_NRLX', found_rlx)
  if (found_rlx) then
    call Get_iScalar('MCLR_NRLX', nRlx)
    if (nRlx > 0) then
      call mma_allocate(rlx_meta, 3, nRlx, Label='wfx_rmet')
      call mma_allocate(rlx_dao, nbast2, nRlx, Label='wfx_rdao')
      call Get_iArray('MCLR_RLX_META', rlx_meta, 3*nRlx)
      call Get_dArray('MCLR_RLX_DAO', rlx_dao, nbast2*nRlx)
      do iState=1,NSTATE
        job1 = JBNUM(iState)
        iRootJob = LROOT(iState)
        if (iRootJob <= 0) iRootJob = iState - ISTAT(job1) + 1
        do iRlx=1,nRlx
          if ((rlx_meta(1,iRlx) == st_mult(iState)) .and. (rlx_meta(2,iRlx) == st_irrep(iState)) .and. &
              (rlx_meta(3,iRlx) == iRootJob)) then
            call unpack_sym_tdm_wfx(rlx_dao(:,iRlx), 1_iwp, nSym, nBas, nbast, D_ao)
            D_mo(:,:) = mm_wfx(transpose(SC_ref), mm_wfx(D_ao, SC_ref))
            D_rlx_mo(:,:,iState) = Half * (D_mo + transpose(D_mo))
            has_rlx(iState) = .true.
            exit
          end if
        end do
      end do
      call mma_deallocate(rlx_meta)
      call mma_deallocate(rlx_dao)
    end if
  end if

  ! Extract State Interaction Matrix Elements from PROP
  call mma_allocate(EDIP, 3, NSTATE, NSTATE, Label='wfx_edip')
  call mma_allocate(VELDIP, 3, NSTATE, NSTATE, Label='wfx_vdip')
  call mma_allocate(ANGMOM, 3, NSTATE, NSTATE, Label='wfx_angm')
  call mma_allocate(AMFI, 3, NSTATE, NSTATE, Label='wfx_amfi')
  EDIP(:,:,:) = Zero
  VELDIP(:,:,:) = Zero
  ANGMOM(:,:,:) = Zero
  AMFI(:,:,:) = Zero
  has_dip = .false.
  has_vel = .false.
  has_ang = .false.
  has_amfi = .false.
  do iProp=1,NPROP
    if ((PNAME(iProp) == 'MLTPL  1') .and. (PTYPE(iProp) == 'HERMSING')) then
      has_dip = .true.
      EDIP(ICOMP(iProp),:,:) = PROP(:,:,iProp)
    else if (PNAME(iProp) == 'VELOCITY') then
      has_vel = .true.
      VELDIP(ICOMP(iProp),:,:) = PROP(:,:,iProp)
    else if (PNAME(iProp)(1:6) == 'ANGMOM') then
      has_ang = .true.
      ANGMOM(ICOMP(iProp),:,:) = PROP(:,:,iProp)
    else if (PNAME(iProp)(1:4) == 'AMFI') then
      has_amfi = .true.
      AMFI(ICOMP(iProp),:,:) = PROP(:,:,iProp)
    end if
  end do

  ! External electromagnetic fields
  efield(:) = Zero
  bfield(:) = Zero
  efg(:) = Zero
  call Qpg_dArray('FFPT_EFIELD', found_ef, nEF)
  if (found_ef .and. (nEF == 3)) call Get_dArray('FFPT_EFIELD', efield, 3)
  call Qpg_dArray('FFPT_EFG', found_ef, nEF)
  if (found_ef .and. (nEF == 6)) call Get_dArray('FFPT_EFG', efg, 6)

  ! Natural orbitals of State 1 for Core AIMAll WFX section
  call mma_allocate(tri_d1, nTri_Elem(nbast), Label='wfx_trd1')
  call mma_allocate(U_no, nbast, nbast, Label='wfx_Uno')
  call mma_allocate(no_occ, nbast, Label='wfx_nocc')
  call mma_allocate(no_ene, nbast, Label='wfx_nene')
  call mma_allocate(orb_ene, nbast, Label='wfx_oene')
  orb_ene(:) = Zero
  call Qpg_dArray('RASSCF OrbE', found_orbe, nEF)
  if (found_orbe .and. (nEF == nbast)) call Get_dArray('RASSCF OrbE', orb_ene, nbast)

  do p=1,nbast
    do q=1,p
      tri_d1(p*(p-1)/2 + q) = Half * (D_ci_mo(p,q,1) + D_ci_mo(q,p,1))
    end do
  end do
  call unitmat(U_no, nbast)
  call JACOB(tri_d1, U_no, nbast, nbast)
  call JACORD(tri_d1, U_no, nbast, nbast)

  no_cnt = 0
  do k=nbast,1,-1
    f1 = tri_d1(k*(k+1)/2)
    if ((abs(f1) > 1.0e-12_wp) .or. (no_cnt == 0 .and. k == 1)) then
      no_cnt = no_cnt + 1
      no_occ(no_cnt) = max(Zero, f1)
      no_ene(no_cnt) = sum((U_no(:,k)**2) * orb_ene(:))
    end if
  end do

  call mma_allocate(C_prim_no, nPrim_wfx, no_cnt, Label='wfx_Cpno')
  j = 0
  do k=nbast,1,-1
    f1 = tri_d1(k*(k+1)/2)
    if ((abs(f1) > 1.0e-12_wp) .or. (j == 0 .and. k == 1)) then
      j = j + 1
      C_prim_no(:, j) = mm_wfx(C_prim, U_no(:, k))
    end if
  end do

  f1 = Zero
  do p=1,nbast
    f1 = f1 + D_ci_mo(p, p, 1)
  end do
  nElec = nint(f1, kind=iwp)
  mult1 = st_mult(1)
  nAlpha = (nElec + (mult1 - 1)) / 2
  nBeta = (nElec - (mult1 - 1)) / 2
  net_chg = sum(charges(1:nNuc)) - real(nElec, kind=wp)

  call mma_allocate(E_tot, NSTATE, Label='wfx_Etot')
  E_tot(:) = ENERGY(:) + EMIN

  T1_kin = sum(D_ci_mo(:,:,1) * Tkin_mo(:,:))
  virial1 = Two
  if (abs(T1_kin) > 1.0e-14_wp) virial1 = One - E_tot(1) / T1_kin

  ! Load correlated State 1 active 2-RDM from JOBIPH when available
  call load_state1_active_2rdm_wfx(nSym, nBas(1:nSym), nbast, EigVec, D_ci_mo(:,:,1), &
                                   has_act_2rdm, nAct_2rdm, act_idx_2rdm, p2_act_flat)

  ext_wfx_path = ' '
#ifdef _AIM_WFX_
  if (IFWFX) then
    ! Write standard RASSIWFX ($Project.rassi.wfx)
    lu_wfx = IsFreeUnit(61)
    call molcas_open(lu_wfx, 'RASSIWFX')
    call write_wfx_stream(lu_wfx, nNuc, atnums, charges, coords, nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), &
                          prim_exp(1:nPrim_wfx), nbast, C_prim, no_cnt, C_prim_no, no_occ(1:no_cnt), no_ene(1:no_cnt), &
                          nElec, nAlpha, nBeta, net_chg, mult1, E_tot(1), virial1, efield, bfield, efg, &
                          NSTATE, st_mult, st_irrep, st_weight, E_tot, st_label, D_ci_mo, has_rlx, D_rlx_mo, &
                          has_spin, D_spin_mo, has_act_2rdm, nAct_2rdm, act_idx_2rdm, p2_act_flat, &
                          has_tdm, TDM_mo, has_wetdm, WETDM_mo, has_dip, EDIP, has_vel, VELDIP, &
                          has_ang, ANGMOM, has_amfi, AMFI)
    close(lu_wfx)

    ! Also write directly to MOLCAS_WFX_FILE if specified
    call get_environment_variable('MOLCAS_WFX_FILE', ext_wfx_path)
    if (len_trim(ext_wfx_path) > 0) then
      lu_ext = IsFreeUnit(62)
      call molcas_open_ext2(lu_ext,trim(ext_wfx_path),'SEQUENTIAL','FORMATTED',iostat_wfx,.false.,1,'REPLACE',is_error)
      if (is_error) then
        write(u6,'(3a,i0)') 'RASSI WFX: Error opening external WFX file "',trim(ext_wfx_path),'", iostat=',iostat_wfx
        call Abend()
      end if
      call write_wfx_stream(lu_ext, nNuc, atnums, charges, coords, nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), &
                            prim_exp(1:nPrim_wfx), nbast, C_prim, no_cnt, C_prim_no, no_occ(1:no_cnt), no_ene(1:no_cnt), &
                            nElec, nAlpha, nBeta, net_chg, mult1, E_tot(1), virial1, efield, bfield, efg, &
                            NSTATE, st_mult, st_irrep, st_weight, E_tot, st_label, D_ci_mo, has_rlx, D_rlx_mo, &
                            has_spin, D_spin_mo, has_act_2rdm, nAct_2rdm, act_idx_2rdm, p2_act_flat, &
                            has_tdm, TDM_mo, has_wetdm, WETDM_mo, has_dip, EDIP, has_vel, VELDIP, &
                            has_ang, ANGMOM, has_amfi, AMFI)
      close(lu_ext)
      write(u6,'(1X,A,A)') 'AIM-WFX-3.0 / PGA-WFX-2.0 file written to: ', trim(ext_wfx_path)
    end if
  end if
#else
  if (IFWFX) then
    write(u6,'(1X,A)') 'RASSI: AIM_WFX support is disabled in this build.'
  end if
#endif

#ifdef _AIM_DIRECT_
  if (IFAIM) then
    potential = aim_potential_atoms(nNuc,coords)
    call mma_allocate(prim_lxyz, 3_iwp, nPrim_wfx, Label='wfx_plx')
    do k=1,nPrim_wfx
      prim_lxyz(1, k) = WFX_LXYZ(1, prim_typ(k))
      prim_lxyz(2, k) = WFX_LXYZ(2, prim_typ(k))
      prim_lxyz(3, k) = WFX_LXYZ(3, prim_typ(k))
    end do
    if (has_rlx(1)) then
      aim_st_lbl = trim(st_label(1))//' (ZVEC_RELAXED)'
      call run_molcas_aim_in_memory( &
        'RASSI', aim_st_lbl, E_tot(1), nNuc, atnums, charges, coords, &
        nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), prim_lxyz, prim_exp(1:nPrim_wfx), &
        nbast, C_prim, D_rlx_mo(:,:,1), &
        has_act_2rdm, nAct_2rdm, act_idx_2rdm, p2_act_flat, potential == AIM_POTENTIAL_ECP, &
        potential == AIM_POTENTIAL_FRAGMENT, trim(ext_wfx_path))
    else
      aim_st_lbl = trim(st_label(1))//' (CI_UNRELAXED)'
      call run_molcas_aim_in_memory( &
        'RASSI', aim_st_lbl, E_tot(1), nNuc, atnums, charges, coords, &
        nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), prim_lxyz, prim_exp(1:nPrim_wfx), &
        nbast, C_prim, D_ci_mo(:,:,1), &
        has_act_2rdm, nAct_2rdm, act_idx_2rdm, p2_act_flat, potential == AIM_POTENTIAL_ECP, &
        potential == AIM_POTENTIAL_FRAGMENT, trim(ext_wfx_path))
    end if
    call mma_deallocate(prim_lxyz)
  end if
#else
  if (IFAIM) then
    write(u6,'(1X,A)') 'RASSI: AIM_DIRECT in-memory bridge is disabled in this build.'
  end if
#endif

  call mma_deallocate(E_tot)
  call mma_deallocate(p2_act_flat)
  call mma_deallocate(act_idx_2rdm)

  ! Cleanup
  call mma_deallocate(atnums)
  call mma_deallocate(charges)
  call mma_deallocate(coords)
  call mma_deallocate(bf_ids)
  call mma_deallocate(sm)
  call mma_deallocate(prim_ids)
  call mma_deallocate(prims)
  call mma_deallocate(prim_norm)
  call mma_deallocate(prim_cnt)
  call mma_deallocate(prim_typ)
  call mma_deallocate(prim_exp)
  call mma_deallocate(T_prim_desym)
  call mma_deallocate(C_so)
  call mma_deallocate(C_desym)
  call mma_deallocate(C_prim)
  call mma_deallocate(S_ao)
  call mma_deallocate(SC_ref)
  call mma_deallocate(S_prim)
  call mma_deallocate(Tkin_prim)
  call mma_deallocate(S_mo)
  call mma_deallocate(Tkin_mo)
  call mma_deallocate(st_mult)
  call mma_deallocate(st_irrep)
  call mma_deallocate(st_weight)
  call mma_deallocate(st_label)
  call mma_deallocate(D_ci_mo)
  call mma_deallocate(D_rlx_mo)
  call mma_deallocate(D_spin_mo)
  call mma_deallocate(TDM_mo)
  call mma_deallocate(WETDM_mo)
  call mma_deallocate(has_rlx)
  call mma_deallocate(has_spin)
  call mma_deallocate(has_tdm)
  call mma_deallocate(has_wetdm)
  call mma_deallocate(TDMZZ)
  call mma_deallocate(TSDMZZ)
  call mma_deallocate(WDMZZ)
  call mma_deallocate(TDMIJ)
  call mma_deallocate(TSDMIJ)
  call mma_deallocate(WDMIJ)
  call mma_deallocate(D_ao)
  call mma_deallocate(D_mo)
  call mma_deallocate(EDIP)
  call mma_deallocate(VELDIP)
  call mma_deallocate(ANGMOM)
  call mma_deallocate(AMFI)
  call mma_deallocate(tri_d1)
  call mma_deallocate(U_no)
  call mma_deallocate(no_occ)
  call mma_deallocate(no_ene)
  call mma_deallocate(orb_ene)
  call mma_deallocate(C_prim_no)

end subroutine Export_RASSI_WFX

end module wfx_export
