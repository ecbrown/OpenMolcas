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
! Variational 2-Component Quaternion Kramers-Restricted & Finite-B
! Kramers-Unrestricted State-Averaged GASSCF (KR/KU-SA-GASSCF, N_GAS=1..8),
! Coupled-Perturbed Quaternion Z-Vector Relaxed Properties, and Native
! Spinor PGA-WFX-2.0 / HDF5 Wavefunction Exporter for OpenMolcas.
!***********************************************************************

module kr_sagasscf_mod

use Definitions, only: wp, iwp, u6
use Constants, only: Zero, One, Two, Three, Four, Half, Quart, Pi, TwoP34, auTocm, auToeV, gElectron
use blas_wrappers, only: dgemm_, dgemv_, zgemm_
use lapack_wrappers, only: dgesvd_, dsyev_, zheev_
use stdalloc, only: mma_allocate, mma_deallocate
use Index_Functions, only: C_Ind3, nTri_Elem, nTri_Elem1
use Symmetry_Info, only: nIrrep, Mul
use Orbital_Spaces, only: NBAS, NSYM
use rasscf_global, only: PotNuc
use OneDat, only: sNoNuc, sNoOri
use DKH_Info, only: DKroll, IRELAE, DKH_Info_Get
use input_ras, only: CMD
#ifdef _AIM_WFX_
use aim_potential, only: aim_potential_write
#endif
#ifdef _AIM_DIRECT_
use aim_molcas_bridge, only: run_molcas_aim_in_memory
use aim_potential, only: AIM_POTENTIAL_ECP, AIM_POTENTIAL_FRAGMENT, aim_potential_atoms
#endif
#ifdef _HDF5_
use mh5, only: mh5_close_dset, mh5_close_file, mh5_create_dset_int, mh5_create_dset_real, &
               mh5_create_dset_str, mh5_create_file, mh5_init_attr, mh5_put_dset
#endif

implicit none
private
public :: Run_KR_SAGASSCF

complex(kind=wp), parameter :: CZ = (0.0_wp, 0.0_wp)
complex(kind=wp), parameter :: CO = (1.0_wp, 0.0_wp)
complex(kind=wp), parameter :: CI_U = (0.0_wp, 1.0_wp)
real(kind=wp), parameter :: C_LIGHT_CODATA = 137.035999084_wp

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

interface mm_kr
  module procedure rmm22_kr, rmm21_kr, rmm12_kr, zmm22_kr, zmm21_kr
end interface mm_kr

contains

function rmm22_kr(A, B) result(C)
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
end function rmm22_kr

function rmm21_kr(A, x) result(y)
  real(kind=wp), intent(in) :: A(:,:), x(:)
  real(kind=wp) :: y(size(A, 1))
  integer(kind=iwp) :: m, n
  m = size(A, 1)
  n = size(A, 2)
  y(:) = Zero
  if ((m > 0) .and. (n > 0)) then
    call dgemv_('N', m, n, One, A, m, x, 1_iwp, Zero, y, 1_iwp)
  end if
end function rmm21_kr

function rmm12_kr(v, M) result(y)
  real(kind=wp), intent(in) :: v(:), M(:,:)
  real(kind=wp) :: y(size(M, 2))
  integer(kind=iwp) :: nr, nc
  nr = size(M, 1)
  nc = size(M, 2)
  y(:) = Zero
  if ((nr > 0) .and. (nc > 0)) then
    call dgemv_('T', nr, nc, One, M, nr, v, 1_iwp, Zero, y, 1_iwp)
  end if
end function rmm12_kr

function zmm22_kr(A, B) result(C)
  complex(kind=wp), intent(in) :: A(:,:), B(:,:)
  complex(kind=wp) :: C(size(A, 1), size(B, 2))
  integer(kind=iwp) :: m, n, k
  m = size(A, 1)
  k = size(A, 2)
  n = size(B, 2)
  C(:,:) = CZ
  if ((m > 0) .and. (n > 0) .and. (k > 0)) then
    call zgemm_('N', 'N', m, n, k, CO, A, m, B, k, CZ, C, m)
  end if
end function zmm22_kr

pure function zmm21_kr(A, x) result(y)
  complex(kind=wp), intent(in) :: A(:,:), x(:)
  complex(kind=wp) :: y(size(A, 1))
  integer(kind=iwp) :: j, n
  n = size(A, 2)
  y(:) = CZ
  do j=1,n
    if (x(j) /= CZ) y(:) = y(:) + A(:, j) * x(j)
  end do
end function zmm21_kr

! ======================================================================
! Primitive & analytical integral helpers (Overlap, Kinetic, Boys, Vne,
! Orbital Angular Momentum L, Bare 1e Breit-Pauli Spin-Orbit BP1e)
! ======================================================================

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

pure function dblfac_kr(n) result(res)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp) :: res
  integer(kind=iwp) :: k
  res = One
  if (n <= 1) return
  do k=n,2,-2
    res = res * real(k, kind=wp)
  end do
end function dblfac_kr

pure function binom_kr(n, k) result(res)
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
end function binom_kr

pure function ov1d_kr(la, lb, xa, xb, a, b) result(val)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp) :: val, p, px, dxa, dxb, pref, tot, ca, cb
  integer(kind=iwp) :: ia, ib, k
  if ((la < 0) .or. (lb < 0)) then
    val = Zero
    return
  end if
  p = a + b
  px = (a*xa + b*xb) / p
  dxa = px - xa
  dxb = px - xb
  pref = exp(-a*b*(xa - xb)**2 / p) * sqrt(Pi / p)
  tot = Zero
  do ia=0,la
    ca = binom_kr(la, ia) * (dxa**(la - ia))
    do ib=0,lb
      if (mod(ia + ib, 2_iwp) == 0) then
        cb = binom_kr(lb, ib) * (dxb**(lb - ib))
        k = (ia + ib) / 2
        tot = tot + ca * cb * dblfac_kr(2*k - 1) / ((Two * p)**k)
      end if
    end do
  end do
  val = pref * tot
end function ov1d_kr

pure function kin1d_kr(la, lb, xa, xb, a, b) result(val)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp) :: val
  val = b * real(2*lb + 1, kind=wp) * ov1d_kr(la, lb, xa, xb, a, b) &
      - Two * (b**2) * ov1d_kr(la, lb + 2, xa, xb, a, b)
  if (lb >= 2) then
    val = val - Half * real(lb*(lb - 1), kind=wp) * ov1d_kr(la, lb - 2, xa, xb, a, b)
  end if
end function kin1d_kr

pure function deriv1d_ov_kr(la, lb, xa, xb, a, b) result(val)
  ! < (x-xa)^la e^{-a(x-xa)^2} | d/dx | (x-xb)^lb e^{-b(x-xb)^2} >
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp) :: val
  val = -Two * b * ov1d_kr(la, lb + 1, xa, xb, a, b)
  if (lb >= 1) val = val + real(lb, kind=wp) * ov1d_kr(la, lb - 1, xa, xb, a, b)
end function deriv1d_ov_kr

pure function pos1d_ov_kr(la, lb, xa, xb, a, b) result(val)
  ! < (x-xa)^la e^{-a(x-xa)^2} | x | (x-xb)^lb e^{-b(x-xb)^2} > (origin 0)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp) :: val
  val = ov1d_kr(la + 1, lb, xa, xb, a, b) + xa * ov1d_kr(la, lb, xa, xb, a, b)
end function pos1d_ov_kr

pure subroutine boys_array_kr(mmax, Tval, F)
  integer(kind=iwp), intent(in) :: mmax
  real(kind=wp), intent(in) :: Tval
  real(kind=wp), intent(out) :: F(0:mmax)
  integer(kind=iwp) :: k, m
  real(kind=wp) :: expt, term, s, sqt
  if (Tval <= 25.0_wp) then
    expt = exp(-Tval)
    term = One / real(2*mmax + 1, kind=wp)
    s = term
    do k=1,120
      term = term * (Two * Tval) / real(2*mmax + 2*k + 1, kind=wp)
      s = s + term
      if (abs(term) < 1.0e-17_wp * abs(s)) exit
    end do
    F(mmax) = expt * s
    do m=mmax,1,-1
      F(m-1) = (Two * Tval * F(m) + expt) / real(2*m - 1, kind=wp)
    end do
  else
    expt = exp(-Tval)
    sqt = sqrt(Tval)
    F(0) = Half * sqrt(Pi / Tval) * erf(sqt)
    do m=1,mmax
      F(m) = (real(2*m - 1, kind=wp) * F(m-1) - expt) / (Two * Tval)
    end do
  end if
end subroutine boys_array_kr

pure subroutine hermite_1d_kr(la, lb, xa, xb, a, b, E)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: xa, xb, a, b
  real(kind=wp), intent(out) :: E(0:la+lb)
  real(kind=wp) :: tbl(0:8, 0:8, -1:18)
  real(kind=wp) :: p, px, pa, pb, inv2p
  integer(kind=iwp) :: i, j, t
  E(:) = Zero
  if ((la < 0) .or. (lb < 0)) return
  p = a + b
  px = (a*xa + b*xb) / p
  pa = px - xa
  pb = px - xb
  inv2p = Half / p
  tbl(:,:,:) = Zero
  tbl(0, 0, 0) = exp(-a*b*(xa - xb)**2 / p)
  do i=0,la-1
    do t=0,i+1
      tbl(i+1, 0, t) = inv2p * tbl(i, 0, t-1) + pa * tbl(i, 0, t) + real(t+1, kind=wp) * tbl(i, 0, t+1)
    end do
  end do
  do i=0,la
    do j=0,lb-1
      do t=0,i+j+1
        tbl(i, j+1, t) = inv2p * tbl(i, j, t-1) + pb * tbl(i, j, t) + real(t+1, kind=wp) * tbl(i, j, t+1)
      end do
    end do
  end do
  do t=0,la+lb
    E(t) = tbl(la, lb, t)
  end do
end subroutine hermite_1d_kr

pure function vnuc_prim_kr(la, ma, na, Axyz, a, lb, mb, nb, Bxyz, b, Cxyz) result(val)
  ! Exact < chi_a | 1/|r - C| | chi_b > via McMurchie-Davidson Hermite expansion
  integer(kind=iwp), intent(in) :: la, ma, na, lb, mb, nb
  real(kind=wp), intent(in) :: Axyz(3), Bxyz(3), Cxyz(3), a, b
  real(kind=wp) :: val
  real(kind=wp) :: Ex(0:16), Ey(0:16), Ez(0:16), Fb(0:24)
  real(kind=wp) :: R(0:16, 0:16, 0:16, 0:20)
  real(kind=wp) :: p, Pxyz(3), PC(3), Tval
  integer(kind=iwp) :: lmax, mmax, nmax, totmax, n, t, u, v
  if ((la < 0) .or. (ma < 0) .or. (na < 0) .or. (lb < 0) .or. (mb < 0) .or. (nb < 0)) then
    val = Zero
    return
  end if
  lmax = la + lb
  mmax = ma + mb
  nmax = na + nb
  totmax = lmax + mmax + nmax
  call hermite_1d_kr(la, lb, Axyz(1), Bxyz(1), a, b, Ex(0:lmax))
  call hermite_1d_kr(ma, mb, Axyz(2), Bxyz(2), a, b, Ey(0:mmax))
  call hermite_1d_kr(na, nb, Axyz(3), Bxyz(3), a, b, Ez(0:nmax))
  p = a + b
  Pxyz(:) = (a*Axyz(:) + b*Bxyz(:)) / p
  PC(:) = Pxyz(:) - Cxyz(:)
  Tval = p * (PC(1)**2 + PC(2)**2 + PC(3)**2)
  call boys_array_kr(totmax, Tval, Fb(0:totmax))
  R(:,:,:,:) = Zero
  do n=0,totmax
    R(0, 0, 0, n) = ((-Two * p)**n) * Fb(n)
  end do
  do t=0,lmax-1
    do n=0,totmax-t-1
      if (t >= 1) then
        R(t+1, 0, 0, n) = real(t, kind=wp) * R(t-1, 0, 0, n+1) + PC(1) * R(t, 0, 0, n+1)
      else
        R(t+1, 0, 0, n) = PC(1) * R(t, 0, 0, n+1)
      end if
    end do
  end do
  do t=0,lmax
    do u=0,mmax-1
      do n=0,totmax-t-u-1
        if (u >= 1) then
          R(t, u+1, 0, n) = real(u, kind=wp) * R(t, u-1, 0, n+1) + PC(2) * R(t, u, 0, n+1)
        else
          R(t, u+1, 0, n) = PC(2) * R(t, u, 0, n+1)
        end if
      end do
    end do
  end do
  do t=0,lmax
    do u=0,mmax
      do v=0,nmax-1
        do n=0,totmax-t-u-v-1
          if (v >= 1) then
            R(t, u, v+1, n) = real(v, kind=wp) * R(t, u, v-1, n+1) + PC(3) * R(t, u, v, n+1)
          else
            R(t, u, v+1, n) = PC(3) * R(t, u, v, n+1)
          end if
        end do
      end do
    end do
  end do
  val = Zero
  do t=0,lmax
    do u=0,mmax
      do v=0,nmax
        val = val + Ex(t) * Ey(u) * Ez(v) * R(t, u, v, 0)
      end do
    end do
  end do
  val = (Two * Pi / p) * val
end function vnuc_prim_kr

pure function vnuc_grad_pair_kr(dir_a, dir_b, la, ma, na, Axyz, a, lb, mb, nb, Bxyz, b, Cxyz) result(val)
  ! < d_{dir_a} chi_a | 1/|r - C| | d_{dir_b} chi_b >
  integer(kind=iwp), intent(in) :: dir_a, dir_b, la, ma, na, lb, mb, nb
  real(kind=wp), intent(in) :: Axyz(3), Bxyz(3), Cxyz(3), a, b
  real(kind=wp) :: val, wa(2), wb(2)
  integer(kind=iwp) :: lma(3,2), lmb(3,2), na_t, nb_t, ia, ib, orig_a(3), orig_b(3)

  orig_a = [la, ma, na]
  orig_b = [lb, mb, nb]
  na_t = 1
  lma(:,1) = orig_a(:)
  lma(dir_a,1) = orig_a(dir_a) + 1
  wa(1) = -Two * a
  if (orig_a(dir_a) >= 1) then
    na_t = 2
    lma(:,2) = orig_a(:)
    lma(dir_a,2) = orig_a(dir_a) - 1
    wa(2) = real(orig_a(dir_a), kind=wp)
  end if

  nb_t = 1
  lmb(:,1) = orig_b(:)
  lmb(dir_b,1) = orig_b(dir_b) + 1
  wb(1) = -Two * b
  if (orig_b(dir_b) >= 1) then
    nb_t = 2
    lmb(:,2) = orig_b(:)
    lmb(dir_b,2) = orig_b(dir_b) - 1
    wb(2) = real(orig_b(dir_b), kind=wp)
  end if

  val = Zero
  do ia=1,na_t
    do ib=1,nb_t
      val = val + wa(ia) * wb(ib) * vnuc_prim_kr( &
        lma(1,ia), lma(2,ia), lma(3,ia), Axyz, a, &
        lmb(1,ib), lmb(2,ib), lmb(3,ib), Bxyz, b, Cxyz)
    end do
  end do
end function vnuc_grad_pair_kr

subroutine build_real_spherical_kr(lTarget, cspf, P_out)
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
        df = dblfac_kr(ijx - 1) * dblfac_kr(ijy - 1) * dblfac_kr(ijz - 1)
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
end subroutine build_real_spherical_kr

! ======================================================================
! Unpack symmetric / antisymmetric ONEINT buffer into full nbast x nbast
! ======================================================================

subroutine unpack_oneint_kr(buf, is_anti, iSyLbl, nSym_in, nBas_in, nbast, full_so)
  real(kind=wp), intent(in) :: buf(*)
  logical(kind=iwp), intent(in) :: is_anti
  integer(kind=iwp), intent(in) :: iSyLbl, nSym_in, nBas_in(nSym_in), nbast
  real(kind=wp), intent(out) :: full_so(nbast, nbast)
  integer(kind=iwp) :: off_s(8), isy1, isy2, i12, nb1, nb2, pos, i, j

  full_so(:,:) = Zero
  off_s(1) = 0
  do isy1=1,nSym_in-1
    off_s(isy1+1) = off_s(isy1) + nBas_in(isy1)
  end do
  pos = 0
  do isy1=1,nSym_in
    nb1 = nBas_in(isy1)
    if (nb1 == 0) cycle
    do isy2=1,isy1
      i12 = Mul(isy1, isy2)
      if (.not. btest(iSyLbl, i12 - 1)) cycle
      nb2 = nBas_in(isy2)
      if (nb2 == 0) cycle
      if (isy1 == isy2) then
        do i=1,nb1
          do j=1,i
            pos = pos + 1
            if (is_anti) then
              if (i == j) then
                full_so(off_s(isy1)+i, off_s(isy1)+i) = Zero
              else
                full_so(off_s(isy1)+i, off_s(isy1)+j) = buf(pos)
                full_so(off_s(isy1)+j, off_s(isy1)+i) = -buf(pos)
              end if
            else
              full_so(off_s(isy1)+i, off_s(isy1)+j) = buf(pos)
              full_so(off_s(isy1)+j, off_s(isy1)+i) = buf(pos)
            end if
          end do
        end do
      else
        do j=1,nb2
          do i=1,nb1
            pos = pos + 1
            full_so(off_s(isy1)+i, off_s(isy2)+j) = buf(pos)
            if (is_anti) then
              full_so(off_s(isy2)+j, off_s(isy1)+i) = -buf(pos)
            else
              full_so(off_s(isy2)+j, off_s(isy1)+i) = buf(pos)
            end if
          end do
        end do
      end if
    end do
  end do
end subroutine unpack_oneint_kr

! ======================================================================
! Read full 2-electron AO/SO ERIs (pq|rs) from ORDINT via RdOrd
! ======================================================================

subroutine load_ao_eri_kr(nSym_in, nBas_in, nbast, eri_so)
  integer(kind=iwp), intent(in) :: nSym_in, nBas_in(nSym_in), nbast
  real(kind=wp), intent(out) :: eri_so(nbast, nbast, nbast, nbast)
  integer(kind=iwp) :: off_s(8), isP, isQ, isR, isS, ijS, klS
  integer(kind=iwp) :: nbP, nbQ, nbR, nbS, npq_tot, nrs_len, lBuf, iOpt, iRc, nMat
  integer(kind=iwp) :: lpq, irsst, p, q, qmax, r, s, pos, pg, qg, rg, sg
  real(kind=wp), allocatable :: buf(:), sq(:,:)

  eri_so(:,:,:,:) = Zero
  off_s(1) = 0
  do isP=1,nSym_in-1
    off_s(isP+1) = off_s(isP) + nBas_in(isP)
  end do

  do isP=1,nSym_in
    nbP = nBas_in(isP)
    if (nbP == 0) cycle
    do isQ=1,isP
      nbQ = nBas_in(isQ)
      if (nbQ == 0) cycle
      ijS = isQ + nTri_Elem(isP - 1)
      do isR=1,isP
        nbR = nBas_in(isR)
        if (nbR == 0) cycle
        do isS=1,isR
          nbS = nBas_in(isS)
          if (nbS == 0) cycle
          if (Mul(Mul(isP, isQ), Mul(isR, isS)) /= 1) cycle
          klS = isS + nTri_Elem(isR - 1)
          if (ijS < klS) cycle

          if (isP == isQ) then
            npq_tot = nTri_Elem(nbP)
          else
            npq_tot = nbP * nbQ
          end if
          if (isR == isS) then
            nrs_len = nTri_Elem(nbR)
          else
            nrs_len = nbR * nbS
          end if
          lBuf = npq_tot * nrs_len + 32
          call mma_allocate(buf, lBuf, Label='kr_ebuf')
          call mma_allocate(sq, nbR, nbS, Label='kr_esq')

          iOpt = 1
          iRc = 0
          lpq = 0
          nMat = 0
          irsst = 1 - nrs_len
          do p=1,nbP
            qmax = nbQ
            if (isP == isQ) qmax = p
            do q=1,qmax
              if (lpq == nMat) then
                call RdOrd(iRc, iOpt, isP, isQ, isR, isS, buf, lBuf, nMat)
                if (iRc > 1) then
                  write(u6,*) 'load_ao_eri_kr: RdOrd failed with iRc =', iRc
                  call Abend()
                end if
                iOpt = 2
                lpq = 0
                irsst = 1 - nrs_len
              end if
              lpq = lpq + 1
              irsst = irsst + nrs_len
              if (isR == isS) then
                pos = irsst - 1
                do r=1,nbR
                  do s=1,r
                    pos = pos + 1
                    sq(r, s) = buf(pos)
                    sq(s, r) = buf(pos)
                  end do
                end do
              else
                ! RdOrd stores (kSym, lSym) with lSym fastest or kSym fastest?
                ! Check tr2sq.F90:140 DGEMM('N','N',NBS,NOCR,NBR,One,X2,NBS,...) -> s (NBS) is row (fastest), r (NBR) is col!
                pos = irsst - 1
                do r=1,nbR
                  do s=1,nbS
                    pos = pos + 1
                    sq(r, s) = buf(pos)
                  end do
                end do
              end if

              pg = off_s(isP) + p
              qg = off_s(isQ) + q
              do r=1,nbR
                rg = off_s(isR) + r
                do s=1,nbS
                  sg = off_s(isS) + s
                  eri_so(pg, qg, rg, sg) = sq(r, s)
                  eri_so(qg, pg, rg, sg) = sq(r, s)
                  eri_so(pg, qg, sg, rg) = sq(r, s)
                  eri_so(qg, pg, sg, rg) = sq(r, s)
                  eri_so(rg, sg, pg, qg) = sq(r, s)
                  eri_so(sg, rg, pg, qg) = sq(r, s)
                  eri_so(rg, sg, qg, pg) = sq(r, s)
                  eri_so(sg, rg, qg, pg) = sq(r, s)
                end do
              end do
            end do
          end do

          call mma_deallocate(sq)
          call mma_deallocate(buf)
        end do
      end do
    end do
  end do
end subroutine load_ao_eri_kr

subroutine transform_eri_real_kr(nbast, nmo, C_mo, eri_so, eri_mo)
  integer(kind=iwp), intent(in) :: nbast, nmo
  real(kind=wp), intent(in) :: C_mo(nbast, nmo), eri_so(nbast, nbast, nbast, nbast)
  real(kind=wp), intent(out) :: eri_mo(nmo, nmo, nmo, nmo)
  real(kind=wp), allocatable :: t1(:,:,:,:), t2(:,:,:,:), t3(:,:,:,:)
  integer(kind=iwp) :: a, b, c, d, p, q, r, s
  real(kind=wp) :: s_val

  call mma_allocate(t1, nmo, nbast, nbast, nbast, Label='kr_t1')
  call mma_allocate(t2, nmo, nmo, nbast, nbast, Label='kr_t2')
  call mma_allocate(t3, nmo, nmo, nmo, nbast, Label='kr_t3')

  t1(:,:,:,:) = Zero
  do d=1,nbast
    do c=1,nbast
      do b=1,nbast
        do p=1,nmo
          s_val = Zero
          do a=1,nbast
            s_val = s_val + C_mo(a, p) * eri_so(a, b, c, d)
          end do
          t1(p, b, c, d) = s_val
        end do
      end do
    end do
  end do

  t2(:,:,:,:) = Zero
  do d=1,nbast
    do c=1,nbast
      do q=1,nmo
        do p=1,nmo
          s_val = Zero
          do b=1,nbast
            s_val = s_val + C_mo(b, q) * t1(p, b, c, d)
          end do
          t2(p, q, c, d) = s_val
        end do
      end do
    end do
  end do
  call mma_deallocate(t1)

  t3(:,:,:,:) = Zero
  do d=1,nbast
    do r=1,nmo
      do q=1,nmo
        do p=1,nmo
          s_val = Zero
          do c=1,nbast
            s_val = s_val + C_mo(c, r) * t2(p, q, c, d)
          end do
          t3(p, q, r, d) = s_val
        end do
      end do
    end do
  end do
  call mma_deallocate(t2)

  eri_mo(:,:,:,:) = Zero
  do s=1,nmo
    do r=1,nmo
      do q=1,nmo
        do p=1,nmo
          s_val = Zero
          do d=1,nbast
            s_val = s_val + C_mo(d, s) * t3(p, q, r, d)
          end do
          eri_mo(p, q, r, s) = s_val
        end do
      end do
    end do
  end do
  call mma_deallocate(t3)
end subroutine transform_eri_real_kr

! ======================================================================
! Complex Hermitian eigensolver & Real SVD Moore-Penrose pseudoinverse
! ======================================================================

subroutine zheev_wrap_kr(n, A_in, eigvals, eigvecs)
  integer(kind=iwp), intent(in) :: n
  complex(kind=wp), intent(in) :: A_in(n, n)
  real(kind=wp), intent(out) :: eigvals(n)
  complex(kind=wp), intent(out) :: eigvecs(n, n)
  complex(kind=wp), allocatable :: work(:), cquery(:)
  real(kind=wp), allocatable :: rwork(:)
  real(kind=wp) :: qr_len
  integer(kind=iwp) :: lwork, info

  if (n <= 0) return
  eigvecs(:,:) = Half * (A_in(:,:) + conjg(transpose(A_in(:,:))))
  call mma_allocate(rwork, max(1_iwp, 3*n - 2), Label='kr_zrw')
  call mma_allocate(cquery, 2_iwp, Label='kr_zqw')
  lwork = -1
  info = 0
  call zheev_('V', 'U', n, eigvecs, n, eigvals, cquery, lwork, rwork, info)
  qr_len = real(cquery(1), kind=wp)
  lwork = max(2*n + 16_iwp, int(qr_len, kind=iwp) + 8_iwp)
  call mma_deallocate(cquery)
  call mma_allocate(work, lwork, Label='kr_zwk')
  call zheev_('V', 'U', n, eigvecs, n, eigvals, work, lwork, rwork, info)
  if (info /= 0) then
    write(u6,*) 'zheev_wrap_kr: ZHEEV failed with info =', info
    call Abend()
  end if
  call mma_deallocate(work)
  call mma_deallocate(rwork)
end subroutine zheev_wrap_kr

subroutine dsyev_wrap_kr(n, A_in, eigvals, eigvecs)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: A_in(n, n)
  real(kind=wp), intent(out) :: eigvals(n), eigvecs(n, n)
  real(kind=wp), allocatable :: work(:)
  real(kind=wp) :: wq(2)
  integer(kind=iwp) :: lwork, info

  if (n <= 0) return
  eigvecs(:,:) = Half * (A_in(:,:) + transpose(A_in(:,:)))
  lwork = -1
  info = 0
  call dsyev_('V', 'U', n, eigvecs, n, eigvals, wq, lwork, info)
  lwork = max(3*n + 16_iwp, int(wq(1), kind=iwp) + 8_iwp)
  call mma_allocate(work, lwork, Label='kr_dwk')
  call dsyev_('V', 'U', n, eigvecs, n, eigvals, work, lwork, info)
  if (info /= 0) then
    write(u6,*) 'dsyev_wrap_kr: DSYEV failed with info =', info
    call Abend()
  end if
  call mma_deallocate(work)
end subroutine dsyev_wrap_kr

subroutine svd_pinv_solve_kr(n, nrhs, A_in, B_rhs, rcond, X_sol, rank_out, smin_out, smax_out)
  ! Solves A_in * X_sol = B_rhs via full Moore-Penrose SVD pseudoinverse
  integer(kind=iwp), intent(in) :: n, nrhs
  real(kind=wp), intent(in) :: A_in(n, n), B_rhs(n, nrhs), rcond
  real(kind=wp), intent(out) :: X_sol(n, nrhs), smin_out, smax_out
  integer(kind=iwp), intent(out) :: rank_out
  real(kind=wp), allocatable :: Amat(:,:), svals(:), Umat(:,:), VTmat(:,:), work(:), utb(:)
  real(kind=wp) :: wq(2), cutoff
  integer(kind=iwp) :: lwork, info, k, irhs

  X_sol(:,:) = Zero
  rank_out = 0
  smin_out = Zero
  smax_out = Zero
  if (n <= 0) return

  call mma_allocate(Amat, n, n, Label='kr_svA')
  call mma_allocate(svals, n, Label='kr_svS')
  call mma_allocate(Umat, n, n, Label='kr_svU')
  call mma_allocate(VTmat, n, n, Label='kr_svVT')
  call mma_allocate(utb, n, Label='kr_utb')
  Amat(:,:) = A_in(:,:)
  lwork = -1
  info = 0
  call dgesvd_('A', 'A', n, n, Amat, n, svals, Umat, n, VTmat, n, wq, lwork, info)
  lwork = max(6*n + 32_iwp, int(wq(1), kind=iwp) + 16_iwp)
  call mma_allocate(work, lwork, Label='kr_svW')
  call dgesvd_('A', 'A', n, n, Amat, n, svals, Umat, n, VTmat, n, work, lwork, info)
  if (info /= 0) then
    write(u6,*) 'svd_pinv_solve_kr: DGESVD failed with info =', info
    call Abend()
  end if

  smax_out = svals(1)
  cutoff = rcond * max(smax_out, 1.0e-30_wp)
  rank_out = 0
  smin_out = smax_out
  do k=1,n
    if (svals(k) > cutoff) then
      rank_out = rank_out + 1
      smin_out = svals(k)
    end if
  end do

  do irhs=1,nrhs
    do k=1,n
      if (svals(k) > cutoff) then
        utb(k) = sum(Umat(:, k) * B_rhs(:, irhs)) / svals(k)
      else
        utb(k) = Zero
      end if
    end do
    do k=1,n
      if (svals(k) > cutoff) then
        X_sol(:, irhs) = X_sol(:, irhs) + VTmat(k, :) * utb(k)
      end if
    end do
  end do

  call mma_deallocate(work)
  call mma_deallocate(utb)
  call mma_deallocate(VTmat)
  call mma_deallocate(Umat)
  call mma_deallocate(svals)
  call mma_deallocate(Amat)
end subroutine svd_pinv_solve_kr

! ======================================================================
! Time-reversal operator T on spinor vectors in reference {phi_p alpha, phi_p beta}
! T |phi_p alpha> = +|phi_p beta>, T |phi_p beta> = -|phi_p alpha> (antilinear)
! ======================================================================

pure subroutine apply_time_rev_vec_kr(nsp, v_in, v_tr)
  integer(kind=iwp), intent(in) :: nsp
  complex(kind=wp), intent(in) :: v_in(nsp)
  complex(kind=wp), intent(out) :: v_tr(nsp)
  integer(kind=iwp) :: p
  do p=1,nsp/2
    v_tr(2*p - 1) = -conjg(v_in(2*p))
    v_tr(2*p)     =  conjg(v_in(2*p - 1))
  end do
end subroutine apply_time_rev_vec_kr

subroutine enforce_kramers_pairs_kr(nsp, U_sp)
  integer(kind=iwp), intent(in) :: nsp
  complex(kind=wp), intent(inout) :: U_sp(nsp, nsp)
  integer(kind=iwp) :: p, q
  complex(kind=wp) :: ov
  real(kind=wp) :: nrm

  do p=1,nsp/2
    do q=1,p-1
      ov = dot_product(U_sp(:, 2*q - 1), U_sp(:, 2*p - 1))
      U_sp(:, 2*p - 1) = U_sp(:, 2*p - 1) - ov * U_sp(:, 2*q - 1)
      ov = dot_product(U_sp(:, 2*q), U_sp(:, 2*p - 1))
      U_sp(:, 2*p - 1) = U_sp(:, 2*p - 1) - ov * U_sp(:, 2*q)
    end do
    nrm = sqrt(real(dot_product(U_sp(:, 2*p - 1), U_sp(:, 2*p - 1)), kind=wp))
    U_sp(:, 2*p - 1) = U_sp(:, 2*p - 1) / max(nrm, 1.0e-30_wp)
    call apply_time_rev_vec_kr(nsp, U_sp(:, 2*p - 1), U_sp(:, 2*p))
  end do
end subroutine enforce_kramers_pairs_kr

subroutine exp_antiherm_kr(nsp, kappa, expK)
  ! Exact unitary exp(kappa) for anti-Hermitian kappa (kappa^+ = -kappa)
  ! Uses H = i * kappa (Hermitian) -> kappa = -i * V * diag(w) * V^+ -> exp(kappa) = V * diag(e^{-i w}) * V^+
  integer(kind=iwp), intent(in) :: nsp
  complex(kind=wp), intent(in) :: kappa(nsp, nsp)
  complex(kind=wp), intent(out) :: expK(nsp, nsp)
  complex(kind=wp), allocatable :: Hmat(:,:), V(:,:), Vsc(:,:)
  real(kind=wp), allocatable :: w(:)
  integer(kind=iwp) :: k

  call mma_allocate(Hmat, nsp, nsp, Label='kr_exH')
  call mma_allocate(V, nsp, nsp, Label='kr_exV')
  call mma_allocate(Vsc, nsp, nsp, Label='kr_exS')
  call mma_allocate(w, nsp, Label='kr_exW')
  Hmat(:,:) = CI_U * Half * (kappa(:,:) - conjg(transpose(kappa(:,:))))
  call zheev_wrap_kr(nsp, Hmat, w, V)
  do k=1,nsp
    Vsc(:, k) = V(:, k) * cmplx(cos(w(k)), -sin(w(k)), kind=wp)
  end do
  expK(:,:) = mm_kr(Vsc, conjg(transpose(V)))
  call mma_deallocate(w)
  call mma_deallocate(Vsc)
  call mma_deallocate(V)
  call mma_deallocate(Hmat)
end subroutine exp_antiherm_kr

! ======================================================================
! Parameterization of non-redundant orbital rotations:
! - KR mode: quaternion sp(M_K), 4 real params per inter-subspace pair (p < q)
! - KU mode: unitary u(2*M_K), 8 real params per inter-subspace pair (p < q)
! ======================================================================

subroutine unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, xvec, kappa)
  integer(kind=iwp), intent(in) :: mk, nsp, nPairs, pair_pq(2, nPairs), nRot
  logical(kind=iwp), intent(in) :: is_ku
  real(kind=wp), intent(in) :: xvec(nRot)
  complex(kind=wp), intent(out) :: kappa(nsp, nsp)
  integer(kind=iwp) :: ip, p, q, p1, p2, q1, q2, base, r, c
  real(kind=wp) :: x0, x1, x2, x3, ur, ui

  if (.false.) write(u6,*) mk
  kappa(:,:) = CZ
  if (.not. is_ku) then
    do ip=1,nPairs
      p = pair_pq(1, ip)
      q = pair_pq(2, ip)
      p1 = 2*p - 1
      p2 = 2*p
      q1 = 2*q - 1
      q2 = 2*q
      base = 4*(ip - 1)
      x0 = xvec(base + 1)
      x1 = xvec(base + 2)
      x2 = xvec(base + 3)
      x3 = xvec(base + 4)
      kappa(p1, q1) = cmplx( x0,  x1, kind=wp)
      kappa(p1, q2) = cmplx( x2,  x3, kind=wp)
      kappa(p2, q1) = cmplx(-x2,  x3, kind=wp)
      kappa(p2, q2) = cmplx( x0, -x1, kind=wp)

      kappa(q1, p1) = -conjg(kappa(p1, q1))
      kappa(q2, p1) = -conjg(kappa(p1, q2))
      kappa(q1, p2) = -conjg(kappa(p2, q1))
      kappa(q2, p2) = -conjg(kappa(p2, q2))
    end do
  else
    base = 0
    do ip=1,nPairs
      p = pair_pq(1, ip)
      q = pair_pq(2, ip)
      do r=2*p-1, 2*p
        do c=2*q-1, 2*q
          ur = xvec(base + 1)
          ui = xvec(base + 2)
          base = base + 2
          kappa(r, c) = cmplx(ur, ui, kind=wp)
          kappa(c, r) = cmplx(-ur, ui, kind=wp)
        end do
      end do
    end do
  end if
end subroutine unpack_kappa_vec_kr

subroutine pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, Wmat, gvec)
  ! Exact gradient dE/dx_mu = sum_{A,B} (d kappa_{AB}/dx_mu) * (W_{AB} - conjg(W_{BA}))
  ! For A < B with kappa_{BA} = -conjg(kappa_{AB}): contribution is 2 * Re[ (d kappa_{AB}/dx_mu) * G_{AB} ]
  ! where G_{AB} = W_{AB} - conjg(W_{BA})!
  integer(kind=iwp), intent(in) :: nsp, nPairs, pair_pq(2, nPairs), nRot
  logical(kind=iwp), intent(in) :: is_ku
  complex(kind=wp), intent(in) :: Wmat(nsp, nsp)
  real(kind=wp), intent(out) :: gvec(nRot)
  integer(kind=iwp) :: ip, p, q, p1, p2, q1, q2, base, r, c
  complex(kind=wp) :: g11, g12, g21, g22, grc

  gvec(:) = Zero
  if (.not. is_ku) then
    do ip=1,nPairs
      p = pair_pq(1, ip)
      q = pair_pq(2, ip)
      p1 = 2*p - 1
      p2 = 2*p
      q1 = 2*q - 1
      q2 = 2*q
      g11 = Wmat(p1, q1) - conjg(Wmat(q1, p1))
      g12 = Wmat(p1, q2) - conjg(Wmat(q2, p1))
      g21 = Wmat(p2, q1) - conjg(Wmat(q1, p2))
      g22 = Wmat(p2, q2) - conjg(Wmat(q2, p2))
      base = 4*(ip - 1)
      ! kappa(p1,q1) = x0 + i x1, kappa(p2,q2) = x0 - i x1
      ! kappa(p1,q2) = x2 + i x3, kappa(p2,q1) = -x2 + i x3
      ! 2 * Re[ (dx) * g ] -> Re((1)*g) = Re(g), Re((i)*g) = -Im(g)
      gvec(base + 1) = Two * ( real(g11, kind=wp) + real(g22, kind=wp))
      gvec(base + 2) = Two * (-aimag(g11)         + aimag(g22))
      gvec(base + 3) = Two * ( real(g12, kind=wp) - real(g21, kind=wp))
      gvec(base + 4) = Two * (-aimag(g12)         - aimag(g21))
    end do
  else
    base = 0
    do ip=1,nPairs
      p = pair_pq(1, ip)
      q = pair_pq(2, ip)
      do r=2*p-1, 2*p
        do c=2*q-1, 2*q
          grc = Wmat(r, c) - conjg(Wmat(c, r))
          gvec(base + 1) =  Two * real(grc, kind=wp)
          gvec(base + 2) = -Two * aimag(grc)
          base = base + 2
        end do
      end do
    end do
  end if
end subroutine pack_grad_vec_kr

subroutine apply_single_coord_rot_kr(nsp, is_ku, nPairs, pair_pq, mu, eps_val, U_base, U_out)
  ! Exact closed-form unitary U_out = U_base * exp(eps_val * T_mu) touching only 2 or 4 columns!
  integer(kind=iwp), intent(in) :: nsp, nPairs, pair_pq(2, nPairs), mu
  logical(kind=iwp), intent(in) :: is_ku
  real(kind=wp), intent(in) :: eps_val
  complex(kind=wp), intent(in) :: U_base(nsp, nsp)
  complex(kind=wp), intent(out) :: U_out(nsp, nsp)
  integer(kind=iwp) :: ip, sub, p, q, p1, p2, q1, q2, r, c, pair_idx, rc_idx
  real(kind=wp) :: cs, sn
  complex(kind=wp), allocatable :: up1(:), up2(:), uq1(:), uq2(:)

  U_out(:,:) = U_base(:,:)
  cs = cos(eps_val)
  sn = sin(eps_val)
  call mma_allocate(up1, nsp, Label='kr_up1')
  call mma_allocate(up2, nsp, Label='kr_up2')
  call mma_allocate(uq1, nsp, Label='kr_uq1')
  call mma_allocate(uq2, nsp, Label='kr_uq2')

  if (.not. is_ku) then
    ip = (mu - 1) / 4 + 1
    sub = mod(mu - 1, 4_iwp) + 1
    p = pair_pq(1, ip)
    q = pair_pq(2, ip)
    p1 = 2*p - 1
    p2 = 2*p
    q1 = 2*q - 1
    q2 = 2*q
    up1(:) = U_base(:, p1)
    up2(:) = U_base(:, p2)
    uq1(:) = U_base(:, q1)
    uq2(:) = U_base(:, q2)
    ! Note (U * exp(eps T))_{:, col} = cs * U(:, col) + sn * sum_row U(:, row) * T(row, col)
    select case (sub)
      case (1) ! x0=1: T(p1,q1)=+1, T(q1,p1)=-1; T(p2,q2)=+1, T(q2,p2)=-1
        U_out(:, p1) = cs * up1(:) - sn * uq1(:)
        U_out(:, q1) = cs * uq1(:) + sn * up1(:)
        U_out(:, p2) = cs * up2(:) - sn * uq2(:)
        U_out(:, q2) = cs * uq2(:) + sn * up2(:)
      case (2) ! x1=1: T(p1,q1)=+i, T(q1,p1)=+i; T(p2,q2)=-i, T(q2,p2)=-i
        U_out(:, p1) = cs * up1(:) + CI_U * sn * uq1(:)
        U_out(:, q1) = cs * uq1(:) + CI_U * sn * up1(:)
        U_out(:, p2) = cs * up2(:) - CI_U * sn * uq2(:)
        U_out(:, q2) = cs * uq2(:) - CI_U * sn * up2(:)
      case (3) ! x2=1: T(p1,q2)=+1, T(q2,p1)=-1; T(p2,q1)=-1, T(q1,p2)=+1
        U_out(:, p1) = cs * up1(:) - sn * uq2(:)
        U_out(:, q2) = cs * uq2(:) + sn * up1(:)
        U_out(:, p2) = cs * up2(:) + sn * uq1(:)
        U_out(:, q1) = cs * uq1(:) - sn * up2(:)
      case (4) ! x3=1: T(p1,q2)=+i, T(q2,p1)=+i; T(p2,q1)=+i, T(q1,p2)=+i
        U_out(:, p1) = cs * up1(:) + CI_U * sn * uq2(:)
        U_out(:, q2) = cs * uq2(:) + CI_U * sn * up1(:)
        U_out(:, p2) = cs * up2(:) + CI_U * sn * uq1(:)
        U_out(:, q1) = cs * uq1(:) + CI_U * sn * up2(:)
    end select
  else
    pair_idx = (mu - 1) / 8 + 1
    rc_idx = mod(mu - 1, 8_iwp) ! 0..7
    sub = mod(rc_idx, 2_iwp) + 1
    rc_idx = rc_idx / 2 ! 0..3
    p = pair_pq(1, pair_idx)
    q = pair_pq(2, pair_idx)
    r = (2*p - 1) + (rc_idx / 2)
    c = (2*q - 1) + mod(rc_idx, 2_iwp)
    up1(:) = U_base(:, r)
    uq1(:) = U_base(:, c)
    if (sub == 1) then ! T(r,c)=+1, T(c,r)=-1
      U_out(:, r) = cs * up1(:) - sn * uq1(:)
      U_out(:, c) = cs * uq1(:) + sn * up1(:)
    else               ! T(r,c)=+i, T(c,r)=+i
      U_out(:, r) = cs * up1(:) + CI_U * sn * uq1(:)
      U_out(:, c) = cs * uq1(:) + CI_U * sn * up1(:)
    end if
  end if

  call mma_deallocate(uq2)
  call mma_deallocate(uq1)
  call mma_deallocate(up2)
  call mma_deallocate(up1)
end subroutine apply_single_coord_rot_kr

! ======================================================================
! Cumulative-Occupation GAS Determinant Generator & Complex Slater-Condon CI
! ======================================================================

recursive subroutine enum_gas_dets_rec(pos, nact_sp, nact_el, ngas, gas_end_sp, cum_min, cum_max, &
                                       cur_gas, cur_el, cur_bits, pass_mode, cnt, det_list)
  integer(kind=iwp), intent(in) :: pos, nact_sp, nact_el, ngas, gas_end_sp(ngas), cum_min(ngas), cum_max(ngas)
  integer(kind=iwp), intent(in) :: cur_gas, cur_el, cur_bits, pass_mode
  integer(kind=iwp), intent(inout) :: cnt, det_list(*)
  integer(kind=iwp) :: rem_sp, next_gas, e_try, new_el, new_bits

  if (pos > nact_sp) then
    if (cur_el == nact_el) then
      cnt = cnt + 1
      if (pass_mode == 2) det_list(cnt) = cur_bits
    end if
    return
  end if

  rem_sp = nact_sp - pos + 1
  if ((cur_el > nact_el) .or. (cur_el + rem_sp < nact_el)) return

  next_gas = cur_gas
  do while ((next_gas < ngas) .and. (pos > gas_end_sp(next_gas)))
    next_gas = next_gas + 1
  end do

  ! Try unoccupied (0) then occupied (1) -> produces strictly ascending bitstrings!
  do e_try=0,1
    new_el = cur_el + e_try
    if (new_el > cum_max(next_gas)) cycle
    if (new_el + (gas_end_sp(next_gas) - pos) < cum_min(next_gas)) cycle
    if (pos == gas_end_sp(next_gas)) then
      if ((new_el < cum_min(next_gas)) .or. (new_el > cum_max(next_gas))) cycle
    end if
    new_bits = cur_bits
    if (e_try == 1) new_bits = ibset(cur_bits, pos - 1)
    call enum_gas_dets_rec(pos + 1, nact_sp, nact_el, ngas, gas_end_sp, cum_min, cum_max, &
                           next_gas, new_el, new_bits, pass_mode, cnt, det_list)
  end do
end subroutine enum_gas_dets_rec

pure function find_det_kr(ndet, dets, target_bits) result(idx)
  integer(kind=iwp), intent(in) :: ndet, dets(ndet), target_bits
  integer(kind=iwp) :: idx, lo, hi, mid
  idx = 0
  lo = 1
  hi = ndet
  do while (lo <= hi)
    mid = (lo + hi) / 2
    if (dets(mid) == target_bits) then
      idx = mid
      return
    else if (dets(mid) < target_bits) then
      lo = mid + 1
    else
      hi = mid - 1
    end if
  end do
end function find_det_kr

pure function fermi_phase_single_kr(bits, p, q) result(sgn)
  ! Phase of a^+_p a_q |bits> (with q occupied in bits, p unoccupied or p==q; 1-based spinor indices)
  integer(kind=iwp), intent(in) :: bits, p, q
  real(kind=wp) :: sgn
  integer(kind=iwp) :: k, nperm
  if (p == q) then
    sgn = One
    return
  end if
  nperm = 0
  do k=min(p, q)+1, max(p, q)-1
    if (btest(bits, k - 1)) nperm = nperm + 1
  end do
  if (mod(nperm, 2_iwp) == 0) then
    sgn = One
  else
    sgn = -One
  end if
end function fermi_phase_single_kr

subroutine build_gas_hci_kr(ndet, dets, nact_sp, nact_el, E_core, h_eff, eri_act, H_ci)
  ! Builds exact complex Hermitian CI matrix:
  ! H = E_core + sum_{t,u} h_eff(t,u) a^+_t a_u + 1/2 sum_{t,u,v,w} eri_act(t,u,v,w) a^+_t a^+_v a_w a_u
  integer(kind=iwp), intent(in) :: ndet, dets(ndet), nact_sp, nact_el
  real(kind=wp), intent(in) :: E_core
  complex(kind=wp), intent(in) :: h_eff(nact_sp, nact_sp), eri_act(nact_sp, nact_sp, nact_sp, nact_sp)
  complex(kind=wp), intent(out) :: H_ci(ndet, ndet)
  integer(kind=iwp) :: occ_list(64), vir_list(64)
  integer(kind=iwp) :: Jdet, Idet, bits, bits1, bits2, nocc, nvir, sp, ia, ib, ja, jb, p, q, r, s, k
  real(kind=wp) :: ph1, ph2
  complex(kind=wp) :: val

  if (.false.) write(u6,*) nact_el
  H_ci(:,:) = CZ
  do Jdet=1,ndet
    bits = dets(Jdet)
    nocc = 0
    nvir = 0
    do sp=1,nact_sp
      if (btest(bits, sp - 1)) then
        nocc = nocc + 1
        occ_list(nocc) = sp
      else
        nvir = nvir + 1
        vir_list(nvir) = sp
      end if
    end do

    ! Diagonal element <J|H|J>
    val = cmplx(E_core, Zero, kind=wp)
    do ia=1,nocc
      p = occ_list(ia)
      val = val + h_eff(p, p)
      do ib=1,ia-1
        q = occ_list(ib)
        val = val + (eri_act(p, p, q, q) - eri_act(p, q, q, p))
      end do
    end do
    H_ci(Jdet, Jdet) = val

    ! Single excitations: a^+_p a_q |J> (q in occ, p in vir)
    do ia=1,nocc
      q = occ_list(ia)
      do ja=1,nvir
        p = vir_list(ja)
        bits1 = ibset(ibclr(bits, q - 1), p - 1)
        Idet = find_det_kr(ndet, dets, bits1)
        if (Idet > 0) then
          ph1 = fermi_phase_single_kr(bits, p, q)
          val = h_eff(p, q)
          do ib=1,nocc
            k = occ_list(ib)
            if (k /= q) val = val + (eri_act(p, q, k, k) - eri_act(p, k, k, q))
          end do
          H_ci(Idet, Jdet) = H_ci(Idet, Jdet) + ph1 * val
        end if
      end do
    end do

    ! Double excitations: a^+_p a^+_r a_s a_q |J> with q < s in occ and p < r in vir
    ! Note: in 1/2 sum_{t,u,v,w} (tu|vw) a^+_t a^+_v a_w a_u, for distinct {t,v}={p,r} (p<r) and {u,w}={q,s} (q<s):
    ! The 4 terms (t,v) in {(p,r),(r,p)} x (u,w) in {(q,s),(s,q)} each equal +[(pq|rs) - (ps|rq)] * a^+_p a^+_r a_s a_q |J>,
    ! so 1/2 * 2 = 1? Wait: there are FOUR ordered tuples (t,u,v,w):
    ! 1) t=p,v=r,u=q,w=s: (pq|rs) a^+_p a^+_r a_s a_q
    ! 2) t=r,v=p,u=s,w=q: (rs|pq) a^+_r a^+_p a_q a_s = +(pq|rs) a^+_p a^+_r a_s a_q
    ! 3) t=p,v=r,u=s,w=q: (ps|rq) a^+_p a^+_r a_q a_s = -(ps|rq) a^+_p a^+_r a_s a_q
    ! 4) t=r,v=p,u=q,w=s: (rq|ps) a^+_r a^+_p a_s a_q = -(ps|rq) a^+_p a^+_r a_s a_q
    ! Sum with 1/2 prefactor = +[(pq|rs) - (ps|rq)] * a^+_p a^+_r a_s a_q |J>!!
    do ia=1,nocc-1
      q = occ_list(ia)
      do ib=ia+1,nocc
        s = occ_list(ib)
        do ja=1,nvir-1
          p = vir_list(ja)
          do jb=ja+1,nvir
            r = vir_list(jb)
            bits1 = ibclr(ibclr(bits, q - 1), s - 1)
            bits2 = ibset(ibset(bits1, r - 1), p - 1)
            Idet = find_det_kr(ndet, dets, bits2)
            if (Idet > 0) then
              ! Step 1: a_q |bits> -> phase (-1)^{#(occupied < q)}
              ! Wait: a^+_p a^+_r a_s a_q |bits>:
              ! First apply a^+_r a_s to |bits> -> ph_rs = fermi_phase_single_kr(bits, r, s),
              ! giving bits_mid = ibset(ibclr(bits, s-1), r-1)
              ! Because p /= r and q /= s and r /= q (r was vir, q was occ):
              ! a^+_p a^+_r a_s a_q = a^+_p (a^+_r a_s) a_q? Check sign!
              ! a^+_r a_s a_q = -a^+_r a_q a_s = -( -a_q a^+_r ) a_s = +a_q (a^+_r a_s) (since r /= q)!!
              ! Wait: a^+_p a_q (a^+_r a_s) |bits> = ph_rs * ph_pq(on bits_mid) |bits2>!
              ! Let's check with p=3,r=4, q=1,s=2 on |1,2> = a^+_1 a^+_2 |0>:
              ! a^+_3 a^+_4 a_2 a_1 (a^+_1 a^+_2 |0>):
              ! a_1(a^+_1 a^+_2|0>) = +a^+_2|0>; a_2(+a^+_2|0>) = +|0>; a^+_3 a^+_4 |0> = +|3,4>!
              ! Check formula: bits={1,2}, r=4, s=2 -> ph_rs(bits,4,2): between 2 and 4 none occupied -> +1, bits_mid={1,4};
              ! ph_pq(bits_mid={1,4}, p=3, q=1): between 1 and 3 none occupied -> +1! Product = +1!
              ! Check with s=2,q=1 vs p=2,r=4, q=1,s=3 on |1,2,3> = a^+_1 a^+_2 a^+_3 |0>? (2 occupied -> can't excite to 2).
              ! Check |1,3> = a^+_1 a^+_3 |0>, excite q=1,s=3 -> p=2,r=4 (|2,4> = a^+_2 a^+_4 |0>):
              ! Exact: a_1(a^+_1 a^+_3|0>) = +a^+_3|0>; a_3(+a^+_3|0>) = +|0>; a^+_2 a^+_4|0> = +|2,4> (+1).
              ! Formula: bits={1,3}, r=4,s=3 -> between 3 and 4 none -> ph_rs=+1, bits_mid={1,4};
              ! ph_pq({1,4}, p=2, q=1) -> between 1 and 2 none -> ph_pq=+1! Product = +1!
              ! Check |1,4> -> |2,3> (q=1,s=4 -> p=2,r=3):
              ! Exact: a_1|1,4> = |4>; a_4|4> = |0>; a^+_2 a^+_3|0> = +|2,3> (+1).
              ! Formula: bits={1,4}, r=3,s=4 -> between 3 and 4 none -> ph_rs=+1, bits_mid={1,3};
              ! ph_pq({1,3}, p=2,q=1) -> between 1 and 2 none -> +1!
              ! Check |2,3> -> |1,4> (q=2,s=3 -> p=1,r=4):
              ! Exact: a_2|2,3>=|3>, a_3|3>=|0> -> +|1,4> (+1).
              ! Formula: bits={2,3}, r=4,s=3 -> ph_rs=+1, bits_mid={2,4}; ph_pq({2,4}, p=1,q=2) -> +1!
              ! Check |1,3,5> -> |2,4,5> vs |1,2,4> (excite q=2,s=4 -> p=3,r=5 on |1,2,4>):
              ! Exact: a_2(a^+_1 a^+_2 a^+_4|0>) = -a^+_1 a^+_4|0>; a_4(-a^+_1 a^+_4|0>) = +a^+_1|0>;
              ! a^+_3 a^+_5 (+a^+_1|0>) = a^+_3 a^+_5 a^+_1 |0> = +a^+_1 a^+_3 a^+_5|0> = +|1,3,5> (+1)!
              ! Formula: bits={1,2,4}, r=5,s=4 -> none between 4,5 -> ph_rs=+1, bits_mid={1,2,5};
              ! ph_pq({1,2,5}, p=3,q=2) -> none between 2,3 -> ph_pq=+1! Product = +1!
              ! Check |1,3,4> -> excite q=1,s=4 -> p=2,r=5 (|2,3,5>):
              ! Exact: a_1(a^+_1 a^+_3 a^+_4|0>) = +a^+_3 a^+_4|0>; a_4(+a^+_3 a^+_4|0>) = -a^+_3|0>;
              ! a^+_2 a^+_5 (-a^+_3|0>) = -a^+_2 a^+_5 a^+_3|0> = +a^+_2 a^+_3 a^+_5|0> = +|2,3,5> (+1)!
              ! Formula: bits={1,3,4}, r=5,s=4 -> none -> ph_rs=+1, bits_mid={1,3,5};
              ! ph_pq({1,3,5}, p=2,q=1) -> none -> ph_pq=+1! Product = +1!
              ! Check |1,2,4> -> excite q=1,s=4 -> p=3,r=5 (|2,3,5>):
              ! Exact: a_1|1,2,4> = +|2,4>; a_4|2,4> = -|2>; a^+_3 a^+_5(-|2>) = -a^+_3 a^+_5 a^+_2|0> = -|2,3,5> (-1)!
              ! Formula: bits={1,2,4}, r=5,s=4 -> ph_rs=+1, bits_mid={1,2,5};
              ! ph_pq({1,2,5}, p=3,q=1) -> 2 is occupied between 1 and 3 -> ph_pq = -1! Product = -1!!
              bits1 = ibset(ibclr(bits, s - 1), r - 1)
              ph1 = fermi_phase_single_kr(bits, r, s) * fermi_phase_single_kr(bits1, p, q)
              val = eri_act(p, q, r, s) - eri_act(p, s, r, q)
              H_ci(Idet, Jdet) = H_ci(Idet, Jdet) + ph1 * val
            end if
          end do
        end do
      end do
    end do
  end do

  ! Symmetrize numerical roundoff
  H_ci(:,:) = Half * (H_ci(:,:) + conjg(transpose(H_ci(:,:))))
end subroutine build_gas_hci_kr

subroutine compute_active_1rdm_kr(ndet, dets, nact_sp, vec_bra, vec_ket, rdm1)
  ! Computes rdm1(t, u) = <vec_bra | a^+_t a_u | vec_ket>
  integer(kind=iwp), intent(in) :: ndet, dets(ndet), nact_sp
  complex(kind=wp), intent(in) :: vec_bra(ndet), vec_ket(ndet)
  complex(kind=wp), intent(out) :: rdm1(nact_sp, nact_sp)
  integer(kind=iwp) :: Jdet, Idet, bits, bits1, t, u
  real(kind=wp) :: ph
  complex(kind=wp) :: cj

  rdm1(:,:) = CZ
  do Jdet=1,ndet
    cj = vec_ket(Jdet)
    if (abs(cj) < 1.0e-16_wp) cycle
    bits = dets(Jdet)
    do u=1,nact_sp
      if (.not. btest(bits, u - 1)) cycle
      rdm1(u, u) = rdm1(u, u) + conjg(vec_bra(Jdet)) * cj
      do t=1,nact_sp
        if ((t == u) .or. btest(bits, t - 1)) cycle
        bits1 = ibset(ibclr(bits, u - 1), t - 1)
        Idet = find_det_kr(ndet, dets, bits1)
        if (Idet > 0) then
          ph = fermi_phase_single_kr(bits, t, u)
          rdm1(t, u) = rdm1(t, u) + ph * conjg(vec_bra(Idet)) * cj
        end if
      end do
    end do
  end do
end subroutine compute_active_1rdm_kr

subroutine compute_sa_active_2rdm_kr(ndet, dets, nact_sp, nRoots, weights, ci_vecs, gamma_sa, Gamma2_sa)
  ! Computes SA 1-RDM gamma_sa(t,u) and SA 2-RDM Gamma2_sa(t,u,v,w) = sum_I w_I <I| a^+_t a^+_v a_w a_u |I>
  integer(kind=iwp), intent(in) :: ndet, dets(ndet), nact_sp, nRoots
  real(kind=wp), intent(in) :: weights(nRoots)
  complex(kind=wp), intent(in) :: ci_vecs(ndet, nRoots)
  complex(kind=wp), intent(out) :: gamma_sa(nact_sp, nact_sp), Gamma2_sa(nact_sp, nact_sp, nact_sp, nact_sp)
  integer(kind=iwp) :: occ_list(64), vir_list(64)
  integer(kind=iwp) :: Jdet, Idet, bits, bits1, bits2, nocc, nvir, sp
  integer(kind=iwp) :: ia, ib, ja, jb, p, q, r, s, k, ir
  real(kind=wp) :: ph1, wdiag
  complex(kind=wp) :: rho_ij, tmp1(nact_sp, nact_sp)

  gamma_sa(:,:) = CZ
  do ir=1,nRoots
    if (abs(weights(ir)) < 1.0e-16_wp) cycle
    call compute_active_1rdm_kr(ndet, dets, nact_sp, ci_vecs(:, ir), ci_vecs(:, ir), tmp1)
    gamma_sa(:,:) = gamma_sa(:,:) + weights(ir) * tmp1(:,:)
  end do
  gamma_sa(:,:) = Half * (gamma_sa(:,:) + conjg(transpose(gamma_sa(:,:))))

  Gamma2_sa(:,:,:,:) = CZ
  do Jdet=1,ndet
    bits = dets(Jdet)
    nocc = 0
    nvir = 0
    do sp=1,nact_sp
      if (btest(bits, sp - 1)) then
        nocc = nocc + 1
        occ_list(nocc) = sp
      else
        nvir = nvir + 1
        vir_list(nvir) = sp
      end if
    end do

    wdiag = Zero
    do ir=1,nRoots
      wdiag = wdiag + weights(ir) * (real(ci_vecs(Jdet, ir), kind=wp)**2 + aimag(ci_vecs(Jdet, ir))**2)
    end do

    if (wdiag > 1.0e-18_wp) then
      do ia=1,nocc
        p = occ_list(ia)
        do ib=1,nocc
          if (ib == ia) cycle
          q = occ_list(ib)
          ! <J| a^+_p a^+_q a_q a_p |J> = +1, <J| a^+_p a^+_q a_p a_q |J> = -1
          Gamma2_sa(p, p, q, q) = Gamma2_sa(p, p, q, q) + cmplx(wdiag, Zero, kind=wp)
          Gamma2_sa(p, q, q, p) = Gamma2_sa(p, q, q, p) - cmplx(wdiag, Zero, kind=wp)
        end do
      end do
    end if

    ! 1-body excitation contributions to 2-RDM: a^+_p a^+_k a_k a_q |J> = a^+_p a_q |J> (for k in occ, k /= q, p in vir)
    do ia=1,nocc
      q = occ_list(ia)
      do ja=1,nvir
        p = vir_list(ja)
        bits1 = ibset(ibclr(bits, q - 1), p - 1)
        Idet = find_det_kr(ndet, dets, bits1)
        if (Idet > 0) then
          rho_ij = CZ
          do ir=1,nRoots
            rho_ij = rho_ij + weights(ir) * conjg(ci_vecs(Idet, ir)) * ci_vecs(Jdet, ir)
          end do
          if (abs(rho_ij) > 1.0e-18_wp) then
            ph1 = fermi_phase_single_kr(bits, p, q)
            rho_ij = ph1 * rho_ij
            do ib=1,nocc
              k = occ_list(ib)
              if (k == q) cycle
              Gamma2_sa(p, q, k, k) = Gamma2_sa(p, q, k, k) + rho_ij
              Gamma2_sa(k, k, p, q) = Gamma2_sa(k, k, p, q) + rho_ij
              Gamma2_sa(p, k, k, q) = Gamma2_sa(p, k, k, q) - rho_ij
              Gamma2_sa(k, q, p, k) = Gamma2_sa(k, q, p, k) - rho_ij
            end do
          end if
        end if
      end do
    end do

    ! Pure 2-body excitation contributions: q < s in occ, p < r in vir -> a^+_p a^+_r a_s a_q |J>
    do ia=1,nocc-1
      q = occ_list(ia)
      do ib=ia+1,nocc
        s = occ_list(ib)
        do ja=1,nvir-1
          p = vir_list(ja)
          do jb=ja+1,nvir
            r = vir_list(jb)
            bits1 = ibset(ibclr(bits, s - 1), r - 1)
            bits2 = ibset(ibclr(bits1, q - 1), p - 1)
            Idet = find_det_kr(ndet, dets, bits2)
            if (Idet > 0) then
              rho_ij = CZ
              do ir=1,nRoots
                rho_ij = rho_ij + weights(ir) * conjg(ci_vecs(Idet, ir)) * ci_vecs(Jdet, ir)
              end do
              if (abs(rho_ij) > 1.0e-18_wp) then
                ph1 = fermi_phase_single_kr(bits, r, s) * fermi_phase_single_kr(bits1, p, q)
                rho_ij = ph1 * rho_ij
                Gamma2_sa(p, q, r, s) = Gamma2_sa(p, q, r, s) + rho_ij
                Gamma2_sa(r, s, p, q) = Gamma2_sa(r, s, p, q) + rho_ij
                Gamma2_sa(p, s, r, q) = Gamma2_sa(p, s, r, q) - rho_ij
                Gamma2_sa(r, q, p, s) = Gamma2_sa(r, q, p, s) - rho_ij
              end if
            end if
          end do
        end do
      end do
    end do
  end do
end subroutine compute_sa_active_2rdm_kr

! ======================================================================
! BLAS-accelerated 2-electron active/general integral transform (dgemm + zgemm)
! ======================================================================

subroutine compute_eri_tXvw_blas_kr(mk, nsp, nact_sp, act_off, need_full_X, eri_mo, U_sp, eri_tXvw, eri_act)
  integer(kind=iwp), intent(in) :: mk, nsp, nact_sp, act_off
  logical(kind=iwp), intent(in) :: need_full_X
  real(kind=wp), intent(in) :: eri_mo(mk, mk, mk, mk)
  complex(kind=wp), intent(in) :: U_sp(nsp, nsp)
  complex(kind=wp), intent(out) :: eri_tXvw(nact_sp, nsp, nact_sp, nact_sp)
  complex(kind=wp), intent(out) :: eri_act(nact_sp, nact_sp, nact_sp, nact_sp)

  integer(kind=iwp) :: mk2, na2, ntX, p, q, pq, v, w, vw, t, u, X_sp, tX
  real(kind=wp), allocatable :: M_ri(:,:), J_ri(:,:)
  complex(kind=wp), allocatable :: M_c(:,:), J_c(:,:), N_c(:,:)
  mk2 = mk * mk
  na2 = nact_sp * nact_sp
  if ((mk2 <= 0) .or. (na2 <= 0)) then
    if (need_full_X) eri_tXvw(:,:,:,:) = CZ
    eri_act(:,:,:,:) = CZ
    return
  end if

  call mma_allocate(M_ri, mk2, 2_iwp * na2, Label='kr_Mri')
  call mma_allocate(J_ri, mk2, 2_iwp * na2, Label='kr_Jri')
  call mma_allocate(J_c, mk2, na2, Label='kr_Jc')
  if (.not. need_full_X) call mma_allocate(M_c, mk2, na2, Label='kr_Mc')

  do w=1,nact_sp
    do v=1,nact_sp
      vw = v + (w - 1) * nact_sp
      do q=1,mk
        do p=1,mk
          pq = p + (q - 1) * mk
          J_c(pq, vw) = conjg(U_sp(2*p-1, act_off+v)) * U_sp(2*q-1, act_off+w) &
                      + conjg(U_sp(2*p,   act_off+v)) * U_sp(2*q,   act_off+w)
          M_ri(pq, 2*vw - 1) = real(J_c(pq, vw), kind=wp)
          M_ri(pq, 2*vw)     = aimag(J_c(pq, vw))
          if (.not. need_full_X) M_c(pq, vw) = J_c(pq, vw)
        end do
      end do
    end do
  end do

  call dgemm_('N', 'N', mk2, 2_iwp * na2, mk2, One, eri_mo, mk2, M_ri, mk2, Zero, J_ri, mk2)

  do vw=1,na2
    do pq=1,mk2
      J_c(pq, vw) = cmplx(J_ri(pq, 2*vw - 1), J_ri(pq, 2*vw), kind=wp)
    end do
  end do

  if (need_full_X) then
    ntX = nact_sp * nsp
    call mma_allocate(N_c, mk2, ntX, Label='kr_Nc')
    do X_sp=1,nsp
      do t=1,nact_sp
        tX = t + (X_sp - 1) * nact_sp
        do q=1,mk
          do p=1,mk
            pq = p + (q - 1) * mk
            N_c(pq, tX) = conjg(U_sp(2*p-1, act_off+t)) * U_sp(2*q-1, X_sp) &
                        + conjg(U_sp(2*p,   act_off+t)) * U_sp(2*q,   X_sp)
          end do
        end do
      end do
    end do
    call zgemm_('T', 'N', ntX, na2, mk2, CO, N_c, mk2, J_c, mk2, CZ, eri_tXvw, ntX)
    call mma_deallocate(N_c)
    do w=1,nact_sp
      do v=1,nact_sp
        do u=1,nact_sp
          eri_act(:, u, v, w) = eri_tXvw(:, act_off+u, v, w)
        end do
      end do
    end do
  else
    call zgemm_('T', 'N', na2, na2, mk2, CO, M_c, mk2, J_c, mk2, CZ, eri_act, na2)
    call mma_deallocate(M_c)
  end if

  call mma_deallocate(J_c)
  call mma_deallocate(J_ri)
  call mma_deallocate(M_ri)
end subroutine compute_eri_tXvw_blas_kr

! ======================================================================
! Evaluate core energy, F_core, active ERIs, GAS CI eigenstates, and
! Generalized Spinor Fock Matrix W(1:nsp, 1:nsp) for a given U_sp!
! ======================================================================

subroutine evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets, nact_el, &
                                   nRoots, iRoot_idx, weights, PotNuc_in, h2c_ref, eri_mo, U_sp, &
                                   canonicalize_deg, Jz_ref, &
                                   E_sa, root_ene, ci_vecs, H_ci_out, F_core_sp, F_tot_sp, W_sa)
  integer(kind=iwp), intent(in) :: mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets(ndet), nact_el, nRoots
  integer(kind=iwp), intent(in) :: iRoot_idx(nRoots)
  real(kind=wp), intent(in) :: weights(nRoots), PotNuc_in, eri_mo(mk, mk, mk, mk)
  complex(kind=wp), intent(in) :: h2c_ref(nsp, nsp), U_sp(nsp, nsp), Jz_ref(nsp, nsp)
  logical(kind=iwp), intent(in) :: canonicalize_deg
  real(kind=wp), intent(out) :: E_sa, root_ene(ndet)
  complex(kind=wp), intent(out) :: ci_vecs(ndet, ndet), H_ci_out(ndet, ndet)
  complex(kind=wp), intent(out) :: F_core_sp(nsp, nsp), F_tot_sp(nsp, nsp), W_sa(nsp, nsp)

  complex(kind=wp), allocatable :: D_core_ref(:,:,:,:), F_core_ref(:,:), h_sp(:,:)
  complex(kind=wp), allocatable :: eri_tXvw(:,:,:,:), eri_act(:,:,:,:)
  complex(kind=wp), allocatable :: gamma_sa(:,:), Gamma2_sa(:,:,:,:), Jz_sp(:,:), Jz_act(:,:)
  complex(kind=wp), allocatable :: Jz_ci(:,:), sub_mat(:,:), sub_vecs(:,:), new_vecs(:,:)
  real(kind=wp), allocatable :: sub_w(:)
  integer(kind=iwp) :: p, q, r, s, sig, tau, I_sp, t, u, g_start, g_end, dlen, a, b
  complex(kind=wp) :: csum, e_core_c

  call mma_allocate(D_core_ref, mk, mk, 2, 2, Label='kr_Dcr')
  call mma_allocate(F_core_ref, nsp, nsp, Label='kr_Fcr')
  call mma_allocate(h_sp, nsp, nsp, Label='kr_hsp')

  ! 1. Core density in reference {phi_p alpha, phi_p beta} basis (covers Frozen + Inactive = 1..ncore_sp)
  D_core_ref(:,:,:,:) = CZ
  do I_sp=1,ncore_sp
    do q=1,mk
      do p=1,mk
        do tau=1,2
          do sig=1,2
            D_core_ref(p, q, sig, tau) = D_core_ref(p, q, sig, tau) &
              + U_sp(2*(p-1)+sig, I_sp) * conjg(U_sp(2*(q-1)+tau, I_sp))
          end do
        end do
      end do
    end do
  end do

  ! Build F_core_ref = h2c_ref + J_core - K_core in reference spinor basis
  F_core_ref(:,:) = h2c_ref(:,:)
  if (ncore_sp > 0) then
    do q=1,mk
      do p=1,mk
        ! Coulomb J_pq = sum_{r,s} (pq|rs) * (D_{sr,aa} + D_{sr,bb})
        csum = CZ
        do s=1,mk
          do r=1,mk
            csum = csum + eri_mo(p, q, r, s) * (D_core_ref(s, r, 1, 1) + D_core_ref(s, r, 2, 2))
          end do
        end do
        F_core_ref(2*p-1, 2*q-1) = F_core_ref(2*p-1, 2*q-1) + csum
        F_core_ref(2*p,   2*q  ) = F_core_ref(2*p,   2*q  ) + csum

        ! Exchange -K_{p sig, q tau} = -sum_{r,s} (pr|sq) * D_{rs, sig tau}
        do tau=1,2
          do sig=1,2
            csum = CZ
            do s=1,mk
              do r=1,mk
                csum = csum + eri_mo(p, r, s, q) * D_core_ref(r, s, sig, tau)
              end do
            end do
            F_core_ref(2*(p-1)+sig, 2*(q-1)+tau) = F_core_ref(2*(p-1)+sig, 2*(q-1)+tau) - csum
          end do
        end do
      end do
    end do
  end if

  h_sp(:,:) = mm_kr(conjg(transpose(U_sp)), mm_kr(h2c_ref, U_sp))
  F_core_sp(:,:) = mm_kr(conjg(transpose(U_sp)), mm_kr(F_core_ref, U_sp))
  F_core_sp(:,:) = Half * (F_core_sp(:,:) + conjg(transpose(F_core_sp(:,:))))

  e_core_c = cmplx(PotNuc_in, Zero, kind=wp)
  do I_sp=1,ncore_sp
    e_core_c = e_core_c + Half * (h_sp(I_sp, I_sp) + F_core_sp(I_sp, I_sp))
  end do

  ! 2. Compute active-general 2e integrals (t X | v w) for t,v,w in 1..nact_sp, X in 1..nsp via BLAS
  call mma_allocate(eri_tXvw, nact_sp, nsp, nact_sp, nact_sp, Label='kr_tXvw')
  call mma_allocate(eri_act, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_eact')
  call compute_eri_tXvw_blas_kr(mk, nsp, nact_sp, act_off, .true., eri_mo, U_sp, eri_tXvw, eri_act)

  ! 3. Build and diagonalize GAS spinor CI Hamiltonian
  call build_gas_hci_kr(ndet, dets, nact_sp, nact_el, real(e_core_c, kind=wp), &
                        F_core_sp(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp), &
                        eri_act, H_ci_out)
  call zheev_wrap_kr(ndet, H_ci_out, root_ene, ci_vecs)

  ! Optional canonicalization of degenerate multiplets wrt J_z (L_z + |g_e| S_z)
  if (canonicalize_deg .and. (ndet > 1)) then
    call mma_allocate(Jz_sp, nsp, nsp, Label='kr_Jsp')
    call mma_allocate(Jz_act, nact_sp, nact_sp, Label='kr_Jac')
    Jz_sp(:,:) = mm_kr(conjg(transpose(U_sp)), mm_kr(Jz_ref, U_sp))
    Jz_act(:,:) = Jz_sp(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp)
    g_start = 1
    do while (g_start <= min(ndet, maxval(iRoot_idx(1:nRoots)) + 4_iwp))
      g_end = g_start
      do while (g_end < ndet)
        if (abs(root_ene(g_end + 1) - root_ene(g_start)) < 1.0e-10_wp) then
          g_end = g_end + 1
        else
          exit
        end if
      end do
      dlen = g_end - g_start + 1
      if (dlen > 1) then
        call mma_allocate(sub_mat, dlen, dlen, Label='kr_sbm')
        call mma_allocate(sub_vecs, dlen, dlen, Label='kr_sbv')
        call mma_allocate(new_vecs, ndet, dlen, Label='kr_nwv')
        call mma_allocate(sub_w, dlen, Label='kr_sbw')
        call mma_allocate(Jz_ci, nact_sp, nact_sp, Label='kr_Jci')
        do b=1,dlen
          do a=1,b
            call compute_active_1rdm_kr(ndet, dets, nact_sp, ci_vecs(:, g_start+a-1), ci_vecs(:, g_start+b-1), Jz_ci)
            csum = CZ
            do u=1,nact_sp
              do t=1,nact_sp
                csum = csum + Jz_act(t, u) * Jz_ci(t, u)
              end do
            end do
            sub_mat(a, b) = csum
            sub_mat(b, a) = conjg(csum)
          end do
        end do
        call zheev_wrap_kr(dlen, sub_mat, sub_w, sub_vecs)
        new_vecs(:,:) = mm_kr(ci_vecs(:, g_start:g_end), sub_vecs)
        ci_vecs(:, g_start:g_end) = new_vecs(:,:)
        call mma_deallocate(Jz_ci)
        call mma_deallocate(sub_w)
        call mma_deallocate(new_vecs)
        call mma_deallocate(sub_vecs)
        call mma_deallocate(sub_mat)
      end if
      g_start = g_end + 1
    end do
    call mma_deallocate(Jz_act)
    call mma_deallocate(Jz_sp)
  end if

  E_sa = Zero
  do a=1,nRoots
    E_sa = E_sa + weights(a) * root_ene(iRoot_idx(a))
  end do

  ! 4. Compute SA active 1-RDM, SA active 2-RDM, F_act_sp, F_tot_sp, and Generalized Fock W_sa
  call mma_allocate(gamma_sa, nact_sp, nact_sp, Label='kr_gsa')
  call mma_allocate(Gamma2_sa, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_G2s')
  call mma_allocate(new_vecs, ndet, nRoots, Label='kr_slv')
  do a=1,nRoots
    new_vecs(:, a) = ci_vecs(:, iRoot_idx(a))
  end do
  call compute_sa_active_2rdm_kr(ndet, dets, nact_sp, nRoots, weights, new_vecs, gamma_sa, Gamma2_sa)
  call mma_deallocate(new_vecs)

  call build_generalized_fock_kr(mk, nsp, ncore_sp, nact_sp, act_off, eri_mo, U_sp, &
                                 F_core_sp, eri_tXvw, gamma_sa, Gamma2_sa, F_tot_sp, W_sa)

  call mma_deallocate(Gamma2_sa)
  call mma_deallocate(gamma_sa)
  call mma_deallocate(eri_act)
  call mma_deallocate(eri_tXvw)
  call mma_deallocate(h_sp)
  call mma_deallocate(F_core_ref)
  call mma_deallocate(D_core_ref)
end subroutine evaluate_krgas_state_kr

subroutine build_generalized_fock_kr(mk, nsp, ncore_sp, nact_sp, act_off, eri_mo, U_sp, &
                                     F_core_sp, eri_tXvw, gamma_act, Gamma2_act, F_tot_sp, W_out)
  ! Builds W_out(X, Q) = sum_P h_{PX} gamma_{PQ} + sum_{P,R,S} (PX|RS) Gamma_{PQRS}
  integer(kind=iwp), intent(in) :: mk, nsp, ncore_sp, nact_sp, act_off
  real(kind=wp), intent(in) :: eri_mo(mk, mk, mk, mk)
  complex(kind=wp), intent(in) :: U_sp(nsp, nsp), F_core_sp(nsp, nsp), eri_tXvw(nact_sp, nsp, nact_sp, nact_sp)
  complex(kind=wp), intent(in) :: gamma_act(nact_sp, nact_sp), Gamma2_act(nact_sp, nact_sp, nact_sp, nact_sp)
  complex(kind=wp), intent(out) :: F_tot_sp(nsp, nsp), W_out(nsp, nsp)

  complex(kind=wp), allocatable :: D_act_ref(:,:,:,:), F_act_ref(:,:), F_act_sp(:,:)
  integer(kind=iwp) :: t, u, v, w, p, q, r, s, sig, tau, I_sp, X_sp
  complex(kind=wp) :: csum

  call mma_allocate(D_act_ref, mk, mk, 2, 2, Label='kr_Dar')
  call mma_allocate(F_act_ref, nsp, nsp, Label='kr_Far')
  call mma_allocate(F_act_sp, nsp, nsp, Label='kr_Fas')

  ! Note: in sum_{t,u} [(PX|tu) - (Pu|tX)] gamma_{tu}, since gamma_{tu} = <a^+_t a_u>:
  ! sum_{t,u} U^*_{r,t} U_{s,u} gamma_{tu} -> conjg(U)*U*gamma -> D_act(s, r) = sum_{t,u} U_{s,u} conjg(U_{r,t}) gamma_{tu}!
  D_act_ref(:,:,:,:) = CZ
  do u=1,nact_sp
    do t=1,nact_sp
      if (abs(gamma_act(t, u)) < 1.0e-18_wp) cycle
      do q=1,mk
        do p=1,mk
          do tau=1,2
            do sig=1,2
              D_act_ref(p, q, sig, tau) = D_act_ref(p, q, sig, tau) &
                + U_sp(2*(p-1)+sig, act_off+u) * conjg(U_sp(2*(q-1)+tau, act_off+t)) * gamma_act(t, u)
            end do
          end do
        end do
      end do
    end do
  end do

  F_act_ref(:,:) = CZ
  do q=1,mk
    do p=1,mk
      csum = CZ
      do s=1,mk
        do r=1,mk
          csum = csum + eri_mo(p, q, r, s) * (D_act_ref(s, r, 1, 1) + D_act_ref(s, r, 2, 2))
        end do
      end do
      F_act_ref(2*p-1, 2*q-1) = F_act_ref(2*p-1, 2*q-1) + csum
      F_act_ref(2*p,   2*q  ) = F_act_ref(2*p,   2*q  ) + csum

      do tau=1,2
        do sig=1,2
          csum = CZ
          do s=1,mk
            do r=1,mk
              csum = csum + eri_mo(p, r, s, q) * D_act_ref(r, s, sig, tau)
            end do
          end do
          F_act_ref(2*(p-1)+sig, 2*(q-1)+tau) = F_act_ref(2*(p-1)+sig, 2*(q-1)+tau) - csum
        end do
      end do
    end do
  end do

  F_act_sp(:,:) = mm_kr(conjg(transpose(U_sp)), mm_kr(F_act_ref, U_sp))
  F_tot_sp(:,:) = Half * ((F_core_sp(:,:) + F_act_sp(:,:)) + conjg(transpose(F_core_sp(:,:) + F_act_sp(:,:))))

  W_out(:,:) = CZ
  ! Core columns I_sp = 1..ncore_sp: W(X, I_sp) = F_tot_sp(I_sp, X)
  do I_sp=1,ncore_sp
    do X_sp=1,nsp
      W_out(X_sp, I_sp) = F_tot_sp(I_sp, X_sp)
    end do
  end do

  ! Active columns act_off + u (u = 1..nact_sp):
  ! W(X, act_off+u) = sum_t F_core_sp(act_off+t, X) * gamma_act(t, u) + sum_{t,v,w} eri_tXvw(t, X, v, w) * Gamma2_act(t, u, v, w)
  do u=1,nact_sp
    do X_sp=1,nsp
      csum = CZ
      do t=1,nact_sp
        csum = csum + F_core_sp(act_off+t, X_sp) * gamma_act(t, u)
      end do
      do w=1,nact_sp
        do v=1,nact_sp
          do t=1,nact_sp
            csum = csum + eri_tXvw(t, X_sp, v, w) * Gamma2_act(t, u, v, w)
          end do
        end do
      end do
      W_out(X_sp, act_off+u) = csum
    end do
  end do

  call mma_deallocate(F_act_sp)
  call mma_deallocate(F_act_ref)
  call mma_deallocate(D_act_ref)
end subroutine build_generalized_fock_kr

! ======================================================================
! Intra-subspace semi-canonical Fock diagonalizer (quaternion KR / unitary KU)
! ======================================================================

subroutine semicanonicalize_subspaces_kr(nsp, is_ku, nSub, sub_start_sp, sub_len_sp, F_tot_sp, U_sp, eps_sp)
  integer(kind=iwp), intent(in) :: nsp, nSub, sub_start_sp(nSub), sub_len_sp(nSub)
  logical(kind=iwp), intent(in) :: is_ku
  complex(kind=wp), intent(in) :: F_tot_sp(nsp, nsp)
  complex(kind=wp), intent(inout) :: U_sp(nsp, nsp)
  real(kind=wp), intent(out) :: eps_sp(nsp)

  integer(kind=iwp) :: isub, s0, slen, mpairs, p, q, cand
  complex(kind=wp), allocatable :: Fblk(:,:), Vblk(:,:), Unew(:,:), vc(:), vtr(:)
  real(kind=wp), allocatable :: wblk(:)
  real(kind=wp) :: nrm
  complex(kind=wp) :: ov

  eps_sp(:) = Zero
  do isub=1,nSub
    s0 = sub_start_sp(isub)
    slen = sub_len_sp(isub)
    if (slen <= 0) cycle
    call mma_allocate(Fblk, slen, slen, Label='kr_Fbk')
    call mma_allocate(Vblk, slen, slen, Label='kr_Vbk')
    call mma_allocate(Unew, nsp, slen, Label='kr_Unw')
    call mma_allocate(wblk, slen, Label='kr_wbk')
    Fblk(:,:) = F_tot_sp(s0:s0+slen-1, s0:s0+slen-1)
    call zheev_wrap_kr(slen, Fblk, wblk, Vblk)

    if (.not. is_ku) then
      ! Construct exact Kramers-paired eigenvectors in reference space: u_{2p} = T u_{2p-1}
      call mma_allocate(vc, nsp, Label='kr_vc')
      call mma_allocate(vtr, nsp, Label='kr_vtr')
      mpairs = slen / 2
      cand = 1
      do p=1,mpairs
        do while (cand <= slen)
          vc(:) = mm_kr(U_sp(:, s0:s0+slen-1), Vblk(:, cand))
          do q=1,2*(p-1)
            ov = dot_product(Unew(:, q), vc)
            vc(:) = vc(:) - ov * Unew(:, q)
          end do
          nrm = sqrt(real(dot_product(vc, vc), kind=wp))
          if (nrm > 1.0e-5_wp) then
            vc(:) = vc(:) / nrm
            call apply_time_rev_vec_kr(nsp, vc, vtr)
            Unew(:, 2*p - 1) = vc(:)
            Unew(:, 2*p)     = vtr(:)
            eps_sp(s0 + 2*p - 2) = wblk(cand)
            eps_sp(s0 + 2*p - 1) = wblk(cand)
            cand = cand + 1
            exit
          end if
          cand = cand + 1
        end do
      end do
      U_sp(:, s0:s0+slen-1) = Unew(:,:)
      call mma_deallocate(vtr)
      call mma_deallocate(vc)
    else
      Unew(:,:) = mm_kr(U_sp(:, s0:s0+slen-1), Vblk)
      U_sp(:, s0:s0+slen-1) = Unew(:,:)
      eps_sp(s0:s0+slen-1) = wblk(:)
    end if

    call mma_deallocate(wblk)
    call mma_deallocate(Unew)
    call mma_deallocate(Vblk)
    call mma_deallocate(Fblk)
  end do
end subroutine semicanonicalize_subspaces_kr

! ======================================================================
! Finite-difference Jacobian of the analytic gradient (central differences,
! symmetrized), M_cp(mu, nu) = d g_sa(mu) / d x(nu). Used only as a test
! check of the exact Hessian (MOLCAS_KRGAS_HESSCHECK), not by the optimizer.
! ======================================================================

subroutine build_cp_hessian_kr(mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets, nact_el, &
                               nRoots, iRoot_idx, weights, PotNuc_in, h2c_ref, eri_mo, Jz_ref, &
                               is_ku, nPairs, pair_pq, nRot, U_sp, M_cp, g_fd)
  integer(kind=iwp), intent(in) :: mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets(ndet), nact_el, nRoots
  integer(kind=iwp), intent(in) :: iRoot_idx(nRoots), nPairs, pair_pq(2, nPairs), nRot
  logical(kind=iwp), intent(in) :: is_ku
  real(kind=wp), intent(in) :: weights(nRoots), PotNuc_in, eri_mo(mk, mk, mk, mk)
  complex(kind=wp), intent(in) :: h2c_ref(nsp, nsp), Jz_ref(nsp, nsp), U_sp(nsp, nsp)
  real(kind=wp), intent(out) :: M_cp(nRot, nRot), g_fd(nRot) ! g_fd: central differences of the energy

  real(kind=wp), parameter :: eps_fd = 1.0e-6_wp
  complex(kind=wp), allocatable :: U_disp(:,:), ci_tmp(:,:), H_tmp(:,:), Fc_tmp(:,:), Ft_tmp(:,:), W_tmp(:,:)
  real(kind=wp), allocatable :: ene_tmp(:), gp(:), gm(:)
  real(kind=wp) :: esa_tmp, esa_plus
  integer(kind=iwp) :: nu

  M_cp(:,:) = Zero
  g_fd(:) = Zero
  if (nRot <= 0) return

  call mma_allocate(U_disp, nsp, nsp, Label='kr_Uds')
  call mma_allocate(ci_tmp, ndet, ndet, Label='kr_cit')
  call mma_allocate(H_tmp, ndet, ndet, Label='kr_Htm')
  call mma_allocate(Fc_tmp, nsp, nsp, Label='kr_Fct')
  call mma_allocate(Ft_tmp, nsp, nsp, Label='kr_Ftt')
  call mma_allocate(W_tmp, nsp, nsp, Label='kr_Wtm')
  call mma_allocate(ene_tmp, ndet, Label='kr_ent')
  call mma_allocate(gp, nRot, Label='kr_gp')
  call mma_allocate(gm, nRot, Label='kr_gm')

  do nu=1,nRot
    call apply_single_coord_rot_kr(nsp, is_ku, nPairs, pair_pq, nu,  eps_fd, U_sp, U_disp)
    call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets, nact_el, &
                                 nRoots, iRoot_idx, weights, PotNuc_in, h2c_ref, eri_mo, U_disp, .false., Jz_ref, &
                                 esa_tmp, ene_tmp, ci_tmp, H_tmp, Fc_tmp, Ft_tmp, W_tmp)
    call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_tmp, gp)
    esa_plus = esa_tmp

    call apply_single_coord_rot_kr(nsp, is_ku, nPairs, pair_pq, nu, -eps_fd, U_sp, U_disp)
    call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets, nact_el, &
                                 nRoots, iRoot_idx, weights, PotNuc_in, h2c_ref, eri_mo, U_disp, .false., Jz_ref, &
                                 esa_tmp, ene_tmp, ci_tmp, H_tmp, Fc_tmp, Ft_tmp, W_tmp)
    call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_tmp, gm)

    M_cp(:, nu) = (gp(:) - gm(:)) / (Two * eps_fd)
    g_fd(nu) = (esa_plus - esa_tmp) / (Two * eps_fd)
  end do

  ! Symmetrize exact Conservative Hessian d^2 E_SA / (dx_mu dx_nu)
  M_cp(:,:) = Half * (M_cp(:,:) + transpose(M_cp(:,:)))

  call mma_deallocate(gm)
  call mma_deallocate(gp)
  call mma_deallocate(ene_tmp)
  call mma_deallocate(W_tmp)
  call mma_deallocate(Ft_tmp)
  call mma_deallocate(Fc_tmp)
  call mma_deallocate(H_tmp)
  call mma_deallocate(ci_tmp)
  call mma_deallocate(U_disp)
end subroutine build_cp_hessian_kr


#ifdef _AIM_WFX_
! ======================================================================
! Native Spinor AIM-WFX-3.0 / PGA-WFX-2.0 Stream Writer
! ======================================================================

subroutine write_krgas_wfx_stream(lu, title_str, rel_ham_str, is_ku, nNuc, atnums, charges, coords, &
                                  nPrim_wfx, prim_cnt, prim_typ, prim_exp, mk, C_prim, &
                                  no_cnt, C_prim_no, no_occ, no_ene, nElec, nAlpha, nBeta, net_chg, &
                                  mult1, E1, virial1, efield, bfield, efg, &
                                  nfro_p, nish_p, ngas, gas_pairs, cum_min, cum_max, nact_p, nsec_p, nact_el, &
                                  nsp, space_lbl, eps_sp, sa_occ_sp, U_sp, &
                                  nRoots, weights, root_ene, st_label, &
                                  D_scal_ci, D_scal_rlx, D_sz_ci, &
                                  has_act_2rdm, act_idx_1based, p2_act_flat, &
                                  D_sp_ci, D_sp_rlx, TDM_sp, &
                                  dip_unrlx, dip_rlx, dip_tr, ang_tr, spin_tr, zeeman_tr)
  integer(kind=iwp), intent(in) :: lu, nNuc, atnums(nNuc), nPrim_wfx, prim_cnt(nPrim_wfx), prim_typ(nPrim_wfx)
  integer(kind=iwp), intent(in) :: mk, no_cnt, nElec, nAlpha, nBeta, mult1
  integer(kind=iwp), intent(in) :: nfro_p, nish_p, ngas, gas_pairs(ngas), cum_min(ngas), cum_max(ngas), nact_p, nsec_p, nact_el
  integer(kind=iwp), intent(in) :: nsp, nRoots, act_idx_1based(*)
  logical(kind=iwp), intent(in) :: is_ku, has_act_2rdm
  character(len=*), intent(in) :: title_str, rel_ham_str
  character(len=8), intent(in) :: space_lbl(nsp)
  character(len=16), intent(in) :: st_label(nRoots)
  real(kind=wp), intent(in) :: charges(nNuc), coords(3, nNuc), prim_exp(nPrim_wfx)
  real(kind=wp), intent(in) :: C_prim(nPrim_wfx, mk), C_prim_no(nPrim_wfx, no_cnt), no_occ(no_cnt), no_ene(no_cnt)
  real(kind=wp), intent(in) :: net_chg, E1, virial1, efield(3), bfield(3), efg(6)
  real(kind=wp), intent(in) :: eps_sp(nsp), sa_occ_sp(nsp), weights(nRoots), root_ene(nRoots), p2_act_flat(*)
  complex(kind=wp), intent(in) :: U_sp(nsp, nsp)
  real(kind=wp), intent(in) :: D_scal_ci(mk, mk, nRoots), D_scal_rlx(mk, mk, nRoots), D_sz_ci(mk, mk, nRoots)
  complex(kind=wp), intent(in) :: D_sp_ci(nsp, nsp, nRoots), D_sp_rlx(nsp, nsp, nRoots), TDM_sp(nsp, nsp, nRoots, nRoots)
  real(kind=wp), intent(in) :: dip_unrlx(3, nRoots), dip_rlx(3, nRoots)
  complex(kind=wp), intent(in) :: dip_tr(3, nRoots, nRoots), ang_tr(3, nRoots, nRoots)
  complex(kind=wp), intent(in) :: spin_tr(3, nRoots, nRoots), zeeman_tr(3, nRoots, nRoots)

  integer(kind=iwp) :: i, j, k, p, q, znum, pair_idx, partner_idx
  real(kind=wp) :: q0, q1, q2, q3, fnrm, v3(3)
  real(kind=wp), allocatable :: rowbuf(:), spbuf_r(:), spbuf_i(:), Qprim(:,:)
  character(len=16) :: nname

  call mma_allocate(rowbuf, mk*mk, Label='kr_wrb')
  call mma_allocate(spbuf_r, nsp*nsp, Label='kr_sbr')
  call mma_allocate(spbuf_i, nsp*nsp, Label='kr_sbi')
  call mma_allocate(Qprim, nPrim_wfx, 4, Label='kr_Qpr')

  write(lu,'(A)') '<Title>'
  if (len_trim(title_str) > 0) then
    write(lu,'(1X,A)') trim(title_str)
  else
    write(lu,'(A)') ' OpenMolcas 2c Quaternion KR/KU-SA-GASSCF Spinor Wavefunction (PGA-WFX-2.0)'
  end if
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
  if (is_ku) then
    write(lu,'(A)') ' 2c-KU-SA-GASSCF (OpenMolcas)'
  else
    write(lu,'(A)') ' 2c-KR-SA-GASSCF (OpenMolcas)'
  end if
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
  write(lu,'(A)') ' FieldSignConvention: H_int = -mu.E + 1/2 B.(L + g_e S)'
  write(lu,'(A)') '</Field Sign Convention>'

  call aim_potential_write(lu,nNuc,atnums,charges,coords)

  write(lu,'(A)') '<Extended MO Count>'
  write(lu,'(1X,I0)') mk
  write(lu,'(A)') '</Extended MO Count>'

  write(lu,'(A)') '<Extended MO Primitive Coefficients>'
  do p=1,mk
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
  write(lu,'(1X,I0)') nRoots
  do i=1,nRoots
    ! mult_2Splus1 = 0 denotes 2-component relativistic Kramers spinor eigenstate
    write(lu,'(1X,I4,2X,I4,2X,I4,2X,ES23.15E3,2X,ES23.15E3,2X,A)') &
      i, 0_iwp, 1_iwp, weights(i), root_ene(i), trim(st_label(i))
  end do
  write(lu,'(A)') '</State Ensemble Metadata>'

  ! Scalar projected 1-RDMs (exact real charge density D_scal_ci & D_scal_rlx on Extended MOs)
  write(lu,'(A)') '<State Specific 1-RDMs>'
  do i=1,nRoots
    write(lu,'(A)') '<RDM Block>'
    write(lu,'(1X,I0,2X,A)') i, 'CI_UNRELAXED'
    k = 0
    do p=1,mk
      do q=1,mk
        k = k + 1
        rowbuf(k) = D_scal_ci(p, q, i)
      end do
    end do
    write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,mk*mk)
    write(lu,'(A)') '</RDM Block>'

    write(lu,'(A)') '<RDM Block>'
    write(lu,'(1X,I0,2X,A)') i, 'ZVEC_RELAXED'
    k = 0
    do p=1,mk
      do q=1,mk
        k = k + 1
        rowbuf(k) = D_scal_rlx(p, q, i)
      end do
    end do
    write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,mk*mk)
    write(lu,'(A)') '</RDM Block>'

    if (maxval(abs(D_sz_ci(:,:,i))) > 1.0e-12_wp) then
      write(lu,'(A)') '<RDM Block>'
      write(lu,'(1X,I0,2X,A)') i, 'SPIN_DENSITY'
      k = 0
      do p=1,mk
        do q=1,mk
          k = k + 1
          rowbuf(k) = D_sz_ci(p, q, i)
        end do
      end do
      write(lu,'(5(1X,ES23.15E3))') (rowbuf(k), k=1,mk*mk)
      write(lu,'(A)') '</RDM Block>'
    end if
  end do
  write(lu,'(A)') '</State Specific 1-RDMs>'

  if (has_act_2rdm .and. (nact_p > 0)) then
    write(lu,'(A)') '<Active 2-RDMs>'
    write(lu,'(1X,I0)') nact_p
    write(lu,'(10(1X,I6))') (act_idx_1based(k), k=1,nact_p)
    write(lu,'(A)') '<2RDM Block>'
    write(lu,'(1X,I0)') 1_iwp
    write(lu,'(5(1X,ES23.15E3))') (p2_act_flat(k), k=1,nact_p*nact_p*nact_p*nact_p)
    write(lu,'(A)') '</2RDM Block>'
    write(lu,'(A)') '</Active 2-RDMs>'
  end if

  write(lu,'(A)') '<State Interaction Matrix Elements>'
  do i=1,nRoots
    v3(:) = dip_unrlx(:, i)
    fnrm = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)
    write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, i, 'DIPLEN', v3(1), v3(2), v3(3), fnrm
    v3(:) = dip_rlx(:, i)
    fnrm = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)
    write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, i, 'DIPLEN_RLX', v3(1), v3(2), v3(3), fnrm
    do j=i,nRoots
      if (j > i) then
        fnrm = sqrt(abs(dip_tr(1,i,j))**2 + abs(dip_tr(2,i,j))**2 + abs(dip_tr(3,i,j))**2)
        if (fnrm > 1.0e-14_wp) then
          write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'DIPLEN', &
            real(dip_tr(1,i,j), kind=wp), real(dip_tr(2,i,j), kind=wp), real(dip_tr(3,i,j), kind=wp), fnrm
        end if
      end if
      fnrm = sqrt(abs(ang_tr(1,i,j))**2 + abs(ang_tr(2,i,j))**2 + abs(ang_tr(3,i,j))**2)
      if (fnrm > 1.0e-14_wp) then
        write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'ANGMOM', &
          real(ang_tr(1,i,j), kind=wp), real(ang_tr(2,i,j), kind=wp), real(ang_tr(3,i,j), kind=wp), fnrm
      end if
      fnrm = sqrt(abs(spin_tr(1,i,j))**2 + abs(spin_tr(2,i,j))**2 + abs(spin_tr(3,i,j))**2)
      if (fnrm > 1.0e-14_wp) then
        write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'SPIN_S', &
          real(spin_tr(1,i,j), kind=wp), real(spin_tr(2,i,j), kind=wp), real(spin_tr(3,i,j), kind=wp), fnrm
      end if
      fnrm = sqrt(abs(zeeman_tr(1,i,j))**2 + abs(zeeman_tr(2,i,j))**2 + abs(zeeman_tr(3,i,j))**2)
      if (fnrm > 1.0e-14_wp) then
        write(lu,'(1X,I4,2X,I4,2X,A12,4(2X,ES23.15E3))') i, j, 'ZEEMAN_1E', &
          real(zeeman_tr(1,i,j), kind=wp), real(zeeman_tr(2,i,j), kind=wp), real(zeeman_tr(3,i,j), kind=wp), fnrm
      end if
    end do
  end do
  write(lu,'(A)') '</State Interaction Matrix Elements>'

  ! ==================== LOSSLESS 2C KRAMERS SPINOR BLOCKS ====================
  write(lu,'(A)') '<Relativistic 4c and X2C Spinor Blocks>'
  write(lu,'(A)') '<Relativistic Hamiltonian>'
  write(lu,'(1X,A,2X,F15.9)') trim(rel_ham_str), C_LIGHT_CODATA
  write(lu,'(A)') '</Relativistic Hamiltonian>'

  write(lu,'(A)') '<Kramers Symmetry Mode>'
  if (is_ku) then
    write(lu,'(A)') ' KU'
  else
    write(lu,'(A)') ' KR'
  end if
  write(lu,'(A)') '</Kramers Symmetry Mode>'

  write(lu,'(A)') '<GAS Subspace Specification>'
  write(lu,'(6(1X,I6))') nfro_p, nish_p, ngas, nact_p, nsec_p, nact_el
  do i=1,ngas
    write(lu,'(5(1X,I6))') i, gas_pairs(i), 2*gas_pairs(i), cum_min(i), cum_max(i)
  end do
  write(lu,'(A)') '</GAS Subspace Specification>'

  write(lu,'(A)') '<Small Component Primitive Count>'
  write(lu,'(A)') ' 0'
  write(lu,'(A)') '</Small Component Primitive Count>'

  write(lu,'(A)') '<Kramers Spinor Count>'
  write(lu,'(1X,I0)') nsp
  write(lu,'(A)') '</Kramers Spinor Count>'

  write(lu,'(A)') '<Quaternion Kramers Spinor Basis>'
  do p=1,nsp
    pair_idx = (p + 1) / 2
    if (mod(p, 2_iwp) == 1) then
      partner_idx = p + 1
    else
      partner_idx = p - 1
    end if
    write(lu,'(A)') '<Spinor>'
    write(lu,'(1X,I4,2X,I4,2X,I4,2X,A8,2(2X,ES23.15E3))') &
      p, pair_idx, partner_idx, trim(space_lbl(p)), eps_sp(p), sa_occ_sp(p)
    write(lu,'(A)') '<MO Quaternion Q0 Q1 Q2 Q3>'
    do q=1,mk
      q0 = real(U_sp(2*q - 1, p), kind=wp)
      q1 = aimag(U_sp(2*q - 1, p))
      q2 = real(U_sp(2*q,     p), kind=wp)
      q3 = aimag(U_sp(2*q,     p))
      write(lu,'(4(1X,ES23.15E3))') q0, q1, q2, q3
    end do
    write(lu,'(A)') '</MO Quaternion Q0 Q1 Q2 Q3>'
    write(lu,'(A)') '</Spinor>'
  end do
  write(lu,'(A)') '</Quaternion Kramers Spinor Basis>'

  ! Also emit primitive-unfolded <Kramers Pair Spinor Count> + <Kramers Spinor Quaternion Coefficients>
  ! matching DIRAC 2c/4c Quaternion4cRKB convention (psi_{p,a} = Q0 + i Q1, psi_{p,b} = Q2 + i Q3)
  write(lu,'(A)') '<Kramers Pair Spinor Count>'
  write(lu,'(1X,I0)') mk
  write(lu,'(A)') '</Kramers Pair Spinor Count>'
  write(lu,'(A)') '<Kramers Spinor Quaternion Coefficients>'
  do p=1,mk
    Qprim(:,:) = Zero
    do q=1,mk
      q0 = real(U_sp(2*q - 1, 2*p - 1), kind=wp)
      q1 = aimag(U_sp(2*q - 1, 2*p - 1))
      q2 = real(U_sp(2*q,     2*p - 1), kind=wp)
      q3 = aimag(U_sp(2*q,     2*p - 1))
      Qprim(:, 1) = Qprim(:, 1) + C_prim(:, q) * q0
      Qprim(:, 2) = Qprim(:, 2) + C_prim(:, q) * q1
      Qprim(:, 3) = Qprim(:, 3) + C_prim(:, q) * q2
      Qprim(:, 4) = Qprim(:, 4) + C_prim(:, q) * q3
    end do
    write(lu,'(A)') '<Kramers Pair>'
    write(lu,'(1X,I4,2(2X,ES23.15E3),2X,I4)') &
      p, Half*(eps_sp(2*p-1) + eps_sp(2*p)), sa_occ_sp(2*p-1) + sa_occ_sp(2*p), 0_iwp
    write(lu,'(A)') '<Large Quaternion Q0 Q1 Q2 Q3>'
    do k=1,nPrim_wfx
      write(lu,'(4(1X,ES23.15E3))') Qprim(k,1), Qprim(k,2), Qprim(k,3), Qprim(k,4)
    end do
    write(lu,'(A)') '</Large Quaternion Q0 Q1 Q2 Q3>'
    write(lu,'(A)') '</Kramers Pair>'
  end do
  write(lu,'(A)') '</Kramers Spinor Quaternion Coefficients>'

  write(lu,'(A)') '<Kramers State Specific Spinor 1-RDMs>'
  do i=1,nRoots
    write(lu,'(A)') '<Spinor RDM Block>'
    write(lu,'(1X,I0,2X,A,2X,I0)') i, 'CI_UNRELAXED', nsp
    k = 0
    do p=1,nsp
      do q=1,nsp
        k = k + 1
        spbuf_r(k) = real(D_sp_ci(p, q, i), kind=wp)
        spbuf_i(k) = aimag(D_sp_ci(p, q, i))
      end do
    end do
    write(lu,'(A)') '<Real Part>'
    write(lu,'(5(1X,ES23.15E3))') (spbuf_r(k), k=1,nsp*nsp)
    write(lu,'(A)') '</Real Part>'
    write(lu,'(A)') '<Imag Part>'
    write(lu,'(5(1X,ES23.15E3))') (spbuf_i(k), k=1,nsp*nsp)
    write(lu,'(A)') '</Imag Part>'
    write(lu,'(A)') '</Spinor RDM Block>'

    write(lu,'(A)') '<Spinor RDM Block>'
    write(lu,'(1X,I0,2X,A,2X,I0)') i, 'ZVEC_RELAXED', nsp
    k = 0
    do p=1,nsp
      do q=1,nsp
        k = k + 1
        spbuf_r(k) = real(D_sp_rlx(p, q, i), kind=wp)
        spbuf_i(k) = aimag(D_sp_rlx(p, q, i))
      end do
    end do
    write(lu,'(A)') '<Real Part>'
    write(lu,'(5(1X,ES23.15E3))') (spbuf_r(k), k=1,nsp*nsp)
    write(lu,'(A)') '</Real Part>'
    write(lu,'(A)') '<Imag Part>'
    write(lu,'(5(1X,ES23.15E3))') (spbuf_i(k), k=1,nsp*nsp)
    write(lu,'(A)') '</Imag Part>'
    write(lu,'(A)') '</Spinor RDM Block>'
  end do
  write(lu,'(A)') '</Kramers State Specific Spinor 1-RDMs>'

  write(lu,'(A)') '<Kramers Transition Spinor 1-RDMs>'
  do i=1,nRoots
    do j=i+1,nRoots
      fnrm = Zero
      k = 0
      do p=1,nsp
        do q=1,nsp
          k = k + 1
          spbuf_r(k) = real(TDM_sp(p, q, i, j), kind=wp)
          spbuf_i(k) = aimag(TDM_sp(p, q, i, j))
          fnrm = fnrm + spbuf_r(k)**2 + spbuf_i(k)**2
        end do
      end do
      if (sqrt(fnrm) > 1.0e-14_wp) then
        write(lu,'(A)') '<Spinor TDM Block>'
        write(lu,'(1X,I0,2X,I0,2X,I0)') i, j, nsp
        write(lu,'(A)') '<Real Part>'
        write(lu,'(5(1X,ES23.15E3))') (spbuf_r(k), k=1,nsp*nsp)
        write(lu,'(A)') '</Real Part>'
        write(lu,'(A)') '<Imag Part>'
        write(lu,'(5(1X,ES23.15E3))') (spbuf_i(k), k=1,nsp*nsp)
        write(lu,'(A)') '</Imag Part>'
        write(lu,'(A)') '</Spinor TDM Block>'
      end if
    end do
  end do
  write(lu,'(A)') '</Kramers Transition Spinor 1-RDMs>'
  write(lu,'(A)') '</Relativistic 4c and X2C Spinor Blocks>'
  write(lu,'(A)') '<End of WFX File>'

  call mma_deallocate(Qprim)
  call mma_deallocate(spbuf_i)
  call mma_deallocate(spbuf_r)
  call mma_deallocate(rowbuf)
end subroutine write_krgas_wfx_stream
#endif

! ======================================================================
! Main Driver: Run_KR_SAGASSCF
! ======================================================================

subroutine Run_KR_SAGASSCF(LuIn, DSCF, DoCholesky, iReturn)
  integer(kind=iwp), intent(in) :: LuIn
  logical(kind=iwp), intent(in) :: DSCF, DoCholesky
  integer(kind=iwp), intent(out) :: iReturn

  integer(kind=iwp), parameter :: MAX_GAS = 8, LBFGS_M = 12
  integer(kind=iwp) :: nSym_l, nBas_l(8), nbast, nbast1, nbast2, mk, nsp
  integer(kind=iwp) :: nFro_s(8), nIsh_s(8), nDel_s(8), nRs1_s(8), nRs2_s(8), nRs3_s(8)
  integer(kind=iwp) :: ngssh_s(MAX_GAS, 8), igsoccx_s(MAX_GAS, 2), gas_pairs(MAX_GAS), cum_min(MAX_GAS), cum_max(MAX_GAS)
  integer(kind=iwp) :: gas_end_sp(MAX_GAS), nfro_p, nish_p, nact_p, nsec_p, ncore_sp, nact_sp, act_off
  integer(kind=iwp) :: ngas, nact_el, nhole1, nelec3, nRoots, lRoots, iAll, iRlxRoot, maxIterOrb, maxIterCI
  integer(kind=iwp) :: nAlter, alt_pairs(3, 64), igas_cvs, nDet, nPairs, nRot, nSub, sub_start_sp(12), sub_len_sp(12)
  integer(kind=iwp) :: istatus, i, j, k, l, p, q, r, s, isym, igas, ioff1, ioff2, iRc, iOpt, iCmpOne, iSyLbl
  integer(kind=iwp) :: mCentr, nNuc, nPrim_rad, max_cart_prim, nPrim_wfx, cid, ibas, ltag, mtag, lang, mpl, lyz
  integer(kind=iwp) :: lx, ly, lz, tcode, key_match, kp, a, b, iter_orb, hist_len, hist_idx, m_used, idx_h, ls_step
  integer(kind=iwp) :: rank_cp, no_cnt, nElec_tot, nAlpha_wfx, nBeta_wfx, mult_wfx, nEF
#ifdef _AIM_WFX_
  integer(kind=iwp) :: lu_wfx, lu_ext, iostat_wfx
  logical(kind=iwp) :: is_error_wfx
#endif
#ifdef _HDF5_
  integer(kind=iwp) :: h5id, dset_id
#endif

  logical(kind=iwp) :: is_ku, do_gass, do_ci_only, do_wfx, do_aim, cspf, found, has_amfi_1e, has_ang_1e, ls_ok
  ! Orbital optimization: iterations done, convergence; CIROot seen (WEIGhts must follow it)
  integer(kind=iwp) :: n_lbfgs, n_nr
  logical(kind=iwp) :: orb_conv, seen_ciro
  ! Second-order phase (trust-region Newton with the exact Hessian), state following, stability
  integer(kind=iwp), parameter :: MAX_TR = 100
  integer(kind=iwp) :: n_rej, n_flip, i_round, n_neg, n_red, n_used_tr
  logical(kind=iwp) :: do_opt, need_hess, hess_cur, eval_cur, flip, red_sp(0:MAX_GAS+2, 0:MAX_GAS+2)
  real(kind=wp) :: tr_rad, pred, rho_tr, lam_tr, e_noise, chk_err, deg_cpl, hmin_final, e_plus, e_minus, hmin_r
  real(kind=wp) :: dum_r(1,1)
  complex(kind=wp) :: dum_c(1,1,1)
  logical(kind=iwp) :: newton_try, prof_even
  ! Time reversal and spin analysis of the final state (kr_final_analysis_kr): parts of the averaged density
  ! (kr_density_parts), its <S>, and <S^2> of every averaged root
  real(kind=wp) :: ana_sa(4), ana_spin(3)
  real(kind=wp), allocatable :: root_s2(:)
  integer(kind=iwp) :: red_cnt(0:MAX_GAS+2, 0:MAX_GAS+2)
  integer(kind=iwp), allocatable :: occ_gas(:,:)
  real(kind=wp), allocatable :: hev(:), Vh(:,:), s_tr(:), g_mod(:)
  complex(kind=wp), allocatable :: ci_sel(:,:)
  character(len=180) :: Line, so_line, title_str
  character(len=512) :: env_val, ext_wfx_path
  character(len=32) :: so_mode, rel_ham_str
  character(len=8) :: cmd4, Label1
  real(kind=wp) :: thrE, thrRot, thrGrad, so_scale, bfield(3), efield(3), efg(6), g_elec
  real(kind=wp) :: pwr, pro_ab, sum_ab, ncon, crad, wang, weight, f1, f2, err_ovlp, err_mo_ov, err_oneham
  real(kind=wp) :: E_sa, E_prev, E_trial, dE_orb, gmax_orb, gnorm_orb, ys, yy, step_len, dg0
  real(kind=wp) :: e_rise ! largest rise of E_SA between accepted steps without state following
  real(kind=wp) :: smin_cp, smax_cp, rcond_cp, tr_err, krm_err, T1_kin, virial1, net_chg, tot_nuc_chg
  real(kind=wp) :: P_sph(28, -6:6, 0:6), exps_sh(256), cffs_sh(256), srad_sh(256, 256), tmp_ints(3)
  integer(kind=iwp) :: idx_sh(256)

  integer(kind=iwp), allocatable :: iRoot_idx(:), space_id_p(:), pair_pq(:,:), det_bits(:)
  integer(kind=iwp), allocatable :: atnums(:), bf_ids(:,:), prim_ids(:,:), qm_map(:), prim_cnt(:), prim_typ(:)
  logical(kind=iwp), allocatable :: prim_done(:)
  character(len=8), allocatable :: space_lbl(:)
  character(len=16), allocatable :: st_label(:)
  real(kind=wp), allocatable :: weights(:), charges(:), coords(:,:), sm(:,:), prims(:,:), prim_norm(:), prim_exp(:)
  real(kind=wp), allocatable :: T_prim_desym(:,:), cmo_raw(:), C_so(:,:), C_desym(:,:), C_prim(:,:)
  real(kind=wp), allocatable :: buf1(:), S_so(:,:), h1_so(:,:), dip_so(:,:,:), dip_nuc(:), amfi_so(:,:,:), ang_so(:,:,:)
  real(kind=wp), allocatable :: S_mo(:,:), h1_mo(:,:), dip_mo(:,:,:), amfi_mo(:,:,:), L_mo(:,:,:), bp1e_mo(:,:,:), so_use_mo(:,:,:)
  real(kind=wp), allocatable :: S_prim(:,:), Tkin_prim(:,:), Vne_prim(:,:), L_prim(:,:,:), bp1e_prim(:,:,:)
  real(kind=wp), allocatable :: S_pchk(:,:), Tkin_mo(:,:), Vne_mo(:,:), eri_so(:,:,:,:), eri_mo(:,:,:,:)
  real(kind=wp), allocatable :: root_ene(:), root_ene_trial(:), eps_sp(:), sa_occ_sp(:)
  real(kind=wp), allocatable :: g_sa(:), g_prev(:), g_trial(:), d_dir(:), q_lbfgs(:), alpha_lbfgs(:)
  real(kind=wp), allocatable :: s_hist(:,:), y_hist(:,:), rho_hist(:), diag_h0(:)
  real(kind=wp), allocatable :: M_cp(:,:), dx_nr(:,:), g_roots(:,:), z_roots(:,:)
  real(kind=wp), allocatable :: D_scal_ci(:,:,:), D_scal_rlx(:,:,:), D_sz_ci(:,:,:)
  real(kind=wp), allocatable :: U_no(:,:), no_occ(:), no_ene(:), C_prim_no(:,:), dip_unrlx(:,:), dip_rlx(:,:)

  complex(kind=wp), allocatable :: h2c_ref(:,:), dip_ref(:,:,:), L_ref(:,:,:), S_spin_ref(:,:,:), Jz_ref(:,:)
  complex(kind=wp), allocatable :: U_sp(:,:), U_trial(:,:), kappa_mat(:,:), expK(:,:)
  complex(kind=wp), allocatable :: ci_vecs(:,:), ci_trial(:,:), H_ci(:,:), dH_ci(:,:)
  complex(kind=wp), allocatable :: F_core_sp(:,:), F_tot_sp(:,:), W_sa(:,:), W_root(:,:)
  complex(kind=wp), allocatable :: eri_tXvw(:,:,:,:)
  complex(kind=wp), allocatable :: gamma_act_r(:,:,:), Gamma2_r(:,:,:,:), gamma_sa_full(:,:), D_sp_ci(:,:,:), D_sp_rlx(:,:,:)
  complex(kind=wp), allocatable :: TDM_sp(:,:,:,:), cbar_j(:), dgamma_ci(:,:), dgamma_orb(:,:)
  complex(kind=wp), allocatable :: dip_sp(:,:,:), L_sp(:,:,:), S_spin_sp(:,:,:)
  complex(kind=wp), allocatable :: dip_tr(:,:,:), ang_tr(:,:,:), spin_tr(:,:,:), zeeman_tr(:,:,:)

  integer(kind=iwp), external :: IsFreeUnit
#include "warnings.h"

  if (.false.) write(u6,*) DSCF
  iReturn = _RC_ALL_IS_WELL_

  nSym_l = NSYM
  nBas_l(1:nSym_l) = NBAS(1:nSym_l)
  nbast = sum(nBas_l(1:nSym_l))
  nbast1 = 0
  nbast2 = 0
  do isym=1,nSym_l
    nbast1 = nbast1 + nTri_Elem(nBas_l(isym))
    nbast2 = nbast2 + nBas_l(isym)**2
  end do

  ! Defaults
  title_str = ''
  nFro_s(:) = 0
  nIsh_s(:) = 0
  nDel_s(:) = 0
  nRs1_s(:) = 0
  nRs2_s(:) = 0
  nRs3_s(:) = 0
  ngssh_s(:,:) = 0
  igsoccx_s(:,:) = 0
  ngas = 0
  do_gass = .false.
  nact_el = 0
  nhole1 = 0
  nelec3 = 0
  nRoots = 1
  lRoots = 1
  iAll = 1
  iRlxRoot = 1
  maxIterOrb = 120
  maxIterCI = 200
  thrE = 1.0e-11_wp
  thrRot = 1.0e-9_wp
  thrGrad = 1.0e-8_wp
  is_ku = .false.
  do_ci_only = .false.
  ! The WFX file is written on request: KRWFx, or MOLCAS_WFX_FILE (see below)
  do_wfx = .false.
  do_aim = .false.
  n_lbfgs = 0
  e_rise = Zero
  n_nr = 0
  orb_conv = .true.
  seen_ciro = .false.
  so_mode = 'AUTO'
  so_scale = One
  bfield(:) = Zero
  g_elec = abs(gElectron)
  nAlter = 0
  igas_cvs = 0

  call mma_allocate(iRoot_idx, 256, Label='kr_irti')
  call mma_allocate(weights, 256, Label='kr_wgts')
  iRoot_idx(:) = 0
  weights(:) = Zero
  iRoot_idx(1) = 1
  weights(1) = One

  ! Parse LuIn (CleanInput). Every read is checked: malformed keyword data, the
  ! keyword KRTH (not implemented) and RASSCF keywords that this parser does not
  ! read stop the module with _RC_INPUT_ERROR_ (kr_input_error) instead of being
  ! ignored. A list-directed read with too few values would otherwise consume the
  ! next keyword line without notice.
  rewind(LuIn)
  do
    read(LuIn, '(A)', iostat=istatus) Line
    if (istatus /= 0) exit
    Line = adjustl(Line)
    if ((len_trim(Line) == 0) .or. (Line(1:1) == '*') .or. (Line(1:1) == '!')) cycle
    cmd4 = Line(1:4)
    call UpCase(cmd4)
    select case (cmd4)
      case ('END ')
        exit
      case ('&RAS','KRGA','KRRA')
        continue
      case ('TITL')
        read(LuIn, '(A)', iostat=istatus) title_str
        if (istatus /= 0) call kr_input_error('TITLe', 'the title line is missing')
      case ('FROZ')
        read(LuIn, *, iostat=istatus) (nFro_s(isym), isym=1,nSym_l)
        if (istatus /= 0) call kr_input_error('FROZen', 'expected one integer per irreducible representation')
      case ('INAC')
        read(LuIn, *, iostat=istatus) (nIsh_s(isym), isym=1,nSym_l)
        if (istatus /= 0) call kr_input_error('INACtive', 'expected one integer per irreducible representation')
      case ('DELE')
        read(LuIn, *, iostat=istatus) (nDel_s(isym), isym=1,nSym_l)
        if (istatus /= 0) call kr_input_error('DELEted', 'expected one integer per irreducible representation')
      case ('RAS1')
        read(LuIn, *, iostat=istatus) (nRs1_s(isym), isym=1,nSym_l)
        if (istatus /= 0) call kr_input_error('RAS1', 'expected one integer per irreducible representation')
      case ('RAS2')
        read(LuIn, *, iostat=istatus) (nRs2_s(isym), isym=1,nSym_l)
        if (istatus /= 0) call kr_input_error('RAS2', 'expected one integer per irreducible representation')
      case ('RAS3')
        read(LuIn, *, iostat=istatus) (nRs3_s(isym), isym=1,nSym_l)
        if (istatus /= 0) call kr_input_error('RAS3', 'expected one integer per irreducible representation')
      case ('NACT')
        read(LuIn, '(A)', iostat=istatus) so_line
        if (istatus /= 0) call kr_input_error('NACTel', 'the line with the number of active electrons is missing')
        tmp_ints(:) = 0
        read(so_line, *, iostat=istatus) tmp_ints(1), tmp_ints(2), tmp_ints(3)
        if (istatus /= 0) then
          read(so_line, *, iostat=istatus) tmp_ints(1)
          tmp_ints(2) = 0
          tmp_ints(3) = 0
        end if
        if (istatus /= 0) call kr_input_error('NACTel', 'expected the number of active electrons')
        nact_el = int(tmp_ints(1), kind=iwp)
        nhole1  = int(tmp_ints(2), kind=iwp)
        nelec3  = int(tmp_ints(3), kind=iwp)
      case ('GASS')
        do_gass = .true.
        read(LuIn, *, iostat=istatus) ngas
        if (istatus /= 0) call kr_input_error('GASScf', 'expected the number of GAS spaces')
        if ((ngas < 1) .or. (ngas > MAX_GAS)) then
          write(u6,*) 'KR-SA-GASSCF: NGAS must be in 1..8, got', ngas
          call Abend()
        end if
        do igas=1,ngas
          read(LuIn, *, iostat=istatus) (ngssh_s(igas, isym), isym=1,nSym_l)
          if (istatus /= 0) call kr_input_error('GASScf', 'expected the orbitals of each GAS space, one integer per irrep')
          read(LuIn, *, iostat=istatus) igsoccx_s(igas, 1), igsoccx_s(igas, 2)
          if (istatus /= 0) call kr_input_error('GASScf', 'expected the cumulative minimum and maximum number of electrons')
        end do
      case ('CIRO')
        read(LuIn, '(A)', iostat=istatus) so_line
        if (istatus /= 0) call kr_input_error('CIROot', 'the line with the number of roots is missing')
        iAll = 0
        read(so_line, *, iostat=istatus) nRoots, lRoots, iAll
        if (istatus /= 0) then
          read(so_line, *, iostat=istatus) nRoots, lRoots
          iAll = 0
        end if
        if (istatus /= 0) call kr_input_error('CIROot', 'expected the number of roots and the CI dimension')
        if ((nRoots < 1) .or. (nRoots > size(iRoot_idx))) &
          call kr_input_error('CIROot', 'the number of roots must be between 1 and 256')
        seen_ciro = .true.
        if (iAll == 1) then
          do i=1,nRoots
            iRoot_idx(i) = i
            weights(i) = One / real(nRoots, kind=wp)
          end do
        else
          read(LuIn, *, iostat=istatus) (iRoot_idx(i), i=1,nRoots)
          if (istatus /= 0) call kr_input_error('CIROot', 'expected one root number per root')
          if (nRoots == 1) then
            weights(1) = One
          else
            read(LuIn, *, iostat=istatus) (weights(i), i=1,nRoots)
            if (istatus /= 0) call kr_input_error('CIROot', 'expected one weight per root')
            if (any(weights(1:nRoots) < Zero) .or. (sum(weights(1:nRoots)) <= Zero)) &
              call kr_input_error('CIROot', 'the weights must not be negative, and their sum must be positive')
            weights(1:nRoots) = weights(1:nRoots) / max(sum(weights(1:nRoots)), 1.0e-30_wp)
          end if
        end if
      case ('WEIG')
        ! The weights belong to the roots of CIROot, which would overwrite them
        if (.not. seen_ciro) call kr_input_error('WEIGhts', 'WEIGhts must come after CIROot')
        read(LuIn, *, iostat=istatus) (weights(i), i=1,nRoots)
        if (istatus /= 0) call kr_input_error('WEIGhts', 'expected one weight per root of CIROot')
        if (any(weights(1:nRoots) < Zero) .or. (sum(weights(1:nRoots)) <= Zero)) &
          call kr_input_error('WEIGhts', 'the weights must not be negative, and their sum must be positive')
        weights(1:nRoots) = weights(1:nRoots) / max(sum(weights(1:nRoots)), 1.0e-30_wp)
      case ('RLXR')
        read(LuIn, *, iostat=istatus) iRlxRoot
        if (istatus /= 0) call kr_input_error('RLXRoot', 'expected the number of a root')
      case ('CION')
        do_ci_only = .true.
      case ('ITER')
        read(LuIn, *, iostat=istatus) maxIterOrb, maxIterCI
        if (istatus /= 0) call kr_input_error('ITERations', 'expected two integers (maximum orbital and CI iterations)')
      case ('THRS')
        read(LuIn, *, iostat=istatus) thrE, thrRot, thrGrad
        if (istatus /= 0) &
          call kr_input_error('THRS', 'expected three thresholds (only the last one, for the orbital gradient, is used)')
      case ('ALTE')
        read(LuIn, *, iostat=istatus) nAlter
        if (istatus /= 0) call kr_input_error('ALTEr', 'expected the number of orbital pairs')
        if ((nAlter < 0) .or. (nAlter > size(alt_pairs, 2))) &
          call kr_input_error('ALTEr', 'the number of orbital pairs must be between 0 and 64')
        do i=1,nAlter
          read(LuIn, *, iostat=istatus) alt_pairs(1,i), alt_pairs(2,i), alt_pairs(3,i)
          if (istatus /= 0) call kr_input_error('ALTEr', 'expected one line per pair: irrep and two orbital numbers')
          isym = alt_pairs(1,i)
          if ((isym < 1) .or. (isym > nSym_l)) call kr_input_error('ALTEr', 'irrep number out of range')
          if ((min(alt_pairs(2,i), alt_pairs(3,i)) < 1) .or. (max(alt_pairs(2,i), alt_pairs(3,i)) > nBas_l(isym))) &
            call kr_input_error('ALTEr', 'orbital number out of range for its irrep')
        end do
      case ('KRKU')
        is_ku = .true.
      case ('KRSO')
        read(LuIn, '(A)', iostat=istatus) so_line
        if (istatus /= 0) call kr_input_error('KRSO', 'the line with the spin-orbit operator is missing')
        so_line = adjustl(so_line)
        call UpCase(so_line)
        so_mode = 'AMFI'
        so_scale = One
        if (index(so_line, 'NONE') > 0 .or. index(so_line, 'ZERO') > 0 .or. index(so_line, 'OFF') > 0) then
          so_mode = 'NONE'
          so_scale = Zero
        else if (index(so_line, 'BP1E') > 0 .or. index(so_line, 'BREI') > 0) then
          so_mode = 'BP1E'
        else if (index(so_line, 'AMFI') > 0) then
          so_mode = 'AMFI'
        else
          call kr_input_error('KRSO', 'unknown spin-orbit operator "'//trim(so_line)//'"; use AMFI, BP1E or NONE')
        end if
      case ('KRBF')
        read(LuIn, '(A)', iostat=istatus) so_line
        if (istatus /= 0) call kr_input_error('KRBField', 'the line with the magnetic field is missing')
        read(so_line, *, iostat=istatus) bfield(1), bfield(2), bfield(3), g_elec
        if (istatus /= 0) then
          read(so_line, *, iostat=istatus) bfield(1), bfield(2), bfield(3)
          g_elec = abs(gElectron)
        end if
        if (istatus /= 0) call kr_input_error('KRBField', 'expected Bx, By and Bz (au), optionally followed by the g factor')
      case ('KRWF')
        do_wfx = .true.
      case ('KRAI')
        do_aim = .true.
      case ('KRCV')
        read(LuIn, *, iostat=istatus) igas_cvs
        if (istatus /= 0) call kr_input_error('KRCVs', 'expected the number of core GAS spaces (an integer)')
      case ('KRTH')
        ! Reserved in input_ras.F90, but nothing is implemented for it
        call kr_input_error('KRTH', 'this keyword is not implemented')
      case default
        if (any(CMD(:) == cmd4(1:4))) then
          ! A RASSCF keyword that has no effect in a KR-SA-GASSCF calculation
          write(u6,'(1X,A)') 'The KR-SA-GASSCF input accepts only TITLe, FROZen, INACtive, DELEted, RAS1, RAS2, RAS3, NACTel,'
          write(u6,'(1X,A)') 'GASScf, CIROot, WEIGhts, RLXRoot, CIONly, ITERations, THRS, ALTEr, KRGAsscf, KRRAsscf,'
          write(u6,'(1X,A)') 'KRKUnrestricted, KRSO, KRBField, KRWFx, KRAIm and KRCVs.'
          call kr_input_error(trim(cmd4), 'this RASSCF keyword is not available in a KR-SA-GASSCF calculation')
        else
          ! Neither a keyword nor data read by one (as ChkIfKey does in RASSCF)
          call WarningMessage(1, 'KR-SA-GASSCF: input line not recognized and ignored: '//trim(Line(1:60)))
        end if
    end select
  end do

  ! MOLCAS_WFX_FILE also requests the WFX file (as it does for WFXExport in RASSI)
  ext_wfx_path = ''
  call get_environment_variable('MOLCAS_WFX_FILE', ext_wfx_path)
  if (len_trim(ext_wfx_path) > 0) do_wfx = .true.
  env_val = ''
  call get_environment_variable('MOLCAS_AIM', env_val)
  call UpCase(env_val)
  if ((trim(env_val) == '1') .or. (trim(env_val) == 'ON') .or. &
      (trim(env_val) == 'YES') .or. (trim(env_val) == 'TRUE')) do_aim = .true.

  ! The orbitals of every irreducible representation must fit its basis functions. Without this check
  ! an irrep with too many orbitals (for instance an input that lists the irreps in another order than
  ! SEWARD, or one that puts an orbital in an irrep without basis functions) gave zero orbitals in the
  ! active space and wrote the orbitals of the next irreps past the end of the orbital matrix: the
  ! energies were then wrong without any message.
  do isym=1,nSym_l
    if (do_gass) then
      j = sum(ngssh_s(1:ngas, isym))
      l = minval(ngssh_s(1:ngas, isym))
    else
      j = nRs1_s(isym) + nRs2_s(isym) + nRs3_s(isym)
      l = min(nRs1_s(isym), nRs2_s(isym), nRs3_s(isym))
    end if
    if (min(nFro_s(isym), nIsh_s(isym), nDel_s(isym), l) < 0) then
      write(so_line, '(A,I0)') 'a negative number of orbitals was given for irrep ', isym
      call kr_input_error('FROZen/INACtive/DELEted/RAS/GASScf', so_line)
    end if
    k = nFro_s(isym) + nIsh_s(isym) + j + nDel_s(isym)
    if (k > nBas_l(isym)) then
      write(u6,'(1X,A,8(1X,I0))') 'Basis functions per irrep (in the order of the symmetry species printed by SEWARD):', &
        nBas_l(1:nSym_l)
      write(so_line, '(A,I0,A,I0,A,I0,A)') 'irrep ', isym, ' has ', nBas_l(isym), &
        ' basis functions, but its frozen, inactive, active and deleted orbitals add up to ', k, &
        ' (check the order of the irreps)'
      call kr_input_error('INACtive/RAS/GASScf', so_line)
    end if
  end do

  ! Build GAS subspace specification (subsuming CAS [N_GAS=1] and RAS [N_GAS=3])
  nfro_p = sum(nFro_s(1:nSym_l))
  nish_p = sum(nIsh_s(1:nSym_l))
  if (do_gass) then
    do igas=1,ngas
      gas_pairs(igas) = sum(ngssh_s(igas, 1:nSym_l))
      cum_min(igas) = igsoccx_s(igas, 1)
      cum_max(igas) = igsoccx_s(igas, 2)
    end do
    if (nact_el <= 0) nact_el = cum_max(ngas)
  else
    i = sum(nRs1_s(1:nSym_l))
    j = sum(nRs2_s(1:nSym_l))
    k = sum(nRs3_s(1:nSym_l))
    if ((i > 0) .or. (k > 0)) then
      ngas = 0
      if (i > 0) then
        ngas = ngas + 1
        gas_pairs(ngas) = i
        cum_min(ngas) = max(0_iwp, 2*i - nhole1)
        cum_max(ngas) = min(nact_el, 2*i)
      end if
      if (j > 0) then
        ngas = ngas + 1
        gas_pairs(ngas) = j
        cum_min(ngas) = max(0_iwp, nact_el - nelec3)
        cum_max(ngas) = min(nact_el, 2*(i + j))
      end if
      if (k > 0) then
        ! RAS3 holds at most nelec3 electrons: the spaces before it hold at least the rest, with or without RAS2
        if (ngas > 0) then
          cum_min(ngas) = max(cum_min(ngas), nact_el - nelec3)
        else if (nelec3 < nact_el) then
          call kr_input_error('NACTel', 'RAS3 is the only active space, so it cannot be limited to fewer than the active electrons')
        end if
        ngas = ngas + 1
        gas_pairs(ngas) = k
        cum_min(ngas) = nact_el
        cum_max(ngas) = nact_el
      end if
    else
      ngas = 1
      gas_pairs(1) = j
      cum_min(1) = nact_el
      cum_max(1) = nact_el
    end if
  end if

  ! KRCVs n separates GAS 1..n from GAS n+1..ngas, so n >= ngas would exclude nothing
  if ((igas_cvs < 0) .or. ((igas_cvs > 0) .and. (igas_cvs >= ngas))) then
    write(so_line, '(A,I0,A,I0,A)') 'KRCVs ', igas_cvs, ' must be between 0 and ', ngas - 1, &
      ' (the number of GAS spaces minus one)'
    call kr_input_error('KRCVs', so_line)
  end if

  nact_p = sum(gas_pairs(1:ngas))
  mk = nbast - sum(nDel_s(1:nSym_l))
  nsec_p = mk - nfro_p - nish_p - nact_p
  if (nsec_p < 0) then
    write(u6,*) 'KR-SA-GASSCF: Fro + Ish + Act exceeds total MOs!', nfro_p, nish_p, nact_p, mk
    call Abend()
  end if
  nsp = 2 * mk
  ncore_sp = 2 * (nfro_p + nish_p)
  nact_sp = 2 * nact_p
  act_off = ncore_sp

  gas_end_sp(1) = 2 * gas_pairs(1)
  do igas=2,ngas
    gas_end_sp(igas) = gas_end_sp(igas - 1) + 2 * gas_pairs(igas)
  end do

  ! Enumerate cumulative-occupation GAS spinor determinants
  nDet = 0
  idx_sh(1) = 0
  call enum_gas_dets_rec(1_iwp, nact_sp, nact_el, ngas, gas_end_sp(1:ngas), cum_min(1:ngas), cum_max(1:ngas), &
                         1_iwp, 0_iwp, 0_iwp, 1_iwp, nDet, idx_sh)
  if (nDet <= 0) then
    write(u6,*) 'KR-SA-GASSCF: Zero GAS spinor determinants for NACTEL =', nact_el
    call Abend()
  end if
  if (nRoots > nDet) then
    write(u6,*) 'KR-SA-GASSCF: Reducing nRoots from', nRoots, 'to nDet =', nDet
    nRoots = nDet
    do i=1,nRoots
      iRoot_idx(i) = i
    end do
    weights(1:nRoots) = One / real(nRoots, kind=wp)
  end if
  ! A root that does not exist, or an RLXRoot outside the selected roots, is an
  ! input error (it was silently replaced or clamped before)
  do i=1,nRoots
    if ((iRoot_idx(i) < 1) .or. (iRoot_idx(i) > nDet)) then
      write(so_line, '(A,I0,A,I0,A)') 'root ', iRoot_idx(i), ' does not exist: the CI space has ', nDet, ' determinants'
      call kr_input_error('CIROot', so_line)
    end if
  end do
  if ((iRlxRoot < 1) .or. (iRlxRoot > nRoots)) then
    write(so_line, '(A,I0,A,I0,A)') 'RLXRoot ', iRlxRoot, ' is not between 1 and the number of roots (', nRoots, ')'
    call kr_input_error('RLXRoot', so_line)
  end if

  call mma_allocate(det_bits, nDet, Label='kr_dets')
  k = 0
  call enum_gas_dets_rec(1_iwp, nact_sp, nact_el, ngas, gas_end_sp(1:ngas), cum_min(1:ngas), cum_max(1:ngas), &
                         1_iwp, 0_iwp, 0_iwp, 2_iwp, k, det_bits)
  ! Sort det_bits(1:nDet) into strictly ascending integer order for O(log nDet) binary search
  do i=2,nDet
    p = det_bits(i)
    j = i - 1
    do while (j >= 1)
      if (det_bits(j) <= p) exit
      det_bits(j + 1) = det_bits(j)
      j = j - 1
    end do
    det_bits(j + 1) = p
  end do

  ! Redundant rotations. Rotations between two orbital spaces leave the averaged energy unchanged when
  ! the CI space is closed under the excitations between them: two GAS spaces whose cumulative
  ! constraints make the boundary between them irrelevant (an electron can always move between them),
  ! a GAS space that is always full (against the inactive orbitals) or always empty (against the
  ! secondary ones). Their gradient and Hessian vanish identically; they are not optimized. Space ids:
  ! 0 frozen, 1 inactive, 1+g GAS g, 2+ngas secondary.
  ! With KRCVs (excluded non-redundant rotations) they are kept: there they still change which spinors
  ! the excluded rotations would connect, and leaving them out would change the constrained problem.
  red_sp(:,:) = .false.
  red_cnt(:,:) = 0
  if (igas_cvs == 0) then
    call mma_allocate(occ_gas, ngas, nDet, Label='kr_ocg')
    do i=1,nDet
      do igas=1,ngas
        k = 0
        j = 0
        if (igas > 1) j = gas_end_sp(igas-1)
        do p=j+1,gas_end_sp(igas)
          if (btest(det_bits(i), p - 1)) k = k + 1
        end do
        occ_gas(igas, i) = k
      end do
    end do
    do a=1,ngas
      do b=a+1,ngas
        red_sp(1+a, 1+b) = kr_occ_move_closed(ngas, gas_pairs(1:ngas), cum_min(1:ngas), cum_max(1:ngas), nDet, occ_gas, a, b) &
                     .and. kr_occ_move_closed(ngas, gas_pairs(1:ngas), cum_min(1:ngas), cum_max(1:ngas), nDet, occ_gas, b, a)
      end do
      red_sp(1, 1+a) = all(occ_gas(a, 1:nDet) == 2*gas_pairs(a))
      red_sp(1+a, 2+ngas) = all(occ_gas(a, 1:nDet) == 0)
    end do
    call mma_deallocate(occ_gas)
  end if

  ! Assign Kramers pair subspace IDs and non-redundant rotation pairs
  call mma_allocate(space_id_p, mk, Label='kr_spid')
  call mma_allocate(space_lbl, nsp, Label='kr_splb')
  p = 0
  do i=1,nfro_p
    p = p + 1
    space_id_p(p) = 0
    space_lbl(2*p-1) = 'FRO'
    space_lbl(2*p)   = 'FRO'
  end do
  do i=1,nish_p
    p = p + 1
    space_id_p(p) = 1
    space_lbl(2*p-1) = 'ISH'
    space_lbl(2*p)   = 'ISH'
  end do
  do igas=1,ngas
    do i=1,gas_pairs(igas)
      p = p + 1
      space_id_p(p) = 1 + igas
      write(space_lbl(2*p-1), '(A,I0)') 'GAS', igas
      write(space_lbl(2*p),   '(A,I0)') 'GAS', igas
    end do
  end do
  do i=1,nsec_p
    p = p + 1
    space_id_p(p) = 2 + ngas
    space_lbl(2*p-1) = 'SEC'
    space_lbl(2*p)   = 'SEC'
  end do

  ! Subspace intervals for semi-canonical Fock block diagonalization
  nSub = 0
  if (nfro_p > 0) then
    nSub = nSub + 1
    sub_start_sp(nSub) = 1
    sub_len_sp(nSub) = 2 * nfro_p
  end if
  if (nish_p > 0) then
    nSub = nSub + 1
    sub_start_sp(nSub) = 2*nfro_p + 1
    sub_len_sp(nSub) = 2 * nish_p
  end if
  k = 2*(nfro_p + nish_p)
  do igas=1,ngas
    if (gas_pairs(igas) > 0) then
      nSub = nSub + 1
      sub_start_sp(nSub) = k + 1
      sub_len_sp(nSub) = 2 * gas_pairs(igas)
      k = k + 2 * gas_pairs(igas)
    end if
  end do
  if (nsec_p > 0) then
    nSub = nSub + 1
    sub_start_sp(nSub) = k + 1
    sub_len_sp(nSub) = 2 * nsec_p
  end if

  nPairs = 0
  n_red = 0
  do p=1,mk
    if (space_id_p(p) < 1) cycle
    do q=p+1,mk
      if (space_id_p(p) < space_id_p(q)) then
        if ((igas_cvs > 0) .and. (space_id_p(p) >= 2) .and. (space_id_p(p) <= 1 + igas_cvs) .and. &
            (space_id_p(q) > 1 + igas_cvs) .and. (space_id_p(q) <= 1 + ngas)) cycle
        if (red_sp(space_id_p(p), space_id_p(q))) then
          n_red = n_red + 1
          red_cnt(space_id_p(p), space_id_p(q)) = red_cnt(space_id_p(p), space_id_p(q)) + 1
          cycle
        end if
        nPairs = nPairs + 1
      end if
    end do
  end do
  call mma_allocate(pair_pq, 2, max(1_iwp, nPairs), Label='kr_ppq')
  k = 0
  do p=1,mk
    if (space_id_p(p) < 1) cycle
    do q=p+1,mk
      if (space_id_p(p) < space_id_p(q)) then
        if ((igas_cvs > 0) .and. (space_id_p(p) >= 2) .and. (space_id_p(p) <= 1 + igas_cvs) .and. &
            (space_id_p(q) > 1 + igas_cvs) .and. (space_id_p(q) <= 1 + ngas)) cycle
        if (red_sp(space_id_p(p), space_id_p(q))) cycle
        k = k + 1
        pair_pq(1, k) = p
        pair_pq(2, k) = q
      end if
    end do
  end do
  if (is_ku) then
    nRot = 8 * nPairs
  else
    nRot = 4 * nPairs
  end if

  ! ====================================================================
  ! Unfold Cartesian primitives & load 1e / 2e integrals + starting MOs
  ! ====================================================================
  call Get_iScalar('LP_nCenter', mCentr)
  if (nSym_l > 1) then
    nNuc = mCentr
    call mma_allocate(atnums, nNuc, Label='kr_atn')
    call mma_allocate(charges, nNuc, Label='kr_chg')
    call mma_allocate(coords, 3, nNuc, Label='kr_crd')
    call mma_allocate(bf_ids, 4, nbast, Label='kr_bfid')
    call mma_allocate(sm, nbast, nbast, Label='kr_sm')
    call Get_iArray('LP_A', atnums, nNuc)
    call Get_dArray('LP_Q', charges, nNuc)
    call Get_dArray('LP_Coor', coords, 3*nNuc)
    call Get_iArray('Desym Basis IDs', bf_ids, 4*nbast)
    call Get_dArray('SM', sm, nbast*nbast)
  else
    call Get_iScalar('Unique centers', nNuc)
    call mma_allocate(atnums, nNuc, Label='kr_atn')
    call mma_allocate(charges, nNuc, Label='kr_chg')
    call mma_allocate(coords, 3, nNuc, Label='kr_crd')
    call mma_allocate(bf_ids, 4, nbast, Label='kr_bfid')
    call mma_allocate(sm, nbast, nbast, Label='kr_sm')
    call Get_iArray('Un_cen Charge', atnums, nNuc)
    call Get_dArray('Un_cen Effective Charge', charges, nNuc)
    call Get_dArray('Un_cen Coordinates', coords, 3*nNuc)
    call Get_iArray('Basis IDs', bf_ids, 4*nbast)
    sm(:,:) = Zero
    do i=1,nbast
      sm(i,i) = One
    end do
  end if

  call Get_iScalar('nPrim', nPrim_rad)
  call mma_allocate(prim_ids, 3, nPrim_rad, Label='kr_pid')
  call mma_allocate(prims, 2, nPrim_rad, Label='kr_prm')
  call mma_allocate(prim_norm, nPrim_rad, Label='kr_pnrm')
  call Get_iArray('primitive ids', prim_ids, 3*nPrim_rad)
  call Get_dArray('primitives', prims, 2*nPrim_rad)

  call mma_allocate(qm_map, mCentr, Label='kr_qmm')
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

  call mma_allocate(prim_done, nPrim_rad, Label='kr_pdn')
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
    call build_real_spherical_kr(l, cspf, P_sph(:,:,l))
  end do

  max_cart_prim = 28 * nPrim_rad
  call mma_allocate(prim_cnt, max_cart_prim, Label='kr_pcnt')
  call mma_allocate(prim_typ, max_cart_prim, Label='kr_ptyp')
  call mma_allocate(prim_exp, max_cart_prim, Label='kr_pexp')
  call mma_allocate(T_prim_desym, max_cart_prim, nbast, Label='kr_Tpd')
  T_prim_desym(:,:) = Zero
  nPrim_wfx = 0

  do i=1,nbast
    cid = bf_ids(1,i)
    ibas = bf_ids(2,i)
    ltag = bf_ids(3,i)
    mtag = bf_ids(4,i)
    lang = abs(ltag)
    if (lang > 6) then
      write(u6,*) 'Run_KR_SAGASSCF: angular momentum > i (l > 6) not supported in Keith WFX Types 1..84'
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

  ! Read ONEINT matrices: Overlap, OneHam, Dipole, AngMom, AMFI
  call mma_allocate(buf1, nbast*nbast + 8, Label='kr_buf1')
  call mma_allocate(S_so, nbast, nbast, Label='kr_Sso')
  call mma_allocate(h1_so, nbast, nbast, Label='kr_h1so')
  call mma_allocate(dip_so, nbast, nbast, 3, Label='kr_dso')
  call mma_allocate(dip_nuc, 3, Label='kr_dnuc')
  call mma_allocate(amfi_so, nbast, nbast, 3, Label='kr_amso')
  call mma_allocate(ang_so, nbast, nbast, 3, Label='kr_anso')

  iRc = -1
  iOpt = ibset(0, sNoOri)
  iCmpOne = 1
  iSyLbl = 1
  Label1 = 'Mltpl  0'
  call RdOne(iRc, iOpt, Label1, iCmpOne, buf1, iSyLbl)
  if (iRc /= 0) then
    write(u6,*) 'KR-SA-GASSCF: cannot read the overlap matrix (Mltpl  0) from ONEINT, iRc =', iRc
    call Abend()
  end if
  tot_nuc_chg = buf1(nbast1 + 4)
  call unpack_oneint_kr(buf1, .false., iSyLbl, nSym_l, nBas_l, nbast, S_so)

  iRc = -1
  iOpt = ibset(ibset(0, sNoOri), sNoNuc)
  iCmpOne = 1
  iSyLbl = 1
  Label1 = 'OneHam  '
  call RdOne(iRc, iOpt, Label1, iCmpOne, buf1, iSyLbl)
  if (iRc /= 0) then
    write(u6,*) 'KR-SA-GASSCF: cannot read the one-electron Hamiltonian (OneHam) from ONEINT, iRc =', iRc
    call Abend()
  end if
  call unpack_oneint_kr(buf1, .false., iSyLbl, nSym_l, nBas_l, nbast, h1_so)

  dip_so(:,:,:) = Zero
  dip_nuc(:) = Zero
  do iCmpOne=1,3
    dip_nuc(iCmpOne) = sum(charges(1:nNuc) * coords(iCmpOne, 1:nNuc))
    iRc = -1
    iOpt = ibset(ibset(0, sNoOri), sNoNuc)
    iSyLbl = 255
    Label1 = 'Mltpl  1'
    call RdOne(iRc, iOpt, Label1, iCmpOne, buf1, iSyLbl)
    if (iRc == 0) then
      call unpack_oneint_kr(buf1, .false., iSyLbl, nSym_l, nBas_l, nbast, dip_so(:,:,iCmpOne))
      ! Electronic dipole operator is -r
      dip_so(:,:,iCmpOne) = -dip_so(:,:,iCmpOne)
    else
      ! Without them every dipole moment printed and exported would be nuclear only
      write(u6,*) 'KR-SA-GASSCF: cannot read the dipole integrals (Mltpl  1, component', iCmpOne, ') from ONEINT, iRc =', iRc
      call Abend()
    end if
  end do

  has_ang_1e = .false.
  ang_so(:,:,:) = Zero
  do iCmpOne=1,3
    iRc = -1
    iOpt = ibset(ibset(0, sNoOri), sNoNuc)
    iSyLbl = 255
    Label1 = 'AngMom  '
    call RdOne(iRc, iOpt, Label1, iCmpOne, buf1, iSyLbl)
    if (iRc == 0) then
      has_ang_1e = .true.
      call unpack_oneint_kr(buf1, .true., iSyLbl, nSym_l, nBas_l, nbast, ang_so(:,:,iCmpOne))
    end if
  end do

  has_amfi_1e = .false.
  amfi_so(:,:,:) = Zero
  do iCmpOne=1,3
    iRc = -1
    iOpt = ibset(ibset(0, sNoOri), sNoNuc)
    iSyLbl = 255
    Label1 = 'AMFI    '
    call RdOne(iRc, iOpt, Label1, iCmpOne, buf1, iSyLbl)
    if (iRc == 0) then
      has_amfi_1e = .true.
      call unpack_oneint_kr(buf1, .true., iSyLbl, nSym_l, nBas_l, nbast, amfi_so(:,:,iCmpOne))
    end if
  end do
  call mma_deallocate(buf1)

  if (so_mode == 'AUTO') then
    if (has_amfi_1e) then
      so_mode = 'AMFI'
    else
      so_mode = 'NONE'
      so_scale = Zero
    end if
  else if ((so_mode == 'AMFI') .and. (.not. has_amfi_1e)) then
    write(u6,*) 'KR-SA-GASSCF: KRSO=AMFI requested, but AMFI not found on ONEINT; falling back to BP1E!'
    so_mode = 'BP1E'
  end if

  ! Load starting spatial MOs from RunFile ('RASSCF orbitals', 'SCF orbitals', 'Guessorb') or OneHam
  call mma_allocate(cmo_raw, nbast2, Label='kr_cmor')
  call mma_allocate(C_so, nbast, mk, Label='kr_Cso')
  cmo_raw(:) = Zero
  call Qpg_dArray('RASSCF orbitals', found, k)
  if (found .and. (k >= nbast2)) then
    call Get_dArray('RASSCF orbitals', cmo_raw, nbast2)
  else
    call Qpg_dArray('SCF orbitals', found, k)
    if (found .and. (k >= nbast2)) then
      call Get_dArray('SCF orbitals', cmo_raw, nbast2)
    else
      call Qpg_dArray('Guessorb', found, k)
      if (found .and. (k >= nbast2)) then
        call Get_dArray('Guessorb', cmo_raw, nbast2)
      else
        ! Core guess via generalized eigenproblem in NoSym / block
        cmo_raw(:) = Zero
      end if
    end if
  end if

  ! Unpack symmetry-blocked starting orbitals into [Frozen | Inactive | GAS_1..N_GAS | Secondary]
  C_so(:,:) = Zero
  if (maxval(abs(cmo_raw)) > 1.0e-12_wp) then
    ! Apply any ALTER swaps within symmetry blocks before unpacking
    do i=1,nAlter
      isym = alt_pairs(1,i)
      a = alt_pairs(2,i)
      b = alt_pairs(3,i)
      ioff2 = 0
      do j=1,isym-1
        ioff2 = ioff2 + nBas_l(j)**2
      end do
      k = nBas_l(isym)
      do p=1,k
        f1 = cmo_raw(ioff2 + (a-1)*k + p)
        cmo_raw(ioff2 + (a-1)*k + p) = cmo_raw(ioff2 + (b-1)*k + p)
        cmo_raw(ioff2 + (b-1)*k + p) = f1
      end do
    end do

    ! Order columns by subspace across irreps: Fro, Ish, GAS_1..ngas, Sec
    col_fill: block
      integer(kind=iwp) :: cur_irrep_orb(8), col_out, nb_s, idx_in
      cur_irrep_orb(:) = 0
      col_out = 0
      ! Frozen
      do isym=1,nSym_l
        ioff1 = sum(nBas_l(1:isym-1))
        ioff2 = 0
        do j=1,isym-1
          ioff2 = ioff2 + nBas_l(j)**2
        end do
        nb_s = nBas_l(isym)
        do i=1,nFro_s(isym)
          cur_irrep_orb(isym) = cur_irrep_orb(isym) + 1
          col_out = col_out + 1
          idx_in = cur_irrep_orb(isym)
          C_so(ioff1+1:ioff1+nb_s, col_out) = cmo_raw(ioff2+(idx_in-1)*nb_s+1 : ioff2+idx_in*nb_s)
        end do
      end do
      ! Inactive
      do isym=1,nSym_l
        ioff1 = sum(nBas_l(1:isym-1))
        ioff2 = 0
        do j=1,isym-1
          ioff2 = ioff2 + nBas_l(j)**2
        end do
        nb_s = nBas_l(isym)
        do i=1,nIsh_s(isym)
          cur_irrep_orb(isym) = cur_irrep_orb(isym) + 1
          col_out = col_out + 1
          idx_in = cur_irrep_orb(isym)
          C_so(ioff1+1:ioff1+nb_s, col_out) = cmo_raw(ioff2+(idx_in-1)*nb_s+1 : ioff2+idx_in*nb_s)
        end do
      end do
      ! Active GAS_1 .. GAS_ngas
      if (do_gass) then
        do igas=1,ngas
          do isym=1,nSym_l
            ioff1 = sum(nBas_l(1:isym-1))
            ioff2 = 0
            do j=1,isym-1
              ioff2 = ioff2 + nBas_l(j)**2
            end do
            nb_s = nBas_l(isym)
            do i=1,ngssh_s(igas, isym)
              cur_irrep_orb(isym) = cur_irrep_orb(isym) + 1
              col_out = col_out + 1
              idx_in = cur_irrep_orb(isym)
              C_so(ioff1+1:ioff1+nb_s, col_out) = cmo_raw(ioff2+(idx_in-1)*nb_s+1 : ioff2+idx_in*nb_s)
            end do
          end do
        end do
      else
        do isym=1,nSym_l
          ioff1 = sum(nBas_l(1:isym-1))
          ioff2 = 0
          do j=1,isym-1
            ioff2 = ioff2 + nBas_l(j)**2
          end do
          nb_s = nBas_l(isym)
          do i=1,nRs1_s(isym)+nRs2_s(isym)+nRs3_s(isym)
            cur_irrep_orb(isym) = cur_irrep_orb(isym) + 1
            col_out = col_out + 1
            idx_in = cur_irrep_orb(isym)
            C_so(ioff1+1:ioff1+nb_s, col_out) = cmo_raw(ioff2+(idx_in-1)*nb_s+1 : ioff2+idx_in*nb_s)
          end do
        end do
      end if
      ! Secondary
      do isym=1,nSym_l
        ioff1 = sum(nBas_l(1:isym-1))
        ioff2 = 0
        do j=1,isym-1
          ioff2 = ioff2 + nBas_l(j)**2
        end do
        nb_s = nBas_l(isym)
        do while (cur_irrep_orb(isym) < nb_s - nDel_s(isym))
          cur_irrep_orb(isym) = cur_irrep_orb(isym) + 1
          col_out = col_out + 1
          idx_in = cur_irrep_orb(isym)
          C_so(ioff1+1:ioff1+nb_s, col_out) = cmo_raw(ioff2+(idx_in-1)*nb_s+1 : ioff2+idx_in*nb_s)
        end do
      end do
      ! Every orbital is assigned exactly once (the counts per irrep were checked against the basis)
      if (col_out /= mk) then
        write(u6,'(1X,A,I0,A,I0)') 'KR-SA-GASSCF: internal error, starting orbitals assigned: ', col_out, ' of ', mk
        call Abend()
      end if
    end block col_fill
  else
    ! Lowdin S^{-1/2} core guess
    write(u6,'(1X,A)') 'KR-SA-GASSCF: no starting orbitals (RASSCF, SCF or GUESSORB) on the RUNFILE;'
    write(u6,'(1X,A)') 'the orbitals of the one-electron Hamiltonian in the Lowdin basis are used instead.'
    if (nAlter > 0) call kr_input_error('ALTEr', 'there are no starting orbitals on the RUNFILE to permute')
    lowdin_blk: block
      real(kind=wp), allocatable :: sv(:), su(:,:), shinv(:,:), hc(:,:), hv(:,:), he(:)
      call mma_allocate(sv, nbast, Label='kr_lsv')
      call mma_allocate(su, nbast, nbast, Label='kr_lsu')
      call mma_allocate(shinv, nbast, nbast, Label='kr_lsh')
      call mma_allocate(hc, nbast, nbast, Label='kr_lhc')
      call mma_allocate(hv, nbast, nbast, Label='kr_lhv')
      call mma_allocate(he, nbast, Label='kr_lhe')
      call dsyev_wrap_kr(nbast, S_so, sv, su)
      shinv(:,:) = Zero
      do p=1,nbast
        if (sv(p) > 1.0e-12_wp) then
          do j=1,nbast
            do i=1,nbast
              shinv(i, j) = shinv(i, j) + su(i, p) * su(j, p) / sqrt(sv(p))
            end do
          end do
        end if
      end do
      hc(:,:) = mm_kr(transpose(shinv), mm_kr(h1_so, shinv))
      call dsyev_wrap_kr(nbast, hc, he, hv)
      su(:,:) = mm_kr(shinv, hv)
      C_so(:, 1:mk) = su(:, 1:mk)
      call mma_deallocate(he)
      call mma_deallocate(hv)
      call mma_deallocate(hc)
      call mma_deallocate(shinv)
      call mma_deallocate(su)
      call mma_deallocate(sv)
    end block lowdin_blk
  end if
  call mma_deallocate(cmo_raw)

  ! Modified Gram-Schmidt wrt S_so to guarantee C_so^T S_so C_so == I_mk to < 1e-15
  do p=1,mk
    do q=1,p-1
      f1 = dot_product(C_so(:, q), mm_kr(S_so, C_so(:, p)))
      C_so(:, p) = C_so(:, p) - f1 * C_so(:, q)
    end do
    f1 = dot_product(C_so(:, p), mm_kr(S_so, C_so(:, p)))
    ! A zero or linearly dependent starting orbital is an error (it was normalized to a zero vector)
    if (.not. (f1 > 1.0e-10_wp)) then
      write(u6,'(1X,A,I0,A,ES11.3)') 'KR-SA-GASSCF: starting orbital ', p, &
        ' is zero or linearly dependent on the previous ones; squared norm after orthogonalization =', f1
      call WarningMessage(2,'KR-SA-GASSCF: linearly dependent starting orbitals.')
      call Abend()
    end if
    f1 = sqrt(f1)
    C_so(:, p) = C_so(:, p) / f1
  end do

  call mma_allocate(C_desym, nbast, mk, Label='kr_Cds')
  call mma_allocate(C_prim, nPrim_wfx, mk, Label='kr_Cpr')
  ! Arrays from mma_allocate are assigned through (:,:): a whole-array assignment may
  ! reallocate them (gfortran does so for some matrix-product results even with equal shapes),
  ! and mma_deallocate then stops with a memory error (seen for OH cc-pVTZ)
  C_desym(:,:) = mm_kr(sm, C_so)
  C_prim(:,:) = mm_kr(T_prim_desym(1:nPrim_wfx, 1:nbast), C_desym)

  ! Analytical primitive integrals: S_prim, Tkin_prim, Vne_prim, L_prim (r x grad), bp1e_prim
  call mma_allocate(S_prim, nPrim_wfx, nPrim_wfx, Label='kr_Spr')
  call mma_allocate(Tkin_prim, nPrim_wfx, nPrim_wfx, Label='kr_Tpr')
  call mma_allocate(Vne_prim, nPrim_wfx, nPrim_wfx, Label='kr_Vpr')
  call mma_allocate(L_prim, nPrim_wfx, nPrim_wfx, 3, Label='kr_Lpr')
  call mma_allocate(bp1e_prim, nPrim_wfx, nPrim_wfx, 3, Label='kr_Bpr')
  L_prim(:,:,:) = Zero
  bp1e_prim(:,:,:) = Zero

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
      f1 = ov1d_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j))
      f2 = ov1d_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j))
      wang = ov1d_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j))
      S_prim(i, j) = f1 * f2 * wang
      S_prim(j, i) = S_prim(i, j)
      Tkin_prim(i, j) = kin1d_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j)) * f2 * wang &
                      + f1 * kin1d_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j)) * wang &
                      + f1 * f2 * kin1d_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j))
      Tkin_prim(j, i) = Tkin_prim(i, j)

      sum_ab = Zero
      do a=1,nNuc
        sum_ab = sum_ab - charges(a) * vnuc_prim_kr( &
          lx, ly, lz, coords(:,cid), prim_exp(i), &
          p, q, l, coords(:,k), prim_exp(j), coords(:,a))
      end do
      Vne_prim(i, j) = sum_ab
      Vne_prim(j, i) = sum_ab
    end do

    do j=1,nPrim_wfx
      k = prim_cnt(j)
      p = WFX_LXYZ(1, prim_typ(j))
      q = WFX_LXYZ(2, prim_typ(j))
      l = WFX_LXYZ(3, prim_typ(j))
      f1 = ov1d_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j))
      f2 = ov1d_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j))
      wang = ov1d_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j))

      ! <chi_i | (r x grad)_x | chi_j> = <y d_z - z d_y>
      L_prim(i, j, 1) = f1 * pos1d_ov_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j)) &
                           * deriv1d_ov_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j)) &
                      - f1 * deriv1d_ov_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j)) &
                           * pos1d_ov_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j))
      ! <chi_i | (r x grad)_y | chi_j> = <z d_x - x d_z>
      L_prim(i, j, 2) = pos1d_ov_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j)) &
                      * deriv1d_ov_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j)) * f2 &
                      - deriv1d_ov_kr(lz, l, coords(3,cid), coords(3,k), prim_exp(i), prim_exp(j)) &
                      * pos1d_ov_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j)) * f2
      ! <chi_i | (r x grad)_z | chi_j> = <x d_y - y d_x>
      L_prim(i, j, 3) = pos1d_ov_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j)) &
                      * deriv1d_ov_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j)) * wang &
                      - deriv1d_ov_kr(lx, p, coords(1,cid), coords(1,k), prim_exp(i), prim_exp(j)) &
                      * pos1d_ov_kr(ly, q, coords(2,cid), coords(2,k), prim_exp(i), prim_exp(j)) * wang

      if (j < i) then
        ! Exact 1e Breit-Pauli SO real antisymmetric spatial integral:
        ! B^{BP1e}_{k, ij} = 1/(2 c^2) sum_A Z_A eps_{klm} < d_l chi_i | 1/|r - R_A| | d_m chi_j >
        do a=1,nNuc
          bp1e_prim(i, j, 1) = bp1e_prim(i, j, 1) + (Half / (C_LIGHT_CODATA**2)) * charges(a) * ( &
            vnuc_grad_pair_kr(2_iwp, 3_iwp, lx, ly, lz, coords(:,cid), prim_exp(i), p, q, l, coords(:,k), prim_exp(j), &
                              coords(:,a)) &
          - vnuc_grad_pair_kr(3_iwp, 2_iwp, lx, ly, lz, coords(:,cid), prim_exp(i), p, q, l, coords(:,k), prim_exp(j), coords(:,a)))
          bp1e_prim(i, j, 2) = bp1e_prim(i, j, 2) + (Half / (C_LIGHT_CODATA**2)) * charges(a) * ( &
            vnuc_grad_pair_kr(3_iwp, 1_iwp, lx, ly, lz, coords(:,cid), prim_exp(i), p, q, l, coords(:,k), prim_exp(j), &
                              coords(:,a)) &
          - vnuc_grad_pair_kr(1_iwp, 3_iwp, lx, ly, lz, coords(:,cid), prim_exp(i), p, q, l, coords(:,k), prim_exp(j), coords(:,a)))
          bp1e_prim(i, j, 3) = bp1e_prim(i, j, 3) + (Half / (C_LIGHT_CODATA**2)) * charges(a) * ( &
            vnuc_grad_pair_kr(1_iwp, 2_iwp, lx, ly, lz, coords(:,cid), prim_exp(i), p, q, l, coords(:,k), prim_exp(j), &
                              coords(:,a)) &
          - vnuc_grad_pair_kr(2_iwp, 1_iwp, lx, ly, lz, coords(:,cid), prim_exp(i), p, q, l, coords(:,k), prim_exp(j), coords(:,a)))
        end do
        bp1e_prim(j, i, :) = -bp1e_prim(i, j, :)
      end if
    end do
  end do

  ! Symmetrize/antisymmetrize L_prim cleanly
  do a=1,3
    L_prim(:,:,a) = Half * (L_prim(:,:,a) - transpose(L_prim(:,:,a)))
  end do

  ! Transform 1e integrals into orthonormal scalar MO basis (1..mk)
  call mma_allocate(S_mo, mk, mk, Label='kr_Smo')
  call mma_allocate(S_pchk, mk, mk, Label='kr_Spc')
  call mma_allocate(Tkin_mo, mk, mk, Label='kr_Tmo')
  call mma_allocate(Vne_mo, mk, mk, Label='kr_Vmo')
  call mma_allocate(h1_mo, mk, mk, Label='kr_hmo')
  call mma_allocate(dip_mo, mk, mk, 3, Label='kr_dmo')
  call mma_allocate(amfi_mo, mk, mk, 3, Label='kr_amo')
  call mma_allocate(L_mo, mk, mk, 3, Label='kr_Lmo')
  call mma_allocate(bp1e_mo, mk, mk, 3, Label='kr_bmo')
  call mma_allocate(so_use_mo, mk, mk, 3, Label='kr_smo')

  S_mo(:,:) = mm_kr(transpose(C_so), mm_kr(S_so, C_so))
  S_pchk(:,:) = mm_kr(transpose(C_prim), mm_kr(S_prim, C_prim))
  Tkin_mo(:,:) = mm_kr(transpose(C_prim), mm_kr(Tkin_prim, C_prim))
  Vne_mo(:,:) = mm_kr(transpose(C_prim), mm_kr(Vne_prim, C_prim))
  h1_mo(:,:) = mm_kr(transpose(C_so), mm_kr(h1_so, C_so))

  err_ovlp = Zero
  err_mo_ov = Zero
  do p=1,mk
    do q=1,mk
      if (p == q) then
        err_ovlp = max(err_ovlp, abs(S_pchk(p,q) - One))
        err_mo_ov = max(err_mo_ov, abs(S_mo(p,q) - One))
      else
        err_ovlp = max(err_ovlp, abs(S_pchk(p,q)))
        err_mo_ov = max(err_mo_ov, abs(S_mo(p,q)))
      end if
    end do
  end do

  do a=1,3
    dip_mo(:,:,a) = mm_kr(transpose(C_so), mm_kr(dip_so(:,:,a), C_so))
    amfi_mo(:,:,a) = mm_kr(transpose(C_so), mm_kr(amfi_so(:,:,a), C_so))
    amfi_mo(:,:,a) = Half * (amfi_mo(:,:,a) - transpose(amfi_mo(:,:,a)))
    L_mo(:,:,a) = mm_kr(transpose(C_prim), mm_kr(L_prim(:,:,a), C_prim))
    L_mo(:,:,a) = Half * (L_mo(:,:,a) - transpose(L_mo(:,:,a)))
    bp1e_mo(:,:,a) = mm_kr(transpose(C_prim), mm_kr(bp1e_prim(:,:,a), C_prim))
    bp1e_mo(:,:,a) = Half * (bp1e_mo(:,:,a) - transpose(bp1e_mo(:,:,a)))
  end do

  ! Check external FFPT Stark field if present on RunFile
  efield(:) = Zero
  efg(:) = Zero
  call Qpg_dArray('FFPT_EFIELD', found, nEF)
  if (found .and. (nEF >= 3)) call Get_dArray('FFPT_EFIELD', efield, 3)
  call Qpg_dArray('FFPT_EFG', found, nEF)
  if (found .and. (nEF >= 6)) call Get_dArray('FFPT_EFG', efg, 6)

  err_oneham = maxval(abs((Tkin_mo + Vne_mo) - h1_mo))

  ! Restore DKH / X2C flags from RunFile ('DKH_Info') before classifying Hamiltonian
  call Qpg_dArray('DKH_Info', found, nEF)
  if (found .and. (nEF >= 17)) call DKH_Info_Get()

  ! Determine relativistic Hamiltonian tag & spin-orbit spatial antisymmetric matrix so_use_mo
  ! Recall h^{SO}_k = -i * so_use_mo(:,:,k) in h_2c = h_scal x I_2 + 1/2 sum_k h^{SO}_k sigma_k:
  ! - For AMFI: h^{SO}_k = -2i * A^{AMFI}_k  => so_use_mo = 2 * amfi_mo
  ! - For BP1E: h^{SO}_k = -i  * B^{BP1e}_k  => so_use_mo = bp1e_mo
  so_use_mo(:,:,:) = Zero
  if (so_mode == 'AMFI') then
    so_use_mo(:,:,:) = Two * so_scale * amfi_mo(:,:,:)
    if (IRELAE == 101) then
      rel_ham_str = '2C-X2C-AMFI'
    else if (DKroll) then
      rel_ham_str = '2C-DKH-AMFI'
    else
      rel_ham_str = '2C-AMFI'
    end if
  else if (so_mode == 'BP1E') then
    so_use_mo(:,:,:) = so_scale * bp1e_mo(:,:,:)
    if (IRELAE == 101) then
      rel_ham_str = '2C-X2C-BP1E'
    else if (DKroll) then
      rel_ham_str = '2C-DKH-BP1E'
    else
      rel_ham_str = '2C-BP1E'
    end if
  else
    so_use_mo(:,:,:) = Zero
    if (IRELAE == 101) then
      rel_ham_str = 'SF-X2C'
    else if (DKroll) then
      rel_ham_str = 'SF-DKH'
    else
      rel_ham_str = 'SF-NONREL'
    end if
  end if

  ! Load 2e AO ERIs from ORDINT and transform to orthonormal real MO basis eri_mo(1..mk)
  call mma_allocate(eri_so, nbast, nbast, nbast, nbast, Label='kr_eso')
  call mma_allocate(eri_mo, mk, mk, mk, mk, Label='kr_emo')
  ! With Cholesky or RI (DoCholesky), RdOrd generates the integrals from the Cholesky/RI vectors in
  ! full storage. Those are made here, as MOTRA does (Cho_X_ReoVec); without them RdOrd returned zero
  ! integrals, and the energies were wrong without any message.
  if (DoCholesky) then
    write(u6,'(1X,A)') 'KR-SA-GASSCF: the two-electron integrals are generated from the Cholesky/RI vectors;'
    write(u6,'(1X,A)') 'their accuracy is that of the decomposition (threshold of SEWARD).'
    call Cho_X_init(iRc, Zero)
    if (iRc == 0) call Cho_X_ReoVec(iRc)
    if (iRc == 0) call Cho_X_final(iRc)
    if (iRc /= 0) then
      write(u6,'(1X,A,I0)') 'KR-SA-GASSCF: the Cholesky/RI vectors could not be prepared, return code ', iRc
      call Abend()
    end if
  end if
  call load_ao_eri_kr(nSym_l, nBas_l, nbast, eri_so)
  ! Every basis function has a positive Coulomb self-repulsion (pp|pp): a value that is not positive
  ! means that the integrals were not read (a check against zero integrals)
  do i=1,nbast
    if (.not. (eri_so(i, i, i, i) > Zero)) then
      write(u6,'(1X,A,I0,A,ES12.4)') 'KR-SA-GASSCF: two-electron integral (pp|pp) of basis function ', i, ' is ', &
        eri_so(i, i, i, i)
      write(u6,'(1X,A)') 'The two-electron integrals were not read correctly.'
      call WarningMessage(2,'KR-SA-GASSCF: invalid two-electron integrals.')
      call Abend()
    end if
  end do
  call transform_eri_real_kr(nbast, mk, C_so, eri_so, eri_mo)
  call mma_deallocate(eri_so)

  ! ====================================================================
  ! Build 2-component reference spinor operators (h2c_ref, dip_ref, L_ref, S_spin_ref, Jz_ref)
  ! ====================================================================
  call mma_allocate(h2c_ref, nsp, nsp, Label='kr_h2r')
  call mma_allocate(dip_ref, nsp, nsp, 3, Label='kr_dpr')
  call mma_allocate(L_ref, nsp, nsp, 3, Label='kr_Lrf')
  call mma_allocate(S_spin_ref, nsp, nsp, 3, Label='kr_Srf')
  call mma_allocate(Jz_ref, nsp, nsp, Label='kr_Jzr')

  h2c_ref(:,:) = CZ
  dip_ref(:,:,:) = CZ
  L_ref(:,:,:) = CZ
  S_spin_ref(:,:,:) = CZ
  Jz_ref(:,:) = CZ

  do q=1,mk
    do p=1,mk
      ! Scalar 1e Hamiltonian on alpha-alpha and beta-beta
      h2c_ref(2*p-1, 2*q-1) = h2c_ref(2*p-1, 2*q-1) + cmplx(h1_mo(p, q), Zero, kind=wp)
      h2c_ref(2*p,   2*q  ) = h2c_ref(2*p,   2*q  ) + cmplx(h1_mo(p, q), Zero, kind=wp)

      ! Spin-orbit 1/2 (h^SO_x sigma_x + h^SO_y sigma_y + h^SO_z sigma_z) with h^SO_k = -i * S_k
      h2c_ref(2*p-1, 2*q-1) = h2c_ref(2*p-1, 2*q-1) + cmplx(Zero, -Half * so_use_mo(p, q, 3), kind=wp)
      h2c_ref(2*p,   2*q  ) = h2c_ref(2*p,   2*q  ) + cmplx(Zero,  Half * so_use_mo(p, q, 3), kind=wp)
      h2c_ref(2*p-1, 2*q  ) = h2c_ref(2*p-1, 2*q  ) + cmplx(-Half * so_use_mo(p, q, 2), -Half * so_use_mo(p, q, 1), kind=wp)
      h2c_ref(2*p,   2*q-1) = h2c_ref(2*p,   2*q-1) + cmplx( Half * so_use_mo(p, q, 2), -Half * so_use_mo(p, q, 1), kind=wp)

      ! Electric dipole & orbital angular momentum L_k = -i (r x grad)_k
      do a=1,3
        dip_ref(2*p-1, 2*q-1, a) = cmplx(dip_mo(p, q, a), Zero, kind=wp)
        dip_ref(2*p,   2*q,   a) = cmplx(dip_mo(p, q, a), Zero, kind=wp)
        L_ref(2*p-1, 2*q-1, a) = cmplx(Zero, -L_mo(p, q, a), kind=wp)
        L_ref(2*p,   2*q,   a) = cmplx(Zero, -L_mo(p, q, a), kind=wp)
      end do

      ! Orbital Zeeman 1/2 B . L
      f1 = bfield(1)*L_mo(p, q, 1) + bfield(2)*L_mo(p, q, 2) + bfield(3)*L_mo(p, q, 3)
      h2c_ref(2*p-1, 2*q-1) = h2c_ref(2*p-1, 2*q-1) + cmplx(Zero, -Half * f1, kind=wp)
      h2c_ref(2*p,   2*q  ) = h2c_ref(2*p,   2*q  ) + cmplx(Zero, -Half * f1, kind=wp)
    end do

    ! Spin operators S_x, S_y, S_z = 1/2 sigma_k
    S_spin_ref(2*q-1, 2*q,   1) = cmplx(Half, Zero, kind=wp)
    S_spin_ref(2*q,   2*q-1, 1) = cmplx(Half, Zero, kind=wp)
    S_spin_ref(2*q-1, 2*q,   2) = cmplx(Zero, -Half, kind=wp)
    S_spin_ref(2*q,   2*q-1, 2) = cmplx(Zero,  Half, kind=wp)
    S_spin_ref(2*q-1, 2*q-1, 3) = cmplx( Half, Zero, kind=wp)
    S_spin_ref(2*q,   2*q,   3) = cmplx(-Half, Zero, kind=wp)

    ! Spin Zeeman 1/2 g_e B . S = (g_e / 4) B . sigma
    h2c_ref(2*q-1, 2*q-1) = h2c_ref(2*q-1, 2*q-1) + cmplx( Quart * g_elec * bfield(3), Zero, kind=wp)
    h2c_ref(2*q,   2*q  ) = h2c_ref(2*q,   2*q  ) + cmplx(-Quart * g_elec * bfield(3), Zero, kind=wp)
    h2c_ref(2*q-1, 2*q  ) = h2c_ref(2*q-1, 2*q  ) + Quart * g_elec * cmplx(bfield(1), -bfield(2), kind=wp)
    h2c_ref(2*q,   2*q-1) = h2c_ref(2*q,   2*q-1) + Quart * g_elec * cmplx(bfield(1),  bfield(2), kind=wp)
  end do

  ! Jz_ref = L_z + g_elec * S_z (plus tiny 1e-5 S_z tie-breaker for spin multiplets at SO=0)
  Jz_ref(:,:) = L_ref(:,:,3) + (g_elec + 1.0e-5_wp) * S_spin_ref(:,:,3)

  write(u6,*)
  write(u6,'(1X,A)') repeat('=', 82)
  write(u6,'(1X,A)') ' OpenMolcas Variational 2-Component Quaternion KR/KU-SA-GASSCF & Z-Vector Module'
  write(u6,'(1X,A)') repeat('=', 82)
  write(u6,'(1X,A,A,A,A)') ' Hamiltonian: ', trim(rel_ham_str), ' | Kramers Mode: ', merge('KU (u(2M_K))', 'KR (sp(M_K))', is_ku)
  write(u6,'(1X,A,I0,A,I0,A,I0,A,I0,A,I0)') ' Kramers Pairs M_K = ', mk, ' (2M_K = ', nsp, &
    ' spinors) | Fro=', nfro_p, ' Ish=', nish_p, ' Act=', nact_p
  write(u6,'(1X,A,I0,A,I0,A,I0,A,I0)') ' N_GAS = ', ngas, ' | Active Electrons = ', nact_el, &
    ' | Spinor Determinants = ', nDet, ' | SA Roots = ', nRoots
  do igas=1,ngas
    write(u6,'(3X,A,I0,A,I3,A,I3,A,I3,A,I3,A)') 'GAS', igas, ': ', gas_pairs(igas), ' pairs (', &
      2*gas_pairs(igas), ' spinors), cumulative occ [', cum_min(igas), ', ', cum_max(igas), ']'
  end do
  write(u6,'(1X,A,I0,A,3ES12.4)') ' Non-redundant orbital parameters = ', nRot, ' | B-field (au) =', bfield(1:3)
  if (n_red > 0) then
    do a=1,2+ngas
      do b=a+1,2+ngas
        if (red_cnt(a, b) > 0) write(u6,'(3X,A,A,A,A,A)') 'Rotations between ', trim(kr_space_name(a, ngas)), ' and ', &
          trim(kr_space_name(b, ngas)), ' are redundant (the CI space is closed under them) and are not optimized'
      end do
    end do
  end if
  write(u6,'(1X,A,I0,A,ES11.3,A,ES11.3)') ' Unfolded Cartesian primitives = ', nPrim_wfx, &
    ' | max|<phi_p|phi_q>-d_pq| = ', err_ovlp, ' | |T+V-h1|_NR = ', err_oneham
  ! The orbitals must be orthonormal in the basis of the integrals (S_mo) and when expanded in the
  ! Cartesian primitives (used for L, the BP1E operator and the WFX file); both hold to ~1e-15 with
  ! and without point-group symmetry. (|T+V-h1| is not checked: h1 includes the DKH/X2C terms.)
  if (.not. ((err_ovlp <= 1.0e-6_wp) .and. (err_mo_ov <= 1.0e-6_wp))) then
    write(u6,'(1X,A,2ES11.3)') 'KR-SA-GASSCF: the orbitals are not orthonormal; max error in the basis and in primitives =', &
      err_mo_ov, err_ovlp
    write(u6,'(1X,A)') 'The starting orbitals or their expansion in primitives are inconsistent (internal error).'
    call WarningMessage(2,'KR-SA-GASSCF: the orbitals are not orthonormal.')
    call Abend()
  end if

  ! ====================================================================
  ! Orbital optimization: L-BFGS, then trust-region Newton with the exact
  ! Hessian (below)
  ! ====================================================================
  call mma_allocate(U_sp, nsp, nsp, Label='kr_Usp')
  call mma_allocate(U_trial, nsp, nsp, Label='kr_Utr')
  call mma_allocate(kappa_mat, nsp, nsp, Label='kr_kpm')
  call mma_allocate(expK, nsp, nsp, Label='kr_exK')
  call mma_allocate(root_ene, nDet, Label='kr_ren')
  call mma_allocate(root_ene_trial, nDet, Label='kr_ret')
  call mma_allocate(ci_vecs, nDet, nDet, Label='kr_civ')
  call mma_allocate(ci_trial, nDet, nDet, Label='kr_cit2')
  call mma_allocate(H_ci, nDet, nDet, Label='kr_Hci')
  call mma_allocate(F_core_sp, nsp, nsp, Label='kr_Fcs')
  call mma_allocate(F_tot_sp, nsp, nsp, Label='kr_Fts')
  call mma_allocate(W_sa, nsp, nsp, Label='kr_Wsa')
  call mma_allocate(g_sa, max(1_iwp, nRot), Label='kr_gsa2')
  call mma_allocate(g_prev, max(1_iwp, nRot), Label='kr_gpr')
  call mma_allocate(g_trial, max(1_iwp, nRot), Label='kr_gtr')

  U_sp(:,:) = CZ
  do i=1,nsp
    U_sp(i, i) = CO
  end do

  call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                               nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_sp, .true., Jz_ref, &
                               E_sa, root_ene, ci_vecs, H_ci, F_core_sp, F_tot_sp, W_sa)
  if (nRot > 0) then
    call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_sa)
    gmax_orb = maxval(abs(g_sa(1:nRot)))
    gnorm_orb = sqrt(sum(g_sa(1:nRot)**2))
  else
    gmax_orb = Zero
    gnorm_orb = Zero
  end if

  write(u6,'(1X,A,F18.10,A,ES11.3)') ' Iter   0 (Initial CASCI/GASCI): E_SA = ', E_sa, ' Ha | max|g_orb| = ', gmax_orb

  ! Orbital optimization: L-BFGS (below), then trust-region Newton with the exact Hessian
  do_opt = (.not. do_ci_only) .and. (nRot > 0) .and. (maxIterOrb > 0)
  need_hess = (.not. do_ci_only) .and. (nRot > 0)
  n_flip = 0
  n_neg = 0
  hmin_final = Zero
  e_plus = Zero
  e_minus = Zero
  prof_even = .false.
  call mma_allocate(ci_sel, nDet, nRoots, Label='kr_csel')
  if (need_hess) then
    call mma_allocate(M_cp, nRot, nRot, Label='kr_Mcp')
    call mma_allocate(hev, nRot, Label='kr_hev')
    call mma_allocate(Vh, nRot, nRot, Label='kr_Vh')
    call mma_allocate(s_tr, nRot, Label='kr_str')
    call mma_allocate(g_mod, nRot, Label='kr_gmd')
  end if
  if (do_opt .and. (gnorm_orb > thrGrad)) then
    call mma_allocate(d_dir, nRot, Label='kr_dd')
    call mma_allocate(q_lbfgs, nRot, Label='kr_qlb')
    call mma_allocate(alpha_lbfgs, LBFGS_M, Label='kr_alb')
    call mma_allocate(s_hist, nRot, LBFGS_M, Label='kr_shs')
    call mma_allocate(y_hist, nRot, LBFGS_M, Label='kr_yhs')
    call mma_allocate(rho_hist, LBFGS_M, Label='kr_rhs')
    call mma_allocate(diag_h0, nRot, Label='kr_dh0')

    ! Build diagonal preconditioner from F_tot_sp orbital energy differences
    do i=1,nPairs
      p = pair_pq(1, i)
      q = pair_pq(2, i)
      f1 = Four * max(abs(real(F_tot_sp(2*q-1, 2*q-1) - F_tot_sp(2*p-1, 2*p-1), kind=wp)), 0.25_wp)
      if (.not. is_ku) then
        diag_h0(4*(i-1)+1 : 4*i) = One / f1
      else
        diag_h0(8*(i-1)+1 : 8*i) = One / f1
      end if
    end do

    hist_len = 0
    hist_idx = 0
    do iter_orb=1,maxIterOrb
      n_lbfgs = iter_orb
      E_prev = E_sa
      g_prev(1:nRot) = g_sa(1:nRot)

      ! L-BFGS two-loop recursion
      q_lbfgs(1:nRot) = g_sa(1:nRot)
      m_used = min(hist_len, LBFGS_M)
      do k=m_used,1,-1
        idx_h = mod(hist_idx - (m_used - k) - 1 + 100*LBFGS_M, LBFGS_M) + 1
        alpha_lbfgs(k) = rho_hist(idx_h) * sum(s_hist(:, idx_h) * q_lbfgs(:))
        q_lbfgs(:) = q_lbfgs(:) - alpha_lbfgs(k) * y_hist(:, idx_h)
      end do
      if (hist_len > 0) then
        idx_h = mod(hist_idx - 1 + 100*LBFGS_M, LBFGS_M) + 1
        ys = sum(y_hist(:, idx_h) * s_hist(:, idx_h))
        yy = sum(y_hist(:, idx_h) * y_hist(:, idx_h))
        if ((ys > 1.0e-14_wp) .and. (yy > 1.0e-14_wp)) then
          d_dir(:) = (ys / yy) * q_lbfgs(:)
        else
          d_dir(:) = diag_h0(:) * q_lbfgs(:)
        end if
      else
        d_dir(:) = diag_h0(:) * q_lbfgs(:)
      end if
      do k=1,m_used
        idx_h = mod(hist_idx - (m_used - k) - 1 + 100*LBFGS_M, LBFGS_M) + 1
        f2 = rho_hist(idx_h) * sum(y_hist(:, idx_h) * d_dir(:))
        d_dir(:) = d_dir(:) + s_hist(:, idx_h) * (alpha_lbfgs(k) - f2)
      end do
      d_dir(:) = -d_dir(:)

      dg0 = sum(g_sa(:) * d_dir(:))
      if (dg0 >= Zero) then
        d_dir(:) = -diag_h0(:) * g_sa(:)
        dg0 = sum(g_sa(:) * d_dir(:))
        hist_len = 0
      end if

      ! Trust-radius cap on step norm
      f1 = maxval(abs(d_dir(:)))
      if (f1 > 0.35_wp) then
        d_dir(:) = d_dir(:) * (0.35_wp / f1)
        dg0 = sum(g_sa(:) * d_dir(:))
      end if

      step_len = One
      ls_ok = .false.
      do ls_step=1,12
        call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, step_len * d_dir, kappa_mat)
        call exp_antiherm_kr(nsp, kappa_mat, expK)
        U_trial(:,:) = mm_kr(U_sp, expK)
        if (.not. is_ku) call enforce_kramers_pairs_kr(nsp, U_trial)
        call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                     nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_trial, &
                                     .false., Jz_ref, &
                                     E_trial, root_ene_trial, ci_trial, H_ci, F_core_sp, F_tot_sp, W_sa)
        if (E_trial <= E_prev + 1.0e-4_wp * step_len * dg0 + 1.0e-14_wp) then
          ls_ok = .true.
          exit
        end if
        step_len = Half * step_len
      end do

      if (.not. ls_ok) then
        ! Reset L-BFGS history and take small steepest descent step
        hist_len = 0
        d_dir(:) = -0.1_wp * diag_h0(:) * g_prev(:)
        step_len = One
        call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, d_dir, kappa_mat)
        call exp_antiherm_kr(nsp, kappa_mat, expK)
        U_trial(:,:) = mm_kr(U_sp, expK)
        if (.not. is_ku) call enforce_kramers_pairs_kr(nsp, U_trial)
        call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                     nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_trial, &
                                     .false., Jz_ref, &
                                     E_trial, root_ene_trial, ci_trial, H_ci, F_core_sp, F_tot_sp, W_sa)
        ! a step that raises E_SA beyond its numerical noise is not taken: the trust-region phase goes on
        if (E_trial > E_prev + 1.0e2_wp * epsilon(One) * max(One, abs(E_prev))) then
          call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                       nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_sp, &
                                       .false., Jz_ref, E_sa, root_ene, ci_vecs, H_ci, F_core_sp, F_tot_sp, W_sa)
          exit
        end if
      end if

      ! The averaged roots are taken by their position (CIROot), as in RASSCF, unless the roots at these
      ! positions would split a group of degenerate roots into averaged and not averaged ones (when an
      ! averaged multiplet crosses another root): the averaged states are then followed (largest
      ! overlaps), so that the multiplet stays averaged as a whole. In the second-order phase the
      ! averaged states are always followed.
      flip = .false.
      if (kr_split_degenerate(nDet, nRoots, iRoot_idx(1:nRoots), root_ene_trial)) then
        call kr_follow_at_trial_kr()
        if (flip) hist_len = 0
      end if
      U_sp(:,:) = U_trial(:,:)
      E_sa = E_trial
      root_ene(:) = root_ene_trial(:)
      ci_vecs(:,:) = ci_trial(:,:)
      call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_sa)
      gmax_orb = maxval(abs(g_sa(1:nRot)))
      gnorm_orb = sqrt(sum(g_sa(1:nRot)**2))
      dE_orb = E_sa - E_prev
      if (.not. flip) e_rise = max(e_rise, dE_orb)

      ! Store L-BFGS secant pair
      g_trial(:) = g_sa(:) - g_prev(:)
      ys = sum(g_trial(:) * (step_len * d_dir(:)))
      if (ys > 1.0e-14_wp) then
        hist_idx = mod(hist_idx, LBFGS_M) + 1
        s_hist(:, hist_idx) = step_len * d_dir(:)
        y_hist(:, hist_idx) = g_trial(:)
        rho_hist(hist_idx) = One / ys
        hist_len = hist_len + 1
      end if

      if ((mod(iter_orb, 5_iwp) == 0) .or. (iter_orb == 1) .or. (gmax_orb < 2.0e-3_wp)) then
        write(u6,'(1X,A,I3,A,F18.10,A,ES11.3,A,ES11.3)') ' Iter ', iter_orb, ' (L-BFGS): E_SA = ', &
          E_sa, ' Ha | dE = ', dE_orb, ' | max|g| = ', gmax_orb
      end if

      ! Switch to exact coupled-perturbed Newton-Raphson polishing once in quadratic basin
      if ((gmax_orb < 3.0e-3_wp) .or. ((iter_orb >= 25) .and. (abs(dE_orb) < 1.0e-9_wp))) exit
    end do

    call mma_deallocate(diag_h0)
    call mma_deallocate(rho_hist)
    call mma_deallocate(y_hist)
    call mma_deallocate(s_hist)
    call mma_deallocate(alpha_lbfgs)
    call mma_deallocate(q_lbfgs)
    call mma_deallocate(d_dir)
  end if

  ! ====================================================================
  ! Second-order phase and final orientation: trust-region minimization of
  ! E_SA with the exact analytic Hessian H (kr_lin_derivs: orbital Hessian
  ! with the full CI response, no finite differences) and state following
  ! through root crossings. The first trial of each iteration is a Newton
  ! step in which negative eigenvalues h of H are replaced by max(|h|, 1e-3)
  ! (kr_newton_step), the fallback the exact trust-region step (kr_tr_step).
  ! Both use only the eigenvectors of H along which g has a component, so
  ! they keep the symmetry of the orbitals: negative curvature orthogonal to
  ! g (spin polarization, for instance) is not followed, and descent along
  ! negative curvature is damped, which keeps core-excited (KRCVs) states
  ! from collapsing. It stops when the 2-norm of the gradient is below THRS; that
  ! norm does not change when the spinors are semi-canonicalized inside
  ! their spaces, so the largest component printed in the final orientation
  ! is below THRS too. The convergence is decided on that final, printed
  ! value; if it is not below THRS the optimization continues from the final
  ! orientation. At the end the exact Hessian is checked for negative
  ! eigenvalues (reported, not followed).
  ! ====================================================================
  call mma_allocate(eps_sp, nsp, Label='kr_eps')
  tr_rad = 0.25_wp
  hess_cur = .false.
  eval_cur = .true.
  final_rounds: do i_round=1,4
    if (do_opt) then
      tr_loop: do
        if (gnorm_orb <= thrGrad) exit tr_loop
        if (n_nr >= MAX_TR) exit tr_loop
        n_nr = n_nr + 1
        if (.not. hess_cur) then
          call kr_hessian_at_kr()
        end if
        n_rej = 0
        ! The first trial is the Newton step of kr_newton_step (negative eigenvalues h replaced by
        ! max(|h|, 1e-3)), without the trust radius: along a nearly flat direction it can be much longer
        ! than a radius set by earlier steps. It is skipped when it is longer than 1, or when it is the
        ! trust-region step anyway; if it is not accepted, the trust-region step follows with the radius
        ! unchanged.
        newton_try = .true.
        tr_try: do
          if (newton_try) then
            call kr_newton_step(nRot, hev, Vh, g_sa(1:nRot), s_tr, hmin_r, n_used_tr)
          else
            call kr_tr_step(nRot, hev, Vh, g_sa(1:nRot), tr_rad, s_tr, lam_tr)
          end if
          step_len = sqrt(sum(s_tr(:)**2))
          ! predicted decrease of E_SA from the quadratic model
          g_mod(:) = g_sa(1:nRot) + mm_kr(M_cp, s_tr)
          pred = -(sum(g_sa(1:nRot) * s_tr(:)) + Half * sum(s_tr(:) * (g_mod(:) - g_sa(1:nRot))))
          if (newton_try) then
            if ((step_len > One) .or. (.not. (pred > Zero)) .or. ((hmin_r > Zero) .and. (step_len <= tr_rad))) then
              newton_try = .false.
              cycle tr_try
            end if
          end if
          call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, s_tr, kappa_mat)
          call exp_antiherm_kr(nsp, kappa_mat, expK)
          U_trial(:,:) = mm_kr(U_sp, expK)
          if (.not. is_ku) call enforce_kramers_pairs_kr(nsp, U_trial)
          call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                       nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_trial, .false., &
                                       Jz_ref, E_trial, root_ene_trial, ci_trial, H_ci, F_core_sp, F_tot_sp, W_sa)
          eval_cur = .false.
          call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_trial)
          dE_orb = E_trial - E_sa
          ! Below the numerical noise of the energy its decrease cannot be measured. The merit function
          ! is then the gradient norm, against the model gradient g + H s of the exact Hessian; the
          ! energy must not rise above the noise.
          e_noise = 1.0e2_wp * epsilon(One) * max(One, abs(E_sa))
          if (pred <= 1.0e1_wp * e_noise) then
            f1 = gnorm_orb - sqrt(sum(g_mod(:)**2))
            f2 = gnorm_orb - sqrt(sum(g_trial(1:nRot)**2))
            rho_tr = Zero
            if (f1 > Zero) rho_tr = f2 / f1
            ls_ok = (dE_orb <= e_noise) .and. (rho_tr > 1.0e-1_wp)
          else
            rho_tr = -dE_orb / pred
            ls_ok = (rho_tr > 1.0e-2_wp)
          end if
          if (newton_try) then
            if (ls_ok) then
              if (rho_tr > 0.75_wp) tr_rad = max(tr_rad, min(step_len, One))
              exit tr_try
            end if
            newton_try = .false.
            cycle tr_try
          end if
          if (rho_tr < 0.25_wp) then
            tr_rad = max(0.25_wp * step_len, 1.0e-7_wp)
          else if ((rho_tr > 0.75_wp) .and. (step_len > 0.9_wp * tr_rad)) then
            tr_rad = min(Two * tr_rad, One)
          end if
          if (ls_ok) exit tr_try
          n_rej = n_rej + 1
          if (n_rej >= 25) exit tr_try
        end do tr_try
        if (.not. ls_ok) then
          write(u6,'(1X,A)') ' Trust-region Newton: no acceptable step (25 rejections); the optimization stops here.'
          exit tr_loop
        end if
        call kr_follow_at_trial_kr()
        U_sp(:,:) = U_trial(:,:)
        dE_orb = E_trial - E_sa
        if (.not. flip) e_rise = max(e_rise, dE_orb)
        E_sa = E_trial
        root_ene(:) = root_ene_trial(:)
        ci_vecs(:,:) = ci_trial(:,:)
        g_sa(1:nRot) = g_trial(1:nRot)
        gmax_orb = maxval(abs(g_sa(1:nRot)))
        gnorm_orb = sqrt(sum(g_sa(1:nRot)**2))
        eval_cur = .true.
        hess_cur = .false.
        write(u6,'(1X,A,I3,A,F18.10,A,ES11.3,A,ES10.3,A,ES10.3,A,ES10.3,A,I0,A,I0)') ' Iter ', n_lbfgs + n_nr, &
          ' (TR-Newton): E_SA = ', E_sa, ' Ha | dE = ', dE_orb, ' | max|g| = ', gmax_orb, ' | |step| = ', step_len, &
          ' | lowest Hessian eigenvalue = ', hev(1), ' | rejected steps = ', n_rej, ' | modes used = ', n_used_tr
      end do tr_loop
    end if

    ! Semi-canonicalize the spinors inside each invariant space (this needs the Fock matrix at U_sp)
    if (.not. eval_cur) then
      call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                   nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_sp, .false., Jz_ref, &
                                   E_sa, root_ene, ci_vecs, H_ci, F_core_sp, F_tot_sp, W_sa)
    end if
    call semicanonicalize_subspaces_kr(nsp, is_ku, nSub, sub_start_sp(1:nSub), sub_len_sp(1:nSub), F_tot_sp, U_sp, eps_sp)
    if (.not. is_ku) call enforce_kramers_pairs_kr(nsp, U_sp)

    call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                 nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_sp, .true., Jz_ref, &
                                 E_sa, root_ene, ci_vecs, H_ci, F_core_sp, F_tot_sp, W_sa)
    eval_cur = .true.
    hess_cur = .false.
    do i=1,nsp
      eps_sp(i) = real(F_tot_sp(i, i), kind=wp)
    end do
    if (nRot > 0) then
      call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_sa)
      gmax_orb = maxval(abs(g_sa(1:nRot)))
      gnorm_orb = sqrt(sum(g_sa(1:nRot)**2))
    else
      gmax_orb = Zero
      gnorm_orb = Zero
    end if
    if (.not. need_hess) exit final_rounds

    ! Exact Hessian at the final point: stability of the solution, and the Z-vector equations below
    call kr_hessian_at_kr()
    n_neg = count(hev(1:nRot) < -1.0e-6_wp)
    hmin_final = hev(1)
    if (.not. do_opt) exit final_rounds
    if (.not. (gmax_orb <= thrGrad)) then
      if (n_nr < MAX_TR) cycle final_rounds
      exit final_rounds
    end if
    exit final_rounds
  end do final_rounds

  ! A saddle point of E_SA: the energy along the lowest eigenvector of the Hessian (steps of +-0.1) tells
  ! whether that direction breaks a symmetry of the solution (the energy is then even along it). The
  ! orbitals do not move; the evaluation at U_sp is repeated afterwards.
  if (n_neg > 0) then
    call kr_profile_try_kr(One, e_plus)
    call kr_profile_try_kr(-One, e_minus)
    e_noise = 1.0e2_wp * epsilon(One) * max(One, abs(E_sa))
    prof_even = abs(e_plus - e_minus) <= 1.0e1_wp * e_noise
    call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                 nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_sp, .true., Jz_ref, &
                                 E_sa, root_ene, ci_vecs, H_ci, F_core_sp, F_tot_sp, W_sa)
    call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_sa)
    gmax_orb = maxval(abs(g_sa(1:nRot)))
    gnorm_orb = sqrt(sum(g_sa(1:nRot)**2))
    eval_cur = .true.
  end if

  ! Verify spinor unitarity U_sp^+ U_sp == I_nsp and Kramers pairing residual
  expK(:,:) = mm_kr(conjg(transpose(U_sp)), U_sp)
  tr_err = Zero
  do i=1,nsp
    do j=1,nsp
      if (i == j) then
        tr_err = max(tr_err, abs(expK(i,j) - CO))
      else
        tr_err = max(tr_err, abs(expK(i,j)))
      end if
    end do
  end do
  krm_err = Zero
  if (.not. is_ku) then
    do p=1,mk
      call apply_time_rev_vec_kr(nsp, U_sp(:, 2*p-1), kappa_mat(:, 1))
      krm_err = max(krm_err, maxval(abs(U_sp(:, 2*p) - kappa_mat(:, 1))))
    end do
  end if

  ! Convergence of the orbital optimization. It is decided on the final largest
  ! orbital gradient component (the value printed here and stored as MAX_ORB_GRAD)
  ! against the threshold of THRS; the test is false for a NaN gradient. CIONly
  ! and a calculation without non-redundant rotations have nothing to converge.
  ! As in RASSCF, a calculation that did not converge is completed and its files
  ! are written, but the module returns _RC_NOT_CONVERGED_.
  orb_conv = do_ci_only .or. (nRot == 0) .or. (gmax_orb <= thrGrad)
  write(u6,*)
  if (do_ci_only) then
    write(u6,'(1X,A,F18.10,A,ES11.3,A,ES11.3)') ' CI-only KR/KU-SA-GASSCF (orbitals not optimized): E_SA = ', E_sa, &
      ' Ha | max|g_SA| = ', gmax_orb, ' | ||U^+U-I||_max = ', tr_err
  else if (orb_conv) then
    if (n_neg > 0) then
      write(u6,'(1X,A,F18.10,A,ES11.3,A,ES11.3)') ' Converged KR/KU-SA-GASSCF to a saddle point, not a minimum: E_SA = ', &
        E_sa, ' Ha | max|g_SA| = ', gmax_orb, ' | ||U^+U-I||_max = ', tr_err
    else
      write(u6,'(1X,A,F18.10,A,ES11.3,A,ES11.3)') ' Converged KR/KU-SA-GASSCF: E_SA = ', E_sa, &
        ' Ha | max|g_SA| = ', gmax_orb, ' | ||U^+U-I||_max = ', tr_err
    end if
  else
    iReturn = _RC_NOT_CONVERGED_
    call StatusLine('RASSCF: ','KR-SA-GASSCF not converged')
    write(u6,'(6X,A,I0,A,I0,A,I0,A)') 'No convergence after ', n_lbfgs + n_nr, ' iterations (', n_lbfgs, &
      ' L-BFGS, ', n_nr, ' trust-region Newton)'
    write(u6,'(6X,A,ES11.3,A,ES11.3,A)') 'Largest orbital gradient component ', gmax_orb, ' > threshold ', thrGrad, ' (THRS)'
    write(u6,'(6X,A)') 'The relaxed (Z-vector) densities and properties assume a converged wave function.'
    call WarningMessage(1,'KR-SA-GASSCF: the orbital optimization did not converge.')
    write(u6,'(1X,A,F18.10,A,ES11.3,A,ES11.3)') ' Not converged KR/KU-SA-GASSCF: E_SA = ', E_sa, &
      ' Ha | max|g_SA| = ', gmax_orb, ' | ||U^+U-I||_max = ', tr_err
  end if
  if (.not. is_ku) write(u6,'(1X,A,ES11.3)') ' Exact Kramers pairing residual max||psi_{2p} - T psi_{2p-1}|| = ', krm_err
  if (nRot > 0) write(u6,'(1X,A,ES11.3,A,I0,A,I0,A)') ' Orbital gradient 2-norm = ', gnorm_orb, ' | iterations: ', n_lbfgs, &
    ' L-BFGS, ', n_nr, ' trust-region Newton'
  if (n_lbfgs + n_nr > 0) write(u6,'(1X,A,ES11.3)') &
    ' Largest rise of E_SA between accepted steps (without state following) = ', e_rise
  if (need_hess) then
    write(u6,'(1X,A,ES11.3,A,I0)') ' Exact Hessian at the final point: lowest eigenvalue = ', hmin_final, &
      ', negative eigenvalues (< -1e-6) = ', n_neg
    if (n_neg > 0) then
      write(u6,'(6X,A)') 'The final point is a saddle point of the averaged energy, not a minimum. Directions of'
      write(u6,'(6X,A)') 'negative curvature along which the gradient has no component are not followed.'
      write(u6,'(6X,A,ES11.3,A,ES11.3,A)') 'Along the lowest eigenvector (steps of +-0.1): E(+) + E(-) - 2E = ', &
        e_plus + e_minus - Two * E_sa, ', E(+) - E(-) = ', e_plus - e_minus, ' hartree.'
      if (prof_even) then
        write(u6,'(6X,A)') 'The energy is even along it (to numerical precision), as along a direction that breaks an'
        write(u6,'(6X,A)') 'exact symmetry of the solution (for example by spin polarization): it decreases both ways.'
      else
        write(u6,'(6X,A)') 'The energy is not even along it. A small odd part points to an approximate symmetry (for'
        write(u6,'(6X,A)') 'example spin polarization with weak spin-orbit coupling); otherwise a lower stationary'
        write(u6,'(6X,A)') 'point of the same symmetry may exist.'
      end if
      if (igas_cvs > 0) write(u6,'(6X,A)') 'With KRCVs, core-excited states are saddle points of the averaged energy.'
      call WarningMessage(1,'KR-SA-GASSCF: the final orbitals are a saddle point of the averaged energy.')
    end if
  end if
  ! Time reversal and spin of the final state (densities, <S^2>, character of negative-curvature modes)
  call kr_final_analysis_kr()
  if (n_flip > 0) then
    write(u6,'(1X,A,I0,A,256(1X,I0))') ' State following changed the averaged roots ', n_flip, &
      ' time(s); the averaged CI roots are now:', iRoot_idx(1:nRoots)
    do i=1,nDet
      if (any(iRoot_idx(1:nRoots) == i)) cycle
      if (root_ene(i) < maxval(root_ene(iRoot_idx(1:nRoots)))) then
        write(u6,'(6X,A,I0,A)') 'CI root ', i, ' is not averaged but lies below the highest averaged root.'
      end if
    end do
  end if
  ! A group of degenerate roots split into averaged and not averaged ones: the averaged energy is not
  ! differentiable there, and the result depends on which of the degenerate roots are averaged
  if (kr_split_degenerate(nDet, nRoots, iRoot_idx(1:nRoots), root_ene)) then
    do i=1,nDet
      if (any(iRoot_idx(1:nRoots) == i)) cycle
      do j=1,nRoots
        if (abs(root_ene(iRoot_idx(j)) - root_ene(i)) <= 1.0e-8_wp) then
          write(u6,'(6X,A,I0,A,I0,A,ES11.3,A)') 'CI root ', iRoot_idx(j), ' is averaged and CI root ', i, &
            ' is not, but their energies differ by only ', abs(root_ene(iRoot_idx(j)) - root_ene(i)), ' hartree.'
        end if
      end do
    end do
    write(u6,'(6X,A)') 'The averaged roots split a group of degenerate roots (for example the components of a multiplet):'
    write(u6,'(6X,A)') 'the averaged energy is not differentiable there, and the result depends on which degenerate'
    write(u6,'(6X,A)') 'roots are averaged. Average all the roots of the group (CIROot).'
    call WarningMessage(1,'KR-SA-GASSCF: the averaged roots split a group of degenerate roots.')
  end if

  ! Test check only (environment variable MOLCAS_KRGAS_HESSCHECK set): compare the exact Hessian with
  ! central finite differences of the analytic gradient, and the gradient with central finite
  ! differences of the energy. Not used by the optimization.
  env_val = ''
  call get_environment_variable('MOLCAS_KRGAS_HESSCHECK', env_val)
  if (need_hess .and. (len_trim(env_val) > 0)) then
    call mma_allocate(dx_nr, nRot, nRot, Label='kr_Hfd')
    call build_cp_hessian_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                             nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, Jz_ref, &
                             is_ku, nPairs, pair_pq, nRot, U_sp, dx_nr, g_trial)
    f1 = maxval(abs(dx_nr(:,:) - M_cp(:,:)))
    write(u6,'(1X,A,ES11.3,A,ES11.3)') ' Hessian test check: max|H(exact) - H(finite differences)| = ', f1, &
      ' | max|H| = ', maxval(abs(M_cp(:,:)))
    call Add_Info('KRGAS_HESS_FDERR', [f1], 1, 6)
    f2 = maxval(abs(g_sa(1:nRot) - g_trial(1:nRot)))
    write(u6,'(1X,A,ES11.3,A,ES11.3)') ' Gradient test check: max|g(analytic) - g(finite differences of E)| = ', f2, &
      ' | max|g| = ', maxval(abs(g_sa(1:nRot)))
    call Add_Info('KRGAS_GRAD_FDERR', [f2], 1, 6)
    call mma_deallocate(dx_nr)
  end if

  ! Reorder selected roots iRoot_idx(1:nRoots) into leading slots of root_ene_trial & ci_trial for downstream RDM/ZVec/WFX
  do i=1,nRoots
    root_ene_trial(i) = root_ene(iRoot_idx(i))
  end do
  ! Save the energies on the RunFile (also without convergence, as RASSCF does)
  call Put_dScalar('Last energy', root_ene_trial(iRlxRoot))
  call Put_dArray('Last energies', root_ene_trial(1:nRoots), nRoots)
  ! Values compared by the test suite (pymolcas verify)
  call Add_Info('E_KRGAS', root_ene_trial(1:nRoots), nRoots, 8)
  call Add_Info('KRGAS_CONV', [merge(One, Zero, orb_conv)], 1, 1)
  if (need_hess) call Add_Info('KRGAS_HESS_NNEG', [real(n_neg, kind=wp)], 1, 1)

  ! ====================================================================
  ! Compute unrelaxed spinor 1-RDMs, transition spinor 1-RDMs, & Z-vector
  ! coupled-perturbed relaxed spinor 1-RDMs for ALL roots 1..nRoots!
  ! ====================================================================
  call mma_allocate(gamma_act_r, nact_sp, nact_sp, nRoots, Label='kr_gar')
  call mma_allocate(Gamma2_r, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_G2r')
  call mma_allocate(gamma_sa_full, nsp, nsp, Label='kr_gsf')
  call mma_allocate(D_sp_ci, nsp, nsp, nRoots, Label='kr_Dsc')
  call mma_allocate(D_sp_rlx, nsp, nsp, nRoots, Label='kr_Dsr')
  call mma_allocate(TDM_sp, nsp, nsp, nRoots, nRoots, Label='kr_Tsp')
  call mma_allocate(sa_occ_sp, nsp, Label='kr_soc')

  D_sp_ci(:,:,:) = CZ
  gamma_sa_full(:,:) = CZ
  do i=1,ncore_sp
    gamma_sa_full(i, i) = CO
  end do

  do i=1,nRoots
    do k=1,ncore_sp
      D_sp_ci(k, k, i) = CO
    end do
    p = iRoot_idx(i)
    call compute_active_1rdm_kr(nDet, det_bits, nact_sp, ci_vecs(:, p), ci_vecs(:, p), gamma_act_r(:,:,i))
    gamma_act_r(:,:,i) = Half * (gamma_act_r(:,:,i) + conjg(transpose(gamma_act_r(:,:,i))))
    D_sp_ci(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp, i) = gamma_act_r(:,:,i)
    gamma_sa_full(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp) = &
      gamma_sa_full(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp) + weights(i) * gamma_act_r(:,:,i)
  end do

  do i=1,nsp
    sa_occ_sp(i) = real(gamma_sa_full(i, i), kind=wp)
  end do

  TDM_sp(:,:,:,:) = CZ
  do i=1,nRoots
    do j=i+1,nRoots
      call compute_active_1rdm_kr(nDet, det_bits, nact_sp, ci_vecs(:, iRoot_idx(i)), ci_vecs(:, iRoot_idx(j)), &
                                  TDM_sp(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp, i, j))
      TDM_sp(:,:,j,i) = conjg(transpose(TDM_sp(:,:,i,j)))
    end do
  end do

  ! Coupled-Perturbed Quaternion Z-Vector Solution
  D_sp_rlx(:,:,:) = D_sp_ci(:,:,:)
  if ((.not. do_ci_only) .and. (nRot > 0)) then
    call mma_allocate(eri_tXvw, nact_sp, nsp, nact_sp, nact_sp, Label='kr_ztX')
    call mma_allocate(W_root, nsp, nsp, Label='kr_Wrt')
    call mma_allocate(g_roots, nRot, nRoots, Label='kr_grt')
    call mma_allocate(z_roots, nRot, nRoots, Label='kr_zrt')
    call mma_allocate(dH_ci, nDet, nDet, Label='kr_dHc')
    call mma_allocate(cbar_j, nDet, Label='kr_cbj')
    call mma_allocate(dgamma_ci, nact_sp, nact_sp, Label='kr_dgc')
    call mma_allocate(dgamma_orb, nsp, nsp, Label='kr_dgo')

    ! Precompute eri_tXvw in final converged U_sp via BLAS for all root orbital gradients g^(I)
    call compute_eri_tXvw_blas_kr(mk, nsp, nact_sp, act_off, .true., eri_mo, U_sp, eri_tXvw, Gamma2_r)

    do i=1,nRoots
      p = iRoot_idx(i)
      call compute_sa_active_2rdm_kr(nDet, det_bits, nact_sp, 1_iwp, [One], ci_vecs(:, p:p), &
                                     dgamma_ci, Gamma2_r)
      call build_generalized_fock_kr(mk, nsp, ncore_sp, nact_sp, act_off, eri_mo, U_sp, &
                                     F_core_sp, eri_tXvw, gamma_act_r(:,:,i), Gamma2_r, kappa_mat, W_root)
      call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_root, g_roots(:, i))
    end do

    ! Solve M_cp^T z^(I) = -g^(I) via SVD, with the exact CI-relaxed Hessian M_cp at the final point
    ! (kr_lin_derivs, computed after the final orientation above)
    rcond_cp = 1.0e-10_wp
    call svd_pinv_solve_kr(nRot, nRoots, transpose(M_cp), -g_roots, rcond_cp, z_roots, rank_cp, smin_cp, smax_cp)
    write(u6,'(1X,A,I0,A,I0,A,ES11.3,A,ES11.3)') ' Coupled-Perturbed Z-Vector SVD: rank = ', rank_cp, '/', nRot, &
      ' | sigma_min = ', smin_cp, ' | sigma_max = ', smax_cp

    do i=1,nRoots
      f1 = sqrt(sum(z_roots(:, i)**2))
      if (f1 < 1.0e-15_wp) cycle
      call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, z_roots(:, i), kappa_mat)

      ! 1. Orbital commutator relaxation: Delta gamma^{orb,(I)} = gamma_SA * kappa^T - kappa^T * gamma_SA
      dgamma_orb(:,:) = mm_kr(gamma_sa_full, transpose(kappa_mat)) - mm_kr(transpose(kappa_mat), gamma_sa_full)
      dgamma_orb(:,:) = Half * (dgamma_orb(:,:) + conjg(transpose(dgamma_orb(:,:))))

      ! 2. Coupled CI Z-vector relaxation from the directional derivative H'_ci[kappa^(I)], analytic
      call kr_lin_derivs(2_iwp, mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, nRoots, iRoot_idx(1:nRoots), &
                         weights(1:nRoots), h2c_ref, eri_mo, U_sp, root_ene, ci_vecs, is_ku, nPairs, pair_pq, nRot, &
                         g_sa(1:nRot), 1_iwp, z_roots(:, i:i), dum_r, dH_ci, chk_err, deg_cpl)

      dgamma_ci(:,:) = CZ
      do j=1,nRoots
        if (abs(weights(j)) < 1.0e-16_wp) cycle
        q = iRoot_idx(j)
        cbar_j(:) = CZ
        do a=1,nDet
          if (abs(root_ene(a) - root_ene(q)) > 1.0e-9_wp) then
            cbar_j(:) = cbar_j(:) - ci_vecs(:, a) * &
              (dot_product(ci_vecs(:, a), mm_kr(dH_ci, ci_vecs(:, q))) / (root_ene(a) - root_ene(q)))
          end if
        end do
        call compute_active_1rdm_kr(nDet, det_bits, nact_sp, cbar_j, ci_vecs(:, q), gamma_act_r(:,:,1))
        dgamma_ci(:,:) = dgamma_ci(:,:) + weights(j) * (gamma_act_r(:,:,1) + conjg(transpose(gamma_act_r(:,:,1))))
      end do
      dgamma_ci(:,:) = Half * (dgamma_ci(:,:) + conjg(transpose(dgamma_ci(:,:))))

      D_sp_rlx(:,:,i) = D_sp_ci(:,:,i) + dgamma_orb(:,:)
      D_sp_rlx(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp, i) = &
        D_sp_rlx(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp, i) + dgamma_ci(:,:)
      D_sp_rlx(:,:,i) = Half * (D_sp_rlx(:,:,i) + conjg(transpose(D_sp_rlx(:,:,i))))
    end do

    call mma_deallocate(dgamma_orb)
    call mma_deallocate(dgamma_ci)
    call mma_deallocate(cbar_j)
    call mma_deallocate(dH_ci)
    call mma_deallocate(M_cp)
    call mma_deallocate(g_mod)
    call mma_deallocate(s_tr)
    call mma_deallocate(Vh)
    call mma_deallocate(hev)
    call mma_deallocate(z_roots)
    call mma_deallocate(g_roots)
    call mma_deallocate(W_root)
    call mma_deallocate(eri_tXvw)
  end if

  ! ====================================================================
  ! Expectation values, transition moments, scalar MO projections, & NOs
  ! ====================================================================
  call mma_allocate(dip_sp, nsp, nsp, 3, Label='kr_dps')
  call mma_allocate(L_sp, nsp, nsp, 3, Label='kr_Lsp')
  call mma_allocate(S_spin_sp, nsp, nsp, 3, Label='kr_Ssp')
  call mma_allocate(dip_unrlx, 3, nRoots, Label='kr_du')
  call mma_allocate(dip_rlx, 3, nRoots, Label='kr_dr')
  call mma_allocate(dip_tr, 3, nRoots, nRoots, Label='kr_dtr')
  call mma_allocate(ang_tr, 3, nRoots, nRoots, Label='kr_atr')
  call mma_allocate(spin_tr, 3, nRoots, nRoots, Label='kr_str')
  call mma_allocate(zeeman_tr, 3, nRoots, nRoots, Label='kr_ztr')
  call mma_allocate(D_scal_ci, mk, mk, nRoots, Label='kr_Dsc2')
  call mma_allocate(D_scal_rlx, mk, mk, nRoots, Label='kr_Dsr2')
  call mma_allocate(D_sz_ci, mk, mk, nRoots, Label='kr_Dsz')
  call mma_allocate(st_label, nRoots, Label='kr_slb')

  do a=1,3
    dip_sp(:,:,a) = mm_kr(conjg(transpose(U_sp)), mm_kr(dip_ref(:,:,a), U_sp))
    L_sp(:,:,a) = mm_kr(conjg(transpose(U_sp)), mm_kr(L_ref(:,:,a), U_sp))
    S_spin_sp(:,:,a) = mm_kr(conjg(transpose(U_sp)), mm_kr(S_spin_ref(:,:,a), U_sp))
  end do

  D_scal_ci(:,:,:) = Zero
  D_scal_rlx(:,:,:) = Zero
  D_sz_ci(:,:,:) = Zero
  dip_unrlx(:,:) = Zero
  dip_rlx(:,:) = Zero
  dip_tr(:,:,:) = CZ
  ang_tr(:,:,:) = CZ
  spin_tr(:,:,:) = CZ
  zeeman_tr(:,:,:) = CZ

  do i=1,nRoots
    write(st_label(i), '(A,I0)') 'KR_SP_', i

    ! Project spinor 1-RDMs onto orthonormal scalar MO basis {phi_1 .. phi_mk}:
    ! rho(r) = sum_{P,Q} D_{PQ} psi_P^+(r) psi_Q(r) -> D_scal(m,n) = Re sum_{P,Q} (U^*_{ma,P} U_{na,Q} + U^*_{mb,P} U_{nb,Q}) D_{PQ}
    ! Wait: D_sp_ci(P, Q) = <a^+_P a_Q>, and rho(r) = <psi^+(r) psi(r)> = sum_{P,Q} psi_P^*(r) psi_Q(r) <a^+_P a_Q>!
    ! Let's check: for 1 occupied spinor P=1, D_{11}=1, psi_1(r) = sum_m phi_m(r) U_{m,1}:
    ! psi_1^*(r) psi_1(r) = sum_{m,n} phi_m(r) phi_n(r) (U^*_{ma,1} U_{na,1} + U^*_{mb,1} U_{nb,1})! Exact!
    do q=1,nsp
      do p=1,nsp
        if ((abs(D_sp_ci(p,q,i)) < 1.0e-18_wp) .and. (abs(D_sp_rlx(p,q,i)) < 1.0e-18_wp)) cycle
        do s=1,mk
          do r=1,mk
            D_scal_ci(r, s, i) = D_scal_ci(r, s, i) + real( &
              (conjg(U_sp(2*r-1, p)) * U_sp(2*s-1, q) + conjg(U_sp(2*r, p)) * U_sp(2*s, q)) * D_sp_ci(p, q, i), kind=wp)
            D_scal_rlx(r, s, i) = D_scal_rlx(r, s, i) + real( &
              (conjg(U_sp(2*r-1, p)) * U_sp(2*s-1, q) + conjg(U_sp(2*r, p)) * U_sp(2*s, q)) * D_sp_rlx(p, q, i), kind=wp)
            D_sz_ci(r, s, i) = D_sz_ci(r, s, i) + real( &
              (conjg(U_sp(2*r-1, p)) * U_sp(2*s-1, q) - conjg(U_sp(2*r, p)) * U_sp(2*s, q)) * D_sp_ci(p, q, i), kind=wp)
          end do
        end do
      end do
    end do
    D_scal_ci(:,:,i) = Half * (D_scal_ci(:,:,i) + transpose(D_scal_ci(:,:,i)))
    D_scal_rlx(:,:,i) = Half * (D_scal_rlx(:,:,i) + transpose(D_scal_rlx(:,:,i)))
    D_sz_ci(:,:,i) = Half * (D_sz_ci(:,:,i) + transpose(D_sz_ci(:,:,i)))

    do a=1,3
      dip_unrlx(a, i) = dip_nuc(a) + real(sum(dip_sp(:,:,a) * D_sp_ci(:,:,i)), kind=wp)
      dip_rlx(a, i)   = dip_nuc(a) + real(sum(dip_sp(:,:,a) * D_sp_rlx(:,:,i)), kind=wp)
      dip_tr(a, i, i) = cmplx(dip_unrlx(a, i), Zero, kind=wp)
      ang_tr(a, i, i) = sum(L_sp(:,:,a) * D_sp_ci(:,:,i))
      spin_tr(a, i, i) = sum(S_spin_sp(:,:,a) * D_sp_ci(:,:,i))
      zeeman_tr(a, i, i) = Half * (ang_tr(a, i, i) + g_elec * spin_tr(a, i, i))
    end do

    do j=i+1,nRoots
      do a=1,3
        dip_tr(a, i, j) = sum(dip_sp(:,:,a) * TDM_sp(:,:,i,j))
        dip_tr(a, j, i) = conjg(dip_tr(a, i, j))
        ang_tr(a, i, j) = sum(L_sp(:,:,a) * TDM_sp(:,:,i,j))
        ang_tr(a, j, i) = conjg(ang_tr(a, i, j))
        spin_tr(a, i, j) = sum(S_spin_sp(:,:,a) * TDM_sp(:,:,i,j))
        spin_tr(a, j, i) = conjg(spin_tr(a, i, j))
        zeeman_tr(a, i, j) = Half * (ang_tr(a, i, j) + g_elec * spin_tr(a, i, j))
        zeeman_tr(a, j, i) = conjg(zeeman_tr(a, i, j))
      end do
    end do
  end do

  ! Print comprehensive table of spinor roots, splittings, and unrelaxed vs Z-vector relaxed dipoles
  write(u6,*)
  write(u6,'(1X,A)') repeat('-', 96)
  write(u6,'(1X,A)') ' Root      Energy (Hartree)      dE (cm^-1)      mu_z(CI) (au)     mu_z(ZVec) (au)     <J_z/Z_z>'
  write(u6,'(1X,A)') repeat('-', 96)
  do i=1,nRoots
    write(u6,'(1X,I4,3X,F20.12,2X,F13.4,3(2X,F16.10))') &
      i, root_ene_trial(i), (root_ene_trial(i) - root_ene_trial(1)) * auTocm, dip_unrlx(3, i), dip_rlx(3, i), &
      Two * real(zeeman_tr(3, i, i), kind=wp)
  end do
  write(u6,'(1X,A)') repeat('-', 96)
  ! Relaxed dipole moments for the test suite, where they are defined
  if (orb_conv .and. (.not. do_ci_only)) call Add_Info('KRGAS_DIPZ_RLX', [(dip_rlx(3, i), i=1,nRoots)], nRoots, 6)

  ! Natural orbitals of ground spinor root 1 for core AIMAll <Molecular Orbital ...> tags
  call mma_allocate(U_no, mk, mk, Label='kr_Uno')
  call mma_allocate(no_occ, mk, Label='kr_noc')
  call mma_allocate(no_ene, mk, Label='kr_nen')
  call mma_allocate(C_prim_no, nPrim_wfx, mk, Label='kr_Cpno')
  call dsyev_wrap_kr(mk, -D_scal_ci(:,:,1), no_occ, U_no)
  no_occ(:) = -no_occ(:)
  do p=1,mk
    if (abs(no_occ(p)) < 1.0e-15_wp) no_occ(p) = Zero
  end do
  no_cnt = 0
  do p=1,mk
    if (no_occ(p) > 1.0e-12_wp) no_cnt = p
  end do
  if (no_cnt == 0) no_cnt = min(mk, max(1_iwp, (ncore_sp + nact_el + 1)/2))
  C_prim_no(:,:) = mm_kr(C_prim, U_no)
  do p=1,mk
    no_ene(p) = Half * (eps_sp(2*p - 1) + eps_sp(2*p))
  end do

  nElec_tot = ncore_sp + nact_el
  nAlpha_wfx = (nElec_tot + 1) / 2
  nBeta_wfx = nElec_tot - nAlpha_wfx
  mult_wfx = (nAlpha_wfx - nBeta_wfx) + 1
  net_chg = sum(charges(1:nNuc)) - real(nElec_tot, kind=wp)
  T1_kin = sum(Tkin_mo(:,:) * D_scal_ci(:,:,1))
  if (abs(T1_kin) > 1.0e-12_wp) then
    virial1 = -(root_ene_trial(1) - T1_kin) / T1_kin
  else
    virial1 = Two
  end if

  ! ====================================================================
  ! Export AIM-WFX-3.0 / Spinor PGA-WFX-2.0 (.krgas.wfx & $MOLCAS_WFX_FILE)
  ! and/or run direct in-memory AIM + 3D punctured-Maxwell IQA (KRAIm)
  ! ====================================================================
#if defined(_AIM_WFX_) || defined(_AIM_DIRECT_)
  if (do_wfx .or. do_aim) then
    wfx_aim_blk: block
      logical(kind=iwp) :: has_act_2rdm, can_proj_sub
      integer(kind=iwp) :: ncore_p_wfx, na2_p, na2_sp, pq_i, rs_i
#ifdef _AIM_DIRECT_
      integer(kind=iwp) :: potential
#endif
      real(kind=wp) :: eps_proj_wfx
      integer(kind=iwp), allocatable :: act_idx_wfx(:), prim_lxyz_wfx(:,:)
      real(kind=wp), allocatable :: P_core_wfx(:,:), P_act_wfx(:,:), H_sub_wfx(:,:), ev_sub_wfx(:)
      real(kind=wp), allocatable :: U_orb_wfx(:,:), C_prim_wfx(:,:), D_ci_wfx(:,:,:), D_rlx_wfx(:,:,:), D_sz_wfx(:,:,:)
      real(kind=wp), allocatable :: p2_act_flat(:)
      complex(kind=wp), allocatable :: U_sp_wfx(:,:), gamma_tmp_act(:,:)
      complex(kind=wp), allocatable :: B_act_wfx(:,:), G2_sp_mat(:,:), T_act_wfx(:,:), P2_c_mat(:,:)

      call mma_allocate(P_core_wfx, mk, mk, Label='kr_Pcw')
      call mma_allocate(P_act_wfx, mk, mk, Label='kr_Paw')
      call mma_allocate(H_sub_wfx, mk, mk, Label='kr_Hsw')
      call mma_allocate(ev_sub_wfx, mk, Label='kr_esw')
      call mma_allocate(U_orb_wfx, mk, mk, Label='kr_Uow')
      call mma_allocate(C_prim_wfx, nPrim_wfx, mk, Label='kr_Cpw')
      call mma_allocate(U_sp_wfx, nsp, nsp, Label='kr_Usw')
      call mma_allocate(D_ci_wfx, mk, mk, nRoots, Label='kr_Dcw')
      call mma_allocate(D_rlx_wfx, mk, mk, nRoots, Label='kr_Drw')
      call mma_allocate(D_sz_wfx, mk, mk, nRoots, Label='kr_Dzw')
      call mma_allocate(act_idx_wfx, max(1_iwp, nact_p), Label='kr_aiw')
      call mma_allocate(p2_act_flat, max(1_iwp, nact_p*nact_p*nact_p*nact_p), Label='kr_p2f')
      call mma_allocate(prim_lxyz_wfx, 3_iwp, nPrim_wfx, Label='kr_plx')

      do k=1,nPrim_wfx
        prim_lxyz_wfx(1, k) = WFX_LXYZ(1, prim_typ(k))
        prim_lxyz_wfx(2, k) = WFX_LXYZ(2, prim_typ(k))
        prim_lxyz_wfx(3, k) = WFX_LXYZ(3, prim_typ(k))
      end do

      ncore_p_wfx = nfro_p + nish_p
      P_core_wfx(:,:) = Zero
      P_act_wfx(:,:)  = Zero
      do q=1,mk
        do p=1,mk
          do k=1,ncore_sp
            P_core_wfx(p, q) = P_core_wfx(p, q) + Half * real( &
              U_sp(2*p-1, k) * conjg(U_sp(2*q-1, k)) + U_sp(2*p, k) * conjg(U_sp(2*q, k)), kind=wp)
          end do
          do k=act_off+1,act_off+nact_sp
            P_act_wfx(p, q) = P_act_wfx(p, q) + Half * real( &
              U_sp(2*p-1, k) * conjg(U_sp(2*q-1, k)) + U_sp(2*p, k) * conjg(U_sp(2*q, k)), kind=wp)
          end do
        end do
      end do
      P_core_wfx(:,:) = Half * (P_core_wfx(:,:) + transpose(P_core_wfx(:,:)))
      P_act_wfx(:,:)  = Half * (P_act_wfx(:,:)  + transpose(P_act_wfx(:,:)))
      eps_proj_wfx = max( &
        maxval(abs(mm_kr(P_core_wfx, P_core_wfx) - P_core_wfx)), &
        maxval(abs(mm_kr(P_act_wfx,  P_act_wfx)  - P_act_wfx)))

      has_act_2rdm = .false.
      act_idx_wfx(:) = 1_iwp
      p2_act_flat(:) = Zero
      can_proj_sub = (.not. is_ku) .and. (eps_proj_wfx < 1.0e-7_wp)
      if (can_proj_sub) then
        H_sub_wfx(:,:) = -Two * P_core_wfx(:,:) - P_act_wfx(:,:)
        call dsyev_wrap_kr(mk, H_sub_wfx, ev_sub_wfx, U_orb_wfx)
        if (ncore_p_wfx > 0) then
          if (maxval(abs(ev_sub_wfx(1:ncore_p_wfx) + Two)) > 1.0e-6_wp) can_proj_sub = .false.
        end if
        if (nact_p > 0) then
          if (maxval(abs(ev_sub_wfx(ncore_p_wfx+1:ncore_p_wfx+nact_p) + One)) > 1.0e-6_wp) can_proj_sub = .false.
        end if
      end if

      if (can_proj_sub) then
        C_prim_wfx(:,:) = mm_kr(C_prim, U_orb_wfx)
        U_sp_wfx(:,:) = CZ
        do k=1,nsp
          do p=1,mk
            do q=1,mk
              U_sp_wfx(2*p-1, k) = U_sp_wfx(2*p-1, k) + cmplx(U_orb_wfx(q, p), Zero, kind=wp) * U_sp(2*q-1, k)
              U_sp_wfx(2*p,   k) = U_sp_wfx(2*p,   k) + cmplx(U_orb_wfx(q, p), Zero, kind=wp) * U_sp(2*q,   k)
            end do
          end do
        end do
        do i=1,nRoots
          D_ci_wfx(:,:,i)  = mm_kr(transpose(U_orb_wfx), mm_kr(D_scal_ci(:,:,i), U_orb_wfx))
          D_rlx_wfx(:,:,i) = mm_kr(transpose(U_orb_wfx), mm_kr(D_scal_rlx(:,:,i), U_orb_wfx))
          D_sz_wfx(:,:,i)  = mm_kr(transpose(U_orb_wfx), mm_kr(D_sz_ci(:,:,i), U_orb_wfx))
          D_ci_wfx(:,:,i)  = Half * (D_ci_wfx(:,:,i)  + transpose(D_ci_wfx(:,:,i)))
          D_rlx_wfx(:,:,i) = Half * (D_rlx_wfx(:,:,i) + transpose(D_rlx_wfx(:,:,i)))
          D_sz_wfx(:,:,i)  = Half * (D_sz_wfx(:,:,i)  + transpose(D_sz_wfx(:,:,i)))
        end do
        if (nact_p > 0) then
          has_act_2rdm = .true.
          do p=1,nact_p
            act_idx_wfx(p) = ncore_p_wfx + p
          end do
          na2_p  = nact_p * nact_p
          na2_sp = nact_sp * nact_sp
          call mma_allocate(gamma_tmp_act, nact_sp, nact_sp, Label='kr_gta')
          call mma_allocate(B_act_wfx, na2_p, na2_sp, Label='kr_Baw')
          call mma_allocate(G2_sp_mat, na2_sp, na2_sp, Label='kr_G2m')
          call mma_allocate(T_act_wfx, na2_p, na2_sp, Label='kr_Taw')
          call mma_allocate(P2_c_mat, na2_p, na2_p, Label='kr_P2m')

          p = iRoot_idx(1)
          call compute_sa_active_2rdm_kr(nDet, det_bits, nact_sp, 1_iwp, [One], ci_vecs(:, p:p), &
                                         gamma_tmp_act, Gamma2_r)
          do s=1,nact_sp
            do r=1,nact_sp
              rs_i = r + (s - 1) * nact_sp
              do q=1,nact_p
                do p=1,nact_p
                  pq_i = p + (q - 1) * nact_p
                  B_act_wfx(pq_i, rs_i) = &
                    conjg(U_sp_wfx(2*(ncore_p_wfx+p)-1, act_off+r)) * U_sp_wfx(2*(ncore_p_wfx+q)-1, act_off+s) + &
                    conjg(U_sp_wfx(2*(ncore_p_wfx+p),   act_off+r)) * U_sp_wfx(2*(ncore_p_wfx+q),   act_off+s)
                end do
              end do
              do q=1,nact_sp
                do p=1,nact_sp
                  pq_i = p + (q - 1) * nact_sp
                  G2_sp_mat(pq_i, rs_i) = Gamma2_r(p, q, r, s)
                end do
              end do
            end do
          end do

          T_act_wfx(:,:) = mm_kr(B_act_wfx, G2_sp_mat)
          P2_c_mat(:,:)  = mm_kr(T_act_wfx, transpose(B_act_wfx))

          k = 0
          do p=1,nact_p
            do q=1,nact_p
              do r=1,nact_p
                do s=1,nact_p
                  k = k + 1
                  p2_act_flat(k) = Quart * real( &
                    P2_c_mat(p + (q-1)*nact_p, r + (s-1)*nact_p) + &
                    P2_c_mat(q + (p-1)*nact_p, r + (s-1)*nact_p) + &
                    P2_c_mat(p + (q-1)*nact_p, s + (r-1)*nact_p) + &
                    P2_c_mat(q + (p-1)*nact_p, s + (r-1)*nact_p), kind=wp)
                end do
              end do
            end do
          end do

          call mma_deallocate(P2_c_mat)
          call mma_deallocate(T_act_wfx)
          call mma_deallocate(G2_sp_mat)
          call mma_deallocate(B_act_wfx)
          call mma_deallocate(gamma_tmp_act)
        end if
      else
        C_prim_wfx(:,:)  = C_prim(:,:)
        U_sp_wfx(:,:)    = U_sp(:,:)
        D_ci_wfx(:,:,:)  = D_scal_ci(:,:,:)
        D_rlx_wfx(:,:,:) = D_scal_rlx(:,:,:)
        D_sz_wfx(:,:,:)  = D_sz_ci(:,:,:)
      end if

      ext_wfx_path = ''
#ifdef _AIM_WFX_
      if (do_wfx) then
        lu_wfx = IsFreeUnit(81)
        call molcas_open(lu_wfx, 'KRGASWFX')
        call write_krgas_wfx_stream(lu_wfx, title_str, rel_ham_str, is_ku, nNuc, atnums, charges, coords, &
          nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), prim_exp(1:nPrim_wfx), mk, C_prim_wfx, &
          no_cnt, C_prim_no(:, 1:no_cnt), no_occ(1:no_cnt), no_ene(1:no_cnt), nElec_tot, nAlpha_wfx, nBeta_wfx, net_chg, &
          mult_wfx, root_ene_trial(1), virial1, efield, bfield, efg, &
          nfro_p, nish_p, ngas, gas_pairs(1:ngas), cum_min(1:ngas), cum_max(1:ngas), nact_p, nsec_p, nact_el, &
          nsp, space_lbl, eps_sp, sa_occ_sp, U_sp_wfx, &
          nRoots, weights(1:nRoots), root_ene_trial(1:nRoots), st_label, &
          D_ci_wfx, D_rlx_wfx, D_sz_wfx, has_act_2rdm, act_idx_wfx, p2_act_flat, &
          D_sp_ci, D_sp_rlx, TDM_sp, &
          dip_unrlx, dip_rlx, dip_tr, ang_tr, spin_tr, zeeman_tr)
        close(lu_wfx)

        call get_environment_variable('MOLCAS_WFX_FILE', ext_wfx_path)
        if (len_trim(ext_wfx_path) > 0) then
          lu_ext = IsFreeUnit(82)
          call molcas_open_ext2(lu_ext, trim(ext_wfx_path), 'SEQUENTIAL', 'FORMATTED', &
                                iostat_wfx, .false., 1, 'REPLACE', is_error_wfx)
          if (is_error_wfx) then
            write(u6,'(3a,i0)') 'KR-SA-GASSCF WFX: Error opening external WFX file "', &
                                trim(ext_wfx_path), '", iostat=', iostat_wfx
            call Abend()
          end if
          call write_krgas_wfx_stream(lu_ext, title_str, rel_ham_str, is_ku, nNuc, atnums, charges, coords, &
            nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), prim_exp(1:nPrim_wfx), mk, C_prim_wfx, &
            no_cnt, C_prim_no(:, 1:no_cnt), no_occ(1:no_cnt), no_ene(1:no_cnt), nElec_tot, nAlpha_wfx, nBeta_wfx, net_chg, &
            mult_wfx, root_ene_trial(1), virial1, efield, bfield, efg, &
            nfro_p, nish_p, ngas, gas_pairs(1:ngas), cum_min(1:ngas), cum_max(1:ngas), nact_p, nsec_p, nact_el, &
            nsp, space_lbl, eps_sp, sa_occ_sp, U_sp_wfx, &
            nRoots, weights(1:nRoots), root_ene_trial(1:nRoots), st_label, &
            D_ci_wfx, D_rlx_wfx, D_sz_wfx, has_act_2rdm, act_idx_wfx, p2_act_flat, &
            D_sp_ci, D_sp_rlx, TDM_sp, &
            dip_unrlx, dip_rlx, dip_tr, ang_tr, spin_tr, zeeman_tr)
          close(lu_ext)
          write(u6,'(1X,A,A)') 'AIM-WFX-3.0 / PGA-WFX-2.0 Spinor WFX exported to ', trim(ext_wfx_path)
        end if
      end if
#else
      if (do_wfx) then
        write(u6,'(1X,A)') 'KR-SA-GASSCF: AIM_WFX support is disabled in this build.'
      end if
#endif

#ifdef _AIM_DIRECT_
      if (do_aim) then
        potential = aim_potential_atoms(nNuc,coords)
        call run_molcas_aim_in_memory( &
          'KR-SA-GASSCF', trim(st_label(1))//' (ZVEC_RELAXED)', root_ene_trial(1), &
          nNuc, atnums, charges, coords, &
          nPrim_wfx, prim_cnt(1:nPrim_wfx), prim_typ(1:nPrim_wfx), prim_lxyz_wfx, prim_exp(1:nPrim_wfx), &
          mk, C_prim_wfx, D_rlx_wfx(:,:,1), &
          has_act_2rdm, nact_p, act_idx_wfx, p2_act_flat, potential == AIM_POTENTIAL_ECP, &
          potential == AIM_POTENTIAL_FRAGMENT, trim(ext_wfx_path))
      end if
#else
      if (do_aim) then
        write(u6,'(1X,A)') 'KR-SA-GASSCF: AIM_DIRECT in-memory bridge is disabled in this build.'
      end if
#endif

      call mma_deallocate(prim_lxyz_wfx)
      call mma_deallocate(p2_act_flat)
      call mma_deallocate(act_idx_wfx)
      call mma_deallocate(D_sz_wfx)
      call mma_deallocate(D_rlx_wfx)
      call mma_deallocate(D_ci_wfx)
      call mma_deallocate(U_sp_wfx)
      call mma_deallocate(C_prim_wfx)
      call mma_deallocate(U_orb_wfx)
      call mma_deallocate(ev_sub_wfx)
      call mma_deallocate(H_sub_wfx)
      call mma_deallocate(P_act_wfx)
      call mma_deallocate(P_core_wfx)
    end block wfx_aim_blk
    if (.false.) write(u6,*) env_val
  end if
#else
  if (do_wfx) then
    write(u6,'(1X,A)') 'KR-SA-GASSCF: AIM_WFX support is disabled in this build.'
  end if
  if (do_aim) then
    write(u6,'(1X,A)') 'KR-SA-GASSCF: AIM_DIRECT in-memory bridge is disabled in this build.'
  end if
  if (.false.) write(u6,*) env_val
#endif

  ! ====================================================================
  ! Write $Project.krgas.h5 for Python molcas_to_wfx.py HDF5 workflow
  ! ====================================================================
#ifdef _HDF5_
  h5id = mh5_create_file('KRGASH5')
  call mh5_init_attr(h5id, 'MOLCAS_MODULE', 'KR-SA-GASSCF')
  call mh5_init_attr(h5id, 'RELATIVISTIC_HAMILTONIAN', trim(rel_ham_str))
  call mh5_init_attr(h5id, 'KRAMERS_MODE', merge('KU', 'KR', is_ku))
  call mh5_init_attr(h5id, 'N_KRAMERS_PAIRS', mk)
  call mh5_init_attr(h5id, 'N_SPINORS', nsp)
  call mh5_init_attr(h5id, 'N_FRO_PAIRS', nfro_p)
  call mh5_init_attr(h5id, 'N_ISH_PAIRS', nish_p)
  call mh5_init_attr(h5id, 'N_GAS', ngas)
  call mh5_init_attr(h5id, 'N_ACT_PAIRS', nact_p)
  call mh5_init_attr(h5id, 'N_SEC_PAIRS', nsec_p)
  call mh5_init_attr(h5id, 'N_ACT_ELEC', nact_el)
  call mh5_init_attr(h5id, 'N_DET', nDet)
  call mh5_init_attr(h5id, 'N_ROOTS', nRoots)
  call mh5_init_attr(h5id, 'MAX_ORB_GRAD', gmax_orb)
  call mh5_init_attr(h5id, 'ORB_GRAD_NORM', gnorm_orb)
  call mh5_init_attr(h5id, 'ORB_CONVERGED', merge(1_iwp, 0_iwp, orb_conv))
  call mh5_init_attr(h5id, 'HESSIAN_LOWEST_EIG', hmin_final)
  call mh5_init_attr(h5id, 'HESSIAN_N_NEGATIVE', n_neg)

  call run2h5_molinfo(h5id)
  call one2h5_ovlmat(h5id, nSym_l, nBas_l)
  call one2h5_crtmom(h5id, nSym_l, nBas_l)

  dset_id = mh5_create_dset_int(h5id, 'GAS_SPEC', 2, [ngas, 3_iwp])
  call mh5_put_dset(dset_id, reshape([gas_pairs(1:ngas), cum_min(1:ngas), cum_max(1:ngas)], [ngas, 3_iwp]))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'REF_MO_SO', 2, [nbast, mk])
  call mh5_put_dset(dset_id, C_so)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'EXT_FIELDS', 1, [12_iwp])
  call mh5_put_dset(dset_id, [efield(1), efield(2), efield(3), bfield(1), bfield(2), bfield(3), &
                              efg(1), efg(2), efg(3), efg(4), efg(5), efg(6)])
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'ROOT_ENERGIES', 1, [nRoots])
  call mh5_put_dset(dset_id, root_ene_trial(1:nRoots))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'SA_WEIGHTS', 1, [nRoots])
  call mh5_put_dset(dset_id, weights(1:nRoots))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'SPINOR_ENERGIES', 1, [nsp])
  call mh5_put_dset(dset_id, eps_sp)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'SPINOR_SA_OCC', 1, [nsp])
  call mh5_put_dset(dset_id, sa_occ_sp)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_str(h5id, 'SPINOR_SPACE_LABELS', 1, [nsp], 8_iwp)
  call mh5_put_dset(dset_id, space_lbl)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'U_SPINOR_REAL', 2, [nsp, nsp])
  call mh5_put_dset(dset_id, real(U_sp, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'U_SPINOR_IMAG', 2, [nsp, nsp])
  call mh5_put_dset(dset_id, aimag(U_sp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SCAL_CI', 3, [mk, mk, nRoots])
  call mh5_put_dset(dset_id, D_scal_ci)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SCAL_RLX', 3, [mk, mk, nRoots])
  call mh5_put_dset(dset_id, D_scal_rlx)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SZ_CI', 3, [mk, mk, nRoots])
  call mh5_put_dset(dset_id, D_sz_ci)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SPINOR_CI_REAL', 3, [nsp, nsp, nRoots])
  call mh5_put_dset(dset_id, real(D_sp_ci, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SPINOR_CI_IMAG', 3, [nsp, nsp, nRoots])
  call mh5_put_dset(dset_id, aimag(D_sp_ci))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SPINOR_RLX_REAL', 3, [nsp, nsp, nRoots])
  call mh5_put_dset(dset_id, real(D_sp_rlx, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'D_SPINOR_RLX_IMAG', 3, [nsp, nsp, nRoots])
  call mh5_put_dset(dset_id, aimag(D_sp_rlx))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'TDM_SPINOR_REAL', 3, [nsp, nsp, nRoots*nRoots])
  call mh5_put_dset(dset_id, reshape(real(TDM_sp, kind=wp), [nsp, nsp, nRoots*nRoots]))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'TDM_SPINOR_IMAG', 3, [nsp, nsp, nRoots*nRoots])
  call mh5_put_dset(dset_id, reshape(aimag(TDM_sp), [nsp, nsp, nRoots*nRoots]))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'DIPOLE_UNRELAXED', 2, [3_iwp, nRoots])
  call mh5_put_dset(dset_id, dip_unrlx)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'DIPOLE_RELAXED', 2, [3_iwp, nRoots])
  call mh5_put_dset(dset_id, dip_rlx)
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'DIPOLE_TR_REAL', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, real(dip_tr, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'DIPOLE_TR_IMAG', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, aimag(dip_tr))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'ANGMOM_TR_REAL', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, real(ang_tr, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'ANGMOM_TR_IMAG', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, aimag(ang_tr))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'SPIN_TR_REAL', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, real(spin_tr, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'SPIN_TR_IMAG', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, aimag(spin_tr))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'ZEEMAN_TR_REAL', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, real(zeeman_tr, kind=wp))
  call mh5_close_dset(dset_id)

  dset_id = mh5_create_dset_real(h5id, 'ZEEMAN_TR_IMAG', 3, [3_iwp, nRoots, nRoots])
  call mh5_put_dset(dset_id, aimag(zeeman_tr))
  call mh5_close_dset(dset_id)

  call mh5_close_file(h5id)
#endif

  ! Cleanup all allocations
  if (allocated(root_s2)) call mma_deallocate(root_s2)
  call mma_deallocate(C_prim_no)
  call mma_deallocate(no_ene)
  call mma_deallocate(no_occ)
  call mma_deallocate(U_no)
  call mma_deallocate(st_label)
  call mma_deallocate(D_sz_ci)
  call mma_deallocate(D_scal_rlx)
  call mma_deallocate(D_scal_ci)
  call mma_deallocate(zeeman_tr)
  call mma_deallocate(spin_tr)
  call mma_deallocate(ang_tr)
  call mma_deallocate(dip_tr)
  call mma_deallocate(dip_rlx)
  call mma_deallocate(dip_unrlx)
  call mma_deallocate(S_spin_sp)
  call mma_deallocate(L_sp)
  call mma_deallocate(dip_sp)
  call mma_deallocate(sa_occ_sp)
  call mma_deallocate(TDM_sp)
  call mma_deallocate(D_sp_rlx)
  call mma_deallocate(D_sp_ci)
  call mma_deallocate(gamma_sa_full)
  call mma_deallocate(Gamma2_r)
  call mma_deallocate(gamma_act_r)
  call mma_deallocate(eps_sp)
  call mma_deallocate(ci_sel)
  call mma_deallocate(g_trial)
  call mma_deallocate(g_prev)
  call mma_deallocate(g_sa)
  call mma_deallocate(W_sa)
  call mma_deallocate(F_tot_sp)
  call mma_deallocate(F_core_sp)
  call mma_deallocate(H_ci)
  call mma_deallocate(ci_trial)
  call mma_deallocate(ci_vecs)
  call mma_deallocate(root_ene_trial)
  call mma_deallocate(root_ene)
  call mma_deallocate(expK)
  call mma_deallocate(kappa_mat)
  call mma_deallocate(U_trial)
  call mma_deallocate(U_sp)
  call mma_deallocate(Jz_ref)
  call mma_deallocate(S_spin_ref)
  call mma_deallocate(L_ref)
  call mma_deallocate(dip_ref)
  call mma_deallocate(h2c_ref)
  call mma_deallocate(eri_mo)
  call mma_deallocate(so_use_mo)
  call mma_deallocate(bp1e_mo)
  call mma_deallocate(L_mo)
  call mma_deallocate(amfi_mo)
  call mma_deallocate(dip_mo)
  call mma_deallocate(h1_mo)
  call mma_deallocate(Vne_mo)
  call mma_deallocate(Tkin_mo)
  call mma_deallocate(S_pchk)
  call mma_deallocate(S_mo)
  call mma_deallocate(bp1e_prim)
  call mma_deallocate(L_prim)
  call mma_deallocate(Vne_prim)
  call mma_deallocate(Tkin_prim)
  call mma_deallocate(S_prim)
  call mma_deallocate(C_prim)
  call mma_deallocate(C_desym)
  call mma_deallocate(C_so)
  call mma_deallocate(ang_so)
  call mma_deallocate(amfi_so)
  call mma_deallocate(dip_nuc)
  call mma_deallocate(dip_so)
  call mma_deallocate(h1_so)
  call mma_deallocate(S_so)
  call mma_deallocate(T_prim_desym)
  call mma_deallocate(prim_exp)
  call mma_deallocate(prim_typ)
  call mma_deallocate(prim_cnt)
  call mma_deallocate(prim_norm)
  call mma_deallocate(prims)
  call mma_deallocate(prim_ids)
  call mma_deallocate(sm)
  call mma_deallocate(bf_ids)
  call mma_deallocate(coords)
  call mma_deallocate(charges)
  call mma_deallocate(atnums)
  call mma_deallocate(pair_pq)
  call mma_deallocate(space_lbl)
  call mma_deallocate(space_id_p)
  call mma_deallocate(det_bits)
  call mma_deallocate(weights)
  call mma_deallocate(iRoot_idx)

contains

  subroutine kr_hessian_at_kr()
    ! Exact Hessian at U_sp (from the CI eigenpairs root_ene, ci_vecs of the evaluation at U_sp) and its
    ! eigen-decomposition. The Hellmann-Feynman energy derivatives along every rotation must reproduce
    ! the gradient of the generalized Fock matrix; a mismatch is an internal error.
    real(kind=wp) :: tol
    call kr_lin_derivs(1_iwp, mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, nRoots, iRoot_idx(1:nRoots), &
                       weights(1:nRoots), h2c_ref, eri_mo, U_sp, root_ene, ci_vecs, is_ku, nPairs, pair_pq, nRot, &
                       g_sa(1:nRot), 0_iwp, dum_r, M_cp, dum_c, chk_err, deg_cpl)
    tol = 1.0e-9_wp + 1.0e-6_wp * maxval(abs(g_sa(1:nRot)))
    if (.not. (chk_err <= tol)) then
      write(u6,'(1X,A,ES11.3)') 'KR-SA-GASSCF: the analytic derivatives disagree with the gradient, max error =', chk_err
      call WarningMessage(2,'KR-SA-GASSCF: inconsistent analytic derivatives (internal error).')
      call Abend()
    end if
    if (deg_cpl > 1.0e-8_wp) then
      write(u6,'(1X,A,ES11.3)') 'KR-SA-GASSCF: an averaged root is degenerate with a root of another weight, coupling =', deg_cpl
      call WarningMessage(1,'KR-SA-GASSCF: the averaged energy is not differentiable (degenerate roots of different weight).')
    end if
    call dsyev_wrap_kr(nRot, M_cp, hev, Vh)
    hess_cur = .true.
  end subroutine kr_hessian_at_kr

  subroutine kr_follow_at_trial_kr()
    ! State following between U_sp (averaged vectors ci_vecs(:, iRoot_idx)) and U_trial (ci_trial)
    integer(kind=iwp) :: kk
    flip = .false.
    if (nRoots >= nDet) return
    do kk=1,nRoots
      ci_sel(:, kk) = ci_vecs(:, iRoot_idx(kk))
    end do
    call kr_follow_roots(nDet, nRoots, weights(1:nRoots), ci_sel, ci_trial, iRoot_idx(1:nRoots), flip)
    if (flip) then
      n_flip = n_flip + 1
      write(u6,'(1X,A,256(1X,I0))') ' State following: an averaged root crossed another root; averaged CI roots now:', &
        iRoot_idx(1:nRoots)
      call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                   nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_trial, .false., &
                                   Jz_ref, E_trial, root_ene_trial, ci_trial, H_ci, F_core_sp, F_tot_sp, W_sa)
      call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_trial)
    end if
  end subroutine kr_follow_at_trial_kr

  subroutine kr_profile_try_kr(sgn, e_out)
    ! Energy at U_trial = U_sp exp(kappa(sgn 0.1 v_1)), v_1 the lowest eigenvector of the Hessian; it
    ! overwrites the arrays of the evaluation (H_ci, F_core_sp, F_tot_sp, W_sa)
    real(kind=wp), intent(in) :: sgn
    real(kind=wp), intent(out) :: e_out
    s_tr(:) = sgn * 0.1_wp * Vh(:, 1)
    call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, s_tr, kappa_mat)
    call exp_antiherm_kr(nsp, kappa_mat, expK)
    U_trial(:,:) = mm_kr(U_sp, expK)
    if (.not. is_ku) call enforce_kramers_pairs_kr(nsp, U_trial)
    call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                 nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_trial, .false., &
                                 Jz_ref, E_trial, root_ene_trial, ci_trial, H_ci, F_core_sp, F_tot_sp, W_sa)
    call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_trial)
    eval_cur = .false.
    e_out = E_trial
  end subroutine kr_profile_try_kr

  subroutine kr_energy_at_step_kr(e_out)
    ! E_SA at U_sp exp(kappa(s_tr)); it overwrites the arrays of the evaluation (H_ci, F_core_sp, F_tot_sp, W_sa)
    real(kind=wp), intent(out) :: e_out
    call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, s_tr, kappa_mat)
    call exp_antiherm_kr(nsp, kappa_mat, expK)
    U_trial(:,:) = mm_kr(U_sp, expK)
    if (.not. is_ku) call enforce_kramers_pairs_kr(nsp, U_trial)
    call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                 nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_trial, .false., &
                                 Jz_ref, e_out, root_ene_trial, ci_trial, H_ci, F_core_sp, F_tot_sp, W_sa)
    eval_cur = .false.
  end subroutine kr_energy_at_step_kr

  subroutine kr_final_analysis_kr()
    ! Time reversal and spin of the final state (U_sp, ci_vecs): the time-odd and time-even spin parts of
    ! the averaged one-particle density (kr_density_parts), <S^2> and <S> of every averaged root
    ! (kr_spin_squared), and the character of the orbital part of each negative-curvature mode of the
    ! exact Hessian (kr_rotation_parts). Results in ana_sa, ana_spin and root_s2.
    complex(kind=wp), allocatable :: Rk(:,:), Dr(:,:), rho(:,:), g1(:,:)
    real(kind=wp) :: pr(4), sv(3), nearest, xn, ep, em
    integer(kind=iwp) :: ir, ii, imode, ip, ipbest, nper
    real(kind=wp) :: wbest, wpair

    call mma_allocate(Rk, nsp, nsp, Label='kr_faR')
    call mma_allocate(Dr, nsp, nsp, Label='kr_faD')
    call mma_allocate(rho, nsp, nsp, Label='kr_far')
    call mma_allocate(g1, nact_sp, nact_sp, Label='kr_fag')
    if (.not. allocated(root_s2)) call mma_allocate(root_s2, nRoots, Label='kr_rs2')
    Rk(:,:) = CZ
    do ii=1,ncore_sp
      Rk(ii, ii) = CO
    end do
    write(u6,*)
    write(u6,'(1X,A)') ' Time reversal and spin of the final state'
    write(u6,'(6X,A)') 'Root        <S^2>       nearest S(S+1)  |<S^2>-S(S+1)|      <S_x>        <S_y>        <S_z>    '// &
                       '  time-odd part of its density'
    do ir=1,nRoots
      ! one root: D(p,q) = <a+_p a_q>; ket-first operator matrix transpose(D) in the reference basis
      call compute_active_1rdm_kr(nDet, det_bits, nact_sp, ci_vecs(:, iRoot_idx(ir)), ci_vecs(:, iRoot_idx(ir)), g1)
      g1(:,:) = Half * (g1(:,:) + conjg(transpose(g1(:,:))))
      Dr(:,:) = CZ
      do ii=1,ncore_sp
        Dr(ii, ii) = CO
      end do
      Dr(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp) = transpose(g1(:,:))
      Rk(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp) = Rk(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp) &
                                                                  + weights(ir) * transpose(g1(:,:))
      rho(:,:) = mm_kr(U_sp, mm_kr(Dr, conjg(transpose(U_sp))))
      call kr_density_parts(nsp, rho, pr, sv)
      call kr_spin_squared(nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, U_sp, S_spin_ref, &
                           ci_vecs(:, iRoot_idx(ir):iRoot_idx(ir)), root_s2(ir))
      ! nearest S(S+1), S = 0, 1/2, 1, ...
      xn = Half * (sqrt(One + Four * max(root_s2(ir), Zero)) - One)
      xn = real(nint(Two * xn), kind=wp) * Half
      nearest = xn * (xn + One)
      write(u6,'(6X,I4,2X,F16.12,4X,F6.2,6X,ES11.3,3(1X,ES12.4),3X,ES11.3)') ir, root_s2(ir), nearest, &
        abs(root_s2(ir) - nearest), sv(1:3), sqrt(pr(3)**2 + pr(4)**2)
    end do
    rho(:,:) = mm_kr(U_sp, mm_kr(Rk, conjg(transpose(U_sp))))
    call kr_density_parts(nsp, rho, ana_sa, ana_spin)
    write(u6,'(6X,A,ES11.3,A,ES11.3,A,ES11.3,A)') 'Averaged density: time-odd part ', sqrt(ana_sa(3)**2 + ana_sa(4)**2), &
      ' (spin magnetization ', ana_sa(4), ', charge current ', ana_sa(3), ')'
    write(u6,'(6X,A,ES11.3,A,3ES12.4,A)') 'Averaged density: time-even spin current ', ana_sa(2), ', <S> = (', ana_spin(1:3), ' )'
    write(u6,'(6X,A,F16.12)') 'Averaged <S^2> = ', sum(weights(1:nRoots) * root_s2(1:nRoots))

    ! Character of the negative-curvature modes (orbital part only, fractions of the norm of delta rho)
    if (need_hess .and. (n_neg > 0)) then
      if (is_ku) then
        nper = 8
      else
        nper = 4
      end if
      write(u6,'(6X,A)') 'Negative-curvature modes of the exact Hessian (orbital part of the density change, fractions;'
      write(u6,'(6X,A)') 'the energy at +-0.1 along the mode: odd and even parts):'
      write(u6,'(6X,A)') 'mode   eigenvalue   charge density  spin current  charge current  spin magnetization'// &
                         '   E(+)-E(-)    E(+)+E(-)-2E   largest pair (Kramers pairs)'
      do imode=1,min(n_neg, 16_iwp)
        call kr_rotation_parts(mk, nsp, is_ku, nPairs, pair_pq, nRot, U_sp, Rk, Vh(:, imode), pr)
        xn = sqrt(sum(pr(:)**2))
        if (xn > Zero) pr(:) = pr(:)**2 / xn**2
        ipbest = 1
        wbest = -One
        do ip=1,nPairs
          wpair = sum(Vh(nper*(ip-1)+1:nper*ip, imode)**2)
          if (wpair > wbest) then
            wbest = wpair
            ipbest = ip
          end if
        end do
        s_tr(:) = 0.1_wp * Vh(:, imode)
        call kr_energy_at_step_kr(ep)
        s_tr(:) = -0.1_wp * Vh(:, imode)
        call kr_energy_at_step_kr(em)
        write(u6,'(6X,I4,1X,ES12.4,4(3X,F11.6),2(2X,ES12.4),4X,3A,2(A,I0),A,F6.3,A)') imode, hev(imode), pr(1:4), &
          ep - em, ep + em - Two * E_sa, &
          trim(kr_space_name(space_id_p(pair_pq(1, ipbest)), ngas)), '-', &
          trim(kr_space_name(space_id_p(pair_pq(2, ipbest)), ngas)), &
          ' (', pair_pq(1, ipbest), ',', pair_pq(2, ipbest), ': ', wbest, ')'
      end do
      ! back to the evaluation at U_sp
      call evaluate_krgas_state_kr(mk, nsp, ncore_sp, nact_sp, act_off, nDet, det_bits, nact_el, &
                                   nRoots, iRoot_idx(1:nRoots), weights(1:nRoots), PotNuc, h2c_ref, eri_mo, U_sp, .true., Jz_ref, &
                                   E_sa, root_ene, ci_vecs, H_ci, F_core_sp, F_tot_sp, W_sa)
      call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, W_sa, g_sa)
      eval_cur = .true.
    end if
    call mma_deallocate(g1)
    call mma_deallocate(rho)
    call mma_deallocate(Dr)
    call mma_deallocate(Rk)
  end subroutine kr_final_analysis_kr

end subroutine Run_KR_SAGASSCF

pure function kr_occ_move_closed(ngas, gas_pairs, cum_min, cum_max, ndet, occ_gas, a, b) result(closed)
  ! .true. if moving one electron from GAS a to GAS b keeps every occupation pattern of the CI space
  ! inside the space (cumulative constraints and capacities), i.e. the CI space is closed under the
  ! excitations from a to b
  integer(kind=iwp), intent(in) :: ngas, gas_pairs(ngas), cum_min(ngas), cum_max(ngas), ndet, occ_gas(ngas, ndet), a, b
  logical(kind=iwp) :: closed
  integer(kind=iwp) :: i, g, cum, nocc(ngas)
  closed = .true.
  do i=1,ndet
    if ((occ_gas(a, i) == 0) .or. (occ_gas(b, i) == 2*gas_pairs(b))) cycle
    nocc(:) = occ_gas(:, i)
    nocc(a) = nocc(a) - 1
    nocc(b) = nocc(b) + 1
    cum = 0
    do g=1,ngas
      cum = cum + nocc(g)
      if ((cum < cum_min(g)) .or. (cum > cum_max(g))) then
        closed = .false.
        return
      end if
    end do
  end do
end function kr_occ_move_closed

pure function kr_space_name(id, ngas) result(nm)
  integer(kind=iwp), intent(in) :: id, ngas
  character(len=12) :: nm
  if (id == 1) then
    nm = 'INACTIVE'
  else if (id == 2 + ngas) then
    nm = 'SECONDARY'
  else
    write(nm, '(A,I0)') 'GAS', id - 1
  end if
end function kr_space_name

! ======================================================================
! Time-reversal and spin analysis (third pass)
! ======================================================================

subroutine kr_density_parts(nsp, rho_ref, parts, spin_vec)
  ! rho_ref: a one-particle operator in the reference basis {phi_m alpha, phi_m beta} (phi_m real and
  ! orthonormal), rho_ref(2(m-1)+s, 2(n-1)+t). Each 2x2 spin block (m, n) is n_mn 1 + m_mn . sigma.
  ! Time reversal T = U_T K0 (T phi alpha = phi beta, T phi beta = -phi alpha) maps n -> conjg(n) and
  ! m -> -conjg(m), so
  !   parts(1) = || Re n || (time even: charge density),   parts(2) = || Im m || (time even: spin current),
  !   parts(3) = || Im n || (time odd: charge current),     parts(4) = || Re m || (time odd: spin magnetization),
  ! Frobenius norms of the operator, ||n x 1 + m.sigma||^2 = 2 (||n||^2 + sum_k ||m_k||^2), so that
  ! parts(3)^2 + parts(4)^2 = ||(rho - T rho T^-1)/2||^2. spin_vec = (Tr m_x, Tr m_y, Tr m_z), which is <S>
  ! for a density (S = sigma/2).
  integer(kind=iwp), intent(in) :: nsp
  complex(kind=wp), intent(in) :: rho_ref(nsp, nsp)
  real(kind=wp), intent(out) :: parts(4), spin_vec(3)
  integer(kind=iwp) :: m, n
  complex(kind=wp) :: b11, b12, b21, b22, cn, cm(3)

  parts(:) = Zero
  spin_vec(:) = Zero
  do n=1,nsp/2
    do m=1,nsp/2
      b11 = rho_ref(2*m-1, 2*n-1)
      b12 = rho_ref(2*m-1, 2*n)
      b21 = rho_ref(2*m,   2*n-1)
      b22 = rho_ref(2*m,   2*n)
      cn = Half * (b11 + b22)
      cm(1) = Half * (b12 + b21)
      cm(2) = Half * CI_U * (b12 - b21)
      cm(3) = Half * (b11 - b22)
      parts(1) = parts(1) + real(cn, kind=wp)**2
      parts(2) = parts(2) + sum(aimag(cm(:))**2)
      parts(3) = parts(3) + aimag(cn)**2
      parts(4) = parts(4) + sum(real(cm(:), kind=wp)**2)
      if (m == n) spin_vec(:) = spin_vec(:) + real(cm(:), kind=wp)
    end do
  end do
  parts(:) = sqrt(Two * parts(:))
end subroutine kr_density_parts

subroutine kr_rotation_parts(mk, nsp, is_ku, nPairs, pair_pq, nRot, U_sp, Rk_sp, xvec, parts)
  ! Character of an orbital rotation x (the parameters of unpack_kappa_vec_kr): the parts of
  ! kr_density_parts of the first-order change of the density operator, delta rho = U (kappa Rk - Rk kappa) U^+,
  ! with Rk_sp(q, p) = <a+_p a_q> (ket index first) in the spinor basis U_sp. The CI response is not included.
  integer(kind=iwp), intent(in) :: mk, nsp, nPairs, pair_pq(2, nPairs), nRot
  logical(kind=iwp), intent(in) :: is_ku
  complex(kind=wp), intent(in) :: U_sp(nsp, nsp), Rk_sp(nsp, nsp)
  real(kind=wp), intent(in) :: xvec(nRot)
  real(kind=wp), intent(out) :: parts(4)
  complex(kind=wp), allocatable :: kap(:,:), drho(:,:)
  real(kind=wp) :: svec(3)

  call mma_allocate(kap, nsp, nsp, Label='kr_rpk')
  call mma_allocate(drho, nsp, nsp, Label='kr_rpd')
  call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, xvec, kap)
  drho(:,:) = mm_kr(kap, Rk_sp) - mm_kr(Rk_sp, kap)
  drho(:,:) = mm_kr(U_sp, mm_kr(drho, conjg(transpose(U_sp))))
  call kr_density_parts(nsp, drho, parts, svec)
  call mma_deallocate(drho)
  call mma_deallocate(kap)
end subroutine kr_rotation_parts

subroutine kr_spin_squared(nsp, ncore_sp, nact_sp, act_off, ndet, dets, U_sp, S_spin_ref, ci, s2)
  ! ci(ndet, 1): the CI vector
  ! <S^2> of one CI vector ci (inactive spinors 1..ncore_sp doubly occupied, active ones act_off+1..),
  ! exactly, from its active 1- and 2-RDM gam(t,u) = <a+_t a_u>, Gam(r,s,t,u) = <a+_r a+_t a_u a_s>.
  ! With s = s_k = U^+ S_k U (k = x, y, z) and sum_k s_k^2 = 3/4 over the whole spinor space:
  !   <S^2> = 3 N / 4 + sum_k [ sum_{rstu act} s_rs s_tu Gam_rstu + 2 Tr_c(s) <s>_act
  !           - 2 sum_{c core} sum_{x,y act} s_xc s_cy gam_xy + Tr_c(s)^2 - sum_{r,t core} s_rt s_tr ]
  integer(kind=iwp), intent(in) :: nsp, ncore_sp, nact_sp, act_off, ndet, dets(ndet)
  complex(kind=wp), intent(in) :: U_sp(nsp, nsp), S_spin_ref(nsp, nsp, 3), ci(ndet, 1)
  real(kind=wp), intent(out) :: s2
  complex(kind=wp), allocatable :: gam(:,:), Gam2(:,:,:,:), sk(:,:)
  complex(kind=wp) :: acc, trc, sact
  integer(kind=iwp) :: k, r, s, t, u, c
  real(kind=wp) :: nel

  call mma_allocate(gam, nact_sp, nact_sp, Label='kr_s2g')
  call mma_allocate(Gam2, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_s2G')
  call mma_allocate(sk, nsp, nsp, Label='kr_s2s')
  call compute_sa_active_2rdm_kr(ndet, dets, nact_sp, 1_iwp, [One], ci, gam, Gam2)
  nel = real(ncore_sp, kind=wp)
  do t=1,nact_sp
    nel = nel + real(gam(t, t), kind=wp)
  end do
  acc = cmplx(0.75_wp * nel, Zero, kind=wp)
  do k=1,3
    sk(:,:) = mm_kr(conjg(transpose(U_sp)), mm_kr(S_spin_ref(:,:,k), U_sp))
    ! active-active
    do u=1,nact_sp
      do t=1,nact_sp
        do s=1,nact_sp
          do r=1,nact_sp
            acc = acc + sk(act_off+r, act_off+s) * sk(act_off+t, act_off+u) * Gam2(r, s, t, u)
          end do
        end do
      end do
    end do
    trc = CZ
    do c=1,ncore_sp
      trc = trc + sk(c, c)
    end do
    sact = CZ
    do u=1,nact_sp
      do t=1,nact_sp
        sact = sact + sk(act_off+t, act_off+u) * gam(t, u)
      end do
    end do
    acc = acc + Two * trc * sact + trc**2
    do c=1,ncore_sp
      do u=1,nact_sp
        do t=1,nact_sp
          acc = acc - Two * sk(act_off+t, c) * sk(c, act_off+u) * gam(t, u)
        end do
      end do
      do r=1,ncore_sp
        acc = acc - sk(r, c) * sk(c, r)
      end do
    end do
  end do
  s2 = real(acc, kind=wp)
  call mma_deallocate(sk)
  call mma_deallocate(Gam2)
  call mma_deallocate(gam)
end subroutine kr_spin_squared

! ======================================================================
! Analytic linearization of the averaged energy E_SA(U) (second pass):
! - kr_jk_ref: Coulomb minus exchange G[D] of a spinor density in the
!   reference basis, with the conventions of the core and active Fock
!   matrices of evaluate_krgas_state_kr and build_generalized_fock_kr;
! - kr_bk_rdm12: weighted 1- and 2-RDMs between bra and ket vectors;
! - kr_lin_derivs: for a rotation U(t) = U exp(tT), the exact derivative
!   of every intermediate of evaluate_krgas_state_kr (product rule), the
!   exact first-order CI response (the CI is solved exactly at every U)
!     dc_I = sum_{J: E_J /= E_I} c_J <J|dH|I> / (E_I - E_J),
!   and from them the exact CI-relaxed orbital Hessian, or the derivative
!   of the CI Hamiltonian along given rotations. No finite differences.
! ======================================================================

subroutine kr_jk_ref(mk, nsp, eri_mo, eri_x, D_ref, G_ref)
  ! G_ref(2(p-1)+s, 2(q-1)+t) = delta_st sum_rs (pq|rs) [D(2s-1,2r-1) + D(2s,2r)]
  !                           - sum_rs (pr|sq) D(2(r-1)+s, 2(s-1)+t)
  ! with eri_x(pq, rs) = (pr|sq) (columns pq = p + (q-1) mk, rs = r + (s-1) mk)
  integer(kind=iwp), intent(in) :: mk, nsp
  real(kind=wp), intent(in) :: eri_mo(mk*mk, mk*mk), eri_x(mk*mk, mk*mk)
  complex(kind=wp), intent(in) :: D_ref(nsp, nsp)
  complex(kind=wp), intent(out) :: G_ref(nsp, nsp)
  real(kind=wp), allocatable :: dv(:,:), rv(:,:)
  integer(kind=iwp) :: mk2, p, q, r, s, sig, tau, k, ic
  mk2 = mk*mk
  G_ref(:,:) = CZ
  if (mk2 <= 0) return
  call mma_allocate(dv, mk2, 10_iwp, Label='kr_jkd')
  call mma_allocate(rv, mk2, 10_iwp, Label='kr_jkr')
  do s=1,mk
    do r=1,mk
      k = r + (s-1)*mk
      dv(k, 1) = real(D_ref(2*s-1, 2*r-1) + D_ref(2*s, 2*r), kind=wp)
      dv(k, 2) = aimag(D_ref(2*s-1, 2*r-1) + D_ref(2*s, 2*r))
      do tau=1,2
        do sig=1,2
          ic = 2*(sig + 2*(tau-1)) + 1
          dv(k, ic)   = real(D_ref(2*(r-1)+sig, 2*(s-1)+tau), kind=wp)
          dv(k, ic+1) = aimag(D_ref(2*(r-1)+sig, 2*(s-1)+tau))
        end do
      end do
    end do
  end do
  call dgemm_('N', 'N', mk2, 2_iwp, mk2, One, eri_mo, mk2, dv(:,1:2), mk2, Zero, rv(:,1:2), mk2)
  call dgemm_('N', 'N', mk2, 8_iwp, mk2, One, eri_x, mk2, dv(:,3:10), mk2, Zero, rv(:,3:10), mk2)
  do q=1,mk
    do p=1,mk
      k = p + (q-1)*mk
      G_ref(2*p-1, 2*q-1) = cmplx(rv(k, 1), rv(k, 2), kind=wp)
      G_ref(2*p,   2*q  ) = cmplx(rv(k, 1), rv(k, 2), kind=wp)
      do tau=1,2
        do sig=1,2
          ic = 2*(sig + 2*(tau-1)) + 1
          G_ref(2*(p-1)+sig, 2*(q-1)+tau) = G_ref(2*(p-1)+sig, 2*(q-1)+tau) - cmplx(rv(k, ic), rv(k, ic+1), kind=wp)
        end do
      end do
    end do
  end do
  call mma_deallocate(rv)
  call mma_deallocate(dv)
end subroutine kr_jk_ref

subroutine kr_bk_rdm12(ndet, dets, nact_sp, nvec, wts, bra, ket, gam, Gam2)
  ! gam(t,u)        = sum_k wts(k) <bra_k| a+_t a_u |ket_k>
  ! Gam2(t,u,v,w)   = sum_k wts(k) <bra_k| a+_t a+_v a_w a_u |ket_k>
  ! (compute_active_1rdm_kr and compute_sa_active_2rdm_kr with different bra and ket)
  integer(kind=iwp), intent(in) :: ndet, dets(ndet), nact_sp, nvec
  real(kind=wp), intent(in) :: wts(nvec)
  complex(kind=wp), intent(in) :: bra(ndet, nvec), ket(ndet, nvec)
  complex(kind=wp), intent(out) :: gam(nact_sp, nact_sp), Gam2(nact_sp, nact_sp, nact_sp, nact_sp)
  integer(kind=iwp) :: occ_list(64), vir_list(64)
  integer(kind=iwp) :: Jdet, Idet, bits, bits1, bits2, nocc, nvir, sp, ia, ib, ja, jb, p, q, r, s, k, kv
  real(kind=wp) :: ph1
  complex(kind=wp) :: rho, wd

  gam(:,:) = CZ
  Gam2(:,:,:,:) = CZ
  do Jdet=1,ndet
    bits = dets(Jdet)
    nocc = 0
    nvir = 0
    do sp=1,nact_sp
      if (btest(bits, sp - 1)) then
        nocc = nocc + 1
        occ_list(nocc) = sp
      else
        nvir = nvir + 1
        vir_list(nvir) = sp
      end if
    end do

    wd = CZ
    do kv=1,nvec
      wd = wd + wts(kv) * conjg(bra(Jdet, kv)) * ket(Jdet, kv)
    end do
    do ia=1,nocc
      p = occ_list(ia)
      gam(p, p) = gam(p, p) + wd
      do ib=1,nocc
        if (ib == ia) cycle
        q = occ_list(ib)
        Gam2(p, p, q, q) = Gam2(p, p, q, q) + wd
        Gam2(p, q, q, p) = Gam2(p, q, q, p) - wd
      end do
    end do

    do ia=1,nocc
      q = occ_list(ia)
      do ja=1,nvir
        p = vir_list(ja)
        bits1 = ibset(ibclr(bits, q - 1), p - 1)
        Idet = find_det_kr(ndet, dets, bits1)
        if (Idet > 0) then
          rho = CZ
          do kv=1,nvec
            rho = rho + wts(kv) * conjg(bra(Idet, kv)) * ket(Jdet, kv)
          end do
          ph1 = fermi_phase_single_kr(bits, p, q)
          rho = ph1 * rho
          gam(p, q) = gam(p, q) + rho
          do ib=1,nocc
            k = occ_list(ib)
            if (k == q) cycle
            Gam2(p, q, k, k) = Gam2(p, q, k, k) + rho
            Gam2(k, k, p, q) = Gam2(k, k, p, q) + rho
            Gam2(p, k, k, q) = Gam2(p, k, k, q) - rho
            Gam2(k, q, p, k) = Gam2(k, q, p, k) - rho
          end do
        end if
      end do
    end do

    do ia=1,nocc-1
      q = occ_list(ia)
      do ib=ia+1,nocc
        s = occ_list(ib)
        do ja=1,nvir-1
          p = vir_list(ja)
          do jb=ja+1,nvir
            r = vir_list(jb)
            bits1 = ibset(ibclr(bits, s - 1), r - 1)
            bits2 = ibset(ibclr(bits1, q - 1), p - 1)
            Idet = find_det_kr(ndet, dets, bits2)
            if (Idet > 0) then
              rho = CZ
              do kv=1,nvec
                rho = rho + wts(kv) * conjg(bra(Idet, kv)) * ket(Jdet, kv)
              end do
              ph1 = fermi_phase_single_kr(bits, r, s) * fermi_phase_single_kr(bits1, p, q)
              rho = ph1 * rho
              Gam2(p, q, r, s) = Gam2(p, q, r, s) + rho
              Gam2(r, s, p, q) = Gam2(r, s, p, q) + rho
              Gam2(p, s, r, q) = Gam2(p, s, r, q) - rho
              Gam2(r, q, p, s) = Gam2(r, q, p, s) - rho
            end if
          end do
        end do
      end do
    end do
  end do
end subroutine kr_bk_rdm12

subroutine kr_lin_derivs(mode, mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets, nact_el, nRoots, iRoot_idx, weights, &
                         h2c_ref, eri_mo, U_sp, root_ene, ci_vecs, is_ku, nPairs, pair_pq, nRot, g_chk, nGen, Gen_x, &
                         Hess, dH_gen, chk_err, deg_cpl)
  ! mode = 1: Hess = exact CI-relaxed orbital Hessian d2E_SA/dx_mu dx_nu at U_sp, the symmetric part of
  !           the analytic Jacobian of the gradient (the two differ by terms proportional to the gradient).
  !           chk_err = max_nu |sum_I w_I <I|dH_nu|I> - g_chk(nu)| (Hellmann-Feynman, a consistency check of
  !           the derivative of the CI Hamiltonian against the gradient of the generalized Fock matrix).
  !           deg_cpl = largest |<J|dH_nu|I>| between an averaged root I and a root J degenerate with it
  !           (|E_I - E_J| < 1e-9) that is not averaged with the same weight: E_SA is not differentiable then.
  ! mode = 2: dH_gen(:,:,k) = exact derivative of the CI Hamiltonian along the rotation K(Gen_x(:,k)).
  ! root_ene and ci_vecs are all eigenpairs of H_CI(U_sp), as returned by evaluate_krgas_state_kr.
  integer(kind=iwp), intent(in) :: mode, mk, nsp, ncore_sp, nact_sp, act_off, ndet, dets(ndet), nact_el, nRoots, &
                                   iRoot_idx(nRoots), nPairs, pair_pq(2, nPairs), nRot, nGen
  real(kind=wp), intent(in) :: weights(nRoots), eri_mo(mk, mk, mk, mk), root_ene(ndet), g_chk(nRot), Gen_x(nRot, *)
  complex(kind=wp), intent(in) :: h2c_ref(nsp, nsp), U_sp(nsp, nsp), ci_vecs(ndet, ndet)
  logical(kind=iwp), intent(in) :: is_ku
  real(kind=wp), intent(out) :: Hess(nRot, *), chk_err, deg_cpl
  complex(kind=wp), intent(out) :: dH_gen(ndet, ndet, *)

  real(kind=wp), parameter :: tol_deg = 1.0e-9_wp
  integer(kind=iwp) :: mk2, na2, ntX, i, j, k, p, q, r, s, t, u, v, w, X, nu, ngen_l
  logical(kind=iwp) :: core_blk
  real(kind=wp) :: de_core, dE_hf, dEij
  real(kind=wp), allocatable :: eri_x(:,:), xvec(:), Jac(:,:), M_ri(:,:), J_ri(:,:), w2(:)
  complex(kind=wp), allocatable :: Dm(:,:), Gm(:,:), Fcref(:,:), Fc0(:,:), FcH(:,:), hsp(:,:), Fa0(:,:), Ptil(:,:)
  complex(kind=wp), allocatable :: Mc(:,:), JE(:,:), Nc(:,:), tXvw(:,:), Csa(:,:), gam(:,:), Gam2(:,:,:,:)
  complex(kind=wp), allocatable :: Tg(:,:), dU(:,:), C1(:,:), dFc0(:,:), dFcH(:,:), dhs(:,:), dMc(:,:), dJE(:,:), dNc(:,:)
  complex(kind=wp), allocatable :: dtXvw(:,:), deact(:,:,:,:), dH(:,:), Y(:,:), dc(:,:), bra2(:,:), ket2(:,:)
  complex(kind=wp), allocatable :: dgam(:,:), dGam2(:,:,:,:), dFa0(:,:), dFt(:,:), dW(:,:), tmp(:,:)
  complex(kind=wp) :: csum
  chk_err = Zero
  deg_cpl = Zero
  if (nRot <= 0) return
  mk2 = mk*mk
  na2 = nact_sp*nact_sp
  ntX = nact_sp*nsp
  ngen_l = nRot
  if (mode == 2) ngen_l = nGen

  ! ---- intermediates at U_sp ---------------------------------------------------
  call mma_allocate(eri_x, mk2, mk2, Label='kr_lex')
  do s=1,mk
    do r=1,mk
      do q=1,mk
        do p=1,mk
          eri_x(p + (q-1)*mk, r + (s-1)*mk) = eri_mo(p, r, s, q)
        end do
      end do
    end do
  end do
  call mma_allocate(Dm, nsp, nsp, Label='kr_lDm')
  call mma_allocate(Gm, nsp, nsp, Label='kr_lGm')
  call mma_allocate(Fcref, nsp, nsp, Label='kr_lFcr')
  call mma_allocate(Fc0, nsp, nsp, Label='kr_lFc0')
  call mma_allocate(FcH, nsp, nsp, Label='kr_lFcH')
  call mma_allocate(hsp, nsp, nsp, Label='kr_lhsp')
  call mma_allocate(tmp, nsp, nsp, Label='kr_ltmp')
  ! core density U P_c U^+ and core Fock matrix
  Dm(:,:) = CZ
  if (ncore_sp > 0) Dm(:,:) = mm_kr(U_sp(:, 1:ncore_sp), conjg(transpose(U_sp(:, 1:ncore_sp))))
  call kr_jk_ref(mk, nsp, eri_mo, eri_x, Dm, Gm)
  Fcref(:,:) = h2c_ref(:,:) + Gm(:,:)
  tmp(:,:) = mm_kr(Fcref, U_sp)
  Fc0(:,:) = mm_kr(conjg(transpose(U_sp)), tmp)
  FcH(:,:) = Half * (Fc0(:,:) + conjg(transpose(Fc0(:,:))))
  tmp(:,:) = mm_kr(h2c_ref, U_sp)
  hsp(:,:) = mm_kr(conjg(transpose(U_sp)), tmp)

  ! active pair densities M(pq,vw), eri*M, N(pq,tX), and (tX|vw)
  call mma_allocate(Mc, mk2, na2, Label='kr_lMc')
  call mma_allocate(JE, mk2, na2, Label='kr_lJE')
  call mma_allocate(Nc, mk2, ntX, Label='kr_lNc')
  call mma_allocate(tXvw, ntX, na2, Label='kr_ltX')
  call mma_allocate(M_ri, mk2, 2_iwp*na2, Label='kr_lMri')
  call mma_allocate(J_ri, mk2, 2_iwp*na2, Label='kr_lJri')
  call kr_pairdens(U_sp, U_sp, .false., Mc)
  call kr_eri_times(Mc, JE)
  call kr_pairdens_tX(U_sp, U_sp, .false., Nc)
  call zgemm_('T', 'N', ntX, na2, mk2, CO, Nc, mk2, JE, mk2, CZ, tXvw, ntX)

  ! CI quantities (mode 1)
  if (mode == 1) then
    call mma_allocate(Csa, ndet, nRoots, Label='kr_lCsa')
    call mma_allocate(gam, nact_sp, nact_sp, Label='kr_lgam')
    call mma_allocate(Gam2, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_lGam')
    call mma_allocate(Fa0, nsp, nsp, Label='kr_lFa0')
    call mma_allocate(Ptil, nsp, nsp, Label='kr_lPt')
    do k=1,nRoots
      Csa(:, k) = ci_vecs(:, iRoot_idx(k))
    end do
    call compute_sa_active_2rdm_kr(ndet, dets, nact_sp, nRoots, weights, Csa, gam, Gam2)
    Ptil(:,:) = CZ
    do u=1,nact_sp
      do t=1,nact_sp
        Ptil(act_off+u, act_off+t) = gam(t, u)
      end do
    end do
    tmp(:,:) = mm_kr(Ptil, conjg(transpose(U_sp)))
    Dm(:,:) = mm_kr(U_sp, tmp)
    call kr_jk_ref(mk, nsp, eri_mo, eri_x, Dm, Gm)
    tmp(:,:) = mm_kr(Gm, U_sp)
    Fa0(:,:) = mm_kr(conjg(transpose(U_sp)), tmp)
    call mma_allocate(Jac, nRot, nRot, Label='kr_lJac')
    call mma_allocate(Y, ndet, nRoots, Label='kr_lY')
    call mma_allocate(dc, ndet, nRoots, Label='kr_ldc')
    call mma_allocate(bra2, ndet, 2_iwp*nRoots, Label='kr_lbr')
    call mma_allocate(ket2, ndet, 2_iwp*nRoots, Label='kr_lkt')
    call mma_allocate(w2, 2_iwp*nRoots, Label='kr_lw2')
    call mma_allocate(dgam, nact_sp, nact_sp, Label='kr_ldg')
    call mma_allocate(dGam2, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_ldG')
    call mma_allocate(dFa0, nsp, nsp, Label='kr_ldFa')
    call mma_allocate(dFt, nsp, nsp, Label='kr_ldFt')
    call mma_allocate(dW, nsp, nsp, Label='kr_ldW')
    w2(1:nRoots) = weights(1:nRoots)
    w2(nRoots+1:2*nRoots) = weights(1:nRoots)
  end if

  ! ---- derivatives along each generator -------------------------------------------
  call mma_allocate(xvec, nRot, Label='kr_lxv')
  call mma_allocate(Tg, nsp, nsp, Label='kr_lT')
  call mma_allocate(dU, nsp, nsp, Label='kr_ldU')
  call mma_allocate(C1, nsp, nsp, Label='kr_lC1')
  call mma_allocate(dFc0, nsp, nsp, Label='kr_ldFc')
  call mma_allocate(dFcH, nsp, nsp, Label='kr_ldFH')
  call mma_allocate(dhs, nsp, nsp, Label='kr_ldhs')
  call mma_allocate(dMc, mk2, na2, Label='kr_ldMc')
  call mma_allocate(dJE, mk2, na2, Label='kr_ldJE')
  call mma_allocate(dNc, mk2, ntX, Label='kr_ldNc')
  call mma_allocate(dtXvw, ntX, na2, Label='kr_ldtX')
  call mma_allocate(deact, nact_sp, nact_sp, nact_sp, nact_sp, Label='kr_ldea')
  call mma_allocate(dH, ndet, ndet, Label='kr_ldH')

  do nu=1,ngen_l
    if (mode == 1) then
      xvec(:) = Zero
      xvec(nu) = One
    else
      xvec(:) = Gen_x(1:nRot, nu)
    end if
    call unpack_kappa_vec_kr(mk, nsp, is_ku, nPairs, pair_pq, nRot, xvec, Tg)
    dU(:,:) = mm_kr(U_sp, Tg)

    ! core density: dD_c = U [Tg, P_c] U^+, nonzero only for core / non-core rotations
    C1(:,:) = CZ
    core_blk = .false.
    do j=1,nsp
      do i=1,nsp
        if ((i <= ncore_sp) .neqv. (j <= ncore_sp)) then
          if (j <= ncore_sp) then
            C1(i, j) = Tg(i, j)
          else
            C1(i, j) = -Tg(i, j)
          end if
          if (abs(Tg(i, j)) > Zero) core_blk = .true.
        end if
      end do
    end do
    dFc0(:,:) = mm_kr(Fc0, Tg) - mm_kr(Tg, Fc0)
    if (core_blk) then
      tmp(:,:) = mm_kr(C1, conjg(transpose(U_sp)))
      Dm(:,:) = mm_kr(U_sp, tmp)
      call kr_jk_ref(mk, nsp, eri_mo, eri_x, Dm, Gm)
      tmp(:,:) = mm_kr(Gm, U_sp)
      dFc0(:,:) = dFc0(:,:) + mm_kr(conjg(transpose(U_sp)), tmp)
    end if
    dFcH(:,:) = Half * (dFc0(:,:) + conjg(transpose(dFc0(:,:))))
    dhs(:,:) = mm_kr(hsp, Tg) - mm_kr(Tg, hsp)
    de_core = Zero
    do i=1,ncore_sp
      de_core = de_core + Half * real(dhs(i, i) + dFcH(i, i), kind=wp)
    end do

    ! active integrals: d(tX|vw) = (dN)^T (eri M) + N^T (eri dM)
    call kr_pairdens(dU, U_sp, .true., dMc)
    call kr_eri_times(dMc, dJE)
    call kr_pairdens_tX(dU, U_sp, .true., dNc)
    call zgemm_('T', 'N', ntX, na2, mk2, CO, dNc, mk2, JE, mk2, CZ, dtXvw, ntX)
    call zgemm_('T', 'N', ntX, na2, mk2, CO, Nc, mk2, dJE, mk2, CO, dtXvw, ntX)
    do w=1,nact_sp
      do v=1,nact_sp
        do u=1,nact_sp
          do t=1,nact_sp
            deact(t, u, v, w) = dtXvw(t + (act_off+u-1)*nact_sp, v + (w-1)*nact_sp)
          end do
        end do
      end do
    end do
    ! the CI Hamiltonian is linear in (E_core, h_eff, active integrals)
    call build_gas_hci_kr(ndet, dets, nact_sp, nact_el, de_core, dFcH(act_off+1:act_off+nact_sp, act_off+1:act_off+nact_sp), &
                          deact, dH)
    if (mode == 2) then
      dH_gen(:, :, nu) = dH(:,:)
      cycle
    end if

    ! CI response of the averaged roots
    call zgemm_('N', 'N', ndet, nRoots, ndet, CO, dH, ndet, Csa, ndet, CZ, dc, ndet)
    call zgemm_('C', 'N', ndet, nRoots, ndet, CO, ci_vecs, ndet, dc, ndet, CZ, Y, ndet)
    dE_hf = Zero
    do k=1,nRoots
      i = iRoot_idx(k)
      dE_hf = dE_hf + weights(k) * real(Y(i, k), kind=wp)
    end do
    chk_err = max(chk_err, abs(dE_hf - g_chk(nu)))
    dc(:,:) = CZ
    do k=1,nRoots
      i = iRoot_idx(k)
      do j=1,ndet
        dEij = root_ene(i) - root_ene(j)
        if (abs(dEij) > tol_deg) then
          dc(:, k) = dc(:, k) + ci_vecs(:, j) * (Y(j, k) / dEij)
        else if (j /= i) then
          ! a degenerate root: harmless if it is averaged with the same weight
          r = 0
          do p=1,nRoots
            if (iRoot_idx(p) == j) r = p
          end do
          if (r == 0) then
            deg_cpl = max(deg_cpl, abs(Y(j, k)))
          else if (abs(weights(r) - weights(k)) > 1.0e-12_wp) then
            deg_cpl = max(deg_cpl, abs(Y(j, k)))
          end if
        end if
      end do
    end do
    bra2(:, 1:nRoots) = dc(:,:)
    bra2(:, nRoots+1:2*nRoots) = Csa(:,:)
    ket2(:, 1:nRoots) = Csa(:,:)
    ket2(:, nRoots+1:2*nRoots) = dc(:,:)
    call kr_bk_rdm12(ndet, dets, nact_sp, 2_iwp*nRoots, w2, bra2, ket2, dgam, dGam2)
    dgam(:,:) = Half * (dgam(:,:) + conjg(transpose(dgam(:,:))))

    ! active density and Fock matrix: dD_a = U ([Tg, P~] + dP~) U^+
    C1(:,:) = mm_kr(Tg, Ptil) - mm_kr(Ptil, Tg)
    do u=1,nact_sp
      do t=1,nact_sp
        C1(act_off+u, act_off+t) = C1(act_off+u, act_off+t) + dgam(t, u)
      end do
    end do
    tmp(:,:) = mm_kr(C1, conjg(transpose(U_sp)))
    Dm(:,:) = mm_kr(U_sp, tmp)
    call kr_jk_ref(mk, nsp, eri_mo, eri_x, Dm, Gm)
    tmp(:,:) = mm_kr(Gm, U_sp)
    dFa0(:,:) = mm_kr(Fa0, Tg) - mm_kr(Tg, Fa0) + mm_kr(conjg(transpose(U_sp)), tmp)
    dFt(:,:) = Half * ((dFc0(:,:) + dFa0(:,:)) + conjg(transpose(dFc0(:,:) + dFa0(:,:))))

    ! generalized Fock matrix (build_generalized_fock_kr) and the gradient
    dW(:,:) = CZ
    do i=1,ncore_sp
      do X=1,nsp
        dW(X, i) = dFt(i, X)
      end do
    end do
    do u=1,nact_sp
      do X=1,nsp
        csum = CZ
        do t=1,nact_sp
          csum = csum + dFcH(act_off+t, X) * gam(t, u) + FcH(act_off+t, X) * dgam(t, u)
        end do
        do w=1,nact_sp
          do v=1,nact_sp
            j = v + (w-1)*nact_sp
            do t=1,nact_sp
              i = t + (X-1)*nact_sp
              csum = csum + dtXvw(i, j) * Gam2(t, u, v, w) + tXvw(i, j) * dGam2(t, u, v, w)
            end do
          end do
        end do
        dW(X, act_off+u) = csum
      end do
    end do
    call pack_grad_vec_kr(nsp, is_ku, nPairs, pair_pq, nRot, dW, Jac(:, nu))
  end do

  if (mode == 1) then
    Hess(1:nRot, 1:nRot) = Half * (Jac(:,:) + transpose(Jac(:,:)))
    call mma_deallocate(dW)
    call mma_deallocate(dFt)
    call mma_deallocate(dFa0)
    call mma_deallocate(dGam2)
    call mma_deallocate(dgam)
    call mma_deallocate(w2)
    call mma_deallocate(ket2)
    call mma_deallocate(bra2)
    call mma_deallocate(dc)
    call mma_deallocate(Y)
    call mma_deallocate(Jac)
    call mma_deallocate(Ptil)
    call mma_deallocate(Fa0)
    call mma_deallocate(Gam2)
    call mma_deallocate(gam)
    call mma_deallocate(Csa)
  end if
  call mma_deallocate(dH)
  call mma_deallocate(deact)
  call mma_deallocate(dtXvw)
  call mma_deallocate(dNc)
  call mma_deallocate(dJE)
  call mma_deallocate(dMc)
  call mma_deallocate(dhs)
  call mma_deallocate(dFcH)
  call mma_deallocate(dFc0)
  call mma_deallocate(C1)
  call mma_deallocate(dU)
  call mma_deallocate(Tg)
  call mma_deallocate(xvec)
  call mma_deallocate(J_ri)
  call mma_deallocate(M_ri)
  call mma_deallocate(tXvw)
  call mma_deallocate(Nc)
  call mma_deallocate(JE)
  call mma_deallocate(Mc)
  call mma_deallocate(tmp)
  call mma_deallocate(hsp)
  call mma_deallocate(FcH)
  call mma_deallocate(Fc0)
  call mma_deallocate(Fcref)
  call mma_deallocate(Gm)
  call mma_deallocate(Dm)
  call mma_deallocate(eri_x)

contains

  subroutine kr_pairdens(A, B, deriv, Mout)
    ! Mout(pq, vw) = sum_s conjg(A(2(p-1)+s, act+v)) B(2(q-1)+s, act+w); with deriv (A = dU, B = U)
    ! the term conjg(B(.., act+v)) A(.., act+w) is added, which gives the derivative of the pair density
    complex(kind=wp), intent(in) :: A(nsp, nsp), B(nsp, nsp)
    logical(kind=iwp), intent(in) :: deriv
    complex(kind=wp), intent(out) :: Mout(mk2, na2)
    integer(kind=iwp) :: pp, qq, vv, ww
    logical(kind=iwp) :: same
    same = .not. deriv
    do ww=1,nact_sp
      do vv=1,nact_sp
        do qq=1,mk
          do pp=1,mk
            Mout(pp + (qq-1)*mk, vv + (ww-1)*nact_sp) = conjg(A(2*pp-1, act_off+vv)) * B(2*qq-1, act_off+ww) &
                                                     + conjg(A(2*pp,   act_off+vv)) * B(2*qq,   act_off+ww)
            if (.not. same) Mout(pp + (qq-1)*mk, vv + (ww-1)*nact_sp) = Mout(pp + (qq-1)*mk, vv + (ww-1)*nact_sp) &
                                                     + conjg(B(2*pp-1, act_off+vv)) * A(2*qq-1, act_off+ww) &
                                                     + conjg(B(2*pp,   act_off+vv)) * A(2*qq,   act_off+ww)
          end do
        end do
      end do
    end do
  end subroutine kr_pairdens

  subroutine kr_pairdens_tX(A, B, deriv, Nout)
    ! Nout(pq, tX) as Mout of kr_pairdens, for an active index t and a general spinor X
    complex(kind=wp), intent(in) :: A(nsp, nsp), B(nsp, nsp)
    logical(kind=iwp), intent(in) :: deriv
    complex(kind=wp), intent(out) :: Nout(mk2, ntX)
    integer(kind=iwp) :: pp, qq, tt, xx
    logical(kind=iwp) :: same
    same = .not. deriv
    do xx=1,nsp
      do tt=1,nact_sp
        do qq=1,mk
          do pp=1,mk
            Nout(pp + (qq-1)*mk, tt + (xx-1)*nact_sp) = conjg(A(2*pp-1, act_off+tt)) * B(2*qq-1, xx) &
                                                     + conjg(A(2*pp,   act_off+tt)) * B(2*qq,   xx)
            if (.not. same) Nout(pp + (qq-1)*mk, tt + (xx-1)*nact_sp) = Nout(pp + (qq-1)*mk, tt + (xx-1)*nact_sp) &
                                                     + conjg(B(2*pp-1, act_off+tt)) * A(2*qq-1, xx) &
                                                     + conjg(B(2*pp,   act_off+tt)) * A(2*qq,   xx)
          end do
        end do
      end do
    end do
  end subroutine kr_pairdens_tX

  subroutine kr_eri_times(Min, Jout)
    ! Jout(pq, vw) = sum_rs (pq|rs) Min(rs, vw) (real integrals, complex densities)
    complex(kind=wp), intent(in) :: Min(mk2, na2)
    complex(kind=wp), intent(out) :: Jout(mk2, na2)
    integer(kind=iwp) :: kk, ll
    do ll=1,na2
      do kk=1,mk2
        M_ri(kk, 2*ll-1) = real(Min(kk, ll), kind=wp)
        M_ri(kk, 2*ll)   = aimag(Min(kk, ll))
      end do
    end do
    call dgemm_('N', 'N', mk2, 2_iwp*na2, mk2, One, eri_mo, mk2, M_ri, mk2, Zero, J_ri, mk2)
    do ll=1,na2
      do kk=1,mk2
        Jout(kk, ll) = cmplx(J_ri(kk, 2*ll-1), J_ri(kk, 2*ll), kind=wp)
      end do
    end do
  end subroutine kr_eri_times

end subroutine kr_lin_derivs

subroutine kr_tr_step(n, h, Vh, g, delta, s, lam)
  ! Trust-region step for the quadratic model m(s) = g.s + 1/2 s.H.s, ||s|| <= delta, from the
  ! eigen-decomposition H = Vh diag(h) Vh^T, solved exactly in the eigenbasis (More and Sorensen):
  ! s = -(H + lam)^-1 g with lam >= max(0, -h_min) and lam (delta - ||s||) = 0. Only the eigenvectors
  ! along which g has a component are used (kr_step_modes): the step keeps the symmetry of g, and
  ! negative curvature orthogonal to g (a direction that breaks a symmetry of the orbitals) is not
  ! followed, so there is no hard case.
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: h(n), Vh(n, n), g(n), delta
  real(kind=wp), intent(out) :: s(n), lam
  real(kind=wp), allocatable :: gt(:), st(:)
  logical(kind=iwp), allocatable :: act(:)
  real(kind=wp) :: lam_lo, lam_hi, phi, dphi, snrm, hmin, lam_new
  integer(kind=iwp) :: it

  call mma_allocate(gt, n, Label='kr_trg')
  call mma_allocate(st, n, Label='kr_trs')
  call mma_allocate(act, n, Label='kr_tra')
  gt(:) = mm_kr(g, Vh)
  call kr_step_modes(n, h, gt, act)
  lam = Zero
  st(:) = Zero
  if (any(act)) then
    hmin = minval(h, mask=act)
    if (hmin > Zero) then
      where (act) st = -gt / h
    end if
    snrm = sqrt(sum(st(:)**2))
    if ((hmin <= Zero) .or. (snrm > delta)) then
      ! boundary solution ||s(lam)|| = delta with lam > max(0, -hmin): every mode used has a component
      ! of g, so ||s(lam)|| grows without bound for lam -> -hmin when hmin < 0, and a solution exists
      lam_lo = max(Zero, -hmin)
      lam_hi = lam_lo + sqrt(sum(gt(:)**2, mask=act)) / delta + abs(hmin) + 1.0e-12_wp
      lam = lam_hi
      do it=1,200
        phi = sum((gt(:) / (h(:) + lam))**2, mask=act)
        dphi = -Two * sum(gt(:)**2 / (h(:) + lam)**3, mask=act)
        snrm = sqrt(phi)
        if (abs(snrm - delta) <= 1.0e-12_wp * delta) exit
        if (snrm > delta) then
          lam_lo = lam
        else
          lam_hi = lam
        end if
        ! Newton on 1/||s|| - 1/delta, safeguarded by bisection
        lam_new = lam - (One / snrm - One / delta) / (-Half * dphi / snrm**3)
        if ((lam_new <= lam_lo) .or. (lam_new >= lam_hi)) lam_new = Half * (lam_lo + lam_hi)
        lam = lam_new
      end do
      st(:) = Zero
      where (act) st = -gt / (h + lam)
    end if
  end if
  s(:) = mm_kr(Vh, st)
  call mma_deallocate(act)
  call mma_deallocate(st)
  call mma_deallocate(gt)
end subroutine kr_tr_step

subroutine kr_step_modes(n, h, gt, act)
  ! The eigenvectors of the Hessian that the second-order steps use (gt = components of the gradient
  ! along them): eigenvalues larger than 1e-10 in magnitude (smaller ones are flat to the precision of
  ! the Hessian, e.g. rotations that are redundant but kept), a gradient component above its noise,
  ! |v.g| > max(1e-10 |g|, 1e-12), and, for negative curvature, a substantial one, |v.g| > 1e-4 |g|.
  ! Along a direction of negative curvature a spurious small component of g (numerical noise along a
  ! direction that breaks a symmetry of the orbitals) would otherwise set the shift of the
  ! trust-region step and draw the whole step along that direction; along positive curvature such a
  ! component is harmless (the Newton step removes it).
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: h(n), gt(n)
  logical(kind=iwp), intent(out) :: act(n)
  real(kind=wp), parameter :: h_null = 1.0e-10_wp, g_rel = 1.0e-10_wp, g_abs = 1.0e-12_wp, g_neg = 1.0e-4_wp
  real(kind=wp) :: gnrm
  gnrm = sqrt(sum(gt(:)**2))
  act(:) = (abs(h(:)) > h_null) .and. (abs(gt(:)) > max(g_rel * gnrm, g_abs))
  where (h(:) < Zero) act = act .and. (abs(gt(:)) > g_neg * gnrm)
end subroutine kr_step_modes

subroutine kr_newton_step(n, h, Vh, g, s, hmin_r, n_used)
  ! Newton step from the eigen-decomposition of the Hessian, s = -sum_k (v_k.g)/h~_k v_k, with
  ! h~ = h for h > 0 and h~ = max(|h|, 1e-3) for h < 0: a descent step, damped along directions of
  ! negative curvature (as the level-shifted Newton-Raphson step of the earlier version). As in
  ! kr_tr_step only the eigenvectors selected by kr_step_modes are used; n_used is their number and
  ! hmin_r the lowest eigenvalue among them.
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: h(n), Vh(n, n), g(n)
  real(kind=wp), intent(out) :: s(n), hmin_r
  integer(kind=iwp), intent(out) :: n_used
  real(kind=wp), parameter :: h_neg = 1.0e-3_wp
  real(kind=wp), allocatable :: gt(:)
  logical(kind=iwp), allocatable :: act(:)
  integer(kind=iwp) :: k
  call mma_allocate(gt, n, Label='kr_nwg')
  call mma_allocate(act, n, Label='kr_nwa')
  gt(:) = mm_kr(g, Vh)
  call kr_step_modes(n, h, gt, act)
  hmin_r = huge(One)
  n_used = 0
  do k=1,n
    if (act(k)) then
      n_used = n_used + 1
      hmin_r = min(hmin_r, h(k))
      if (h(k) > Zero) then
        gt(k) = -gt(k) / h(k)
      else
        gt(k) = -gt(k) / max(abs(h(k)), h_neg)
      end if
    else
      gt(k) = Zero
    end if
  end do
  s(:) = mm_kr(Vh, gt)
  call mma_deallocate(act)
  call mma_deallocate(gt)
end subroutine kr_newton_step

pure function kr_split_degenerate(ndet, nRoots, iRoot_idx, ene) result(split)
  ! True if an averaged root and a root that is not averaged are degenerate (|dE| <= 1e-8 hartree)
  integer(kind=iwp), intent(in) :: ndet, nRoots, iRoot_idx(nRoots)
  real(kind=wp), intent(in) :: ene(ndet)
  logical(kind=iwp) :: split
  integer(kind=iwp) :: j, k
  split = .false.
  do j=1,ndet
    if (any(iRoot_idx(1:nRoots) == j)) cycle
    do k=1,nRoots
      if (abs(ene(iRoot_idx(k)) - ene(j)) <= 1.0e-8_wp) then
        split = .true.
        return
      end if
    end do
  end do
end function kr_split_degenerate

subroutine kr_follow_roots(ndet, nRoots, weights, ci_old, ci_new, iRoot_idx, changed)
  ! State following. ci_old(:, k) are the averaged CI vectors of the last accepted point, ci_new all
  ! eigenvectors at the new point. Returns in iRoot_idx the new eigenvectors that continue the averaged
  ! states (largest overlaps), and changed = .true. when that set differs from the current one, i.e.
  ! when an averaged root crossed a root that is not averaged. Overlaps are taken on the subspace of
  ! the averaged states for equal weights, which makes them independent of the basis chosen inside
  ! degenerate multiplets; with different weights each state is assigned greedily by overlap.
  integer(kind=iwp), intent(in) :: ndet, nRoots
  real(kind=wp), intent(in) :: weights(nRoots)
  complex(kind=wp), intent(in) :: ci_old(ndet, nRoots), ci_new(ndet, ndet)
  integer(kind=iwp), intent(inout) :: iRoot_idx(nRoots)
  logical(kind=iwp), intent(out) :: changed
  real(kind=wp), allocatable :: ov(:,:), pj(:)
  integer(kind=iwp), allocatable :: new_idx(:)
  logical(kind=iwp), allocatable :: used_j(:), used_k(:)
  integer(kind=iwp) :: j, k, m, jbest, kbest
  real(kind=wp) :: best
  logical(kind=iwp) :: eqw

  changed = .false.
  if (nRoots >= ndet) return
  call mma_allocate(ov, ndet, nRoots, Label='kr_fov')
  call mma_allocate(pj, ndet, Label='kr_fpj')
  call mma_allocate(new_idx, nRoots, Label='kr_fni')
  call mma_allocate(used_j, ndet, Label='kr_fuj')
  call mma_allocate(used_k, nRoots, Label='kr_fuk')
  do k=1,nRoots
    do j=1,ndet
      ov(j, k) = abs(dot_product(ci_new(:, j), ci_old(:, k)))**2
    end do
  end do
  eqw = (maxval(weights(1:nRoots)) - minval(weights(1:nRoots))) <= 1.0e-12_wp
  used_j(:) = .false.
  used_k(:) = .false.
  if (eqw) then
    pj(:) = sum(ov(:,:), dim=2)
    do m=1,nRoots
      best = -One
      jbest = 0
      do j=1,ndet
        if ((.not. used_j(j)) .and. (pj(j) > best)) then
          best = pj(j)
          jbest = j
        end if
      end do
      used_j(jbest) = .true.
    end do
    m = 0
    do j=1,ndet
      if (used_j(j)) then
        m = m + 1
        new_idx(m) = j
      end if
    end do
  else
    do m=1,nRoots
      best = -One
      jbest = 0
      kbest = 0
      do k=1,nRoots
        if (used_k(k)) cycle
        do j=1,ndet
          if (used_j(j)) cycle
          if (ov(j, k) > best) then
            best = ov(j, k)
            jbest = j
            kbest = k
          end if
        end do
      end do
      used_j(jbest) = .true.
      used_k(kbest) = .true.
      new_idx(kbest) = jbest
    end do
  end if
  do k=1,nRoots
    if (.not. any(iRoot_idx(1:nRoots) == new_idx(k))) changed = .true.
  end do
  if (.not. eqw) then
    do k=1,nRoots
      if (iRoot_idx(k) /= new_idx(k)) changed = .true.
    end do
  end if
  if (changed) iRoot_idx(1:nRoots) = new_idx(1:nRoots)
  call mma_deallocate(used_k)
  call mma_deallocate(used_j)
  call mma_deallocate(new_idx)
  call mma_deallocate(pj)
  call mma_deallocate(ov)
end subroutine kr_follow_roots


subroutine kr_input_error(kword, msg)
  ! Error in the KR-SA-GASSCF input: report it and stop with _RC_INPUT_ERROR_
  character(len=*), intent(in) :: kword, msg
  write(u6,*)
  write(u6,'(1X,A)') 'KR-SA-GASSCF input error ('//kword//'): '//trim(msg)
  call WarningMessage(2,'KR-SA-GASSCF: error in the input of '//kword//'.')
  call Quit_OnUserError()
end subroutine kr_input_error

end module kr_sagasscf_mod
