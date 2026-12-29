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
! ISO_C_BINDING Bridge to the Amalgamated ISO C17 AIM Library
! (External/libaim/aim.c & aim.h, libaim 1.2.0, AIM-WFX-3.0).
!
! NOTE: OpenMolcas compiles Fortran with 64-bit default integers (_I8_).
! Every C ABI call below uses explicit integer(c_int32_t),
! integer(c_int64_t), and real(c_double) bindings so 32-bit int32_t C
! parameters never receive 64-bit Fortran integers.
!***********************************************************************

module aim_molcas_bridge

use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_double, c_int32_t, c_int64_t, &
                                       c_null_char, c_null_ptr, c_ptr, c_sizeof
use Definitions, only: wp, iwp, u6
use Isotopes, only: MaxAtomNum, PTab
use stdalloc, only: mma_allocate, mma_deallocate

implicit none
private

public :: AIM_KEITH_LXYZ
public :: aim_keith_type_from_lxyz
public :: run_molcas_aim_in_memory

integer(c_int32_t), parameter :: AIM_OK_C              = 0_c_int32_t
integer(c_int32_t), parameter :: AIM_ERR_UNSUPPORTED_C = -8_c_int32_t
integer(c_int32_t), parameter :: AIM_HOST_REFUSED_C    = -101_c_int32_t ! aim_host_basins.c
integer(c_int32_t), parameter :: AIM_HOST_NO_SHELL_C   = -102_c_int32_t ! aim_host_basins.c
integer(c_int32_t), parameter :: AIM_HOST_NOT_ZERO_FLUX_C = -103_c_int32_t ! aim_host_basins.c
integer(c_int32_t), parameter :: AIM_EXEC_SERIAL_C     = 0_c_int32_t
integer(c_int32_t), parameter :: AIM_EXEC_OPENMP_C     = 1_c_int32_t
integer(c_int32_t), parameter :: AIM_SYM_C1_C          = 0_c_int32_t
integer(c_int32_t), parameter :: AIM_SYM_MAXIMAL_C     = 1_c_int32_t

! Canonical Keith 1..84 (s..i) -> (lx, ly, lz) table
integer(kind=iwp), parameter :: AIM_KEITH_LXYZ(3, 84) = reshape([ &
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

character(len=2), parameter :: ELEM_SYM_BRIDGE(0:54) = [ &
  'Bq','H ','He','Li','Be','B ','C ','N ','O ','F ','Ne', &
  'Na','Mg','Al','Si','P ','S ','Cl','Ar','K ','Ca','Sc', &
  'Ti','V ','Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge', &
  'As','Se','Br','Kr','Rb','Sr','Y ','Zr','Nb','Mo','Tc', &
  'Ru','Rh','Pd','Ag','Cd','In','Sn','Sb','Te','I ','Xe']

type, bind(C) :: aim_cp_c
  real(c_double)     :: xyz(3)
  real(c_double)     :: rho
  real(c_double)     :: grad_norm
  real(c_double)     :: hess_eig(3)
  real(c_double)     :: laplacian
  real(c_double)     :: krawczyk_radius
  integer(c_int32_t) :: rank
  integer(c_int32_t) :: signature
  integer(c_int32_t) :: cp_type
  integer(c_int32_t) :: local_test_passed
end type aim_cp_c

type, bind(C) :: aim_atom_result_c
  integer(c_int32_t) :: atom_index
  real(c_double)     :: nuclear_charge
  real(c_double)     :: center(3)
  real(c_double)     :: N
  real(c_double)     :: q
  real(c_double)     :: dipole(3)
  real(c_double)     :: volume
  real(c_double)     :: G
  real(c_double)     :: K
  real(c_double)     :: L
  real(c_double)     :: reserved_energy
  real(c_double)     :: V_BIE
  real(c_double)     :: E_BIE
  real(c_double)     :: dV_surf
  real(c_double)     :: lambda_loc
  integer(c_int32_t) :: host_basin
end type aim_atom_result_c

interface
  function c_aim_host_struct_size(which) bind(C, name='aim_host_struct_size') result(nbytes)
    import :: c_int32_t, c_int64_t
    integer(c_int32_t), value :: which
    integer(c_int64_t) :: nbytes
  end function c_aim_host_struct_size

  function c_aim_version_major() bind(C, name='aim_version_major') result(v)
    import :: c_int32_t
    integer(c_int32_t) :: v
  end function c_aim_version_major

  function c_aim_version_minor() bind(C, name='aim_version_minor') result(v)
    import :: c_int32_t
    integer(c_int32_t) :: v
  end function c_aim_version_minor

  function c_aim_version_patch() bind(C, name='aim_version_patch') result(v)
    import :: c_int32_t
    integer(c_int32_t) :: v
  end function c_aim_version_patch

  function c_aim_ctx_create(backend, n_threads) bind(C, name='aim_ctx_create') result(ctx)
    import :: c_int32_t, c_ptr
    integer(c_int32_t), value :: backend, n_threads
    type(c_ptr) :: ctx
  end function c_aim_ctx_create

  subroutine c_aim_ctx_destroy(ctx) bind(C, name='aim_ctx_destroy')
    import :: c_ptr
    type(c_ptr), value :: ctx
  end subroutine c_aim_ctx_destroy

  function c_aim_wfn_create_raw_prims( &
      n_atoms, atomic_Z, atom_xyz, &
      n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit, prim_exponents, &
      n_mo, mo_occ, mo_prim_coeffs, rdm1_mo_optional, check_unit_mos, &
      ortho_err_out, perm_repaired_out, status_out) &
      bind(C, name='aim_wfn_create_raw_prims') result(wfn)
    import :: c_double, c_int32_t, c_ptr
    integer(c_int32_t), value :: n_atoms, n_prims, n_mo, check_unit_mos
    real(c_double), intent(in)     :: atomic_Z(*)
    real(c_double), intent(in)     :: atom_xyz(*)
    integer(c_int32_t), intent(in) :: prim_center_0based(*)
    integer(c_int32_t), intent(in) :: prim_keith_type(*)
    integer(c_int32_t), intent(in) :: prim_lxyz_explicit(*)
    real(c_double), intent(in)     :: prim_exponents(*)
    real(c_double), intent(in)     :: mo_occ(*)
    real(c_double), intent(in)     :: mo_prim_coeffs(*)
    real(c_double), intent(in)     :: rdm1_mo_optional(*)
    real(c_double), intent(out)    :: ortho_err_out
    integer(c_int32_t), intent(out):: perm_repaired_out
    integer(c_int32_t), intent(out):: status_out
    type(c_ptr) :: wfn
  end function c_aim_wfn_create_raw_prims

  function c_aim_wfn_set_active_2rdm( &
      wfn, n_inact, inact_mo_idx, n_act, act_mo_idx, ref_mo_C, rdm1_act, rdm2_act_chem) &
      bind(C, name='aim_wfn_set_active_2rdm') result(rc)
    import :: c_double, c_int32_t, c_ptr
    type(c_ptr), value             :: wfn
    integer(c_int32_t), value      :: n_inact, n_act
    integer(c_int32_t), intent(in) :: inact_mo_idx(*)
    integer(c_int32_t), intent(in) :: act_mo_idx(*)
    real(c_double), intent(in)     :: ref_mo_C(*)
    real(c_double), intent(in)     :: rdm1_act(*)
    real(c_double), intent(in)     :: rdm2_act_chem(*)
    integer(c_int32_t) :: rc
  end function c_aim_wfn_set_active_2rdm

  function c_aim_wfn_load_file(path, format_out, ortho_err_out, perm_repaired_out, status_out) &
      bind(C, name='aim_wfn_load_file') result(wfn)
    import :: c_char, c_double, c_int32_t, c_ptr
    character(kind=c_char), intent(in) :: path(*)
    integer(c_int32_t), intent(out)    :: format_out, perm_repaired_out, status_out
    real(c_double), intent(out)        :: ortho_err_out
    type(c_ptr) :: wfn
  end function c_aim_wfn_load_file

  subroutine c_aim_wfn_destroy(wfn) bind(C, name='aim_wfn_destroy')
    import :: c_ptr
    type(c_ptr), value :: wfn
  end subroutine c_aim_wfn_destroy

  function c_aim_find_critical_points(ctx, wfn, max_cps, cps_out, counts_nbrc_out, euler_out) &
      bind(C, name='aim_find_critical_points') result(n_found)
    import :: c_int32_t, c_ptr, aim_cp_c
    type(c_ptr), value              :: ctx, wfn
    integer(c_int32_t), value       :: max_cps
    type(aim_cp_c), intent(out)     :: cps_out(*)
    integer(c_int32_t), intent(out) :: counts_nbrc_out(4)
    integer(c_int32_t), intent(out) :: euler_out
    integer(c_int32_t) :: n_found
  end function c_aim_find_critical_points

  function c_aim_host_integrate_basins( &
       ctx, wfn, atomic_Z, atom_xyz, n_theta, n_phi, n_rad, compute_bie, sym_mode, unfold_full_orbit, &
       atoms_out, n_unique_computed_out, delta_pair_out, summary_out, report_out9, n_unconverged_atoms_out, &
       atomic_number, core_replaced, n_edf, edf_atom, edf_type, edf_exp, edf_coeff, n_cps, cps, nucleus_gap_out, max_extra, &
       extra_out, n_extra_out, shell_toward_out, shell_depth_out, shell_apart_out, checks_only) &
       bind(C, name='aim_host_integrate_basins') result(rc)
    import :: c_ptr, c_int32_t, c_double, aim_atom_result_c, aim_cp_c
    type(c_ptr), value :: ctx, wfn
    real(c_double), intent(in) :: atomic_Z(*), atom_xyz(*)
    integer(c_int32_t), value :: n_theta, n_phi, n_rad, compute_bie, sym_mode, unfold_full_orbit
    type(aim_atom_result_c), intent(out) :: atoms_out(*)
    integer(c_int32_t), intent(out) :: n_unique_computed_out
    type(c_ptr), value :: delta_pair_out
    real(c_double), intent(out) :: summary_out(4), report_out9(9, *)
    integer(c_int32_t), intent(out) :: n_unconverged_atoms_out
    integer(c_int32_t), intent(in) :: atomic_number(*), core_replaced(*)
    integer(c_int32_t), value :: n_edf
    integer(c_int32_t), intent(in) :: edf_atom(*), edf_type(*)
    real(c_double), intent(in) :: edf_exp(*), edf_coeff(*)
    integer(c_int32_t), value :: n_cps
    type(aim_cp_c), intent(in) :: cps(*)
    real(c_double), intent(out) :: nucleus_gap_out(4, *)
    integer(c_int32_t), value :: max_extra
    real(c_double), intent(out) :: extra_out(4, *)
    integer(c_int32_t), intent(out) :: n_extra_out, shell_toward_out(*)
    real(c_double), intent(out) :: shell_depth_out(*)
    integer(c_int32_t), intent(out) :: shell_apart_out(*)
    integer(c_int32_t), value :: checks_only
    integer(c_int32_t) :: rc
  end function c_aim_host_integrate_basins
end interface

contains

! the symbol of atomic number z; the table above ends at Xe
pure function aim_symbol(z) result(sym)
  integer(kind=iwp), intent(in) :: z
  character(len=2)              :: sym
  if (z <= 54_iwp) then
    sym = ELEM_SYM_BRIDGE(max(0_iwp, z))
  else
    sym = adjustl(PTab(min(z, int(MaxAtomNum, iwp))))
  end if
end function aim_symbol

pure function aim_keith_type_from_lxyz(lx, ly, lz) result(tcode)
  integer(kind=iwp), intent(in) :: lx, ly, lz
  integer(kind=iwp) :: tcode, ltot, k
  tcode = 0
  if ((lx < 0) .or. (ly < 0) .or. (lz < 0)) return
  ltot = lx + ly + lz
  if (ltot <= 4) then
    do k=1,35
      if ((AIM_KEITH_LXYZ(1,k) == lx) .and. &
          (AIM_KEITH_LXYZ(2,k) == ly) .and. &
          (AIM_KEITH_LXYZ(3,k) == lz)) then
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
end function aim_keith_type_from_lxyz

subroutine run_molcas_aim_in_memory( &
    module_tag, state_label, ref_energy, &
    n_atoms, atnums, charges, coords, &
    n_prims, prim_cnt_1based, prim_typ, prim_lxyz, prim_exp, &
    n_mo, C_prim, rdm1_mo, &
    has_2rdm, n_act, act_idx_1based, p2_act_chem_c, &
    ecp_in_operator, fragment_in_operator, wfx_verify_path)
  character(len=*), intent(in)  :: module_tag, state_label
  real(kind=wp), intent(in)     :: ref_energy
  integer(kind=iwp), intent(in) :: n_atoms, atnums(n_atoms), n_prims, n_mo, n_act
  integer(kind=iwp), intent(in) :: prim_cnt_1based(n_prims), prim_typ(n_prims), prim_lxyz(3, n_prims)
  integer(kind=iwp), intent(in) :: act_idx_1based(*)
  real(kind=wp), intent(in)     :: charges(n_atoms), coords(3, n_atoms), prim_exp(n_prims)
  real(kind=wp), intent(in)     :: C_prim(n_prims, n_mo), rdm1_mo(n_mo, n_mo)
  logical(kind=iwp), intent(in) :: has_2rdm
  real(kind=wp), intent(in)     :: p2_act_chem_c(*)
  ! a potential in the one-electron operator beside the nuclear attraction (module aim_potential)
  logical(kind=iwp), intent(in) :: ecp_in_operator, fragment_in_operator
  character(len=*), intent(in), optional :: wfx_verify_path

  integer(c_int32_t) :: nat_c, npr_c, nmo_c, sym_c, nthr_c
  integer(c_int32_t) :: perm_rep_c, status_c, rc_c, n_uniq_c, max_cps_c, n_cps_c, euler_c
  integer(c_int32_t) :: counts_nbrc_c(4), n_inact_c, n_act_c, fmt_wfx_c, perm_wfx_c, st_wfx_c
  real(c_double)     :: ortho_err_c, summary_c(4), ortho_wfx_c, summary_wfx_c(4)
  type(c_ptr)        :: ctx_p, wfn_p, wfn_wfx_p

  integer(c_int32_t), allocatable :: p_ctr0_c(:), p_typ_c(:), p_lxyz_c(:), in_idx0_c(:), act_idx0_c(:), atnum_c(:), repl_c(:)
  integer(c_int32_t), allocatable :: toward_c(:), apart_c(:)
  integer(c_int32_t) :: no_edf_i(1) ! OpenMolcas puts no core density back
  real(c_double)     :: no_edf_r(1)
  real(c_double), allocatable :: depth_c(:)
  logical(kind=iwp), allocatable  :: is_act_mo(:)
  real(c_double), allocatable     :: Z_c(:), xyz_c(:), p_exp_c(:), occ_c(:), mo_C_c(:), rdm1_c(:)
  real(c_double), allocatable     :: d1_act_c(:), p2_act_c(:)
  type(aim_cp_c), allocatable   :: cps_c(:)
  type(aim_atom_result_c), allocatable :: atoms_c(:), atoms_wfx_c(:)
  real(c_double), allocatable            :: report_c(:,:), report_wfx_c(:,:), gap_c(:,:), extra_c(:,:)
  real(kind=wp), allocatable             :: pop_n(:), refused(:), nna_rho(:), flux_l(:)
  logical(kind=iwp)                      :: valence_core, no_bie
  integer(c_int32_t)                     :: n_unconv_c, n_unconv_wfx_c, rc_basin_c, n_extra_c, bie_c
  character(kind=c_char), allocatable    :: cpath(:)

  character(len=256) :: env_buf, wfx_chk
  character(len=72)  :: head
  character(len=16)  :: aname, cp_lbl, reach, value
  integer(kind=iwp)  :: i, j, k, u, v, n4, istat_rd, ithr, znum, slen, n_refused
  real(kind=wp)      :: ellip, mu_perp, max_dN_wfx, max_dEBIE_wfx
  type(aim_cp_c)          :: cp_probe
  type(aim_atom_result_c) :: atom_probe

  if ((n_atoms <= 0) .or. (n_prims <= 0) .or. (n_mo <= 0)) return

  ! libaim writes into arrays of these two types: their sizes must be those of the C structures
  if ((c_aim_host_struct_size(0_c_int32_t) /= int(c_sizeof(cp_probe), c_int64_t)) .or. &
      (c_aim_host_struct_size(1_c_int32_t) /= int(c_sizeof(atom_probe), c_int64_t))) then
    call WarningMessage(2, 'AIM: the Fortran types do not match aim_cp and aim_atom_result of libaim')
    call Abend()
  end if

  nat_c = int(n_atoms, c_int32_t)
  npr_c = int(n_prims, c_int32_t)
  nmo_c = int(n_mo, c_int32_t)

  ! Symmetry & thread defaults (overridable via MOLCAS_AIM_SYM / MOLCAS_AIM_THREADS)
  sym_c  = AIM_SYM_MAXIMAL_C
  nthr_c = 4_c_int32_t

  env_buf = ''
  call get_environment_variable('MOLCAS_AIM_SYM', env_buf)
  call UpCase(env_buf)
  if (trim(adjustl(env_buf)) == 'C1') sym_c = AIM_SYM_C1_C

  env_buf = ''
  call get_environment_variable('MOLCAS_AIM_THREADS', env_buf)
  if (len_trim(env_buf) == 0) call get_environment_variable('OMP_NUM_THREADS', env_buf)
  if (len_trim(env_buf) > 0) then
    read(env_buf, *, iostat=istat_rd) ithr
    if ((istat_rd == 0) .and. (ithr >= 1) .and. (ithr <= 256)) nthr_c = int(ithr, c_int32_t)
  end if

  allocate(Z_c(n_atoms), xyz_c(3*n_atoms))
  allocate(p_ctr0_c(n_prims), p_typ_c(n_prims), p_lxyz_c(3*n_prims), p_exp_c(n_prims))
  allocate(occ_c(n_mo), mo_C_c(n_prims*n_mo), rdm1_c(n_mo*n_mo))

  do i=1,n_atoms
    Z_c(i) = real(charges(i), c_double)
    xyz_c(3*(i-1)+1) = real(coords(1, i), c_double)
    xyz_c(3*(i-1)+2) = real(coords(2, i), c_double)
    xyz_c(3*(i-1)+3) = real(coords(3, i), c_double)
  end do

  do k=1,n_prims
    p_ctr0_c(k)         = int(prim_cnt_1based(k) - 1_iwp, c_int32_t)
    p_typ_c(k)          = int(prim_typ(k), c_int32_t)
    p_lxyz_c(3*(k-1)+1) = int(prim_lxyz(1, k), c_int32_t)
    p_lxyz_c(3*(k-1)+2) = int(prim_lxyz(2, k), c_int32_t)
    p_lxyz_c(3*(k-1)+3) = int(prim_lxyz(3, k), c_int32_t)
    p_exp_c(k)          = real(prim_exp(k), c_double)
  end do

  ! C row-major mo_prim_coeffs[im * n_prims + ip] matches Fortran C_prim(ip, im)
  k = 0
  do i=1,n_mo
    occ_c(i) = real(rdm1_mo(i, i), c_double)
    do j=1,n_prims
      k = k + 1
      mo_C_c(k) = real(C_prim(j, i), c_double)
    end do
  end do

  k = 0
  do i=1,n_mo
    do j=1,n_mo
      k = k + 1
      rdm1_c(k) = real(0.5_wp * (rdm1_mo(i, j) + rdm1_mo(j, i)), c_double)
    end do
  end do

  ctx_p = c_aim_ctx_create(AIM_EXEC_OPENMP_C, nthr_c)
  if (.not. c_associated(ctx_p)) ctx_p = c_aim_ctx_create(AIM_EXEC_SERIAL_C, 1_c_int32_t)

  ortho_err_c = 0.0_c_double
  perm_rep_c  = 0_c_int32_t
  status_c    = 0_c_int32_t
  wfn_p = c_aim_wfn_create_raw_prims( &
    nat_c, Z_c, xyz_c, npr_c, p_ctr0_c, p_typ_c, p_lxyz_c, p_exp_c, &
    nmo_c, occ_c, mo_C_c, rdm1_c, 1_c_int32_t, ortho_err_c, perm_rep_c, status_c)

  if ((.not. c_associated(wfn_p)) .or. (status_c /= AIM_OK_C)) then
    write(u6,'(1X,A,I0)') 'AIM in-memory bridge error: aim_wfn_create_raw_prims returned status = ', int(status_c, iwp)
    if (c_associated(wfn_p)) call c_aim_wfn_destroy(wfn_p)
    if (c_associated(ctx_p)) call c_aim_ctx_destroy(ctx_p)
    deallocate(Z_c, xyz_c, p_ctr0_c, p_typ_c, p_lxyz_c, p_exp_c, occ_c, mo_C_c, rdm1_c)
    return
  end if

  ! Attach correlated active-space 2-RDM identically to AIM-WFX-3.0 <Active 2-RDMs>
  if (has_2rdm .and. (n_act > 0) .and. (n_act <= n_mo)) then
    call mma_allocate(is_act_mo, n_mo, Label='aim_isac')
    is_act_mo(:) = .false.
    allocate(act_idx0_c(n_act), in_idx0_c(max(1_iwp, n_mo)), d1_act_c(n_act*n_act))
    n4 = n_act * n_act * n_act * n_act
    allocate(p2_act_c(n4))

    do u=1,n_act
      act_idx0_c(u) = int(act_idx_1based(u) - 1_iwp, c_int32_t)
      if ((act_idx_1based(u) >= 1) .and. (act_idx_1based(u) <= n_mo)) then
        is_act_mo(act_idx_1based(u)) = .true.
      end if
    end do

    n_inact_c = 0_c_int32_t
    in_idx0_c(:) = 0_c_int32_t
    do i=1,n_mo
      if (is_act_mo(i)) cycle
      if (rdm1_mo(i, i) > 1.90_wp) then
        n_inact_c = n_inact_c + 1_c_int32_t
        in_idx0_c(n_inact_c) = int(i - 1_iwp, c_int32_t)
      end if
    end do

    k = 0
    do u=1,n_act
      do v=1,n_act
        k = k + 1
        d1_act_c(k) = real(0.5_wp * (rdm1_mo(act_idx_1based(u), act_idx_1based(v)) + &
                                     rdm1_mo(act_idx_1based(v), act_idx_1based(u))), c_double)
      end do
    end do

    do k=1,n4
      p2_act_c(k) = real(p2_act_chem_c(k), c_double)
    end do

    n_act_c = int(n_act, c_int32_t)
    rc_c = c_aim_wfn_set_active_2rdm( &
      wfn_p, n_inact_c, in_idx0_c, n_act_c, act_idx0_c, mo_C_c, d1_act_c, p2_act_c)
    if (rc_c /= AIM_OK_C) then
      write(u6,'(1X,A,I0)') 'AIM warning: aim_wfn_set_active_2rdm returned rc = ', int(rc_c, iwp)
    end if

    deallocate(act_idx0_c, in_idx0_c, d1_act_c, p2_act_c)
    call mma_deallocate(is_act_mo)
  end if

  ! 1. Critical-point search + local contraction test
  max_cps_c = int(max(64_iwp, 16_iwp * n_atoms), c_int32_t)
  allocate(cps_c(max_cps_c))
  counts_nbrc_c(:) = 0_c_int32_t
  euler_c = 0_c_int32_t
  n_cps_c = c_aim_find_critical_points(ctx_p, wfn_p, max_cps_c, cps_c, counts_nbrc_c, euler_c)

  if (n_cps_c < 0_c_int32_t) then
    call WarningMessage(1, 'AIM: critical-point search failed')
    write(u6,'(1X,A,I0)') ' AIM WARNING: critical-point search failed, status ', int(n_cps_c, iwp)
  else if (euler_c /= 1_c_int32_t) then
    call WarningMessage(1, 'AIM: critical-point search is incomplete')
    write(u6,'(1X,A)') ' AIM WARNING: Poincare-Hopf sum is not 1: critical points are missing'
  end if

  ! 2. Zero-flux atomic basin & 3D punctured-Maxwell BIE integration (the rules are adaptive)
  allocate(atoms_c(n_atoms), report_c(9, n_atoms), atnum_c(n_atoms), repl_c(n_atoms), gap_c(4, n_atoms), &
           extra_c(4, max(1_c_int32_t, n_cps_c)), toward_c(n_atoms), depth_c(n_atoms), apart_c(n_atoms))
  atnum_c(:) = int(atnums(:), c_int32_t)
  ! 2 where an ECP replaces core electrons: they are not put back, so the valence density needs no maximum
  ! there, but a shell toward every other nucleus and zero-flux basin surfaces (aim_host_basins.c)
  repl_c(:) = merge(2_c_int32_t, 0_c_int32_t, atnums(:) - nint(charges(:), kind(atnums)) >= 1)
  valence_core = any(repl_c(:) == 2_c_int32_t)
  ! a potential in the one-electron operator, whether it replaces core electrons or not, is not partitioned:
  ! no basin interaction energy
  no_bie = ecp_in_operator .or. fragment_in_operator .or. valence_core
  bie_c = merge(0_c_int32_t, 1_c_int32_t, no_bie)
  gap_c(:, :) = -1.0_c_double
  toward_c(:) = -1_c_int32_t
  depth_c(:) = -1.0_c_double
  apart_c(:) = 0_c_int32_t
  n_uniq_c = 0_c_int32_t
  summary_c(:) = 0.0_c_double
  rc_c = c_aim_host_integrate_basins( &
    ctx_p, wfn_p, Z_c, xyz_c, 0_c_int32_t, 0_c_int32_t, 0_c_int32_t, bie_c, sym_c, 1_c_int32_t, &
    atoms_c, n_uniq_c, c_null_ptr, summary_c, report_c, n_unconv_c, atnum_c, repl_c, 0_c_int32_t, no_edf_i, no_edf_i, &
    no_edf_r, no_edf_r, n_cps_c, cps_c, gap_c, &
    int(size(extra_c, 2), c_int32_t), extra_c, n_extra_c, toward_c, depth_c, apart_c, 0_c_int32_t)

  write(u6,*)
  write(u6,'(1X,A)') repeat('=', 108)
  if (no_bie) then
    head = ' OpenMolcas In-Memory AIM (libaim v'
  else
    head = ' OpenMolcas In-Memory AIM & 3D Punctured-Maxwell BIE (libaim v'
  end if
  write(u6,'(1X,A,I0,A,I0,A,I0,A,A,A,A)') &
    trim(head), &
    int(c_aim_version_major(), iwp), '.', int(c_aim_version_minor(), iwp), '.', &
    int(c_aim_version_patch(), iwp), ' | ', trim(module_tag), ' : ', trim(state_label)
  write(u6,'(1X,A)') repeat('=', 108)
  write(u6,'(1X,A,I0,A,I0,A,ES10.3,A,A,A,I0,A,I0)') &
    ' Primitives = ', n_prims, ' | MOs = ', n_mo, ' | max|C^T S C - I| = ', real(ortho_err_c, wp), &
    ' | Active 2-RDM = ', merge('YES', 'NO ', has_2rdm .and. (n_act > 0)), &
    ' | Unique Basins = ', int(n_uniq_c, iwp), '/', n_atoms
  env_buf = ''
  call get_environment_variable('MOLCAS_AIM_GRID', env_buf)
  if (len_trim(env_buf) > 0) write(u6,'(1X,A)') 'MOLCAS_AIM_GRID is ignored: libaim chooses its own quadrature rules'

  if (n_cps_c > 0_c_int32_t) then
    write(u6,'(1X,A,I0,A,I0,A,I0,A,I0,A,I0)') &
      ' Poincare-Hopf Topology (n - b + r - c): n=', int(counts_nbrc_c(1), iwp), &
      ' b=', int(counts_nbrc_c(2), iwp), ' r=', int(counts_nbrc_c(3), iwp), &
      ' c=', int(counts_nbrc_c(4), iwp), ' => chi = ', int(euler_c, iwp)
    write(u6,'(1X,A)') repeat('-', 108)
    write(u6,'(1X,A)') &
      ' CP   (r,s)      x (bohr)     y (bohr)     z (bohr)       rho(r_c)       lap(rho)      lam_1        lam_2       ellip'
    write(u6,'(1X,A)') repeat('-', 108)
    do i=1,int(n_cps_c, iwp)
      write(cp_lbl, '(A,I0,A,I0,A)') '(', int(cps_c(i)%rank, iwp), ',', int(cps_c(i)%signature, iwp), ')'
      ellip = 0.0_wp
      if ((cps_c(i)%cp_type == 2_c_int32_t) .and. (abs(cps_c(i)%hess_eig(2)) > 1.0e-14_wp)) then
        ellip = real(cps_c(i)%hess_eig(1) / cps_c(i)%hess_eig(2) - 1.0_c_double, wp)
      end if
      write(u6,'(1X,I3,2X,A7,3(1X,F12.6),2(1X,ES13.6),2(1X,ES12.5),1X,ES11.4)') &
        i, adjustl(cp_lbl), &
        real(cps_c(i)%xyz(1), wp), real(cps_c(i)%xyz(2), wp), real(cps_c(i)%xyz(3), wp), &
        real(cps_c(i)%rho, wp), real(cps_c(i)%laplacian, wp), &
        real(cps_c(i)%hess_eig(1), wp), real(cps_c(i)%hess_eig(2), wp), ellip
    end do
  end if

  rc_basin_c = rc_c
  if (rc_c == AIM_ERR_UNSUPPORTED_C) then
    call WarningMessage(1, 'AIM: basin interaction energies are not available')
    write(u6,'(1X,A)') ' AIM WARNING: BIE not available (status -8): the data do not determine the pair density'
    write(u6,'(1X,A)') ' (e.g. fractional occupations without an active 2-RDM). V_BIE and E_BIE are NaN.'
  end if

  do i=1,n_atoms
    if (gap_c(1, i) > -2.5_c_double) cycle ! -3: a replaced core without a maximum
    write(u6,'(1X,2A,I0,A,I0,A)') trim(aim_symbol(atnums(i))), ' (centre ', i, '): ', atnums(i) - nint(charges(i), kind(atnums)), &
      ' core electrons are replaced by a pseudopotential; the valence density needs no maximum at this nucleus.'
  end do
  if (rc_c /= AIM_HOST_NO_SHELL_C) then
    do i=1,n_atoms
      if ((toward_c(i) < 0_c_int32_t) .or. (depth_c(i) < 0.0_c_double)) cycle
      j = int(toward_c(i), iwp) + 1
      write(value, '(F16.2)') real(depth_c(i), wp)
      write(u6,'(1X,2A,I0,3A,I0,A)') trim(aim_symbol(atnums(i))), ' (centre ', i, &
        '): shallowest shell depth '//trim(adjustl(value))//', toward ', trim(aim_symbol(atnums(j))), ' (centre ', j, &
        ') (maximum over the minimum behind it).'
    end do
  end if

  if (rc_c == AIM_HOST_NO_SHELL_C) then
    call WarningMessage(1, 'AIM: no atomic basins for this wavefunction')
    write(u6,'(1X,A)') repeat('-', 108)
    write(u6,'(1X,A)') 'No atomic table: the valence density alone does not have the molecule''s basins;'// &
      ' use an all-electron calculation.'
    call mma_allocate(refused, n_atoms, Label='aim_noshell')
    n_refused = 0
    do i=1,n_atoms
      if ((toward_c(i) < 0_c_int32_t) .or. (depth_c(i) >= 0.0_c_double)) cycle
      n_refused = n_refused + 1
      refused(n_refused) = real(i, wp)
      j = int(toward_c(i), iwp) + 1
      write(reach, '(F16.3)') min(2.2_wp, 0.48_wp*sqrt(sum((coords(1:3, j) - coords(1:3, i))**2)))
      write(u6,'(1X,2A,I0,3A,I0,3A)') trim(aim_symbol(atnums(i))), ' (centre ', i, '): no density maximum on the line to ', &
        trim(aim_symbol(atnums(j))), ' (centre ', j, ') within ', trim(adjustl(reach)), ' bohr.'
    end do
    call Add_Info('AIM_NO_SHELL', refused, int(n_refused, kind(1_iwp)), 4)
    call mma_deallocate(refused)
  else if (rc_c == AIM_HOST_NOT_ZERO_FLUX_C) then
    call WarningMessage(1, 'AIM: no atomic basins for this wavefunction')
    write(u6,'(1X,A)') repeat('-', 108)
    write(u6,'(1X,A)') 'No atomic table: the basin surfaces are not zero-flux surfaces of the density:'// &
      ' |L(Omega)| exceeds 1e-4 hartree.'
    call mma_allocate(flux_l, n_atoms, Label='aim_flux')
    n_refused = 0
    do i=1,n_atoms
      if (abs(atoms_c(i)%L) <= 1.0e-4_c_double) cycle
      n_refused = n_refused + 1
      flux_l(n_refused) = real(atoms_c(i)%L, wp)
      write(value, '(ES16.2)') real(atoms_c(i)%L, wp)
      write(u6,'(1X,2A,I0,3A)') trim(aim_symbol(atnums(i))), ' (centre ', i, '): L(Omega) = ', trim(adjustl(value)), ' hartree.'
    end do
    write(u6,'(1X,A)') 'A core is replaced by a pseudopotential,'// &
      ' and the surfaces around it cannot be placed reliably.'
    write(u6,'(1X,A)') 'Use an all-electron calculation (AIM-III).'
    call Add_Info('AIM_FLUX_L', flux_l, int(n_refused, kind(1_iwp)), 4)
    call mma_deallocate(flux_l)
  else if ((rc_c == AIM_HOST_REFUSED_C) .or. (n_cps_c < 0_c_int32_t)) then
    ! a row of a nucleus without a density maximum of its own would be an empty basin of charge +Z (K3), and the
    ! electrons of a maximum at no nucleus would be spread over the atoms
    call WarningMessage(1, 'AIM: no atomic basins for this wavefunction')
    write(u6,'(1X,A)') repeat('-', 108)
    write(u6,'(1X,A)') ' AIM WARNING: no atomic basins for this wavefunction.'
    if (n_cps_c < 0_c_int32_t) then
      write(u6,'(1X,A)') ' The critical-point search failed, so the maxima of the nuclei cannot be verified.'
    else
      call mma_allocate(refused, n_atoms, Label='aim_refused')
      n_refused = 0
      do i=1,n_atoms
        if ((gap_c(1, i) > -1.5_c_double) .and. (gap_c(1, i) < 0.0_c_double)) cycle
        n_refused = n_refused + 1
        refused(n_refused) = real(i, wp)
        znum = max(0_iwp, min(54_iwp, atnums(i)))
        write(aname, '(A,I0)') trim(ELEM_SYM_BRIDGE(znum)), i
        write(u6,'(1X,3A,3F12.6,A)') ' Atom ', trim(aname), ' at (', coords(1:3, i), ') bohr has no density maximum of its own.'
        if (gap_c(1, i) >= 0.0_c_double) then
          write(u6,'(1X,A,3F12.6,A)') '   The nearest maximum is at (', real(gap_c(2:4, i), wp), ') bohr,'
          write(u6,'(1X,A,F10.6,A)') '   ', real(gap_c(1, i), wp), ' bohr away.'
        else
          write(u6,'(1X,A)') '   No density maximum is listed.'
        end if
      end do
      if (n_refused > 0) then
        call Add_Info('AIM_REFUSED', refused, int(n_refused, kind(1_iwp)), 4)
        write(u6,'(1X,A)') ' Each all-electron nucleus needs a density maximum of its own within 0.3 bohr.'
      end if
      call mma_deallocate(refused)
      if (n_extra_c > 0_c_int32_t) then
        call mma_allocate(nna_rho, int(n_extra_c, iwp), Label='aim_nna_rho')
        do i=1,int(n_extra_c, iwp)
          write(u6,'(1X,A,3F12.6,A)') ' The density has a maximum at no nucleus, at (', real(extra_c(1:3, i), wp), ') bohr,'
          write(u6,'(1X,A,ES14.6,A)') '   density ', real(extra_c(4, i), wp), ' e/bohr^3.'
          nna_rho(i) = real(extra_c(4, i), wp)
        end do
        write(u6,'(1X,A)') ' The atom-by-atom integration would spread its electrons over the atoms on no topological ground.'
        call Add_Info('AIM_NNA_RHO', nna_rho, int(n_extra_c, kind(1_iwp)), 4)
        call mma_deallocate(nna_rho)
      end if
    end if
    write(u6,'(1X,A)') ' No atomic table and no basin interaction energies are given.'
    if (valence_core) then
      continue ! `aim run` on an exported valence density has the same fault around the replaced core
    else if (n_extra_c > 0_c_int32_t) then
      write(u6,'(1X,A)') ' `aim run` of AIM 1.2.0 on an exported WFX file (WFXExport) gives each maximum a basin of its own'
      write(u6,'(1X,A)') ' except for some very weak ones; AIM 1.3.0 will keep these maxima too.'
    else
      write(u6,'(1X,A)') ' `aim run` on an exported WFX file (WFXExport) reports the multinuclear basin.'
    end if
  else if ((rc_c == AIM_OK_C) .or. (rc_c == AIM_ERR_UNSUPPORTED_C)) then
    write(u6,'(1X,A)') repeat('-', 108)
    write(u6,'(1X,A)') &
      ' Atom     Z        N(Omega)        Q(Omega)        G(Omega)       L(Omega)      V_BIE(Omega)    E_BIE(Omega)     |mu_perp|'
    write(u6,'(1X,A)') repeat('-', 108)
    do i=1,n_atoms
      znum = max(0_iwp, min(54_iwp, atnums(i)))
      write(aname, '(A,I0)') trim(ELEM_SYM_BRIDGE(znum)), i
      mu_perp = sqrt(real(atoms_c(i)%dipole(1), wp)**2 + real(atoms_c(i)%dipole(2), wp)**2)
      if (no_bie) then
        write(u6,'(1X,A6,1X,F5.1,2(2X,F14.8),1X,F14.8,1X,ES12.4,2(2X,A14),2X,ES11.4)') &
          aname, real(atoms_c(i)%nuclear_charge, wp), &
          real(atoms_c(i)%N, wp), real(atoms_c(i)%q, wp), &
          real(atoms_c(i)%G, wp), real(atoms_c(i)%L, wp), &
          'not computed', 'not computed', mu_perp
      else
        write(u6,'(1X,A6,1X,F5.1,2(2X,F14.8),1X,F14.8,1X,ES12.4,2(2X,F14.8),2X,ES11.4)') &
          aname, real(atoms_c(i)%nuclear_charge, wp), &
          real(atoms_c(i)%N, wp), real(atoms_c(i)%q, wp), &
          real(atoms_c(i)%G, wp), real(atoms_c(i)%L, wp), &
          real(atoms_c(i)%V_BIE, wp), real(atoms_c(i)%E_BIE, wp), mu_perp
      end if
    end do
    write(u6,'(1X,A)') repeat('-', 108)
    if (no_bie) then
      write(u6,'(1X,A,ES12.4,A,ES12.4)') &
        ' Raw Closure: sum(N)-N_e = ', real(summary_c(1), wp), &
        ' | max|L| = ', real(summary_c(4), wp)
      if (fragment_in_operator .and. (.not. (ecp_in_operator .or. valence_core))) then
        write(u6,'(1X,A)') 'No basin interaction energies: the one-electron operator of the embedding fragments'// &
          ' is not partitioned.'
      else
        write(u6,'(1X,A)') 'No basin interaction energies: at least one atom has a pseudopotential,'// &
          ' whose one-electron operator is not partitioned.'
        write(u6,'(1X,A)') 'Kinetic integrals and L(Omega) are those of the valence density.'
      end if
    else
      write(u6,'(1X,A,ES12.4,A,ES12.4,A,F18.10,A,ES12.4)') &
        ' Raw Closure: sum(N)-N_e = ', real(summary_c(1), wp), &
        ' | max|L| = ', real(summary_c(4), wp), &
        ' | sum(E_BIE) = ', real(summary_c(3), wp), &
        ' | sum(E_BIE)-E_ref = ', real(summary_c(3), wp) - ref_energy
    end if

    ! atomic populations for the verification checkfile
    call mma_allocate(pop_n, n_atoms, Label='aim_popn')
    do i=1,n_atoms
      pop_n(i) = real(atoms_c(i)%N, wp)
    end do
    call Add_Info('AIM_N', pop_n, int(n_atoms, kind(1_iwp)), 4)
    call mma_deallocate(pop_n)

    write(u6,'(1X,A)') repeat('-', 108)
    write(u6,'(1X,A)') ' Basin convergence (tol_N = 5.0E-05 e, tol_E = 3.0E-04 Ha, max. 400000 rays per atom):'
    write(u6,'(1X,A)') ' Atom  Conv   AngErr N    AngErr E    RadErr N    RadErr L    RadErr E   BadPanels      Rays'
    do i=1,n_atoms
      write(u6,'(1X,I5,1X,L3,5ES12.2,I12,I10)') i, report_c(9, i) > 0.5_c_double, &
        real(report_c(4, i), wp), real(report_c(5, i), wp), real(report_c(1, i), wp), &
        real(report_c(2, i), wp), real(report_c(3, i), wp), &
        int(nint(report_c(8, i)), iwp), int(nint(report_c(6, i)), iwp)
    end do
    if (sum(report_c(8, 1:n_atoms)) > 0.5_c_double) then
      write(u6,'(1X,A,I0,A)') ' NOTE: ', int(nint(sum(report_c(8, 1:n_atoms))), iwp), &
        ' radial panels (or rays with over 16 segments) were accepted unconverged'
    end if
    if ((n_unconv_c > 0_c_int32_t) .and. valence_core) then
      call WarningMessage(1, 'AIM: atomic basin integration did not converge')
      write(u6,'(1X,A,I0,A)') ' AIM WARNING: ', int(n_unconv_c, iwp), ' atomic basins did NOT converge.'
      write(u6,'(1X,A)') 'The library could not verify the region around a replaced core;'// &
        ' compare the sum of N with the number of electrons.'
    else if (n_unconv_c > 0_c_int32_t) then
      call WarningMessage(1, 'AIM: atomic basin integration did not converge')
      write(u6,'(1X,A,I0,A)') ' AIM WARNING: ', int(n_unconv_c, iwp), &
        ' atomic basins did NOT converge; their values and the sums are outside tolerance'
    else
      write(u6,'(1X,A)') ' All atomic basins met the angular tolerances'
    end if
    if (valence_core) call Add_Info('AIM_CONVERGED', [merge(1.0_wp, 0.0_wp, n_unconv_c == 0_c_int32_t)], 1, 4)
    if (no_bie) call Add_Info('AIM_BIE_GIVEN', [0.0_wp], 1, 4) ! none with a potential in the operator

    ! Optional direct parity check against an exported AIM-WFX-3.0 file on disk
    wfx_chk = ''
    if (present(wfx_verify_path)) wfx_chk = wfx_verify_path
    if (len_trim(wfx_chk) == 0) call get_environment_variable('MOLCAS_AIM_VERIFY_WFX', wfx_chk)
    if (len_trim(wfx_chk) > 0) then
      slen = len_trim(wfx_chk)
      allocate(cpath(slen + 1))
      do i=1,slen
        cpath(i) = wfx_chk(i:i)
      end do
      cpath(slen + 1) = c_null_char
      fmt_wfx_c  = 0_c_int32_t
      perm_wfx_c = 0_c_int32_t
      st_wfx_c   = 0_c_int32_t
      ortho_wfx_c = 0.0_c_double
      wfn_wfx_p = c_aim_wfn_load_file(cpath, fmt_wfx_c, ortho_wfx_c, perm_wfx_c, st_wfx_c)
      if (c_associated(wfn_wfx_p) .and. (st_wfx_c == AIM_OK_C)) then
        allocate(atoms_wfx_c(n_atoms), report_wfx_c(9, n_atoms))
        summary_wfx_c(:) = 0.0_c_double
        rc_c = c_aim_host_integrate_basins( &
          ctx_p, wfn_wfx_p, Z_c, xyz_c, 0_c_int32_t, 0_c_int32_t, 0_c_int32_t, bie_c, sym_c, 1_c_int32_t, &
          atoms_wfx_c, n_uniq_c, c_null_ptr, summary_wfx_c, report_wfx_c, n_unconv_wfx_c, atnum_c, repl_c, 0_c_int32_t, &
          no_edf_i, no_edf_i, no_edf_r, no_edf_r, n_cps_c, cps_c, gap_c, &
          int(size(extra_c, 2), c_int32_t), extra_c, n_extra_c, toward_c, depth_c, apart_c, 0_c_int32_t)
        if ((rc_c /= AIM_OK_C) .and. (rc_c /= AIM_ERR_UNSUPPORTED_C)) then
          write(u6,'(1X,A,I0)') ' AIM WARNING: basin integration of the WFX re-read failed, status ', int(rc_c, iwp)
        else
          if (n_unconv_wfx_c > 0_c_int32_t) write(u6,'(1X,A,I0,A)') ' AIM WARNING: ', &
            int(n_unconv_wfx_c, iwp), ' atomic basins of the WFX re-read did NOT converge'
          max_dN_wfx = 0.0_wp
          max_dEBIE_wfx = 0.0_wp
          do i=1,n_atoms
            max_dN_wfx = max(max_dN_wfx, abs(real(atoms_c(i)%N - atoms_wfx_c(i)%N, wp)))
            max_dEBIE_wfx = max(max_dEBIE_wfx, abs(real(atoms_c(i)%E_BIE - atoms_wfx_c(i)%E_BIE, wp)))
          end do
          if (no_bie) then
            write(u6,'(1X,A,ES12.4,A,A)') &
              ' In-Memory vs WFX-3.0 Parity: max|dN| = ', max_dN_wfx, ' | file = ', trim(wfx_chk)
          else if ((rc_c == AIM_OK_C) .and. (rc_basin_c == AIM_OK_C)) then
            write(u6,'(1X,A,ES12.4,A,ES12.4,A,A)') &
              ' In-Memory vs WFX-3.0 Parity: max|dN| = ', max_dN_wfx, &
              ' | max|dE_BIE| = ', max_dEBIE_wfx, ' | file = ', trim(wfx_chk)
          else
            write(u6,'(1X,A,ES12.4,A,I0,A,I0,A,A)') &
              ' In-Memory vs WFX-3.0 Parity: max|dN| = ', max_dN_wfx, &
              ' | dE_BIE not available, status in memory ', int(rc_basin_c, iwp), &
              ', file ', int(rc_c, iwp), ' | file = ', trim(wfx_chk)
          end if
        end if
        deallocate(atoms_wfx_c, report_wfx_c)
        call c_aim_wfn_destroy(wfn_wfx_p)
      else
        call WarningMessage(1, 'AIM: the WFX file could not be re-read')
        write(u6,'(1X,A,I0,A,A)') ' AIM WARNING: WFX re-read failed, status ', int(st_wfx_c, iwp), &
          ' | file = ', trim(wfx_chk)
        if (c_associated(wfn_wfx_p)) call c_aim_wfn_destroy(wfn_wfx_p)
      end if
      deallocate(cpath)
    end if
  else
    call WarningMessage(1, 'AIM: atomic basin integration failed')
    write(u6,'(1X,A,I0)') ' AIM basin integration returned error code ', int(rc_c, iwp)
  end if
  write(u6,'(1X,A)') repeat('=', 108)

  deallocate(cps_c, atoms_c, report_c, atnum_c, repl_c, gap_c, extra_c, toward_c, depth_c, apart_c)
  call c_aim_wfn_destroy(wfn_p)
  if (c_associated(ctx_p)) call c_aim_ctx_destroy(ctx_p)
  deallocate(Z_c, xyz_c, p_ctr0_c, p_typ_c, p_lxyz_c, p_exp_c, occ_c, mo_C_c, rdm1_c)
end subroutine run_molcas_aim_in_memory

end module aim_molcas_bridge
