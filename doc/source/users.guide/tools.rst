GUI
===

The manual for graphical viewer :program:`GV`, and :program:`LUSCUS` can be found
online: https://www.molcas.org/GV/, http://luscus.sourceforge.net/.

.. .. include:: gv.inc

.. .. include:: yattagawa.inc

.. include:: molden.inc

.. .. include:: c2molcas.inc

.. index::
   single: Tool; molcas_to_wfx.py
   single: AIM-WFX-3.0
   single: PGA-WFX-2.0

.. _UG\:sec\:pga_wfx_tools:

AIM-WFX-3.0 / PGA-WFX-2.0 export scripts
----------------------------------------

.. note::

   These scripts are provided in :file:`Tools/wfx_export/` and require
   Python 3 with the :program:`numpy` and :program:`h5py` modules.

The script :file:`Tools/wfx_export/molcas_to_wfx.py` (together with
:file:`Tools/wfx_export/molcas_aimh5.py`) writes an AIM-WFX-3.0 /
PGA-WFX-2.0 file (see :kword:`WFXExport` in :program:`RASSI` and
:numref:`UG:sec:rasscf_krgasscf`) and/or a canonical 14-group AIM HDF5
(``.aim.h5`` / ``.h5``, ``libver=V110``) container from the HDF5 files of a
calculation, checks an existing WFX file, or parses augmented ``<AIM ...>``
result blocks from an ``.out.wfx`` file via ``read_aim_results`` (or
``--read-aim FILE``). Its options are:

* ``--rassi-h5 FILE``: export from :file:`$Project.rassi.h5`. The optional
  ``--rasscf-h5 FILE`` and ``--mclr-h5 FILE`` give the orbitals and orbital
  energies of :program:`RASSCF` and the relaxed density matrices of
  :program:`MCLR`.
* ``--krgas-h5 FILE``: export from :file:`$Project.krgas.h5` (KR-SA-GASSCF);
  this option takes precedence over ``--rassi-h5``.
* ``--scf-h5 FILE`` exports a standard scalar WFX file from
  :file:`$Project.scf.h5` for paired restricted SCF orbitals. The exporter
  checks the occupied orbital metric before and after Cartesian expansion
  and obtains the virial ratio from the analytic electronic kinetic energy
  and the stored total energy. Select a converged SCF calculation.
* ``-o FILE``: name of the output file; by default the name of the HDF5 file
  with ``.h5`` replaced by ``.wfx``.
* ``--efield EX EY EZ``, ``--bfield BX BY BZ`` and
  ``--efg XX XY XZ YY YZ ZZ``: replace the field values written to the file
  (atomic units).
* ``--rasscf-h5 FILE``: export standalone :file:`$Project.rasscf.h5`, or supply
  ``MO_VECTORS``/``MO_ENERGIES`` alongside ``--rassi-h5``.
* ``--aimh5 FILE``: also write (or convert to) a canonical 14-group AIM HDF5
  container (:file:`$Project.aim.h5`), optionally combined with ``--molecule ID``
  for ``#mol_id`` multi-molecule bundles.
* ``--to-aimh5 FILE``: convert an existing ``.wfx`` file directly to ``--aimh5``.
* ``--to-wfx FILE``: export an existing AIM HDF5 container (or ``--molecule ID``)
  to ``-o FILE``.
* ``--verify-wfx FILE``: only check the given WFX file.
* ``--read-aim FILE``: parse augmented ``<AIM ...>`` result blocks from an ``.out.wfx`` file.
* ``--json-out FILE``: also write the result of the export and of the check
  to a JSON file.

After an export, the new file is checked as with ``--verify-wfx``, and the
result of the check is printed in JSON format.

The scripts :file:`run_pga_benchmarks.py` and
:file:`run_krgasscf_benchmarks.py` in the same directory run sets of test
calculations (LiH, H\ :sub:`2`\ CO, OH and HCl) with the :program:`pymolcas`
driver of a local build, compare the exported files with the HDF5 data and
with finite-field results, and write JSON summaries. They contain paths of
the local installation (build, scratch and output directories). Since a
KR-SA-GASSCF calculation that does not converge returns the code 96
(``_RC_NOT_CONVERGED_``, see :numref:`UG:sec:rasscf_krgasscf`),
:file:`run_krgasscf_benchmarks.py`, which runs :program:`pymolcas` with
``check=True``, stops at the first such calculation. With the optimizer
described there (L-BFGS, then trust-region Newton with the exact Hessian), all
44 KR-SA-GASSCF calculations of the script converge. With the earlier
Newton-Raphson polish (eight steps with a finite-difference Hessian), the
:math:`N_{\mathrm{GAS}} = 3` HCl calculations and the
:math:`N_{\mathrm{GAS}} = 4` core-hole calculations, including their
finite-field partners, did not: they ended with largest orbital gradient
components of about :math:`10^{-5}` to :math:`10^{-4}`, and the script stopped
at the first of them. The core-hole calculations need 40 to 60 trust-region
Newton iterations, because the averaged energy is very flat along some
rotations (Hessian eigenvalues of :math:`10^{-8}` hartree or less in magnitude
at the solution).
