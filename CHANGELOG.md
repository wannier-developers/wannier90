# CHANGELOG of Wannier90

## Unreleased

- The projection names `fz(x2-y2)` and `fxyz` give mr = 4 and mr = 5, as in the user guide and in pw2wannier90; they were swapped (test `testw90_proj_f_names`; the `testw90_proj1` and `testw90_proj2` benchmarks corrected). The `.nnkp` parser of the test suite now also compares each projection's l, mr and r, so these benchmarks are checked. A `.amn` written under the old mapping no longer matches a new `.nnkp` for inputs that name only one of the two.

## v4.0.4 (24 November 2026)

### Various improvements and bugfixes

- Fixed `restart = wannierise` restart from checkpoint (previously U matrix was incorrectly overwritten) [[#764]](https://github.com/wannier-developers/wannier90/pull/764) [[#759]](https://github.com/wannier-developers/wannier90/issues/759)

- `w90_get_proj` returns default `s = 0` for non-spinor runs [[#749]](https://github.com/wannier-developers/wannier90/pull/749) [[#748]](https://github.com/wannier-developers/wannier90/issues/748)

- In MPI runs `wannier90.x` ends a fatal error through `mpi_finalize` or `mpi_abort`, so that the launcher reports a nonzero exit status (mpich could report success) [[#763]](https://github.com/wannier-developers/wannier90/pull/763) [[#756]](https://github.com/wannier-developers/wannier90/issues/756)

- Fixed segfaults in MPI builds using the `mpif.h` interface (due to incorrect status object sizing) [[#763]](https://github.com/wannier-developers/wannier90/pull/763)

- `wannier90.h` has its own `extern "C"` guards, C++ programs should include it directly (fixes compilation with mpich) [[#763]](https://github.com/wannier-developers/wannier90/pull/763) [[#753]](https://github.com/wannier-developers/wannier90/issues/753)

- The constrained-centres table in `seedname.wout` lists only the constraint targets (fractional coordinates) [[#765]](https://github.com/wannier-developers/wannier90/pull/765)

- Worked around two nvfortran 25.1 bugs at `-O2` and above (internal compiler error in `disentangle.F90`, segfault during wannierisation) [[#745]](https://github.com/wannier-developers/wannier90/pull/745)

- CMake: `w90chk2chk.x` and `w90spn2spn.x` are always built, installed and exported; the regression tests can be configured on their own against an installed Wannier90 [[#763]](https://github.com/wannier-developers/wannier90/pull/763)

- CMake: the pkg-config file is correct for absolute install directories [[#746]](https://github.com/wannier-developers/wannier90/pull/746)

- Tutorial 23 (silicon G0W0): `pseudo/Si_ONCV_PBE-1.0.upf` is replaced by `pseudo/Si.pbe-nc.UPF`, generated with `ld1.x` of Quantum ESPRESSO 7.5; inputs and reference eigenvalues updated [[#768]](https://github.com/wannier-developers/wannier90/pull/768)

- Test suite: `testw90_example26` (selective localisation) is skipped, being sensitive to numerical noise [[#767]](https://github.com/wannier-developers/wannier90/pull/767) [[#757]](https://github.com/wannier-developers/wannier90/issues/757); `final_spreads` and `omegaD` tolerances raised to 1e-5 [[#745]](https://github.com/wannier-developers/wannier90/pull/745); default timeout raised to 3600 s [[#763]](https://github.com/wannier-developers/wannier90/pull/763)


## v4.0.3 (5 October 2026)

### New features

- The library is now named `libwannier90` for both serial and MPI builds (the prior `_mpi` suffix has been removed) [[#680]](https://github.com/wannier-developers/wannier90/pull/680)

- `w90_free()` deallocates a library-mode data object; `w90_print_timings()` prints the timing report [[#712]](https://github.com/wannier-developers/wannier90/pull/712) [[#707]](https://github.com/wannier-developers/wannier90/pull/707)

- `w90_is_mpi_build()` informs the calling program whether the library is compiled with MPI [[#733]](https://github.com/wannier-developers/wannier90/pull/733)

- New keyword `write_ndegen_applied`: `seedname_hr.dat`, `_r.dat` and `_tb.dat` are written on the expanded (full) Wigner-Seitz R list, allowing interpolation via a plain Fourier sum [[#702]](https://github.com/wannier-developers/wannier90/pull/702)

- `transl_inv_full` (translation-equivariant position matrix elements) now also applies to `seedname_r.dat` and `_tb.dat` outputs; with `use_ws_distance` this requires `write_ndegen_applied` [[#702]](https://github.com/wannier-developers/wannier90/pull/702)

- The tutorial solutions are now part of the online documentation [[#692]](https://github.com/wannier-developers/wannier90/pull/692)

- The developer (FORD) documentation is built in CI and published at <https://wannier-developers.github.io/wannier90/> [[#697]](https://github.com/wannier-developers/wannier90/pull/697)

- WDG membership update [[#729]](https://github.com/wannier-developers/wannier90/pull/729)

### Various improvements and bugfixes

- The test suite now uses pytest (requires Python 3.10 or newer); see `test-suite/README.md` [[#693]](https://github.com/wannier-developers/wannier90/pull/693)

- `wannier90.x`, `postw90.x` and the utilities exit with nonzero status on a fatal error, and every MPI rank reports the same error code [[#693]](https://github.com/wannier-developers/wannier90/pull/693)

- Silent near-miss keyword substring matching and duplicated keywords error reporting fixed [[#723]](https://github.com/wannier-developers/wannier90/pull/723)

- Removed obsolete keywords `energy_unit`, `devel_flag` and `tetrahedron_correction` [[#716]](https://github.com/wannier-developers/wannier90/pull/716)

- `search_supcell_size` keyword rejected in library mode and accepts its default value [[#719]](https://github.com/wannier-developers/wannier90/pull/719)

- A higher-order B1 failure in the automatic shell search was silently ignored when `iprint = 0` [[#720]](https://github.com/wannier-developers/wannier90/pull/720); the SVD cutoff in the shell search is relaxed from 1e-5 to 1e-8 [[#721]](https://github.com/wannier-developers/wannier90/pull/721)

- `conv_window <= 1` disables `conv_tol` and runs all `num_iter` iterations; a warning now says so [[#713]](https://github.com/wannier-developers/wannier90/pull/713) [[#717]](https://github.com/wannier-developers/wannier90/pull/717)

- Fixed a segfault in `overlap_write` when running in parallel [[#672]](https://github.com/wannier-developers/wannier90/pull/672)

- Fixed a segfault on `-h`, `-v` or a missing command-line argument [[#687]](https://github.com/wannier-developers/wannier90/pull/687)

- Fixed a LAPACK failure with `use_bloch_phases` caused by an uninitialised projection matrix [[#688]](https://github.com/wannier-developers/wannier90/pull/688)

- Fixed the site-symmetry gradient in parallel runs, which used the wrong array [[#681]](https://github.com/wannier-developers/wannier90/pull/681)

- Fixed the printed change in spread for selective localisation [[#730]](https://github.com/wannier-developers/wannier90/pull/730)

- Fixed an undefined value in the "System extended in" line of the parameter report [[#698]](https://github.com/wannier-developers/wannier90/pull/698)

- MPI preprocessor symbols renamed to `W90_MPI`, `W90_MPI08`, `W90_MPI90` and `W90_MPIH` to avoid a clash with mpich [[#689]](https://github.com/wannier-developers/wannier90/pull/689)

- All library module files are installed, as required by ifx [[#707]](https://github.com/wannier-developers/wannier90/pull/707)

- Gamma-only wannierisation uses the same convergence test as the general case [[#723]](https://github.com/wannier-developers/wannier90/pull/723)

- Documentation: ordering of `;`-separated projections [[#706]](https://github.com/wannier-developers/wannier90/pull/706); missing parameters and files [[#708]](https://github.com/wannier-developers/wannier90/pull/708); sign of r-bar in the `transl_inv_full` formula [[#702]](https://github.com/wannier-developers/wannier90/pull/702); corrected figures in the tutorial solutions [[#725]](https://github.com/wannier-developers/wannier90/pull/725) [[#726]](https://github.com/wannier-developers/wannier90/pull/726); README and CONTRIBUTING [[#685]](https://github.com/wannier-developers/wannier90/pull/685) [[#695]](https://github.com/wannier-developers/wannier90/pull/695) [[#696]](https://github.com/wannier-developers/wannier90/pull/696)

- `README.install` renamed to `INSTALL.md`

- An alternative function is provided to pass an integer MPI communicator handle (avoiding f08 communicator typing issues) [[#679]](https://github.com/wannier-developers/wannier90/pull/679)


## v4.0.2 (27 August 2026)

### New features

- Automatic thresholds for projectability disentanglement [[#650]](https://github.com/wannier-developers/wannier90/pull/650)

### Various improvements and bugfixes

- CHANGELOG correction/clarification in text relating to v4.0.1 release.


## v4.0.1 (28 July 2026)

### New license

- Wannier90 is now released under the Lesser GPL version 2.1 or later (LGPL v2.1 or later)

### New features

- Higher order finite differences methods [[#504]](https://github.com/wannier-developers/wannier90/pull/504)

- Projectability disentanglement [[#448]](https://github.com/wannier-developers/wannier90/pull/448)

- Spin Hall conductivity according to Ji Hoon Ryoo's method (Phys. Rev. B 99, 235113) [[#353]](https://github.com/wannier-developers/wannier90/pull/353)

- Stengel-Spaldin spread functional [[#498]](https://github.com/wannier-developers/wannier90/pull/498)

- Tetrahedron integration for calculating spin Hall conductivity [[#431]](https://github.com/wannier-developers/wannier90/pull/431)

- Translationally invariant formulation for position matrix elements [[#533]](https://github.com/wannier-developers/wannier90/pull/533)

- Update to the CODATA standard version [[#649]](https://github.com/wannier-developers/wannier90/pull/649)

- User specified lists of k-points for plotting [[#519]](https://github.com/wannier-developers/wannier90/pull/519)

### Various improvements and bugfixes

- Cmake support (see README.install)

- Library interface supporting most Wannier90.x functionality with MPI decomposition over k-points

- Markdown documentation replaces pdf files in the distribution

- Significant code refactoring for data encapsulation, error handling, etc

- Very large number of collected bug fixes and corrections, etc.


## v3.1.0 (5th March 2020)

### New features

- Calculation of spin Hall conductivity according to the formalism given in Junfeng Qiao, Jiaqi Zhou, Zhe Yuan and Weisheng Zhao, PRB 98, 214402 (2018) + examples 29 and 30 and tests [[#264]](https://github.com/wannier-developers/wannier90/pull/264)

- Implementation of the SCDM method in Wannier90 for spinor wavefunctions and added example31 for the tutorial [[#277]](https://github.com/wannier-developers/wannier90/pull/277)

- Utility `w90spn2spn.x` for conversion between formatted and unformatted `.spn` files [[#274]](https://github.com/wannier-developers/wannier90/pull/274)

### Various improvements and bugfixes

- Add `install` target for `make`, now `make install` works [[#307]](https://github.com/wannier-developers/wannier90/pull/307)

- Added new documentation and fixed typos [[#308]](https://github.com/wannier-developers/wannier90/pull/308) [[#256]](https://github.com/wannier-developers/wannier90/pull/256) [[#306]](https://github.com/wannier-developers/wannier90/pull/306) [[#300]](https://github.com/wannier-developers/wannier90/pull/300)

- small restructuring of the routines for the AHC calculation with multiple Fermi energies and adaptive refinement [[#289]](https://github.com/wannier-developers/wannier90/pull/289)

- Fix in restart mode (now gathering matrices before dumping `.chk` file) [[#283]](https://github.com/wannier-developers/wannier90/pull/283)

- Fix `pw90common_fourier_R_to_k` subroutines bugs when `use_ws_distance = .true.` [[#273]](https://github.com/wannier-developers/wannier90/pull/273)[[#271]](https://github.com/wannier-developers/wannier90/issues/271)

- Fixes and speed improvements in `pw2wannier90.f90` [[#295]](https://github.com/wannier-developers/wannier90/pull/295) [[#255]](https://github.com/wannier-developers/wannier90/pull/255)

- Bug fixes of `gw2wannier90.py` and `k_mapper.py` [[#294]](https://github.com/wannier-developers/wannier90/pull/294)

- Various bugfixes in input reading and output generation [[#309]](https://github.com/wannier-developers/wannier90/pull/309) [[#290]](https://github.com/wannier-developers/wannier90/pull/290) [[#270]](https://github.com/wannier-developers/wannier90/pull/270) [[#266]](https://github.com/wannier-developers/wannier90/pull/266) [[#258]](https://github.com/wannier-developers/wannier90/pull/258)

- Adding tests for BoltzWann (at least for the electrical conductivity) [[#282]](https://github.com/wannier-developers/wannier90/pull/282)

- Bug fixed in the disentanglement step with SAWFs, especially when running in parallel [[#315]](https://github.com/wannier-developers/wannier90/pull/315)

## v3.0.0 (27th February 2019)

### New Wannier90 features

- Selective localization and constrained centres from Marianetti et al. [PRB 90, 165125 (2014)] [[#187]](https://github.com/wannier-developers/wannier90/pull/187) [[#207]](https://github.com/wannier-developers/wannier90/pull/207) [[#206]](https://github.com/wannier-developers/wannier90/pull/206) [[#205]](https://github.com/wannier-developers/wannier90/pull/205)

- Implementation of the SCDM method in Wannier90 [[#167]](https://github.com/wannier-developers/wannier90/pull/167) [[#202]](https://github.com/wannier-developers/wannier90/pull/202) and added an example for the tutorial [[#194]](https://github.com/wannier-developers/wannier90/pull/194). Note that during development we have adapted the interface of the SCDM input flags; Quantum ESPRESSO v6.4 has the current implementation. [[#238]](https://github.com/wannier-developers/wannier90/pull/238)


- Parallelisation of the core Wannier90 routines [[#193]](https://github.com/wannier-developers/wannier90/pull/193) [[#185]](https://github.com/wannier-developers/wannier90/pull/185) [[#173]](https://github.com/wannier-developers/wannier90/pull/173) [[#151]](https://github.com/wannier-developers/wannier90/pull/151) [[#149]](https://github.com/wannier-developers/wannier90/pull/149) [[#125]](https://github.com/wannier-developers/wannier90/pull/125) [[#120]](https://github.com/wannier-developers/wannier90/pull/120) [[#76]](https://github.com/wannier-developers/wannier90/pull/76)

- Added feature to select projections from a longer list [[#200]](https://github.com/wannier-developers/wannier90/pull/200)
  [[#215]](https://github.com/wannier-developers/wannier90/pull/215)

- Preconditioning of the SD/CG algorithm to optimize the spread [[#98]](https://github.com/wannier-developers/wannier90/pull/98)

- Allow to generate cube files also for non orthogonal unit cells [[#162]](https://github.com/wannier-developers/wannier90/pull/162), documentation [[#179]](https://github.com/wannier-developers/wannier90/pull/179) and examples [[#198]](https://github.com/wannier-developers/wannier90/pull/198)

- Enable plotting of spinor Wannier functions [[#157]](https://github.com/wannier-developers/wannier90/pull/157) [[#155]](https://github.com/wannier-developers/wannier90/pull/155)

- Improve how band paths are generated when discontinuities are present [[#199]](https://github.com/wannier-developers/wannier90/pull/199)
Moreover, it generates a new file `seedname_band.labelinfo.dat` with information on where the high-symmetry points were located.

- Add possibility to print b-vectors on file. [[#176]](https://github.com/wannier-developers/wannier90/pull/176)

- Add various command line arguments (e.g. for dry-run) and command-line help [[#158]](https://github.com/wannier-developers/wannier90/pull/158)

- Change of some variable defaults [[#218]](https://github.com/wannier-developers/wannier90/pull/218)

### New postw90 features, optimizations and new post-processing codes

- Calculation of nonlinear shift currents according to the formalism given in J. Ibañez-Azpiroz, S. S. Tsirkin and I. Souza, arXiv:1804.04030 (2018) + example 25 [[#181]](https://github.com/wannier-developers/wannier90/pull/181) [[#180]](https://github.com/wannier-developers/wannier90/pull/180)

- New gyrotropic module implementing the method described in S. S. Tsirkin, P. Aguado Puente and I. Souza, arXiv:1710.03204 [[#160]](https://github.com/wannier-developers/wannier90/pull/160)

- G0W0 interface for Wannier90 (tested with QE and Yambo) and documentation [[#102]](https://github.com/wannier-developers/wannier90/pull/102) [[#96]](https://github.com/wannier-developers/wannier90/pull/96)

- Performance improvements of parallel postw90 routines [[#153]](https://github.com/wannier-developers/wannier90/pull/153) [[#108]](https://github.com/wannier-developers/wannier90/pull/108)

### Various improvements and bugfixes

- New extensive solution booklet, contributed by V. Vitale, with solutions for examples 1-22 [[#233]](https://github.com/wannier-developers/wannier90/pull/233)

- Fix guiding center gamma point bug [[#223]](https://github.com/wannier-developers/wannier90/pull/223)

- Fixed issue in the search for points inside the Wigner-Seitz cell, making the code more robust for very anisotropic/stretched cells [[#216]](https://github.com/wannier-developers/wannier90/pull/216)

- Fixes to bugs in library mode [[#196]](https://github.com/wannier-developers/wannier90/pull/196) [[#224]](https://github.com/wannier-developers/wannier90/pull/224) [[#170]](https://github.com/wannier-developers/wannier90/pull/170)

- Fix U matrices not being written [[#177]](https://github.com/wannier-developers/wannier90/pull/177)

- Fixed the `hamiltonian_write_rmn` routine to correspond to `hamiltonian_write_tb` and use the proper formula for diagonal elements [[#168]](https://github.com/wannier-developers/wannier90/pull/168)

- Bugfix to `read_sym` in pw2wannier90 [[#166]](https://github.com/wannier-developers/wannier90/pull/166)

- Fix python script generated by kslice [[#154]](https://github.com/wannier-developers/wannier90/pull/154)

- Bugfixes for reading and writing uHu ad uIu matrices [[#146]](https://github.com/wannier-developers/wannier90/pull/146) [[#140]](https://github.com/wannier-developers/wannier90/pull/140) [[#97]](https://github.com/wannier-developers/wannier90/pull/97)

- Fixed index range when plotting U matrices to file [[#145]](https://github.com/wannier-developers/wannier90/pull/145)

- Fix a bug in Gamma-only routines [[#132]](https://github.com/wannier-developers/wannier90/pull/132)

- Fix to geninterp when run with more processors than kpoints [[#129]](https://github.com/wannier-developers/wannier90/pull/129)

- Update of `get_oper.F90` to correctly pass matrix elements [[#126]](https://github.com/wannier-developers/wannier90/pull/126)

- Fix Fermi energy initialisation in parameters [[#121]](https://github.com/wannier-developers/wannier90/pull/121)

- Improvements to the Wigner-Seitz detection routines [[#117]](https://github.com/wannier-developers/wannier90/pull/117) [[#109]](https://github.com/wannier-developers/wannier90/pull/109)

- Fix berry_task check for morb, and add check for kpoint_path block in parameters [[#258]](https://github.com/wannier-developers/wannier90/pull/258)

- Use 64 bit integer in io_wallclocktime [[#266]](https://github.com/wannier-developers/wannier90/pull/266)



### Improvement for compilation and for developers
- Improvements to the testing infrastructure and addding code coverage check [[#220]](https://github.com/wannier-developers/wannier90/pull/220) [[#217]](https://github.com/wannier-developers/wannier90/pull/217) [[#184]](https://github.com/wannier-developers/wannier90/pull/184) [[#182]](https://github.com/wannier-developers/wannier90/pull/182) [[#163]](https://github.com/wannier-developers/wannier90/pull/163) [[#204]](https://github.com/wannier-developers/wannier90/pull/204) [[#156]](https://github.com/wannier-developers/wannier90/pull/156) [[#141]](https://github.com/wannier-developers/wannier90/pull/141) [[#127]](https://github.com/wannier-developers/wannier90/pull/127)

- Added pre-commit hooks to fix indentation and trailing whitespace [[#203]](https://github.com/wannier-developers/wannier90/pull/203)

- Add support for dynamic library compilation [[#188]](https://github.com/wannier-developers/wannier90/pull/188)

- Added config file for Mac OS X using HomeBrew [[#118]](https://github.com/wannier-developers/wannier90/pull/118)

- Small fix to have some compilers (NAG) not to complain [[#93]](https://github.com/wannier-developers/wannier90/pull/93)




## v2.1.0 (13th January 2017)

### New features

- Implementation of the symmetry-adapted Wannier functions
  (see R. Sakuma, Phys. Rev. B 87, 235109 (2013), courtesy
   of R. Sakuma (Lund University, Sweden), T. Koretsune (Riken, JP),
   Y. Nomura (U. Tokyo, JP), Y. Nohara (Atomic-Scale Material
   Simulations, Co., Ltd.), R. Arita (Riken, JP))

- Streamlined the interface between wannier90 and tight-binding
  codes such as pythtb (new input variable: `write_tb`). Also,
  matrix elements of the position operator can now be printed
  (courtesy P. Garcia Fernandez, Unican, ES)

- Non-collinear sping with ultrasoft pseudos now implemented
  in the pw2wannier90 interface with Quantum ESPRESSO, working
  also in parallel (courtesy F. Thoele (ETHZ, CH), T. Koretsune
  (Riken, JP), L. Paulatto (UPMC Paris))

- postw90 prints an error message when trying to evaluate a quantity
  that requires a Fermi level, but none has been provided by the user
  (input variable fermi_level now has no default value)

- Fixed bug in kslice.F90 (trying to plot isoenergy contours colored
  by the spin gave an error message at runtime).

- Adaptively-refined mesh now implemented correctly for even sizes
  (e.g., 4x4).

- Fixed bug in the calculation of orbital magnetization in berry.F90

- Fixed the `skip_B1_tests` flag, that was ignored

- Fix to documentation of geninterp: k units were 1/ang and not
  2pi/ang as previously stated; also made names for absolute/fractional
  coordinates consistent with the rest of the code:now 'crystal' or
  'frac' mean fractional coordinates for k-points, 'cart' and
  'abs' mean absolute.

- Improvements to various Makefiles

- Renamed make.sys to make.inc to cope with possible issues when this
  file is sent over email (some providers think it's a virus and
  remove it from attachments). If you have already compiled wannier90,
  after updating the version, just rename make.sys to make.inc.

- Added the `use_ws_distance` flag to improve the interpolation of
  band structures (courtesy of L. Paulatto, UPMC Paris).

- Improved the interface with the Z2pack code (courtesy D. Gresch, ETHZ)

### New features for developers

- Added a test-suite, and integrated with GitHub and Travis-CI for
  continuous integration. A number of tests have been added
  (contributed mainly by S. Ponce, Oxford). Also compilation on the
  buildbot test farm at the Oxford Materials Modelling Laboratory
  has been activated.
- First implementation of the FORD infrastructure for code documentation
  (courtesy D. Gresch, ETHZ).

## v2.0.1 (2nd April 2015)

- Added the possibility to disentangle only in small spherical regions
  in k space around a selected number of k points - see also Example 20.
  (contributed by Gabriele Sclauzero, ETH Zurich)

- Added the `skip_B1_tests` flag to be compatible with the Z2PACK code
  (http://www.physics.rutgers.edu/z2pack/)

- Reintroduced the `boltz_bandshift` flag for a rigid shift of the bands
  in BoltzWann; updated reference of BoltzWann paper; added a version
  of BoltzWann tutorial example (example 16) that works also without
  Quantum ESPRESSO.

- Added documentation on pw2wannier90.f90 for QE 5.1.x

- bug fix in w90chk2chk.F90 (missing allocation if there were excluded bands)

- bug fix in kslice.F90 (missing transpose when plotting Fermi lines in
  the python scripts)

## v2.0 (14th October 2013)

- Updated interface to PWscf v5.0 (including a minor bug fix to the
  definition of the projection functions).

- Enabled very general specification of spinor projections

- Generalized the definition of the supercell for real-space plotting of
  the Wannier functions: now the supercell size (`wannier_plot_supercell`)
  can be different along the three directions. Moreover, the home cell
  is left approximately at the center of the supercell, rather than near
  one of its edges.

- Now it is possible to provide both 'seedname' and 'seedname.win' on the
  command line, both will work

- Tabs can now be present in the input file without problems

- Added the new (parallel) postw90.x executable for calculations which use
  the MLWFs calculated by wannier90.x as an input.

- Added the following postw90.x modules:

  - dos
  - berry
  - kpath
  - kslice
  - BoltzWann
  - geninterp

- Added the w90chk2chk.x utility to convert the checkpoint file between
  the formatted/unformatted formats, to move it between different computers
  with different architectures

- Added the w90vdw utility to calculate van der Waals energies with MLWFs

- Added the w90pov utility to render ray-traced isosurfaces using POV-Ray

- A few bugfixes

## v1.2 (14th Jan 2010)

- The information written to the file `seedname_hr.dat` (the Hamiltonian
  in the WF basis) has been extended to include the number of WF (`num_wann`),
  the number of Wigner-Seitz points (nrpts) and the degeneracy of each point
  (ndegen).

- The information contained in seedname.chk has been extended to
  include the number of bands (`num_bands`), the number of excluded
  bands (`num_exclude_bands`), the excluded band indices (`exclude_bands`)
  and the Monkhorst-Pack grid dimensions (`mp_grid`). As a result
  v1.2 is not compatible with checkfiles written with older versions of
  the code.

- Automated lcr transport calculations from a single supercell.
  Includes robust sorting and Wannier function parity determination
  algorithms (new input variables: `tran_num_cell_ll`, `tran_num_cell_rr`,
  `tran_group_threshold`, `easy_fix`)

- Added examples 14, 15 to tutorial to displaying new lcr transport
  functionality

- Updated interface to PWscf v4.1.2 (new input variable `write_unkg`)

- New utility: PL_assessment. Investigates principal layer size
  from bulk transport, many k-point lead calculations.

- Altered `<seedname>_centres.xyz` output file to include atomic
  positions in transport calculations

- Fixes for `tran_num_cell_ll=1` in `tran_hr_one_dim_cut`

- Minor bug fixes

- Addition of Matthew Shelley and Nicolas Poilvert as contributors.

- Report of estimated memory usage

- Improved memory efficiency

## v1.1 (21st Dec 2007)

- Addition of specific algorithms for when only Gamma-point
  sampling is used (new input variable: `gamma_only`)

- Addition of routines for quantum transport and DoS calculations
  (new input variables: `transport`, `transport_mode`, etc.)

- Option to write out hamiltonian matrix elements in the Wannier
  function basis (new input variable: `hr_plot`)

- Option to set a convergence threshold for localisation procedure
  (new input variables: `conv_tol`, `conv_window`)

- Improved minimisation algorithms for localisation routines
  (new input variables: `conv_noise_amp`, `conv_noise_num`)

- Option to specify the number of shells that are searched to find
  nearest neighbour b-vectors (new input variable: `search_shells`)

- Option to plot bandstructures in xmgrace format (`bands_plot_format=xmgrace`)

- Option to plot Wannier functions in cube format (`wannier_plot_format=cube`)
  -- works for isolated molecules, further testing for periodic systems is
  required -- significantly reduces WF file-size
  (new input variable: `wannier_plot_radius`)

- Optional capability to specify some projections in input file and
  have the remaining centres chosen randomly by the code

- Checkpointing and restarts all done via the .chk file (`_um.dat` file
  now obsolete)

- Further enhancements to the way projections are specified

- Option to map Wannier functions onto bandstructure
  (new input variable: `bands_plot_project`)

- Option to have spinor Wannier functions
  (new input variable: `spinors`)

- A few new tutorial examples

- Improvements to "library mode" functionality

## v1.0.2 (1st Dec 2006)

- Addition of "library mode" functionality

- Introduction of "range vectors" for specifying `exclude_bands` and
  `wannier_plot_list` in input file

- Option to specify random projections

- Option to use Bloch phases for initial projections

- Addition of `timing_level` input flag to control how much timing
  information is outputted

- Option to translate final centres to the home unit cell

- Option to write final centres in xyz format

- Acceleration of disentanglement procedure

- Speed-up of localisation routines

- Improved robustness of plotting routines

## v1.0.1 (17th May 2006)

- Bug fix in wannierise minimiser - caused poor convergence in large systems

- Increase precision of k-points in `*.nnkp` file

- More robust selection of eigenvectors in disentanglement (`dis_proj_froz`)

- Addition of `write_proj` keyword -- outputs projection of original bands
  on final Wannier functions

- Longer strings for atom labels in `*.win`

- Minor format change to `*_bands.dat`

- Check restart keyword in `*.win`
