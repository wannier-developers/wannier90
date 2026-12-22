!-*- mode: F90 -*-!
!------------------------------------------------------------!
!                                                            !
!                       WANNIER90                            !
!                                                            !
!          The Maximally-Localised Generalised               !
!                 Wannier Functions Code                     !
!                                                            !
! Please cite                                                !
!                                                            !
!  [ref] "Wannier90 as a community code:                     !
!        new features and applications",                     !
!        G. Pizzi et al.,  J. Phys. Cond. Matt. 32,          !
!        165902 (2020).                                      !
!        http://doi.org/10.1088/1361-648X/ab51ff             !
!                                                            !
! in any publications arising from the use of this code.     !
!                                                            !
! Wannier90 is based on Wannier77, written by N. Marzari,    !
! I. Souza and D. Vanderbilt. For the method please cite     !
!                                                            !
! [ref] N. Marzari and D. Vanderbilt,                        !
!       Phys. Rev. B 56 12847 (1997)                         !
!       http://dx.doi.org/10.1103/PhysRevB.56.12847          !
!                                                            !
! [ref] I. Souza, N. Marzari and D. Vanderbilt,              !
!       Phys. Rev. B 65 035109 (2001)                        !
!       http://dx.doi.org/10.1103/PhysRevB.65.035109         !
!                                                            !
! [ref] N. Marzari, A. A. Mostofi, J. R. Yates, I. Souza,    !
!       D. Vanderbilt, "Maximally localized Wannier          !
!       functions: theory and applications",                 !
!       Rev. Mod. Phys. 84, 1419 (2012)                      !
!       http://dx.doi.org/10.1103/RevModPhys.84.1419         !
!                                                            !
! For a full list of authors and contributors, please        !
! see the README file in the root directory of the           !
! distribution.                                              !
!                                                            !
! Copyright (C) 2026 Wannier Developer Group                 !
!                                                            !
! This library is free software; you can redistribute it     !
! and/or modify it under the terms of the GNU Lesser General !
! Public License as published by the Free Software           !
! Foundation; either version 2.1 of the License, or (at your !
! option) any later version.                                 !
!                                                            !
! This library is distributed in the hope that it will be    !
! useful,but WITHOUT ANY WARRANTY; without even the implied  !
! warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR    !
! PURPOSE.  See the GNU Lesser General Public License for    !
! more details.                                              !
!                                                            !
! You should have received a copy of the GNU Lesser General  !
! Public License along with this library; if not, see        !
! <https://www.gnu.org/licenses/>.                           !
!                                                            !
! The webpage of the Wannier90 code is                       !
! <https://www.wannier.org>.                                 !
!                                                            !
! The Wannier90 code is hosted on GitHub                     !
! <https://github.com/wannier-developers/wannier90>          !
!------------------------------------------------------------!

program wannier
  !! The main Wannier90 program

#ifdef W90_MPI08
  use mpi_f08
#endif
#ifdef W90_MPI90
  use mpi
#endif

  use w90_library
  use w90_library_extra ! for input_reader_special, overlaps, etc

  use w90_comms, only: w90_comm_type, comms_sync_error
  use w90_io, only: io_commandline, io_date, io_time, prterr
  use w90_sitesym, only: sitesym_read
  use w90_error, only: w90_error_type, set_error_input

  implicit none

#ifdef W90_MPIH
  include 'mpif.h'
#endif

! nvfortran fails to correctly handle the dp private attribute in module w90_library
!       nvfortran 25.7-0 64-bit target on x86-64 Linux -tp znve
! if needed in practice, use "only" or rename dp in use directive
#ifndef __NVCOMPILER
  integer, parameter :: dp = kind(0.d0)
#endif

  character(len=:), allocatable :: seedname, progname
  character(len=20) :: cpstatus ! checkpoint file status
  character(len=:), pointer :: restart
  complex(kind=dp), allocatable :: m_matrix_loc(:, :, :, :)
  complex(kind=dp), allocatable :: u_matrix(:, :, :)
  complex(kind=dp), allocatable :: u_matrix_opt(:, :, :)
  real(kind=dp), allocatable :: eigval(:, :)
  integer, allocatable :: dist_k(:)
  integer :: mpisize, rank, ierr, nkl
  integer, pointer :: nb, nk, nw, nn
  integer :: stdout, stderr
  logical, pointer :: pp
  logical :: ld, lovlp, ldsnt, lproj, lwann, lplot, ltran, need_eigvals
  type(lib_common_type), target :: common_data
  type(w90_error_type), allocatable :: error
  character(len=9) :: cdate, ctime

  pp => common_data%w90_calculation%postproc_setup
  restart => common_data%w90_calculation%restart
  nw => common_data%num_wann
  nb => common_data%num_bands
  nk => common_data%num_kpts
  nn => common_data%kmesh_info%nntot

  progname = 'wannier90' ! https://gcc.gnu.org/bugzilla/show_bug.cgi?id=91442
  call io_commandline(progname, ld, pp, seedname)

  call w90_get_fortran_stderr(stderr) ! for early error cases; maybe overwritten later
#ifdef W90_MPI
  call mpi_init(ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: mpi_init() returned an error!'
    stop 1
  end if
  call mpi_comm_rank(mpi_comm_world, rank, ierr) ! the type of comm_world depends on interface used
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: mpi_comm_rank() returned an error!'
    stop 1
  end if
  call mpi_comm_size(mpi_comm_world, mpisize, ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: mpi_comm_size() returned an error!'
    stop 1
  end if
  call w90_set_comm(common_data, mpi_comm_world)
#else
  rank = 0
  mpisize = 1
#endif

  ! open main output file
  if (rank == 0) open (newunit=stdout, file=seedname//'.wout', status="replace")

  ! open main error file
  if (rank == 0) open (newunit=stderr, file=seedname//'.werr', status="replace")

  call io_date(cdate, ctime)
  if (rank == 0) write (stderr, *) 'Wannier90: Execution started on ', cdate, ' at ', ctime

  ! read key parameters from .win file
  call input_reader_special(common_data, seedname, stdout, stderr, ierr)
  if (ierr /= 0) call stop_all_ranks()

  ! read all remaining parameters from .win file
  call w90_input_reader(common_data, stdout, stderr, ierr)
  if (ierr /= 0) call stop_all_ranks()

  ! write useful info (includes jazzy header info)
  call w90_print_info(common_data, stdout, stderr, ierr)
  if (ierr /= 0) call stop_all_ranks()

  ! special branch for writing nnkp file
  ! exit immediately after writing the nnkp file
  if (pp) then
    call write_kmesh(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
    if (rank == 0) close (unit=stderr, status='delete')
    if (rank == 0) write (stdout, '(1x,a25,f11.3,a)') 'Time to write kmesh      ', io_time(), ' (sec)'
    if (rank == 0) write (stdout, '(/a)') ' Exiting... '//trim(seedname)//'.nnkp written.'
#ifdef W90_MPI
    call mpi_finalize(ierr)
#endif
    stop
  end if

  ! test mpi error handling using "unlucky" input token
  if (rank == -common_data%print_output%timing_level) then
    call set_error_input(error, 'received unlucky_rank', common_data%comm)
  else
    ! this is necessary since non-root may never enter an mpi collective if root has exited here
    call comms_sync_error(common_data%comm, error, 0)
  end if
  if (allocated(error)) then ! applies (is t) for all ranks now
    call prterr(error, ierr, stdout, stderr, common_data%comm)
    call stop_all_ranks()
  end if
  ! end unlucky code

  ! setup kpoint distribution
  allocate (dist_k(nk), stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to allocate dist_k array!'
    call abort_run()
  end if
  ! get a basic k-point/rank distribution
  call w90_distribute_kpts(common_data, nk, mpisize, dist_k, stdout, stderr, ierr)
  if (ierr /= 0) call stop_all_ranks()

  ! copy distribution to library
  call set_kpoint_distribution(common_data, dist_k, stdout, stderr, ierr)
  if (ierr /= 0) call stop_all_ranks()

  ! setup SAWF data
  if (common_data%lsitesymmetry) then
    call sitesym_read(common_data%sitesym, nb, nk, nw, seedname, error, common_data%comm) ! (not a library call)
    if (allocated(error)) then
      write (stderr, *) 'Wannier90: failed to setup symmetry!'
      deallocate (error)
      call abort_run()
    end if
  end if

  call w90_get_nn(common_data, nn, stdout, stderr, ierr)
  nkl = count(dist_k == rank) ! number of kpoints this rank
  !write (*, *) 'rank, nw, nb, nk, nn, nk(rank): ', rank, nw, nb, nk, nn, nkl

  allocate (m_matrix_loc(nb, nb, nn, nkl), stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to allocate m_matrix_loc!'
    call abort_run()
  end if
  call w90_set_m_local(common_data, m_matrix_loc)  ! we don't need global m

  allocate (u_matrix(nw, nw, nk), stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to allocate u_matrix!'
    call abort_run()
  end if
  call w90_set_u_matrix(common_data, u_matrix)

  allocate (u_matrix_opt(nb, nw, nk), stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to allocate u_matrix_opt!'
    call abort_run()
  end if
  call w90_set_u_opt(common_data, u_matrix_opt)

! restart system
  lovlp = .true.
  ldsnt = .true.
  lwann = .true.
  lplot = .true.
  ltran = .false.

  if (restart == '') then
    if (rank == 0) write (stdout, '(1x,a/)') 'Starting a new Wannier90 calculation ...'
  else
    cpstatus = ''
    call read_chkpt(common_data, cpstatus, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()

    if (restart == 'wannierise' .or. (restart == 'default' .and. cpstatus == 'postdis')) then
      if (rank == 0) write (stdout, '(1x,a/)') 'Restarting Wannier90 from wannierisation ...'
      lovlp = .false.
      ldsnt = .false.
      lwann = .true.
      lplot = .true.
      ltran = .false.
    elseif (restart == 'plot' .or. (restart == 'default' .and. cpstatus == 'postwann')) then
      if (rank == 0) write (stdout, '(1x,a/)') 'Restarting Wannier90 from plotting routines ...'
      lovlp = .false.
      ldsnt = .false.
      lwann = .false.
      lplot = .true.
      ltran = .false.
    elseif (restart == 'transport') then
      if (rank == 0) write (stdout, '(1x,a/)') 'Restarting Wannier90 from transport routines ...'
      lovlp = .false.
      ldsnt = .false.
      lwann = .false.
      lplot = .false.
      ltran = .true.
      !else
      ! illegitimate restart choice, should declaim the acceptable choices
    end if
  end if
  ltran = (ltran .or. common_data%w90_calculation%transport)
  ldsnt = (ldsnt .and. (nw < nb)) ! disentanglement only needed if space reduced
  ! initial projection applies only to freshly read overlaps: a checkpoint
  ! holds U and M already in the rotated gauge, as does disentanglement output
  lproj = (lovlp .and. .not. ldsnt)

  ! circumstances where eigenvalues are needed are a little overcomplicated
  need_eigvals = .false.
  need_eigvals = common_data%w90_calculation%bands_plot
  need_eigvals = (need_eigvals .or. common_data%w90_calculation%fermi_surface_plot)
  need_eigvals = (need_eigvals .or. common_data%output_file%write_hr)
  need_eigvals = (need_eigvals .or. common_data%output_file%write_tb)
  need_eigvals = (need_eigvals .or. ldsnt) ! disentanglement anyway requires evals
  need_eigvals = (need_eigvals .or. (lovlp .and. common_data%cwf_parameters%use_cwf_method))

  if (need_eigvals) then
    allocate (eigval(nb, nk), stat=ierr)
    if (ierr /= 0) then
      write (stderr, *) 'Wannier90: failed to allocate eigval array!'
      call abort_run()
    end if
    call read_eigvals(common_data, eigval, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
    call w90_set_eigval(common_data, eigval)
  end if

  ! ends setup

  if (lovlp) then
    call overlaps(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
  end if

  if (ldsnt) then
    call w90_disentangle(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
    call write_chkpt(common_data, 'postdis', stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
  end if

  if (lproj) then
    call w90_project_overlap(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
  end if

  if (lwann) then
    call w90_wannierise(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
    call write_chkpt(common_data, 'postwann', stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
  end if

  if (lplot) then
    call w90_plot(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
  end if

  if (ltran) then
    call w90_transport(common_data, stdout, stderr, ierr)
    if (ierr /= 0) call stop_all_ranks()
  end if

  ! cleanup

  if (need_eigvals) then
    deallocate (eigval, stat=ierr)
    if (ierr /= 0) then
      write (stderr, *) 'Wannier90: failed to deallocate eigval array!'
      call abort_run()
    end if
  end if
  deallocate (dist_k, stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to deallocate dist_k array!'
    call abort_run()
  end if
  deallocate (m_matrix_loc, stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to deallocate m_matrix_loc!'
    call abort_run()
  end if
  deallocate (u_matrix, stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to deallocate u_matrix!'
    call abort_run()
  end if
  deallocate (u_matrix_opt, stat=ierr)
  if (ierr /= 0) then
    write (stderr, *) 'Wannier90: failed to deallocate u_matrix_opt!'
    call abort_run()
  end if

  call print_times(common_data, stdout)

  if (rank == 0) then
    close (unit=stderr, status='delete')
    write (stdout, '(1x,a)') 'All done: wannier90 exiting'
    close (unit=stdout)
  end if

#ifdef W90_MPI
  call mpi_finalize(ierr)
#endif

contains

  ! A process that exits after mpi_init without mpi_finalize or mpi_abort leaves
  ! the launcher's exit status undefined (mpich may report success).

  subroutine stop_all_ranks()
    ! for an error every rank has met together (ierr returned through prterr)
    integer :: ierr
#ifdef W90_MPI
    call mpi_finalize(ierr)
#endif
    stop 1
  end subroutine stop_all_ranks

  subroutine abort_run()
    ! for an error that may be confined to this rank: the other ranks cannot be
    ! relied upon to reach mpi_finalize, so the whole job is aborted
    integer :: ierr
#ifdef W90_MPI
    call mpi_abort(mpi_comm_world, 1, ierr)
#endif
    stop 1
  end subroutine abort_run
end program wannier
