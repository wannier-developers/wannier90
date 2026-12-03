#!/bin/bash
# vim: dict+=/usr/share/beakerlib/dictionary.vim cpt=.,w,b,u,t,i,k
# shellcheck disable=all
source /usr/share/beakerlib/beakerlib.sh || exit 1

rlJournalStart
  rlPhaseStartSetup
    [[ -n "${MPI_VARIANT}" ]] || rlDie "MPI_VARIANT was not provided"
    rlRun 'tmp=$(mktemp -d /var/tmp/wannier90.XXXXXX)' 0 "Create temporary build directory" || rlDie "mktemp failed"
    src=$PWD
    runner=()
    if (( EUID == 0 )); then
      # The guest harness runs as root; run CMake, CTest and MPI as a regular user.
      runner=(runuser -u nobody -m -- env HOME="$tmp")
      if ! "${runner[@]}" test -r "$src/CMakeLists.txt"; then
        # Some tmt worktrees have a root-only parent.
        rlRun 'cp -a --reflink=auto "$src" "$tmp/src" && chown -R nobody "$tmp/src"' || rlDie "Cannot stage fixtures"
        src=$tmp/src
      fi
      rlRun 'chown nobody "$tmp"' || rlDie "Cannot give the test user its work directory"
    fi
    prefix=/usr
    if [[ "${MPI_VARIANT}" != "serial" ]]; then
      rlRun 'module load "mpi/${MPI_VARIANT}-$(uname -m)"' 0 "Load MPI" || rlDie "MPI module unavailable"
      prefix=${MPI_HOME:?MPI module did not set MPI_HOME}
      export FC=mpifort CXX=mpicxx
    fi
  rlPhaseEnd

  rlPhaseStartTest
    # Each parallel test already starts two MPI ranks on the guest.
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    rlRun '"${runner[@]}" cmake -S "$src" -B "$tmp/build" -DWannier90_ROOT="$prefix" -DWANNIER90_TEST_KEEP_WORKDIR=OFF' 0 "CMake configure" &&
      rlRun '"${runner[@]}" cmake --build "$tmp/build"' 0 "CMake build" &&
      rlRun '"${runner[@]}" env TMPDIR="$tmp" PYTHONDONTWRITEBYTECODE=1 ctest --test-dir "$tmp/build" --output-on-failure --no-tests=error' 0 "Run CTest"
  rlPhaseEnd

  rlPhaseStartCleanup
    rlRun 'rm -r -- "$tmp"' 0 "Remove temporary build directory"
  rlPhaseEnd
rlJournalEnd
