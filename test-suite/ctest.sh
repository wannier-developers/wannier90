#!/bin/bash -l
set -euo pipefail

: "${MPI_VARIANT:?Set MPI_VARIANT to serial, openmpi or mpich}"
tmp=$(mktemp -d /var/tmp/wannier90.XXXXXX)
trap 'rm -r -- "$tmp"' EXIT

# Testing Farm needs root to stage /var/ARTIFACTS, but MPI must run unprivileged.
if (( EUID == 0 )); then
    if ! runuser -u nobody -- test -r "$PWD/CMakeLists.txt"; then
        cp -R --reflink=auto . "$tmp/suite"
        cd "$tmp/suite"
    fi
    chown nobody "$tmp"
    runuser -u nobody -- env HOME="$tmp" ./ctest.sh
    exit
fi

export TMPDIR="$tmp" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

prefix=/usr
package=wannier90-devel
pytest_args=()
if [[ $MPI_VARIANT != serial ]]; then
    module load "mpi/${MPI_VARIANT}-$(uname -m)"
    prefix=${MPI_HOME:?MPI module did not set MPI_HOME}
    package=wannier90-${MPI_VARIANT}-devel
    pytest_args+=(--nprocs=2)
fi

# Check what an ordinary consumer finds without supplying a package hint.
cmake -S . -B "$tmp/build" -DWANNIER90_WITH_C=ON
config=$(rpm -ql "$package" | grep '/Wannier90Config.cmake$')
grep -Fx "Wannier90_DIR:PATH=${config%/*}" "$tmp/build/CMakeCache.txt"
ctest --test-dir "$tmp/build" -R '^library-mode-test' --output-on-failure --no-tests=error

# Run the regression suite once, discarding the workdirs of passing cases.
python3 -m pytest -p no:cacheprovider -o tmp_path_retention_policy=failed \
    --wannier90-exe="$prefix/bin/wannier90.x" \
    --postw90-exe="$prefix/bin/postw90.x" \
    --w90chk2chk-exe="$prefix/bin/w90chk2chk.x" "${pytest_args[@]}"
