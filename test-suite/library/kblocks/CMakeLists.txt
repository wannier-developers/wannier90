cmake_minimum_required(VERSION 3.25...3.29)
project(kblocks_Wannier90 LANGUAGES Fortran)

find_package(Wannier90 REQUIRED)
find_package(MPI REQUIRED COMPONENTS Fortran)

add_executable(kblocks kblocks.F90)
target_link_libraries(kblocks PRIVATE Wannier90::wannier90 MPI::MPI_Fortran)

enable_testing()

# The test exchanges a few kilobytes and times nothing, so placing more ranks than the
# host has cores costs nothing -- but Open MPI refuses to place a rank without a free
# slot, which leaves the four-rank case unrunnable on a two-core CI runner. Ask it to
# oversubscribe. The other implementations oversubscribe by default and reject the
# option, so it is added only once mpiexec has identified itself.
set(kblocks_preflags ${MPIEXEC_PREFLAGS})
execute_process(COMMAND ${MPIEXEC_EXECUTABLE} --version
        OUTPUT_VARIABLE kblocks_mpiexec_out
        ERROR_VARIABLE kblocks_mpiexec_err
        TIMEOUT 20)
if ("${kblocks_mpiexec_out}${kblocks_mpiexec_err}" MATCHES "Open MPI|OpenRTE|PRRTE")
    list(APPEND kblocks_preflags --map-by :OVERSUBSCRIBE)
endif ()

# Both the distributions and the mesh sizes are built by the program from the rank count,
# so the only thing that varies here is the rank count itself: one rank for the trivial
# map, two for the smallest non-trivial one, four so that the strided, reversed and
# swapped distributions stop coinciding with one another.
foreach (np IN ITEMS 1 2 4)
    add_test(NAME kblocks_np${np}
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
            ${kblocks_preflags} $<TARGET_FILE:kblocks> ${MPIEXEC_POSTFLAGS}
    )
endforeach ()
