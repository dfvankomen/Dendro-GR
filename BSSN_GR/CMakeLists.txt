#
# CMAKE CONFIGURATION FILE FOR BSSN SOLVER
#
# This file in particular contains all of the options that apply specificially
# to the BSSN Solver binary as it is compiled.
#
# Note that all options and compiler flags set in the ../CMakeLists.txt file
# (the one in the root directory of the project) *are carried through* here.
# Meaning, at this point, the C++ standard is set, OpenMP, MPI, GSL, and other
# libraries are found and linked. Also, general Dendro options, such as ordering
# options, dimensionality, CMake's build type, and others will also propagate
# through to here.
#
#

# The BSSN Solver requires TOML in order to read from parameters (as an option)
# the toml11 library handles the reading for us.
# set(EXTERNAL_LIB_HEADERS ${CMAKE_SOURCE_DIR}/lib/toml11)

# these were already found, but it's good to repeat them
find_package(OpenMP REQUIRED)
find_package(MPI REQUIRED)
find_package(GSL REQUIRED)

# only BSSN (GR) options
option(BSSN_PROFILE_HUMAN_READABLE "enables human readable profile outputs" ON)
option(BSSN_CONSEC_COMM_SELECT "rank selection performed using consecative ranks (works with arbitary number of procs.) if off ranks selected in binary tree fashion. (works only with powers of 2)" ON)
option(BSSN_ENABLE_VTU_OUTPUT "Enables vtu output" ON)
option(BSSN_COMPUTE_CONSTRAINTS "Enable constraint equation computations" ON)
option(BSSN_ENABLE_VTU_CONSTRAINT_OUTPUT "write constrints to vtu" ON)
option(BSSN_ETA_FUNCTION "Use function as ETA damping" OFF)
option(BSSN_KERR_SCHILD_TEST "compare with the analytical Kerr-Schild sol. for a single BH" OFF)
option(BSSN_ENABLE_CUDA "enable rhs computation with GPUs" OFF)
#option(BSSN_RHS_STAGED_COMP "enable rhs staged computation" OFF)
option(BSSN_GAUGE_ROCHESTER "enable rochester gauge for bssn equations" OFF)
option(BSSN_EXTRACT_BH_LOCATIONS "compute the BH locations as time evolves" ON)
option(BSSN_REFINE_BASE_EH "enable refine based on BH event horizons" OFF)
option(BSSN_EXTRACT_GRAVITATIONAL_WAVES "extract GW waves" ON)
# GW extraction now comes from dendrolib's shared GR module
# (dendro_gr::extractFarFieldPsi4, GR/include/gw_extract.h). Turn this OFF to
# fall back to the BSSN-local copy in BSSN_GR/include/gwExtract.h, which is
# kept verbatim as a reference implementation.
option(BSSN_GW_USE_DENDROLIB "Use dendrolib's shared GW extraction instead of the BSSN-local copy" ON)
option(BSSN_VERBOSE_LOGGING "Enable more verbose logging (only useful during debug)" OFF)
option(BSSN_ENABLE_SSL_HD "Enable SSL and HD formalism modifications" ON)
option(BSSN_USE_CASCADE "Use cascade RHS (experimental, replaces CSE)" OFF)
option(BSSN_USE_NAIVE "Use math-faithful naive RHS (no CSE; named intermediates per layer)" OFF)
option(BSSN_USE_CASCADE_AVX "Use AVX2-batched cascade RHS (4-lane __m256d, requires AVX2+FMA)" OFF)
option(BSSN_USE_CASCADE_AVX_FUSED "Use AVX2 cascade with inline deriv stencils (fused)" OFF)
option(BSSN_USE_CASCADE_AVX512 "Use AVX-512 cascade RHS (8-lane __m512d). Requires CPU_ARCH with AVX-512 support (e.g. skylake-avx512, icelake-server, znver4, native on capable CPUs)." OFF)
option(BSSN_USE_CASCADE_AVX512_FUSED "Use AVX-512 cascade with inline deriv stencils (fused). Requires CPU_ARCH with AVX-512 support." OFF)
option(BSSN_USE_CASCADE_IR_AVX512 "Use IR-generated polynomial-cascade RHS (AVX-512, 8-wide; SSL/CAHD via runtime coefficients)" OFF)
option(BSSN_USE_CASCADE_IR_AVX "Use IR-generated polynomial-cascade RHS (AVX2, 4-wide; SSL/CAHD via runtime coefficients)" OFF)
option(BSSN_USE_CASCADE_IR_AVX512_FUSED "IR polynomial-cascade RHS with inline deriv stencils (AVX-512, 8-wide; mixed-only deriv pre-pass on interior blocks)" OFF)
option(BSSN_USE_CASCADE_IR_AVX_FUSED "IR polynomial-cascade RHS with inline deriv stencils (AVX2, 4-wide; mixed-only deriv pre-pass on interior blocks)" OFF)
# physcon.cpp is a separate TU from the RHS: these flags do not swap the RHS,
# and the RHS cascade flags do not touch the constraints.
option(BSSN_USE_CASCADE_CONSTRAINTS_AVX "IR polynomial-cascade constraint+psi4 kernel (AVX2, 4-wide)" OFF)
option(BSSN_USE_CASCADE_CONSTRAINTS_AVX512 "IR polynomial-cascade constraint+psi4 kernel (AVX-512, 8-wide). Requires CPU_ARCH with AVX-512 support." OFF)

dgr_require_at_most_one("BSSN vectorized RHS kernel"
  BSSN_USE_CASCADE_AVX BSSN_USE_CASCADE_AVX_FUSED
  BSSN_USE_CASCADE_AVX512 BSSN_USE_CASCADE_AVX512_FUSED
  BSSN_USE_CASCADE_IR_AVX BSSN_USE_CASCADE_IR_AVX_FUSED
  BSSN_USE_CASCADE_IR_AVX512 BSSN_USE_CASCADE_IR_AVX512_FUSED)

dgr_require_at_most_one("BSSN scalar RHS body"
  BSSN_USE_CASCADE BSSN_USE_NAIVE)

dgr_require_at_most_one("BSSN constraint kernel"
  BSSN_USE_CASCADE_CONSTRAINTS_AVX BSSN_USE_CASCADE_CONSTRAINTS_AVX512)
option(BSSN_PHYSCON_BLOCK_HISTO "Dump a per-block-size tally of vector vs scalar constraint kernel dispatch to stderr" OFF)
option(BSSN_DERIV_TRIM "Interior mixed-derivative pre-pass writes the x/y feeders only where the chains read them (new derivs)" ON)
option(BSSN_RK_FUSE "Override the RK stage-input/combine hooks with one fused pass incl. constraint enforcement (needs DENDRO_RK_FUSE)" ${DENDRO_RK_FUSE})
if(BSSN_RK_FUSE AND NOT DENDRO_RK_FUSE)
  set(BSSN_RK_FUSE OFF)
endif()
message(STATUS "BSSN deriv mixed-set trim: ${BSSN_DERIV_TRIM}")
message(STATUS "BSSN RK fusion override: ${BSSN_RK_FUSE} (DENDRO_RK_FUSE=${DENDRO_RK_FUSE})")

# Advisory: if user picks a cascade AVX* option with a CPU_ARCH that doesn't
# provide the ISA, compile will fail on the intrinsics (clear error). The
# runtime CPU check in bssngr_main.cpp catches the login-node vs compute-node
# case where the binary compiles OK but the run-time CPU lacks the feature.

option(BSSN_USE_4TH_ORDER_DERIVS "use 4th order derivs" OFF)
option(BSSN_USE_6TH_ORDER_DERIVS "use 6th order derivs" ON)
option(BSSN_USE_8TH_ORDER_DERIVS "use 8th order derivs" OFF)

# Use the dendrolib object-based derivatives (dendroderivs::DendroDerivatives)
# for the central 1st/2nd derivatives instead of the hand-written stencils.
# The new path lives in src/rhs_experimental.cpp; OFF = pristine production.
option(DENDRO_USE_NEW_DERIVS "Use dendrolib DendroDerivatives objects for BSSN derivatives" OFF)

option(BSSN_ENABLE_AVX "use vectorized computation for RHS (intel compilers only)" OFF)


if(BSSN_ENABLE_AVX)
  if (CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
    add_definitions(-DBSSN_ENABLE_AVX)
    add_definitions(-DDERIV_ENABLE_AVX)
  else()
    message("AVX vectorization currently supported to intel compilers only. use export CC=icc and export CXX=icpc to use intel compilers. AVX vectorization not enabled. ")
  endif()

endif(BSSN_ENABLE_AVX)

# 6th order is the default; an explicit 4th/8th turns it off.
if(BSSN_USE_4TH_ORDER_DERIVS AND BSSN_USE_8TH_ORDER_DERIVS)
  message(FATAL_ERROR "Enable exactly one BSSN derivative order.")
endif()

if(BSSN_USE_4TH_ORDER_DERIVS OR BSSN_USE_8TH_ORDER_DERIVS)
  set(BSSN_USE_6TH_ORDER_DERIVS OFF)
endif()

if(BSSN_USE_4TH_ORDER_DERIVS)
  set(BSSN_DERIV_ORDER 4)
elseif(BSSN_USE_6TH_ORDER_DERIVS)
  set(BSSN_DERIV_ORDER 6)
elseif(BSSN_USE_8TH_ORDER_DERIVS)
  set(BSSN_DERIV_ORDER 8)
else()
  message(FATAL_ERROR "Enable exactly one BSSN derivative order.")
endif()

# element order is a runtime param (BSSN_ELE_ORDER), not checked here
message(STATUS "BSSN derivative order: ${BSSN_DERIV_ORDER}")

option(BSSN_USE_GRAD_SET "Issue derivatives as one planned grad_set per variable (needs DENDRO_USE_NEW_DERIVS)" OFF)
if(BSSN_USE_GRAD_SET)
  add_definitions(-DBSSN_USE_GRAD_SET)
endif()
# the GPU kernels are fixed E6 stencils and the GPU context creates no derivative objects
if(WITH_CUDA AND DENDRO_USE_NEW_DERIVS)
  message(FATAL_ERROR "The GPU solver does not support DENDRO_USE_NEW_DERIVS: "
    "configure with -DDENDRO_USE_NEW_DERIVS=OFF, or build the CPU solver with -DWITH_CUDA=OFF.")
endif()
if(DENDRO_USE_NEW_DERIVS)
  add_definitions(-DDENDRO_USE_NEW_DERIVS)
  message(STATUS "BSSN: dendrolib DendroDerivatives objects ENABLED (new derivs)")
endif()

# Pick the RHS TU: pristine src/rhs.cpp for prod, src/rhs_experimental.cpp when
# any cascade/naive flag is set OR the new dendrolib derivatives are enabled.
# Only one defines bssnRHS, so no collision.
if(BSSN_USE_CASCADE OR BSSN_USE_NAIVE OR BSSN_USE_CASCADE_AVX OR
   BSSN_USE_CASCADE_AVX_FUSED OR BSSN_USE_CASCADE_AVX512 OR
   BSSN_USE_CASCADE_AVX512_FUSED OR BSSN_USE_CASCADE_IR_AVX512 OR
   BSSN_USE_CASCADE_IR_AVX OR BSSN_USE_CASCADE_IR_AVX512_FUSED OR
   BSSN_USE_CASCADE_IR_AVX_FUSED OR DENDRO_USE_NEW_DERIVS)
  set(BSSN_RHS_SRC src/rhs_experimental.cpp)
  message(STATUS "BSSN RHS source: src/rhs_experimental.cpp (experimental flags set)")
else()
  set(BSSN_RHS_SRC src/rhs.cpp)
  message(STATUS "BSSN RHS source: src/rhs.cpp (pristine production)")
endif()

# RHS options for the solver's banner. The options from BSSN_USE_CASCADE_AVX512_FUSED
# to BSSN_USE_NAIVE pick the kernel, in the order rhs_experimental.cpp tests
# them: the first of these that is ON runs.
set(BSSN_RHS_OPTIONS_ON "")
foreach(opt BSSN_ENABLE_CUDA DENDRO_USE_NEW_DERIVS
    BSSN_USE_CASCADE_AVX512_FUSED BSSN_USE_CASCADE_AVX_FUSED
    BSSN_USE_CASCADE_AVX BSSN_USE_CASCADE_IR_AVX512_FUSED
    BSSN_USE_CASCADE_IR_AVX_FUSED BSSN_USE_CASCADE_IR_AVX512
    BSSN_USE_CASCADE_IR_AVX BSSN_USE_CASCADE_AVX512 BSSN_USE_CASCADE
    BSSN_USE_NAIVE BSSN_ENABLE_SSL_HD BSSN_GAUGE_ROCHESTER BSSN_ETA_FUNCTION)
  if(${opt})
    string(APPEND BSSN_RHS_OPTIONS_ON " ${opt}")
  endif()
endforeach()
set_source_files_properties(src/bssngr_main.cpp PROPERTIES COMPILE_DEFINITIONS
  "BSSN_RHS_SOURCE=\"${BSSN_RHS_SRC}\";BSSN_RHS_OPTIONS_ON=\"${BSSN_RHS_OPTIONS_ON}\"")

set(BSSN_SRC_FILES
  src/parameters.cpp
  src/grUtils.cpp
  ${BSSN_RHS_SRC}
  src/sommerfeld_bcs.cpp
  src/derivs.cpp
  src/physcon.cpp
  src/profile_params.cpp
  src/bssn_constraints.cpp
  src/TPCoordTransf.cpp
  src/TPEquations.cpp
  src/TPFuncAndJacobian.cpp
  src/TPNewton.cpp
  src/TPUtilities.cpp
  src/TwoPunctures.cpp
  src/dataUtils.cpp
  src/hadrhs.F90
  src/trumpet.cpp
)

add_library(bssn_common OBJECT ${BSSN_SRC_FILES})

set(BSSN_INCLUDE_DIRS
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_CURRENT_SOURCE_DIR}/scripts
  # Needed by cceWorldtube.cpp for bssn2adm.h / bssn2adm_derivs.h.
  # DENDRO_dendrolib_DIR is set unconditionally in the top-level
  # Dendro-GR/CMakeLists.txt (either to a user-provided path or the
  # FetchContent-fetched source dir) before this file is processed, so it
  # is safe to reference here even though every other use of this
  # variable in this file is currently commented out (disabled test
  # executables). This was NOT previously on BSSN_GR's include path --
  # note that dendrolib/GR/include/adm2bssn.h is consequently unreachable
  # from here too, which is why BSSN_GR/src/TwoPunctures.cpp uses its own
  # separate, sympy-generated copy at BSSN_GR/include/adm2bssn.h instead
  # (see Dendro_CCE_v2.0.md Appendix for this whole investigation).
  ${DENDRO_dendrolib_DIR}/GR/include
)

if(DEFINED CHECK_GIT_INCLUDE_PATH)
  list(APPEND BSSN_INCLUDE_DIRS ${CHECK_GIT_INCLUDE_PATH})
endif()

target_include_directories(bssn_common PUBLIC ${BSSN_INCLUDE_DIRS})
target_compile_options(bssn_common PUBLIC -fext-numeric-literals)

if(WITH_CUDA)
  set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -Xcudafe --diag_suppress=177")

  # cuda source files that are NEEDED
  set(BSSN_CUDA_SRC_FILES
      cuda_gr/src/rhs_cuda.cu
      cuda_gr/src/params_cu.cpp
      cuda_gr/src/profile_gpu.cpp
      cuda_gr/src/bssn_rhs_deriv_mem_cuda.cpp
      cuda_gr/src/cudaUtils.cu

      # derivs bssn might be depreciated???
      # cuda_gr/src/derivs_bssn.cu
      cuda_gr/src/derivs.cu

      # BSSN KERNEL RUNNERS
      cuda_gr/src/rhs_bssn.cu
      # this is a massive fused one, not sure if it even works
      # cuda_gr/src/rhs_bssn1.cu

      # cuda/src/bssnCtxGPU.cu
  )

  target_sources(bssn_common PRIVATE ${BSSN_CUDA_SRC_FILES})
  set_target_properties(bssn_common PROPERTIES CUDA_SEPARABLE_COMPILATION ON)


  target_include_directories(bssn_common PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/cuda/include)
  target_include_directories(bssn_common PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/cuda_gr/include)
endif()

target_link_libraries(bssn_common PUBLIC dendro5 dendro_gr MPI::MPI_CXX GSL::gsl toml11::toml11 dendro_git_version_and_date)

macro(bssn_add_def OPTION_NAME DEF_NAME)
  if(${OPTION_NAME})
    target_compile_definitions(bssn_common PUBLIC ${DEF_NAME})
  endif()
endmacro()

bssn_add_def(BSSN_USE_4TH_ORDER_DERIVS BSSN_USE_4TH_ORDER_DERIVS)
bssn_add_def(BSSN_USE_6TH_ORDER_DERIVS BSSN_USE_6TH_ORDER_DERIVS)
bssn_add_def(BSSN_USE_8TH_ORDER_DERIVS BSSN_USE_8TH_ORDER_DERIVS)
bssn_add_def(BSSN_GW_USE_DENDROLIB BSSN_GW_USE_DENDROLIB)
bssn_add_def(BSSN_PROFILE_HUMAN_READABLE BSSN_PROFILE_HUMAN_READABLE)
bssn_add_def(BSSN_CONSEC_COMM_SELECT BSSN_CONSEC_COMM_SELECT)
bssn_add_def(BSSN_ENABLE_VTU_OUTPUT BSSN_ENABLE_VTU_OUTPUT)
bssn_add_def(BSSN_COMPUTE_CONSTRAINTS BSSN_COMPUTE_CONSTRAINTS)
bssn_add_def(BSSN_ENABLE_VTU_CONSTRAINT_OUTPUT BSSN_ENABLE_VTU_CONSTRAINT_OUTPUT)
bssn_add_def(BSSN_ETA_FUNCTION USE_ETA_FUNC)
bssn_add_def(BSSN_KERR_SCHILD_TEST BSSN_KERR_SCHILD_TEST)
bssn_add_def(BSSN_ENABLE_CUDA BSSN_ENABLE_CUDA)
# bssn_add_def(BSSN_RHS_STAGED_COMP BSSN_RHS_STAGED_COMP)
bssn_add_def(BSSN_EXTRACT_BH_LOCATIONS BSSN_EXTRACT_BH_LOCATIONS)
bssn_add_def(BSSN_REFINE_BASE_EH BSSN_REFINE_BASE_EH)
bssn_add_def(BSSN_GAUGE_ROCHESTER USE_ROCHESTER_GAUGE)
bssn_add_def(BSSN_VERBOSE_LOGGING BSSN_VERBOSE_LOGGING)
bssn_add_def(BSSN_ENABLE_SSL_HD BSSN_ENABLE_SSL_HD)
bssn_add_def(BSSN_USE_CASCADE BSSN_USE_CASCADE)
bssn_add_def(BSSN_USE_NAIVE BSSN_USE_NAIVE)
bssn_add_def(BSSN_USE_CASCADE_AVX BSSN_USE_CASCADE_AVX)
bssn_add_def(BSSN_USE_CASCADE_AVX_FUSED BSSN_USE_CASCADE_AVX_FUSED)
bssn_add_def(BSSN_USE_CASCADE_AVX512 BSSN_USE_CASCADE_AVX512)
bssn_add_def(BSSN_USE_CASCADE_AVX512_FUSED BSSN_USE_CASCADE_AVX512_FUSED)
bssn_add_def(BSSN_USE_CASCADE_IR_AVX512 BSSN_USE_CASCADE_IR_AVX512)
bssn_add_def(BSSN_USE_CASCADE_IR_AVX BSSN_USE_CASCADE_IR_AVX)
bssn_add_def(BSSN_USE_CASCADE_IR_AVX512_FUSED BSSN_USE_CASCADE_IR_AVX512_FUSED)
bssn_add_def(BSSN_USE_CASCADE_IR_AVX_FUSED BSSN_USE_CASCADE_IR_AVX_FUSED)
bssn_add_def(BSSN_USE_CASCADE_CONSTRAINTS_AVX BSSN_USE_CASCADE_CONSTRAINTS_AVX)
bssn_add_def(BSSN_USE_CASCADE_CONSTRAINTS_AVX512 BSSN_USE_CASCADE_CONSTRAINTS_AVX512)
bssn_add_def(BSSN_PHYSCON_BLOCK_HISTO BSSN_PHYSCON_BLOCK_HISTO)
# Otherwise CMakeCache is the only record of which kernel compiled.
if(BSSN_USE_CASCADE_CONSTRAINTS_AVX512)
  message(STATUS "BSSN constraint kernel: IR cascade, AVX-512 8-wide (physconeqs_cascade_ir_avx.cpp)")
elseif(BSSN_USE_CASCADE_CONSTRAINTS_AVX)
  message(STATUS "BSSN constraint kernel: IR cascade, AVX2 4-wide (physconeqs_cascade_ir_avx.cpp)")
else()
  message(STATUS "BSSN constraint kernel: scalar (physconeqs.cpp)")
endif()
bssn_add_def(BSSN_DERIV_TRIM BSSN_DERIV_TRIM)
bssn_add_def(BSSN_RK_FUSE BSSN_RK_FUSE)
bssn_add_def(BSSN_EXTRACT_GRAVITATIONAL_WAVES BSSN_EXTRACT_GRAVITATIONAL_WAVES)

if(BSSN_ENABLE_AVX AND CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
  target_compile_definitions(bssn_common PUBLIC BSSN_ENABLE_AVX DERIV_ENABLE_AVX)
endif()


macro(bssn_add_executable TARGET_NAME)
  add_executable(${TARGET_NAME} ${ARGN})
  target_link_libraries(${TARGET_NAME} PRIVATE
      bssn_common dendro5 MPI::MPI_CXX GSL::gsl toml11::toml11 m dendro_git_version_and_date)
  target_compile_options(${TARGET_NAME} PRIVATE -fext-numeric-literals)
endmacro()

bssn_add_executable(bssnSolver src/bssngr_main.cpp src/bssnAEH.cpp src/bssnCtx.cpp)

# HDF5 is only actually needed by bssnSolver, so cceH5Dat.cpp (the CCE
# worldtube writer's HDF5 I/O, normally a dendrolib/IO/src/ file) is
# compiled directly as one of bssnSolver's OWN sources here, rather than
# being part of the shared dendro5 static library. This is deliberate, not
# an oversight: dendro5 is a STATIC library, and CMake must put even
# PRIVATE link dependencies on the link line of any DIRECT consumer (so the
# archive's own object files can resolve their symbols if the linker pulls
# them in) -- PRIVATE only suppresses propagation to a SECOND hop, not the
# first. So when cceH5Dat.cpp was compiled into dendro5 (even with HDF5
# marked PRIVATE there), every DIRECT dendro5 consumer -- including tpid,
# bssnWAMRTest, and checkDerivs, none of which touch HDF5 at all -- still
# ended up dynamically linking it. This caused a real SIGILL crash in tpid
# on BYU's Marylou cluster (confirmed via `ldd ./tpid | grep hdf5` still
# showing it linked even after the PRIVATE fix): HDF5's static initializers
# apparently ran CPU-incompatible code at process-load time on some nodes,
# even though tpid's own code never calls a single HDF5 function. Compiling
# cceH5Dat.cpp directly into bssnSolver instead means dendro5 itself never
# has any reference to HDF5 in its own build, so nothing else that links
# dendro5 is affected -- only bssnSolver, the one target that genuinely
# needs it, sees HDF5 at all. See dendrolib/CMakeLists.txt's matching note
# near its HDF5-removal for the other half of this story.
option(BSSN_ENABLE_CCE "bssnSolver can write the CCE worldtube file (needs a parallel HDF5)" OFF)
if(BSSN_ENABLE_CCE)
  find_package(HDF5 REQUIRED COMPONENTS C)
  if(NOT HDF5_IS_PARALLEL)
    message(FATAL_ERROR "Found HDF5 is not parallel-enabled. Set HDF5_ROOT to "
                         "point at a parallel HDF5 install before configuring "
                         "(e.g. on Marylou: export HDF5_ROOT=/apps/spack/root/"
                         "opt/spack/linux-rhel9-haswell/gcc-13.2.0/hdf5-1.14.3-"
                         "bm4v3i5etjrhiz6nkugaamp2bjytgoxt).")
  endif()
  target_sources(bssnSolver PRIVATE src/cceWorldtube.cpp ${DENDRO_dendrolib_DIR}/IO/src/cceH5Dat.cpp)
  target_compile_definitions(bssnSolver PRIVATE BSSN_ENABLE_CCE)
  target_link_libraries(bssnSolver PRIVATE ${HDF5_C_LIBRARIES})
  target_include_directories(bssnSolver PRIVATE ${HDF5_INCLUDE_DIRS})
  # a worldtube file continued after a kill and a restore; exits nonzero on fail
  bssn_add_executable(testCceRestart src/testCceRestart.cpp src/cceWorldtube.cpp ${DENDRO_dendrolib_DIR}/IO/src/cceH5Dat.cpp)
  target_link_libraries(testCceRestart PRIVATE ${HDF5_C_LIBRARIES})
  target_include_directories(testCceRestart PRIVATE ${HDF5_INCLUDE_DIRS})
endif()

bssn_add_executable(tpid src/TPID.cpp)
bssn_add_executable(bssnWAMRTest src/gr_wamr_test.cpp)
bssn_add_executable(checkDerivs src/checkDerivatives.cpp)
# exits nonzero on fail
bssn_add_executable(testBssnRhs src/testBssnRhs.cpp)
# Psi4 on the z axis against its neighbors; exits nonzero on fail
bssn_add_executable(testPsi4Axis src/testPsi4Axis.cpp)
# takes a par file, writes and restores checkpoints in the working directory
bssn_add_executable(testRestoreNoHistory src/testRestoreNoHistory.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# takes a par file; needs 2 or more MPI ranks; exits nonzero on fail
bssn_add_executable(testRemeshGhosts src/testRemeshGhosts.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# takes a par file, writes checkpoints in the working directory; needs 2 or more MPI ranks; exits nonzero on fail
bssn_add_executable(testRestoreMoreRanks src/testRestoreMoreRanks.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# takes a par file, writes and reads back files in the working directory; needs 2 or more MPI ranks, 3 for all cases; exits nonzero on fail
bssn_add_executable(testMinDetRanks src/testMinDetRanks.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# exits nonzero on fail
bssn_add_executable(testKerrData src/testKerrData.cpp)
# extents of the block-adaptive initial octree; exits nonzero on fail
bssn_add_executable(testBlockAdaptiveOctree src/testBlockAdaptiveOctree.cpp)
# mirrored elements get the same wavelet tolerance and flags; exits nonzero on fail
bssn_add_executable(testRefineMirror src/testRefineMirror.cpp)
# reads a par file, writes the dump, reads it back; exits nonzero on fail
bssn_add_executable(testParamDump src/testParamDump.cpp)
# takes a par file, writes checkpoints in the working directory; needs MPI ranks
bssn_add_executable(testMergerCheckpoint src/testMergerCheckpoint.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# takes a par file, writes checkpoints in the working directory; exits nonzero on fail
bssn_add_executable(testCheckpointWithdraw src/testCheckpointWithdraw.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# the RK update inside the RHS matches the plain one; takes a par file with
# BSSN_ID_TYPE 1, exits nonzero on fail
if(BSSN_RK_FUSE AND DENDRO_HYBRID_OMP AND DENDRO_ZIP_PLAN AND NOT BSSN_ENABLE_CUDA)
  bssn_add_executable(testRkUpdateInRhs src/testRkUpdateInRhs.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
endif()
# what the par reader says about ignored and unknown keys, and the constraint
# damping form; takes a par file, one rank, exits nonzero on fail
bssn_add_executable(testParWarnings src/testParWarnings.cpp)
# negative values for unsigned par keys are rejected; exits nonzero on fail
bssn_add_executable(testNegativeUnsigned src/testNegativeUnsigned.cpp)
# which blocks is_puncture_block marks, puncture on a face, an edge and a corner; exits nonzero on fail
if(DENDRO_USE_NEW_DERIVS)  # is_puncture_block exists only with the new derivatives
  bssn_add_executable(testPunctureCore src/testPunctureCore.cpp)
endif()
# Strong/weak scaling benchmark: a few RK steps, no remesh, no IO; emits the
# per-step profiling JSONL. Same flag system as bssnSolver, so each compile-flag
# combo's binary mirrors the solver.
bssn_add_executable(bssnScalingBench src/bssn_scaling_bench.cpp src/bssnAEH.cpp src/bssnCtx.cpp)
# which enabled terms the GPU driver must warn about; exits nonzero on fail
bssn_add_executable(testGpuIgnoredTerms src/testGpuIgnoredTerms.cpp)

# ctest: exit 0 passes; each test runs in its own directory (some write files)
function(bssn_add_test NAME NP)
  set(CMD $<TARGET_FILE:${NAME}> ${ARGN})
  if(NP GREATER 0)
    set(CMD ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS} ${CMD})
  endif()
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/ctest/${NAME})
  add_test(NAME ${NAME} COMMAND ${CMD} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/ctest/${NAME})
  set_tests_properties(${NAME} PROPERTIES TIMEOUT 300 ENVIRONMENT OMP_NUM_THREADS=1)
endfunction()
set(BSSN_TEST_PAR ${CMAKE_CURRENT_SOURCE_DIR}/pars/q1.tinytest.par.toml)
foreach(T testBssnRhs testPsi4Axis testKerrData testBlockAdaptiveOctree testRefineMirror)
  bssn_add_test(${T} 0)
endforeach()
foreach(T testParamDump testNegativeUnsigned testParWarnings testRestoreNoHistory)
  bssn_add_test(${T} 0 ${BSSN_TEST_PAR})
endforeach()
bssn_add_test(testGpuIgnoredTerms 0 ${CMAKE_CURRENT_SOURCE_DIR}/pars/q1.par.toml)
bssn_add_test(testMergerCheckpoint 2 ${BSSN_TEST_PAR})
bssn_add_test(testCheckpointWithdraw 2 ${BSSN_TEST_PAR})
bssn_add_test(testRemeshGhosts 4 ${BSSN_TEST_PAR})
bssn_add_test(testRestoreMoreRanks 2 ${BSSN_TEST_PAR})
bssn_add_test(testMinDetRanks 3 ${BSSN_TEST_PAR})
if(TARGET testCceRestart)
  bssn_add_test(testCceRestart 0)
endif()
if(TARGET testPunctureCore)
  bssn_add_test(testPunctureCore 0)
endif()
if(TARGET testRkUpdateInRhs)
  bssn_add_test(testRkUpdateInRhs 2 ${BSSN_TEST_PAR})
  set_tests_properties(testRkUpdateInRhs PROPERTIES ENVIRONMENT OMP_NUM_THREADS=2)
endif()

if(WITH_CUDA)
  # Helper macro for CUDA executables so we guarantee RDC is on!
  macro(bssn_add_cuda_executable TARGET_NAME)
    add_executable(${TARGET_NAME} ${ARGN})
    # Force Relocatable Device Code so these link correctly to dendro5's constant memory
    set_target_properties(${TARGET_NAME} PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
    target_include_directories(${TARGET_NAME} PRIVATE ${BSSN_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR}/cuda/include)
    target_link_libraries(${TARGET_NAME} PRIVATE
        bssn_common dendro5 MPI::MPI_CXX GSL::gsl toml11::toml11 m dendro_git_version_and_date)
  endmacro()

  bssn_add_cuda_executable(rhscpu_test cuda/src/rhs_test.cpp)
  bssn_add_cuda_executable(derivs_test cuda/src/derivs_test.cu)
  bssn_add_cuda_executable(rhsgpu_test cuda/src/rhs_test.cu)
  bssn_add_cuda_executable(bssnSolverCUDA cuda/src/gr_cuda.cu cuda/src/bssnCtxGPU.cu)
  bssn_add_cuda_executable(bssnWSTestCUDA cuda/src/gr_scaling.cu cuda/src/bssnCtxGPU.cu)
  bssn_add_cuda_executable(testRestoreNoHistoryCUDA cuda/src/testRestoreNoHistory.cu cuda/src/bssnCtxGPU.cu)
  # takes a par file; writes and reads back its own constraint file
  bssn_add_cuda_executable(testMinDetSnapshot cuda/src/testMinDetSnapshot.cu cuda/src/bssnCtxGPU.cu)
  # takes a par file; CPU and GPU start from the same mesh; exits nonzero on fail
  bssn_add_cuda_executable(testInitGridRefModeCUDA cuda/src/testInitGridRefMode.cu cuda/src/testInitGridRefModeCpu.cpp
      cuda/src/bssnCtxGPU.cu src/bssnAEH.cpp src/bssnCtx.cpp)
endif()

# # set(SOURCE_FILES src/gr_scaling.cpp include/gr.h ${BSSN_INC} ${BSSN_SRC} ${CUDA_GR_INCLUDE_H} ${CUDA_GR_SRC_CPP})
# # add_executable(bssnScalingTest ${SOURCE_FILES})
# # target_include_directories(bssnScalingTest PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# # target_include_directories(bssnScalingTest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# # target_include_directories(bssnScalingTest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/scripts)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/test/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/examples/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/FEM/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/ODE/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/LinAlg/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/IO/vtk/include)
# # target_include_directories(bssnScalingTest PRIVATE ${DENDRO_dendrolib_DIR}/IO/zlib/inc)
# # target_include_directories(bssnScalingTest PRIVATE ${MPI_INCLUDE_PATH})
# # target_include_directories(bssnScalingTest PRIVATE ${GSL_INCLUDE_DIRS})
# # if(WITH_CUDA)
# #     target_include_directories(bssnScalingTest PRIVATE ${CUDA_INCLUDE_DIRS})
# #     target_link_libraries(bssnScalingTest bssn_cuda)
# #     target_link_libraries(bssnScalingTest ${CUDA_LIBRARIES})
# # endif()
# # target_link_libraries(bssnScalingTest dendro5 ${LAPACK_LIBRARIES} ${MPI_LIBRARIES} ${GSL_LIBRARIES} m)
#
#
# # set(SOURCE_FILES src/gr_nuts.cpp include/gr.h ${BSSN_INC} ${BSSN_SRC} ${CUDA_GR_INCLUDE_H} ${CUDA_GR_SRC_CPP})
# # add_executable(bssnSolverNUTS ${SOURCE_FILES})
#
# # target_include_directories(bssnSolverNUTS PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# # target_include_directories(bssnSolverNUTS PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/scripts)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/test/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/examples/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/FEM/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/ODE/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/LinAlg/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/IO/vtk/include)
# # target_include_directories(bssnSolverNUTS PRIVATE ${DENDRO_dendrolib_DIR}/IO/zlib/inc)
# # target_include_directories(bssnSolverNUTS PRIVATE ${MPI_INCLUDE_PATH})
# # target_include_directories(bssnSolverNUTS PRIVATE ${GSL_INCLUDE_DIRS})
# # if(WITH_CUDA)
# #     target_include_directories(bssnSolverNUTS PRIVATE ${CUDA_INCLUDE_DIRS})
# #     target_link_libraries(bssnSolverNUTS bssn_cuda)
# #     target_link_libraries(bssnSolverNUTS ${CUDA_LIBRARIES})
# # endif()
#
# # target_link_libraries(bssnSolverNUTS dendro5 ${LAPACK_LIBRARIES} ${MPI_LIBRARIES} ${GSL_LIBRARIES} m)
#
#
# # if(WITH_CUDA)
# #     set(SOURCE_FILES cuda_gr/src/gpuBSSNExample.cpp ${BSSN_INC} ${BSSN_SRC} ${CUDA_GR_INCLUDE_H} ${CUDA_GR_SRC_CPP})
# #     add_executable(cudaBSSN ${SOURCE_FILES})
# #     target_include_directories(cudaBSSN PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# #     target_include_directories(cudaBSSN PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# #     target_include_directories(cudaBSSN PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/scripts)
# #     target_include_directories(cudaBSSN PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/cuda_gr/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/include/cuda)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/test/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/examples/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/FEM/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/ODE/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/LinAlg/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/IO/vtk/include)
# #     target_include_directories(cudaBSSN PRIVATE ${DENDRO_dendrolib_DIR}/IO/zlib/inc)
# #     target_include_directories(cudaBSSN PRIVATE ${MPI_INCLUDE_PATH})
# #     target_include_directories(cudaBSSN PRIVATE ${GSL_INCLUDE_DIRS})
# #     target_include_directories(cudaBSSN PRIVATE ${CUDA_INCLUDE_DIRS})
# #     target_link_libraries(cudaBSSN bssn_cuda)
# #     target_link_libraries(cudaBSSN ${CUDA_LIBRARIES})
# #     target_link_libraries(cudaBSSN dendro5 ${LAPACK_LIBRARIES} ${MPI_LIBRARIES} ${GSL_LIBRARIES}  m)
# #     add_dependencies(cudaBSSN BSSN_CODEGEN)
# #     #add_dependencies(cudaBSSN GW_EXTRACT)
# # endif()
#
#
#
# # if(WITH_CUDA)
# # set(SOURCE_FILES cuda_gr/src/gpuTestBed.cpp cuda_gr/include/gpuTestBed.h ${BSSN_INC} ${BSSN_SRC} ${CUDA_GR_INCLUDE_H} ${CUDA_GR_SRC_CPP})
# # add_executable(gpuTestBed ${SOURCE_FILES})
# #     target_include_directories(gpuTestBed PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# #     target_include_directories(gpuTestBed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# #     target_include_directories(gpuTestBed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/scripts)
# #     target_include_directories(gpuTestBed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/cuda_gr/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/include/cuda)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/test/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/examples/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/FEM/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/ODE/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/LinAlg/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/IO/vtk/include)
# #     target_include_directories(gpuTestBed PRIVATE ${DENDRO_dendrolib_DIR}/IO/zlib/inc)
# #     target_include_directories(gpuTestBed PRIVATE ${MPI_INCLUDE_PATH})
# #     target_include_directories(gpuTestBed PRIVATE ${GSL_INCLUDE_DIRS})
# #     target_include_directories(gpuTestBed PRIVATE ${CUDA_INCLUDE_DIRS})
# #     target_link_libraries(gpuTestBed bssn_cuda)
# #     target_link_libraries(gpuTestBed ${CUDA_LIBRARIES})
# #     target_link_libraries(gpuTestBed dendro5 ${LAPACK_LIBRARIES} ${MPI_LIBRARIES} ${GSL_LIBRARIES} m)
# #     add_dependencies(gpuTestBed BSSN_CODEGEN)
# #     #add_dependencies(gpuTestBed GW_EXTRACT)
# # endif()
#
#
# # set(SOURCE_FILES src/rhsTestBed.cpp include/rhsTestBed.h ${BSSN_INC} ${BSSN_SRC} ${CUDA_GR_INCLUDE_H} ${CUDA_GR_SRC_CPP})
# # add_executable(rhsTestBed ${SOURCE_FILES})
# # target_include_directories(rhsTestBed PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# # target_include_directories(rhsTestBed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# # target_include_directories(rhsTestBed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/scripts)
# # target_include_directories(rhsTestBed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/cuda_gr/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/include/cuda)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/test/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/examples/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/FEM/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/ODE/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/LinAlg/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/IO/vtk/include)
# # target_include_directories(rhsTestBed PRIVATE ${DENDRO_dendrolib_DIR}/IO/zlib/inc)
# # target_include_directories(rhsTestBed PRIVATE ${MPI_INCLUDE_PATH})
# # target_include_directories(rhsTestBed PRIVATE ${GSL_INCLUDE_DIRS})
#
# # if(WITH_CUDA)
# #     target_include_directories(rhsTestBed PRIVATE ${CUDA_INCLUDE_DIRS})
# #     target_link_libraries(rhsTestBed bssn_cuda)
# #     target_link_libraries(rhsTestBed ${CUDA_LIBRARIES})
# # endif()
#
# # target_link_libraries(rhsTestBed dendro5 ${LAPACK_LIBRARIES} ${MPI_LIBRARIES} ${GSL_LIBRARIES} m)
#
#
# # NOTE: APRIL 10 DFVK - I turned this off for now due to some BSSN tests with extra values
#
# # set(SOURCE_FILES src/zipUnzipTest.cpp include/zipUnzipTest.h ${BSSN_INC} ${BSSN_SRC} ${CUDA_GR_INCLUDE_H} ${CUDA_GR_SRC_CPP})
# # add_executable(zipUnzipTest ${SOURCE_FILES})
# # target_include_directories(zipUnzipTest PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# # target_include_directories(zipUnzipTest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# # target_include_directories(zipUnzipTest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/scripts)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/test/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/examples/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/FEM/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/ODE/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/LinAlg/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/IO/vtk/include)
# # target_include_directories(zipUnzipTest PRIVATE ${DENDRO_dendrolib_DIR}/IO/zlib/inc)
# # target_include_directories(zipUnzipTest PRIVATE ${MPI_INCLUDE_PATH})
# # target_include_directories(zipUnzipTest PRIVATE ${GSL_INCLUDE_DIRS})
# # target_include_directories(zipUnzipTest PRIVATE ${EXTERNAL_LIB_HEADERS})  # includes for the TOML11 library (and others)
# #
# # if(WITH_CUDA)
# #     target_include_directories(zipUnzipTest PRIVATE ${CUDA_INCLUDE_DIRS})
# #     target_link_libraries(zipUnzipTest bssn_cuda)
# #     target_link_libraries(zipUnzipTest ${CUDA_LIBRARIES})
# # endif()
# #
# # target_link_libraries(zipUnzipTest dendro5 ${LAPACK_LIBRARIES} ${MPI_LIBRARIES} ${GSL_LIBRARIES} m dendro_git_version_and_date)
#
#
#
#
#
#
