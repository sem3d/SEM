FROM ubuntu:24.04

# =============================================================================
# SEM3D - CPU build (gfortran + OpenMPI)
# Base:      Ubuntu 24.04 LTS
# Compilers: gfortran / gcc / g++
# MPI:       Debian/Ubuntu OpenMPI
# HDF5:      distribution libhdf5-openmpi-dev (parallel + Fortran bindings)
#
# This image builds no OpenACC: it is the portable reference build, and it is
# what the nonlinear/viscoplastic work is validated against.  The GPU
# counterpart is sem3d_openacc.dockerfile (NVHPC + OpenACC).  Both images are
# kept on both branches and are byte-identical between them, so a diff of the
# two branches never shows container plumbing.
#
# BUILD_SOURCE=local (the default) builds whichever tree this file sits in.
# SEM_BRANCH below only applies to BUILD_SOURCE=git, and names the branch that
# carries the portable CPU line.
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Toolchain and libraries
# -----------------------------------------------------------------------------
# HDF5 comes from the distribution rather than being built from source as in
# the NVHPC image: the Ubuntu package is already MPI-parallel with Fortran
# bindings and is built against this same OpenMPI, so there is no ABI mismatch
# to work around and the image builds in a fraction of the time.
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        gfortran \
        cmake \
        ninja-build \
        git \
        ca-certificates \
        libopenmpi-dev \
        openmpi-bin \
        libhdf5-openmpi-dev \
        zlib1g-dev \
        python3 \
    && rm -rf /var/lib/apt/lists/*

# -----------------------------------------------------------------------------
# 2. Compiler and library paths
# -----------------------------------------------------------------------------
ENV CC=/usr/bin/gcc
ENV CXX=/usr/bin/g++
ENV FC=/usr/bin/gfortran

ENV MPICC=/usr/bin/mpicc
ENV MPICXX=/usr/bin/mpicxx
ENV MPIFC=/usr/bin/mpif90

# Parallel HDF5 lives in an MPI-specific prefix on Debian/Ubuntu.  Pointing
# HDF5_ROOT at it keeps CMake's FindHDF5 from mixing the serial build's
# headers with the parallel libraries, which is the usual failure here.
ENV HDF5_ROOT=/usr/lib/x86_64-linux-gnu/hdf5/openmpi
ENV HDF5_DIR=${HDF5_ROOT}
# Set rather than appended: the base image leaves LD_LIBRARY_PATH undefined, so
# appending would leave a trailing colon, which the loader reads as "."
ENV LD_LIBRARY_PATH=${HDF5_ROOT}/lib

# -----------------------------------------------------------------------------
# 3. SEM3D sources - local working tree or a pushed branch
# -----------------------------------------------------------------------------
# BUILD_SOURCE=local (the default) builds the tree this dockerfile sits in, so
# work that is committed locally needs no push to be testable in the image.
# BUILD_SOURCE=git clones from GitHub instead, for a reproducible build of a
# branch or commit that has been pushed.
#
#   docker build -t sem3d-cpu -f sem3d_cpu.dockerfile .
#   docker build -t sem3d-cpu -f sem3d_cpu.dockerfile \
#       --build-arg BUILD_SOURCE=git --build-arg SEM_BRANCH=main-next .
#   docker build -t sem3d-cpu -f sem3d_cpu.dockerfile \
#       --build-arg BUILD_SOURCE=git --build-arg SEM_REF=<sha> .
#
ARG BUILD_SOURCE=local
ARG SEM_BRANCH=main-next
ARG SEM_REF=

# Staged unconditionally because COPY cannot be made conditional; only used
# when BUILD_SOURCE=local.  Keep .dockerignore in step with this so build
# trees, VCS metadata and result files stay out of the image.
COPY . /opt/sem3d-staged

WORKDIR /opt
RUN set -eu; \
    if [ "${BUILD_SOURCE}" = "git" ]; then \
        echo "building from git: branch=${SEM_BRANCH} ref=${SEM_REF:-HEAD}"; \
        git clone --branch "${SEM_BRANCH}" https://github.com/sem3d/SEM.git /opt/sem3d; \
        if [ -n "${SEM_REF}" ]; then cd /opt/sem3d && git checkout "${SEM_REF}"; fi; \
    elif [ "${BUILD_SOURCE}" = "local" ]; then \
        echo "building from the local working tree"; \
        cp -a /opt/sem3d-staged /opt/sem3d; \
    else \
        echo "BUILD_SOURCE must be 'local' or 'git', got '${BUILD_SOURCE}'" >&2; \
        exit 1; \
    fi; \
    echo "${BUILD_SOURCE}" > /opt/sem3d.source

# -----------------------------------------------------------------------------
# 4. Configure and build
# -----------------------------------------------------------------------------
# OPT_VEC is the sub-element vectorisation chunk (VCHUNK).  CMake adds -fopenmp
# to the gfortran flags whenever it exceeds 1, for the SIMD directives in the
# force kernels; 8 suits AVX2 doubles.  The GLL range is left at the CMake
# default (4..7 specialised, 8 generic) so the image runs any ngll; pin
# OPT_MIN_GLL_OPT=OPT_MAX_GLL_OPT=<n> to cut the build down to one order.
ARG OPT_VEC=8
ARG OPT_MIN_GLL_OPT=4
ARG OPT_MAX_GLL_OPT=7
ARG OPT_MAX_GLL=8
ARG CMAKE_BUILD_TYPE=Release

WORKDIR /opt/sem3d
RUN cmake -S /opt/sem3d -B /opt/sem3d/build -G Ninja \
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE} \
        -DCMAKE_C_COMPILER=${CC} \
        -DCMAKE_CXX_COMPILER=${CXX} \
        -DCMAKE_Fortran_COMPILER=${FC} \
        -DHDF5_ROOT=${HDF5_ROOT} \
        -DOPT_MPI=ON \
        -DOPT_OPENACC=OFF \
        -DOPT_VEC=${OPT_VEC} \
        -DOPT_MIN_GLL_OPT=${OPT_MIN_GLL_OPT} \
        -DOPT_MAX_GLL_OPT=${OPT_MAX_GLL_OPT} \
        -DOPT_MAX_GLL=${OPT_MAX_GLL} \
    && cmake --build /opt/sem3d/build --target sem3d.exe mesher \
        -j "$(nproc)" 2>&1 | tee /tmp/sem3d_build.log | tail -40

# -----------------------------------------------------------------------------
# 5. Material-point regression for the viscoplastic update
# -----------------------------------------------------------------------------
# verify_viscoplastic.sh builds COMMON/constants.F90, COMMON/invariants.f90 and
# SEM3D/SRC/Modules/Nonlinear.f90 on their own - no HDF5, no MPI - and checks
# check_viscoplasticity on the parameters of TEST_0010: flow-direction
# normalisation, equivalence of the velocity/delta-epsilon force kernel with
# the displacement form in the elastic limit, the forward-Euler stability
# bound, the analytic constant-strain-rate steady state, first-order time-step
# convergence, the eta -> 0 rate-independent limit, implicit versus explicit at
# a realistic SEM time step, and creep relaxation at frozen strain.
#
# A regression in the viscoplastic integrator therefore fails the image build.
# Set --build-arg RUN_VP_VERIFY=0 to skip it.
ARG RUN_VP_VERIFY=1
WORKDIR /opt/sem3d/SEM3D/TESTS/NON-REGR/TEST_0010_viscoplastic_soil_column
RUN set -eu; \
    if [ "${RUN_VP_VERIFY}" != "1" ]; then \
        echo "viscoplastic verification skipped (RUN_VP_VERIFY=${RUN_VP_VERIFY})"; \
    elif [ ! -f ./verify_viscoplastic.sh ]; then \
        echo "verify_viscoplastic.sh is absent from this source tree - skipping"; \
    else \
        if ! FC=gfortran bash ./verify_viscoplastic.sh > /tmp/vp_verify.log 2>&1; then \
            cat /tmp/vp_verify.log; \
            echo "viscoplastic verification could not run" >&2; \
            exit 1; \
        fi; \
        cat /tmp/vp_verify.log; \
        if grep -q 'FAIL' /tmp/vp_verify.log; then \
            echo "viscoplastic verification FAILED" >&2; \
            exit 1; \
        fi; \
        echo "viscoplastic verification passed"; \
    fi

# -----------------------------------------------------------------------------
# 6. Runtime environment
# -----------------------------------------------------------------------------
ENV PATH=/opt/sem3d/build/SEM3D:/opt/sem3d/build/MESH:/opt/sem3d/build/bin:${PATH}
ENV LD_LIBRARY_PATH=/opt/sem3d/build/lib:${HDF5_ROOT}/lib:${LD_LIBRARY_PATH}
# OpenMPI refuses to run as root unless told otherwise, and the container's
# default user is root.
ENV OMPI_ALLOW_RUN_AS_ROOT=1
ENV OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
# vader's single-copy path needs /dev/shm larger than the Docker default, so
# fall back to the copy-in/copy-out mechanism unless the caller raises it.
ENV OMPI_MCA_btl_vader_single_copy_mechanism=none
WORKDIR /workspace
CMD ["tail", "-f", "/dev/null"]
