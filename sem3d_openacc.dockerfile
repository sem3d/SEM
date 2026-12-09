FROM nvcr.io/nvidia/nvhpc:25.9-devel-cuda_multi-rockylinux9

# =============================================================================
# SEM3D - GPU build (NVHPC + OpenACC)
# Base:      NVHPC 25.9 + CUDA multi-arch, Rocky Linux 9
# Compilers: nvfortran / nvc / nvc++ (NVIDIA HPC SDK)
# MPI:       NVHPC bundled OpenMPI (built against nvfortran)
# HDF5:      1.12.2 built from source, parallel + Fortran bindings
#
# The CPU counterpart is sem3d_cpu.dockerfile (gfortran + OpenMPI, no
# OpenACC), which is the portable reference build.  Both images are kept on
# both branches and are byte-identical between them, so a diff of the two
# branches never shows container plumbing.
#
# BUILD_SOURCE=local (the default) builds whichever tree this file sits in.
# SEM_BRANCH below only applies to BUILD_SOURCE=git, and names the branch
# that carries the OpenACC work.
# =============================================================================

# -----------------------------------------------------------------------------
# 1. System tools (no system HDF5 - built from source below)
# -----------------------------------------------------------------------------
RUN dnf install -y \
    cmake git make wget which zlib-devel python3 \
    && dnf clean all

# -----------------------------------------------------------------------------
# 2. NVHPC compiler and MPI paths
# -----------------------------------------------------------------------------
ENV NVHPC_VERSION=25.9
ENV NVHPC_ROOT=/opt/nvidia/hpc_sdk/Linux_x86_64/${NVHPC_VERSION}
ENV NVHPC_COMPILERS=${NVHPC_ROOT}/compilers
ENV NVHPC_MPI=${NVHPC_ROOT}/comm_libs/mpi

ENV CC=${NVHPC_COMPILERS}/bin/nvc
ENV CXX=${NVHPC_COMPILERS}/bin/nvc++
ENV FC=${NVHPC_COMPILERS}/bin/nvfortran
ENV F77=${NVHPC_COMPILERS}/bin/nvfortran

ENV MPICC=${NVHPC_MPI}/bin/mpicc
ENV MPICXX=${NVHPC_MPI}/bin/mpicxx
ENV MPIFC=${NVHPC_MPI}/bin/mpifort
ENV MPI_HOME=${NVHPC_MPI}

ENV PATH=${NVHPC_MPI}/bin:${NVHPC_COMPILERS}/bin:${PATH}
ENV LD_LIBRARY_PATH=${NVHPC_MPI}/lib:${NVHPC_COMPILERS}/lib:${LD_LIBRARY_PATH}

# -----------------------------------------------------------------------------
# 3. Parallel HDF5 1.12.1 — MPI-parallel + Fortran, built with NVHPC mpicc
# -----------------------------------------------------------------------------
ENV HDF5_VERSION=1.12.1
ENV HDF5_INSTALL=/opt/hdf5-parallel

WORKDIR /tmp
RUN wget -q \
    https://support.hdfgroup.org/ftp/HDF5/releases/hdf5-1.12/hdf5-${HDF5_VERSION}/src/hdf5-${HDF5_VERSION}.tar.gz && \
    tar xf hdf5-${HDF5_VERSION}.tar.gz && \
    cd hdf5-${HDF5_VERSION} && \
    CC=${MPICC} FC=${MPIFC} CXX=${MPICXX} \
    FCFLAGS="-fPIC" CFLAGS="-fPIC" CXXFLAGS="-fPIC" \
    ./configure \
    --prefix=${HDF5_INSTALL} \
    --enable-parallel \
    --enable-fortran \
    --enable-shared \
    --disable-static \
    --with-zlib \
    && make -j"$(nproc)" \
    && make install \
    && rm -rf /tmp/hdf5-${HDF5_VERSION}*

ENV HDF5_ROOT=${HDF5_INSTALL}
ENV HDF5_DIR=${HDF5_INSTALL}
ENV PATH=${HDF5_INSTALL}/bin:${PATH}
ENV LD_LIBRARY_PATH=${HDF5_INSTALL}/lib:${LD_LIBRARY_PATH}

# -----------------------------------------------------------------------------
# 4. SEM3D sources - local working tree or a pushed branch
# -----------------------------------------------------------------------------
# BUILD_SOURCE=local (the default) builds the tree this dockerfile sits in, so
# work that is committed locally needs no push to be testable in the image.
# BUILD_SOURCE=git clones from GitHub instead, for a reproducible build of a
# branch or commit that has been pushed.
#
#   docker build -t sem3d -f sem3d_openacc.dockerfile .
#   docker build -t sem3d -f sem3d_openacc.dockerfile \
#       --build-arg BUILD_SOURCE=git --build-arg SEM_BRANCH=openacc-stable .
#   docker build -t sem3d -f sem3d_openacc.dockerfile \
#       --build-arg BUILD_SOURCE=git --build-arg SEM_REF=<sha> .
#
# ARG CACHE_BUST=1
ARG BUILD_SOURCE=local
ARG SEM_BRANCH=openacc-stable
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

WORKDIR /opt/sem3d
RUN mkdir -p build && cd build && \
    cmake .. \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER=${CC} \
    -DCMAKE_CXX_COMPILER=${CXX} \
    -DCMAKE_Fortran_COMPILER=${FC} \
    -DHDF5_ROOT=${HDF5_INSTALL} \
    # -DCMAKE_Fortran_FLAGS='-tp zen2 -acc -gpu=cc80,O2,lineinfo -Minfo=accel' \
    -DOPT_VEC=32 \
    -DOPT_MAX_GLL=5 \
    -DOPT_MAX_GLL_OPT=5 \
    -DOPT_MIN_GLL_OPT=5 \
    -DOPT_MPI=ON \
    -DOPT_OPENACC=ON \
    && make -j"$(nproc)" 2>&1 | tee /tmp/sem3d_build.log | tail -100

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
# gfortran is used rather than nvfortran because this step validates the
# integration scheme, not the production compiler; the script auto-detects the
# compiler, so `FC=$FC ./verify_viscoplastic.sh` runs it under nvfortran too.
# Set --build-arg RUN_VP_VERIFY=0 to skip it.
RUN dnf install -y gcc-gfortran && dnf clean all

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
ENV PATH=/opt/sem3d/build/bin:${PATH}
ENV LD_LIBRARY_PATH=/opt/sem3d/build/lib:${HDF5_INSTALL}/lib:${NVHPC_MPI}/lib:${NVHPC_COMPILERS}/lib:${LD_LIBRARY_PATH}
ENV OMPI_ALLOW_RUN_AS_ROOT=1
ENV OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
WORKDIR /workspace
CMD ["tail", "-f", "/dev/null"]