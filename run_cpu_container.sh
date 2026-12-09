#!/bin/bash
# Build and enter the CPU (gfortran + OpenMPI + distribution HDF5) SEM3D image.
# The GPU counterpart is run_hpc-sdk_container.sh / sem3d_openacc.dockerfile.
set -euo pipefail

IMAGE="${IMAGE:-sem3d-cpu}"
NAME="${NAME:-sem3d-cpu}"
DOCKERFILE="${DOCKERFILE:-sem3d_cpu.dockerfile}"

cd "$(dirname "${BASH_SOURCE[0]}")"

docker rm -f "$NAME" >/dev/null 2>&1 || true

# BUILD_SOURCE=local (the dockerfile default) builds the working tree, so
# locally committed work needs no push.  Override to build a pushed branch:
#   BUILD_ARGS="--build-arg BUILD_SOURCE=git --build-arg SEM_BRANCH=main-next"
# Forces a re-clone/rebuild of SEM3D only, leaving the apt layers cached:
#   BUILD_ARGS="--build-arg CACHE_BUST=$(date +%s)"
docker build -t "$IMAGE" -f "$DOCKERFILE" ${BUILD_ARGS:-} .

mkdir -p workspace

# --shm-size lifts /dev/shm above the 64 MB Docker default, which OpenMPI's
# shared-memory transport needs for anything but the smallest runs.
docker run --name "$NAME" -it \
  --shm-size=512m \
  -e OMPI_MCA_coll_hcoll_enable=0 \
  -v "$(pwd)/workspace:/workspace" \
  "$IMAGE" /bin/bash
