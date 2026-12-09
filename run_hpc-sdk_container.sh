#!/bin/bash

docker stop sem3d
docker rm sem3d

# Forces re-clone and rebuild of SEM3D only, HDF5 stays cached
# docker build --build-arg CACHE_BUST=2 -t sem3d -f sem3d_openacc.dockerfile .
docker build -t sem3d -f sem3d_openacc.dockerfile .

# Run interactively with GPU access
docker run --name sem3d -it --gpus all \
  --shm-size=512m \
  -e OMPI_MCA_btl_vader_single_copy_mechanism=none \
  -e OMPI_MCA_coll_hcoll_enable=0 \
  -e UCX_TLS=tcp \
  -v $(pwd)/workspace:/workspace \
  sem3d /bin/bash