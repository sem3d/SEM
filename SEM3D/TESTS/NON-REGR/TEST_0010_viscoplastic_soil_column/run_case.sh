#!/usr/bin/env bash
set -euo pipefail

if ! type module >/dev/null 2>&1; then
    for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash; do
        [[ -r "$init" ]] && source "$init" && break
    done
fi

if type module >/dev/null 2>&1; then
    module load /opt/nvidia/hpc_sdk/modulefiles/nvhpc/26.3
    module load hdf5/1.12.0-mpi-nvc-26.3
    module load fftw/3.3.10-mpi-nvc-26.3
fi

MESHER="${MESHER:-/home/kltpk89/Data/Filippo/build_sem3d/openmpi/MESH/mesher}"
SEM3D_EXE="${SEM3D_EXE:-/home/kltpk89/Data/Filippo/build_sem3d/openmpi/SEM3D/sem3d.exe}"
NP="${NP:-1}"
MPI_LAUNCHER="${MPI_LAUNCHER:-mpirun}"
MPI_NP_FLAG="${MPI_NP_FLAG:--np}"
MPI_EXTRA_ARGS="${MPI_EXTRA_ARGS:---mca coll ^hcoll}"

[[ -x "$MESHER" ]] || { echo "Mesher not found: $MESHER" >&2; exit 1; }
[[ -x "$SEM3D_EXE" ]] || { echo "SEM3D executable not found: $SEM3D_EXE" >&2; exit 1; }

# mesh.input selects one rank; set it to NP before launching a parallel run.
[[ "$NP" == 1 ]] || {
    echo "Regenerate mesh.input with $NP as its first line before a parallel run." >&2
    exit 2
}

"$MESHER" < mesh.input
exec "$MPI_LAUNCHER" $MPI_EXTRA_ARGS "$MPI_NP_FLAG" "$NP" "$SEM3D_EXE" input.spec
