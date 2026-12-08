#!/usr/bin/env bash
# Standalone material-point verification of the Perzyna viscoplastic update.
#
# Compiles COMMON/constants.F90, COMMON/invariants.f90 and
# SEM3D/SRC/Modules/Nonlinear.f90 outside the SEM build (the two `use`
# statements that pull in the mesh types are stripped: the nonlinear module
# does not actually reference them) and runs verify_viscoplastic.f90.
#
# Checks, on the parameters of this test case:
#   [1] the Mises flow direction has unit equivalent-strain norm, so that the
#       Perzyna kernel is a strain rate and eta is in seconds
#   [2] the velocity/delta-epsilon force kernel reproduces the
#       displacement-based one exactly in the elastic limit
#   [3] the forward-Euler stability bound of the overstress relaxation
#   [4] the analytic constant-strain-rate steady state for N = 1
#   [5] first-order time-step convergence of the implicit update
#   [6] the eta -> 0 rate-independent limit
#   [7] implicit vs explicit at the real SEM time step
#   [8] creep relaxation at frozen strain
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../../.." && pwd)"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

# Pick preprocessing / module-path flags for the compiler in use.  The SEM
# containers export FC=nvfortran, so do not assume gfortran.
FC="${FC:-gfortran}"
case "$($FC --version 2>&1 | head -1)" in
    *GNU*)        FFLAGS="-O2 -cpp -ffree-line-length-none -J$OUT -I$OUT" ;;
    *nvfortran*)  FFLAGS="-O2 -Mpreprocess -module $OUT -I$OUT" ;;
    *ifx*|*ifort*|*IFORT*|*Intel*)
                  FFLAGS="-O2 -fpp -module $OUT -I$OUT" ;;
    *)            echo "warning: unrecognised Fortran compiler '$FC', trying GNU flags" >&2
                  FFLAGS="-O2 -cpp -ffree-line-length-none -J$OUT -I$OUT" ;;
esac
echo "compiler : $($FC --version 2>&1 | head -1)"
echo "flags    : $FFLAGS"
sed -e 's/^ *use sdomain *$/    ! use sdomain/' \
    -e 's/^ *use deriv3d *$/    ! use deriv3d/' \
    "$ROOT/SEM3D/SRC/Modules/Nonlinear.f90" > "$OUT/Nonlinear.f90"
$FC -c $FFLAGS "$ROOT/COMMON/constants.F90"  -o "$OUT/constants.o"
$FC -c $FFLAGS "$ROOT/COMMON/invariants.f90" -o "$OUT/invariants.o"
$FC -c $FFLAGS "$OUT/Nonlinear.f90"          -o "$OUT/Nonlinear.o"
$FC    $FFLAGS "$HERE/verify_viscoplastic.f90" \
    "$OUT/Nonlinear.o" "$OUT/invariants.o" "$OUT/constants.o" -o "$OUT/verify"
"$OUT/verify"
