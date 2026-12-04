#!/bin/bash
# Configure the solver-only (nogui) Windows build of the TRAFOLO Elmer fork,
# MSYS2 UCRT64 toolchain. This is the exact configuration of the solver bundle
# TRAFOLO distributes; it is published here so the distributed binaries can be
# rebuilt from this source (GPL-2 section 3).
#
# Usage (MSYS2 UCRT64 shell, from anywhere):
#   bash build_msys2.sh                        # configure
#   ninja -C "$ELMER_BUILD"                    # build
#   bash deploy_msys2.sh                       # install + runtime DLL closure
# Paths (env overrides; defaults are siblings of this checkout):
#   ELMER_SRC     this repo                    (default: directory of this script)
#   ELMER_BUILD   build dir, WIPED on each run (default: ../elmer-build-win)
#   ELMER_INSTALL install prefix               (default: ../elmer-install-win)
#   MUMPS_PREFIX  install prefix of mumps410/build_mumps410.sh (default: unset,
#                 no MUMPS); the distributed bundle sets it
#
# Toolchain (MSYS2 UCRT64):
#   pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gcc-fortran \
#     mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja \
#     mingw-w64-ucrt-x86_64-openblas mingw-w64-ucrt-x86_64-msmpi
#   with MUMPS also: mingw-w64-ucrt-x86_64-metis mingw-w64-ucrt-x86_64-scalapack
# plus the Microsoft MPI runtime ("C:\Program Files\Microsoft MPI").
#
# MUMPS: only the public-domain MUMPS 4.10.0 built by mumps410/build_mumps410.sh
#   (METIS 5.1 ordering linked statically, no PORD). MUMPS 5.x is CeCILL-C, whose
#   only declared compatibility is with CeCILL (its section 5.3.4), not the GPL:
#   never link it into a distributed build.
#
# WITH_UMFPACK=ON uses Elmer's VENDORED internal UMFPACK 4.4 (umfpack/ in this
# repo; LGPL-2.1-or-later, carries a user-documentation citation duty). It stays
# on with MUMPS: the "Circuit" preconditioner (VankaCreate.F90 CircuitPrec) uses
# UMFPACK unless a direct method is named, and switches to MUMPS only when
# UMFPACK is missing, which would change the iterative runs.
#
# BUNDLE_MSMPI_REDIST=ON stages redist/msmpisetup.exe (the Microsoft MPI
# redistributable installer) into the install tree. Requires the file
# msmpi_redist/msmpisetup.exe as a SIBLING of this checkout -- download
# MS-MPI 10.1.1 msmpisetup.exe from Microsoft and place it there. Drop the flag
# if you do not need the installer in the install tree.
set -e
SRC="${ELMER_SRC:-$(cd "$(dirname "$0")" && pwd)}"
BUILD="${ELMER_BUILD:-$SRC/../elmer-build-win}"
INSTALL="${ELMER_INSTALL:-$SRC/../elmer-install-win}"
PFX="${MSYSTEM_PREFIX:-/ucrt64}"
PW="$(cygpath -m "$PFX")"

# The build dir is wiped below: never a root, the checkout or one of its parents.
SRC_ABS="$(cd "$SRC" && pwd -P)"
mkdir -p "$BUILD"
BUILD_ABS="$(cd "$BUILD" && pwd -P)"
case "$BUILD_ABS" in /|/[a-zA-Z]) echo "ERROR: ELMER_BUILD=$BUILD is a root directory"; exit 1;; esac
case "$SRC_ABS/" in "$BUILD_ABS"/*) echo "ERROR: ELMER_BUILD=$BUILD contains the source checkout"; exit 1;; esac

# MUMPS: every library, the headers and the source record of one mumps410/build_mumps410.sh
# install, pinned so that FindMumps cannot mix in another installation.
MUMPS_SHA256=c76339bba516b96a3021af93d9a31b0fbf5a68cfcd02c9578d665ba8018e4b11
MUMPS_LIBS="dmumps zmumps smumps cmumps mumps_common pord"
if [ -n "${MUMPS_PREFIX:-}" ]; then
  M="$(cd "$MUMPS_PREFIX" 2>/dev/null && pwd -P)" || { echo "ERROR: MUMPS_PREFIX=$MUMPS_PREFIX does not exist"; exit 1; }
  for f in include/dmumps_c.h include/zmumps_c.h BUILD-INFO.txt $(printf 'lib/lib%s.a ' $MUMPS_LIBS); do
    [ -e "$M/$f" ] || { echo "ERROR: $M/$f missing: MUMPS_PREFIX must be an install of mumps410/build_mumps410.sh"; exit 1; }
  done
  grep -q "^tarball_sha256=$MUMPS_SHA256\$" "$M/BUILD-INFO.txt" || {
    echo "ERROR: $M was not built from the pinned MUMPS 4.10.0 archive"; exit 1; }
  MW="$(cygpath -m "$M")"
  MUMPS_FLAGS=(-DWITH_Mumps=ON "-DMumps_INCLUDE_DIR=$MW/include"
    "-DMUMPS_D_LIB=$MW/lib/libdmumps.a" "-DMUMPS_Z_LIB=$MW/lib/libzmumps.a"
    "-DMUMPS_S_LIB=$MW/lib/libsmumps.a" "-DMUMPS_C_LIB=$MW/lib/libcmumps.a"
    "-DMUMPS_COMMON_LIB=$MW/lib/libmumps_common.a" "-DMUMPS_PORD_LIB=$MW/lib/libpord.a"
    "-DMetis_LIBRARIES=$PW/lib/libmetis.a" "-DMetis_INCLUDE_DIR=$PW/include" "-DSCALAPACKROOT=$PW")
else
  MUMPS_FLAGS=(-DWITH_Mumps=OFF)
fi

# MS-MPI from its files, not through the MSYS2 mpicc/mpicxx/mpifort drivers: their rewrite in
# msmpi 10.1.1-25 (2026-10-20) no longer answers FindMPI, which then finds no MPI. These are the
# settings the old drivers gave: headers and mpi.mod in the prefix, libmsmpi, and for Fortran
# libmsmpifec, which holds the gfortran interface since msmpi 10.1.1-23 (see license_audit.sh).
# No guessing either: else a reconfigure (deploy_msys2.sh) adds the SDK headers of $MSMPI_INC.
MPI_FORTRAN_LIBS=msmpi
MPI_FLAGS=(-DMPI_SKIP_COMPILER_WRAPPER=ON -DMPI_SKIP_GUESSING=ON -DMPI_ASSUME_NO_BUILTIN_MPI=ON
  "-DMPI_C_HEADER_DIR=$PW/include" "-DMPI_CXX_HEADER_DIR=$PW/include"
  "-DMPI_Fortran_F77_HEADER_DIR=$PW/include" "-DMPI_Fortran_MODULE_DIR=$PW/include"
  -DMPI_C_LIB_NAMES=msmpi -DMPI_CXX_LIB_NAMES=msmpi "-DMPI_msmpi_LIBRARY=$PW/lib/libmsmpi.dll.a")
if [ -f "$PFX/lib/libmsmpifec.dll.a" ]; then
  MPI_FORTRAN_LIBS="msmpi;msmpifec"
  MPI_FLAGS+=("-DMPI_msmpifec_LIBRARY=$PW/lib/libmsmpifec.dll.a")
fi
MPI_FLAGS+=("-DMPI_Fortran_LIB_NAMES=$MPI_FORTRAN_LIBS")

rm -rf -- "$BUILD_ABS"
mkdir -p "$BUILD_ABS"
cd "$BUILD_ABS"

# OpenMP stays off (DEV-1596). TRAFOLO parallelizes with MPI ranks; threads would
# bring the races of some threaded assemblies (DEV-1595) and, on Windows, libgfortran
# setlocale crashes from formatted output on several threads. license_audit.sh fails
# if an Elmer binary imports libgomp-1.dll.
cmake -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$INSTALL" \
  -DBLA_VENDOR=OpenBLAS \
  -DWITH_OpenMP=OFF \
  -DWITH_LUA=ON \
  -DWITH_MPI=ON \
  "${MPI_FLAGS[@]}" \
  -DMPIEXEC_EXECUTABLE="/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" \
  -DBUNDLE_MSMPI_REDIST=ON \
  -DWITH_UMFPACK=ON \
  "${MUMPS_FLAGS[@]}" \
  -DWITH_Hypre=OFF \
  -DWITH_Zoltan=OFF \
  -DWITH_ELMERGUI=OFF \
  -DWITH_ElmerIce=OFF \
  -DCMAKE_C_FLAGS="-Wno-error=incompatible-pointer-types" \
  "$SRC_ABS" > configure.log 2>&1 || {
    tail -25 configure.log; echo "ERROR: configure failed, see $BUILD_ABS/configure.log"; exit 1; }

grep -E "MPI|BLAS|Mumps|Fortran compiler|Build type|install prefix|Configuring done|Generating done" configure.log | head -18

for lang in C CXX Fortran; do
  grep -q "Found MPI_$lang: $PW/lib/libmsmpi.dll.a" configure.log || {
    echo "ERROR: configure did not take MPI_$lang from $PW/lib/libmsmpi.dll.a"; exit 1; }
done
grep -q "MPI Fortran include dir: $PW/include\$" configure.log || {
  echo "ERROR: the MPI Fortran include dirs are not $PW/include alone"; exit 1; }
if [ "$MPI_FORTRAN_LIBS" != msmpi ]; then
  grep -q "MPI Fortran libraries: .*$PW/lib/libmsmpifec.dll.a" configure.log || {
    echo "ERROR: configure did not link Fortran MPI with $PW/lib/libmsmpifec.dll.a"; exit 1; }
fi

if [ -n "${MUMPS_PREFIX:-}" ]; then
  libs=$(grep -m1 "Mumps libraries:" configure.log) || { echo "ERROR: configure found no MUMPS"; exit 1; }
  for l in $MUMPS_LIBS; do
    case "$libs" in *"$MW/lib/lib$l.a"*) ;; *) echo "ERROR: configure did not pick lib$l.a from $MW"; exit 1;; esac
  done
  case "$libs" in *"$PW/lib/libmetis.a"*) ;; *) echo "ERROR: configure did not pick the static METIS"; exit 1;; esac
  # The list goes on with the METIS include directory, which is the toolchain's own: the pinned headers come first.
  incs=$(sed -n 's/^.*Mumps include: *//p' configure.log | head -1)
  [ "${incs%%;*}" = "$MW/include" ] || { echo "ERROR: configure did not put the MUMPS headers of $MW first"; exit 1; }
  grep -q "Checking if ParMetis library is needed by Mumps -- no" configure.log || {
    echo "ERROR: MUMPS would need ParMETIS"; exit 1; }
fi
