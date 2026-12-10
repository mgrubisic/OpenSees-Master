#!/bin/bash
# =============================================================================
# Build paralelnog OpenSeesPy (MP: MPI + MUMPS + METIS 5 + OpenMP + Zen OpenBLAS)
# za HPC klaster Padobran (Srce, Rocky Linux 8.10, AMD EPYC 7713 znver3).
#
# Uporaba (iz korijena repozitorija OpenSees-Master na Padobranu):
#   bash hpc/build_padobran_mp.sh
#
# Opcionalne varijable okruženja:
#   DEPS_DIR        Mapa za METIS 5, Eigen 3, MUMPS (zadano: $HOME/opt/opensees-mp-deps)
#   VENV_DIR        Python venv za MP build         (zadano: $HOME/venvs/opensees-mp)
#   BUILD_DIR       CMake build mapa                (zadano: $REPO_ROOT/build-padobran-mp)
#   JOBS            Broj paralelnih poslova         (zadano: 8)
#   REBUILD_DEPS=1  Ponovno izgradi METIS/Eigen/MUMPS
#   CLEAN_OPENSEES=1 Obriši BUILD_DIR prije CMake konfiguracije
#   USE_MKL=1       Koristi Intel oneAPI MKL (2023.2.0) BLAS/LAPACK/ScaLAPACK
#                   umjesto OpenBLAS + ScaLAPACK (opcionalno za 1-čvorne MUMPS poslove)
#   ARCH_FLAGS      Prilagođene zastavice kompajlera (zadano: Zen 3 Milan)
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

DEPS_DIR="${DEPS_DIR:-$HOME/opt/opensees-mp-deps}"
VENV_DIR="${VENV_DIR:-$HOME/venvs/opensees-mp}"
BUILD_DIR="${BUILD_DIR:-$REPO_ROOT/build-padobran-mp}"
JOBS="${JOBS:-8}"
REBUILD_DEPS="${REBUILD_DEPS:-0}"
CLEAN_OPENSEES="${CLEAN_OPENSEES:-0}"
USE_MKL="${USE_MKL:-0}"

# AMD EPYC 7713 (Zen 3 / Milan): IEEE-754 sigurne optimizacije (bez -ffast-math),
# s -fno-math-errno i -fno-stack-protector po uzoru na Xara CMakeLists.txt
ARCH_FLAGS="${ARCH_FLAGS:--O3 -march=znver3 -fno-math-errno -fno-stack-protector -fPIC}"

echo "======================================================================"
echo " OpenSeesPy-MP build za Padobran (AMD EPYC 7713 znver3)"
echo "  REPO_ROOT : ${REPO_ROOT}"
echo "  DEPS_DIR  : ${DEPS_DIR}"
echo "  BUILD_DIR : ${BUILD_DIR}"
echo "  VENV_DIR  : ${VENV_DIR}"
echo "  JOBS      : ${JOBS}"
echo "  USE_MKL   : ${USE_MKL}"
echo "  ARCH_FLAGS: ${ARCH_FLAGS}"
echo "======================================================================"

# -----------------------------------------------------------------------------
# 1. Učitavanje verificiranih modula na Padobranu
# -----------------------------------------------------------------------------
set +u
if ! type module >/dev/null 2>&1; then
  source /etc/profile >/dev/null 2>&1 || true
  type module >/dev/null 2>&1 || source /usr/share/lmod/lmod/init/bash
fi
module purge
module load utils/gcc/12
module load mpi/openmpi-x86_64
module load libs/openblas/0.3.21
module load libs/scalapack/2.1.0
module load libs/hdf5/1.14.6
module load utils/python/3.12.2
if [[ "${USE_MKL}" == "1" ]]; then
  module load utils/intel-oneapi-mkl/2023.2.0
fi
set -u

if [[ "${USE_MKL}" == "1" ]]; then
  MKL_LIB_DIR="${MKLROOT}/lib/intel64"
  LAPACK_LIBS="${MKL_LIB_DIR}/libmkl_gf_lp64.so;${MKL_LIB_DIR}/libmkl_gnu_thread.so;${MKL_LIB_DIR}/libmkl_core.so"
  SCALAPACK_LIBS="${MKL_LIB_DIR}/libmkl_scalapack_lp64.so;${MKL_LIB_DIR}/libmkl_blacs_openmpi_lp64.so;${LAPACK_LIBS}"
else
  LAPACK_LIBS="/apps/libs/openblas/0.3.21/lib/libopenblas.so"
  SCALAPACK_LIBS="/apps/libs/scalapack/2.1.0/lib/libscalapack.so"
fi

export CC=gcc
export CXX=g++
export FC=gfortran

echo "--- Alati ---"
gcc --version | head -1
gfortran --version | head -1
mpirun --version | head -1
cmake --version | head -1
python3 --version

mkdir -p "${DEPS_DIR}/src"

# -----------------------------------------------------------------------------
# 2. Eigen 3.4.0 (samo zaglavlja)
# -----------------------------------------------------------------------------
EIGEN_PREFIX="${DEPS_DIR}/eigen"
if [[ "${REBUILD_DEPS}" == "1" || ! -f "${EIGEN_PREFIX}/share/eigen3/cmake/Eigen3Config.cmake" ]]; then
  echo ">>> [1/4] Instalacija Eigen 3.4.0 u ${EIGEN_PREFIX} ..."
  rm -rf "${DEPS_DIR}/src/eigen-3.4.0" "${EIGEN_PREFIX}"
  curl -fL --retry 3 -o "${DEPS_DIR}/src/eigen-3.4.0.tar.gz" \
    "https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz"
  tar -xzf "${DEPS_DIR}/src/eigen-3.4.0.tar.gz" -C "${DEPS_DIR}/src"
  cmake -S "${DEPS_DIR}/src/eigen-3.4.0" -B "${DEPS_DIR}/src/eigen-build" \
    -DCMAKE_INSTALL_PREFIX="${EIGEN_PREFIX}" \
    -DBUILD_TESTING=OFF \
    -DEIGEN_BUILD_DOC=OFF
  cmake --install "${DEPS_DIR}/src/eigen-build"
  rm -rf "${DEPS_DIR}/src/eigen-build"
else
  echo ">>> [1/4] Eigen 3.4.0 već postoji u ${EIGEN_PREFIX}"
fi

# -----------------------------------------------------------------------------
# 3. METIS 5.1.0 (32-bitni idx_t, -fPIC -O3 -march=znver3)
# -----------------------------------------------------------------------------
METIS_PREFIX="${DEPS_DIR}/metis"
if [[ "${REBUILD_DEPS}" == "1" || ! -f "${METIS_PREFIX}/lib/libmetis.a" || ! -f "${METIS_PREFIX}/include/metis.h" ]]; then
  echo ">>> [2/4] Izgradnja METIS 5.1.0 (32-bit idx_t) u ${METIS_PREFIX} ..."
  rm -rf "${DEPS_DIR}/src/metis-5.1.0" "${DEPS_DIR}/src/metis-build" "${METIS_PREFIX}"
  METIS_TGZ="${DEPS_DIR}/src/metis-5.1.0.tar.gz"
  if [[ ! -s "${METIS_TGZ}" ]]; then
    curl -fL --retry 3 -o "${METIS_TGZ}" \
      "https://github.com/mfem/tpls/raw/gh-pages/metis-5.1.0.tar.gz" \
    || curl -fL --retry 3 -o "${METIS_TGZ}" \
      "https://bitbucket.org/petsc/pkg-metis/get/v5.1.0-p11.tar.gz"
  fi
  mkdir -p "${DEPS_DIR}/src/metis-5.1.0"
  tar -xzf "${METIS_TGZ}" -C "${DEPS_DIR}/src/metis-5.1.0" --strip-components=1

  # Provjera da je IDXTYPEWIDTH 32 (nužno za MPI_INT u OpenSeesMiscCommands.cpp)
  sed -i 's/#define IDXTYPEWIDTH 64/#define IDXTYPEWIDTH 32/' "${DEPS_DIR}/src/metis-5.1.0/include/metis.h"

  cmake -S "${DEPS_DIR}/src/metis-5.1.0" -B "${DEPS_DIR}/src/metis-build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${METIS_PREFIX}" \
    -DGKLIB_PATH="${DEPS_DIR}/src/metis-5.1.0/GKlib" \
    -DSHARED=OFF \
    -DCMAKE_C_FLAGS="${ARCH_FLAGS}" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5
  cmake --build "${DEPS_DIR}/src/metis-build" -j "${JOBS}"
  cmake --install "${DEPS_DIR}/src/metis-build"
  rm -rf "${DEPS_DIR}/src/metis-build"
else
  echo ">>> [2/4] METIS 5.1.0 već postoji u ${METIS_PREFIX}"
fi

# -----------------------------------------------------------------------------
# 4. MUMPS 5.5.1 (OpenSees/mumps: MPI + OpenMP + METIS 5 + ScaLAPACK + OpenBLAS)
# -----------------------------------------------------------------------------
MUMPS_PREFIX="${DEPS_DIR}/mumps"
MUMPS_BUILD="${DEPS_DIR}/src/mumps-build"
if [[ "${REBUILD_DEPS}" == "1" || ! -f "${MUMPS_PREFIX}/lib/libdmumps.a" || ! -f "${MUMPS_PREFIX}/include/dmumps_c.h" ]]; then
  echo ">>> [3/4] Izgradnja MUMPS 5.5.1 (MPI + OpenMP + METIS 5 + ScaLAPACK) u ${MUMPS_PREFIX} ..."
  rm -rf "${DEPS_DIR}/src/mumps" "${MUMPS_BUILD}" "${MUMPS_PREFIX}"
  git clone --depth 1 https://github.com/OpenSees/mumps.git "${DEPS_DIR}/src/mumps"

  # Omogući samostalnu -Dmetis=ON opciju u OpenSees/mumps (bez potrebe za Scotch-em)
  python3 - "${DEPS_DIR}/src/mumps/CMakeLists.txt" "${DEPS_DIR}/src/mumps/src/CMakeLists.txt" <<'PYEOF'
import sys, pathlib
p = pathlib.Path(sys.argv[1])
txt = p.read_text()
old = """if(scotch)
  find_package(Scotch COMPONENTS ESMUMPS REQUIRED)
  list(APPEND ORDERING_FLAGS -Dscotch)
  list(APPEND ORDERING_LIBS Scotch::Scotch)
  # Scotch and METIS go together
  find_package(METIS REQUIRED)
  list(APPEND ORDERING_FLAGS -Dmetis)
  list(APPEND ORDERING_LIBS METIS::METIS)
endif()"""
new = old + """
if(metis AND NOT scotch)
  find_package(METIS REQUIRED)
  list(APPEND ORDERING_FLAGS -Dmetis)
  list(APPEND ORDERING_LIBS METIS::METIS)
endif()"""
assert old in txt, "Unexpected OpenSees/mumps CMakeLists.txt layout"
p.write_text(txt.replace(old, new, 1))

psrc = pathlib.Path(sys.argv[2])
stxt = psrc.read_text()
old_s = '"$<$<AND:$<BOOL:${scotch}>,$<VERSION_GREATER_EQUAL:${MUMPS_UPSTREAM_VERSION},5.1>>:mumps_scotch.c;mumps_scotch64.c;mumps_scotch_int.c;mumps_metis.c;mumps_metis64.c;mumps_metis_int.c>"'
new_s = (
    old_s + '\n'
    '"$<$<AND:$<BOOL:${metis}>,$<NOT:$<BOOL:${scotch}>>,$<VERSION_GREATER_EQUAL:${MUMPS_UPSTREAM_VERSION},5.1>>:mumps_metis.c;mumps_metis64.c;mumps_metis_int.c>"'
)
assert old_s in stxt, "Unexpected OpenSees/mumps src/CMakeLists.txt layout"
psrc.write_text(stxt.replace(old_s, new_s, 1))
PYEOF

  cmake -S "${DEPS_DIR}/src/mumps" -B "${MUMPS_BUILD}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${MUMPS_PREFIX}" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DBUILD_SHARED_LIBS=OFF \
    -DBUILD_TESTING=OFF \
    -Darith=d \
    -Dparallel=ON \
    -Dopenmp=ON \
    -Dmetis=ON \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DCMAKE_C_COMPILER=gcc \
    -DCMAKE_CXX_COMPILER=g++ \
    -DCMAKE_Fortran_COMPILER=gfortran \
    -DCMAKE_C_FLAGS="${ARCH_FLAGS}" \
    -DCMAKE_Fortran_FLAGS="${ARCH_FLAGS} -fallow-argument-mismatch" \
    -DMETIS_ROOT="${METIS_PREFIX}" \
    -DSCALAPACK_ROOT="/apps/libs/scalapack/2.1.0" \
    -DLAPACK_ROOT="/apps/libs/openblas/0.3.21" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5
  cmake --build "${MUMPS_BUILD}" -j "${JOBS}"
  cmake --install "${MUMPS_BUILD}"
else
  echo ">>> [3/4] MUMPS 5.5.1 već postoji u ${MUMPS_PREFIX}"
fi

# -----------------------------------------------------------------------------
# 5. Python venv (~/venvs/opensees-mp) s mpi4py + znanstvenim paketima
# -----------------------------------------------------------------------------
if [[ ! -x "${VENV_DIR}/bin/python" ]]; then
  echo ">>> Kreiranje Python 3.12 venv-a u ${VENV_DIR} ..."
  python3 -m venv "${VENV_DIR}"
fi
PY_EXE="${VENV_DIR}/bin/python"
"${PY_EXE}" -m pip install --upgrade pip wheel setuptools
"${PY_EXE}" -m pip install numpy scipy h5py matplotlib
# mpi4py kompiliran protiv Padobran OpenMPI 4.1.1 (ako već nije instaliran)
if ! "${PY_EXE}" -c "import mpi4py" >/dev/null 2>&1; then
  MPICC=/usr/lib64/openmpi/bin/mpicc "${PY_EXE}" -m pip install --no-binary=mpi4py mpi4py
fi

PY_INC="$("${PY_EXE}" -c 'import sysconfig; print(sysconfig.get_paths()["include"])')"
PY_LIB_DIR="/apps/utils/python/3.12.2/lib"
RPATH_DIRS="/usr/lib64/openmpi/lib:/apps/libs/openblas/0.3.21/lib:/apps/libs/scalapack/2.1.0/lib:/apps/libs/hdf5/1.14.6/lib:/opt/rh/gcc-toolset-12/root/usr/lib64:${PY_LIB_DIR}"
if [[ "${USE_MKL}" == "1" ]]; then
  RPATH_DIRS="${MKL_LIB_DIR}:${RPATH_DIRS}"
fi

# -----------------------------------------------------------------------------
# 6. Konfiguracija i izgradnja paralelnog OpenSeesPy
# -----------------------------------------------------------------------------
echo ">>> [4/4] Izgradnja paralelnog OpenSeesPy (OPS_PARALLEL_PYTHON=ON) ..."
if [[ "${CLEAN_OPENSEES}" == "1" ]]; then
  rm -rf "${BUILD_DIR}"
fi

# Pronađi MUMPS zaglavlja i statičke biblioteke
MUMPS_INC="${MUMPS_PREFIX}/include"
if [[ ! -f "${MUMPS_INC}/dmumps_c.h" ]]; then
  echo "GRESKA: dmumps_c.h nije pronadjen u ${MUMPS_INC}" >&2
  exit 1
fi
MUMPS_LIBS="${MUMPS_PREFIX}/lib/libdmumps.a;${MUMPS_PREFIX}/lib/libmumps_common.a;${MUMPS_PREFIX}/lib/libpord.a"

cmake -S "${REPO_ROOT}" -B "${BUILD_DIR}" \
  -DCMAKE_BUILD_TYPE=Release \
  -DOPS_PARALLEL_PYTHON=ON \
  -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_Fortran_COMPILER=gfortran \
  -DCMAKE_C_FLAGS="${ARCH_FLAGS}" \
  -DCMAKE_CXX_FLAGS="${ARCH_FLAGS}" \
  -DCMAKE_Fortran_FLAGS="${ARCH_FLAGS} -fallow-argument-mismatch" \
  -DCMAKE_PREFIX_PATH="${EIGEN_PREFIX};${METIS_PREFIX};/apps/libs/hdf5/1.14.6;/apps/libs/openblas/0.3.21;/apps/libs/scalapack/2.1.0" \
  -DMETIS_DIR="${METIS_PREFIX}" \
  -DMUMPS_DIR="${MUMPS_PREFIX}" \
  -DMUMPS_INCLUDE_DIR="${MUMPS_INC}" \
  -DMUMPS_LIBRARIES="${MUMPS_LIBS}" \
  -DLAPACK_LIBRARIES="${LAPACK_LIBS}" \
  -DSCALAPACK_LIBRARIES="${SCALAPACK_LIBS}" \
  -DPython_EXECUTABLE="${PY_EXE}" \
  -DPython3_EXECUTABLE="${PY_EXE}" \
  -DPython_INCLUDE_DIRS="${PY_INC}" \
  -DPython3_INCLUDE_DIRS="${PY_INC}" \
  -DPython_LIBRARIES="${PY_LIB_DIR}/libpython3.12.so" \
  -DPython_FOUND=TRUE \
  -DCMAKE_BUILD_RPATH="${RPATH_DIRS}" \
  -DCMAKE_INSTALL_RPATH="${RPATH_DIRS}" \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5

cmake --build "${BUILD_DIR}" --target OpenSeesPy -j "${JOBS}"

if [[ ! -f "${BUILD_DIR}/OpenSeesPy.so" ]]; then
  echo "GRESKA: ${BUILD_DIR}/OpenSeesPy.so nije stvoren!" >&2
  exit 1
fi

# -----------------------------------------------------------------------------
# 7. Lokalno pakiranje i instalacija u venv (BEZ auditwheel-a zbog MPI-ja!)
# -----------------------------------------------------------------------------
echo ">>> Instalacija paralelnog opensees.so u ${VENV_DIR} ..."
STAGE_PKG="$(mktemp -d)"
trap 'rm -rf "${STAGE_PKG}"' EXIT
cp -r "${REPO_ROOT}/pkg" "${STAGE_PKG}/pkg"
cp "${BUILD_DIR}/OpenSeesPy.so" "${STAGE_PKG}/pkg/openseespy/opensees.so"
cp "${REPO_ROOT}/COPYRIGHT" "${STAGE_PKG}/pkg/"

OPS_VER="$(grep -oE '#define[[:space:]]+OPS_VERSION[[:space:]]+"[^"]+"' "${REPO_ROOT}/SRC/OPS_Globals.h" | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' || echo '0.0.0')"
export OPENSEESPY_VERSION="${OPS_VER}+padobran.mp"
export OPENSEESPY_BUILD_DATE="$(date -u +%Y-%m-%d)"

"${PY_EXE}" -m pip install --force-reinstall --no-deps "${STAGE_PKG}/pkg"

echo ">>> Brza provjera povezanih biblioteka (ldd) i 2-rank MPI uvoza ..."
SO_PATH="$("${PY_EXE}" -c 'import openseespy.opensees as ops; print(ops.__file__)')"
echo "Instalirani modul: ${SO_PATH}"
ldd "${SO_PATH}" | grep -E "mpi|openblas|scalapack|hdf5|gomp|not found" || true

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mpirun -np 2 "${PY_EXE}" -c \
  "import openseespy.opensees as ops; print(f'MPI OK: pid={ops.getPID()}/{ops.getNP()}')"

echo "======================================================================"
echo " GOTOVO! Paralelni OpenSeesPy instaliran u: ${VENV_DIR}"
echo " Aktivacija: module load utils/gcc/12 mpi/openmpi-x86_64 libs/openblas/0.3.21 libs/scalapack/2.1.0 libs/hdf5/1.14.6 utils/python/3.12.2"
echo "             source ${VENV_DIR}/bin/activate"
echo "======================================================================"
