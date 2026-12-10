#!/bin/bash
# =============================================================================
# Build paralelnog OpenSeesPy (MP: Cray MPICH + Slingshot + MUMPS + METIS 5 +
# OpenMP + Cray LibSci Milan) za superračunalo Supek (Srce, HPE Cray EX2500,
# RHEL 8.10, 2x AMD EPYC 7763 znver3 / čvor, Slingshot 200 Gbps).
#
# Uporaba (iz korijena repozitorija OpenSees-Master na Supeku):
#   bash hpc/build_supek_mp.sh
#
# Opcionalne varijable okruženja:
#   DEPS_DIR         Mapa za METIS 5, Eigen 3, MUMPS (zadano: $HOME/opt/opensees-mp-deps)
#   VENV_DIR         Python venv za MP build         (zadano: $HOME/venvs/opensees-mp)
#   BUILD_DIR        CMake build mapa                (zadano: $REPO_ROOT/build-supek-mp)
#   JOBS             Broj paralelnih poslova         (zadano: 16)
#   REBUILD_DEPS=1   Ponovno izgradi METIS/Eigen/MUMPS
#   CLEAN_OPENSEES=1 Obriši BUILD_DIR prije CMake konfiguracije
#   USE_MKL=1        Koristi Intel oneAPI MKL (2023.1.0) BLAS/LAPACK/ScaLAPACK
#                    umjesto Cray LibSci (opcionalno za 1-čvorne OpenMP/MUMPS poslove)
#   ARCH_FLAGS       Prilagođene zastavice kompajlera (zadano: Zen 3 Milan)
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

DEPS_DIR="${DEPS_DIR:-$HOME/opt/opensees-mp-deps}"
VENV_DIR="${VENV_DIR:-$HOME/venvs/opensees-mp}"
BUILD_DIR="${BUILD_DIR:-$REPO_ROOT/build-supek-mp}"
JOBS="${JOBS:-16}"
REBUILD_DEPS="${REBUILD_DEPS:-0}"
CLEAN_OPENSEES="${CLEAN_OPENSEES:-0}"
USE_MKL="${USE_MKL:-0}"

# AMD EPYC 7763 (Zen 3 / Milan): IEEE-754 sigurne optimizacije (bez -ffast-math),
# s -fno-math-errno i -fno-stack-protector po uzoru na Xara CMakeLists.txt
ARCH_FLAGS="${ARCH_FLAGS:--O3 -march=znver3 -fno-math-errno -fno-stack-protector -fPIC}"

echo "======================================================================"
echo " OpenSeesPy-MP build za Supek (HPE Cray EX2500, AMD EPYC 7763 znver3)"
echo "  REPO_ROOT : ${REPO_ROOT}"
echo "  DEPS_DIR  : ${DEPS_DIR}"
echo "  BUILD_DIR : ${BUILD_DIR}"
echo "  VENV_DIR  : ${VENV_DIR}"
echo "  JOBS      : ${JOBS}"
echo "  USE_MKL   : ${USE_MKL}"
echo "  ARCH_FLAGS: ${ARCH_FLAGS}"
echo "======================================================================"

# -----------------------------------------------------------------------------
# 1. Učitavanje verificiranih HPE Cray modula na Supeku
# -----------------------------------------------------------------------------
set +u
if ! type module >/dev/null 2>&1; then
  source /etc/profile >/dev/null 2>&1 || true
  type module >/dev/null 2>&1 || source /usr/share/lmod/lmod/init/bash
fi
module purge
module load PrgEnv-gnu/8.5.0
module swap gcc-native/11.2 gcc-native/12.2
module load craype-x86-milan
module load cray-hdf5/1.14.3.5
module load cray-pals
module load libs/tcl/8.6.13-gnu
module load utils/python/3.12.2
if [[ "${USE_MKL}" == "1" ]]; then
  module load utils/intel-oneapi-mkl/2023.1.0
fi
set -u

export CRAYPE_LINK_TYPE=dynamic

# Eksplicitno odredi Cray omotače (gcc-native/12.2 inače zasjenjuje 'cc' u PATH-u)
CRAY_BIN="$(dirname "$(which CC)")"
CRAY_CC="${CRAY_BIN}/cc"
CRAY_CXX="${CRAY_BIN}/CC"
CRAY_FC="${CRAY_BIN}/ftn"

export CC="${CRAY_CC}"
export CXX="${CRAY_CXX}"
export FC="${CRAY_FC}"

if [[ "${USE_MKL}" == "1" ]]; then
  MKL_LIB_DIR="${MKLROOT}/lib/intel64"
  BLAS_LAPACK_LIBS="${MKL_LIB_DIR}/libmkl_gf_lp64.so;${MKL_LIB_DIR}/libmkl_gnu_thread.so;${MKL_LIB_DIR}/libmkl_core.so"
  SCALAPACK_LIBS="${MKL_LIB_DIR}/libmkl_scalapack_lp64.so;${MKL_LIB_DIR}/libmkl_blacs_intelmpi_lp64.so;${BLAS_LAPACK_LIBS}"
  LIBSCI_LIB="${BLAS_LAPACK_LIBS}"
  SCALAPACK_LIB="${SCALAPACK_LIBS}"
else
  LIBSCI_LIB="${CRAY_LIBSCI_PREFIX_DIR}/lib/libsci_gnu_mp.so"
  SCALAPACK_LIB="${CRAY_LIBSCI_PREFIX_DIR}/lib/libsci_gnu_mpi_mp.so"
fi

echo "--- Alati i biblioteke ---"
echo "CRAY_CC   : ${CRAY_CC}"
echo "CRAY_CXX  : ${CRAY_CXX}"
echo "CRAY_FC   : ${CRAY_FC}"
"${CRAY_CC}" --version | head -1
"${CRAY_FC}" --version | head -1
mpiexec --version 2>&1 | head -1 || true
cmake --version | head -1
python3 --version
echo "CRAY_MPICH_DIR        : ${CRAY_MPICH_DIR}"
echo "CRAY_LIBSCI_PREFIX_DIR: ${CRAY_LIBSCI_PREFIX_DIR}"
echo "CRAY_HDF5_PREFIX      : ${CRAY_HDF5_PREFIX}"
echo "TCL_ROOT              : ${TCL_ROOT}"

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
    -DCMAKE_C_COMPILER=gcc \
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
# 4. MUMPS 5.5.1 (OpenSees/mumps: Cray MPICH + OpenMP + METIS 5 + Cray LibSci)
# -----------------------------------------------------------------------------
MUMPS_PREFIX="${DEPS_DIR}/mumps"
MUMPS_BUILD="${DEPS_DIR}/src/mumps-build"
if [[ "${REBUILD_DEPS}" == "1" || ! -f "${MUMPS_PREFIX}/lib/libdmumps.a" || ! -f "${MUMPS_PREFIX}/include/dmumps_c.h" ]]; then
  echo ">>> [3/4] Izgradnja MUMPS 5.5.1 (Cray MPICH + OpenMP + METIS 5 + Cray LibSci) u ${MUMPS_PREFIX} ..."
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
    -DCMAKE_C_COMPILER="${CRAY_CC}" \
    -DCMAKE_CXX_COMPILER="${CRAY_CXX}" \
    -DCMAKE_Fortran_COMPILER="${CRAY_FC}" \
    -DCMAKE_C_FLAGS="${ARCH_FLAGS}" \
    -DCMAKE_Fortran_FLAGS="${ARCH_FLAGS} -fallow-argument-mismatch" \
    -DMETIS_ROOT="${METIS_PREFIX}" \
    -DLAPACK_LIBRARIES="${LIBSCI_LIB}" \
    -DSCALAPACK_LIBRARIES="${SCALAPACK_LIB};${LIBSCI_LIB}" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5
  cmake --build "${MUMPS_BUILD}" -j "${JOBS}"
  cmake --install "${MUMPS_BUILD}"
else
  echo ">>> [3/4] MUMPS 5.5.1 već postoji u ${MUMPS_PREFIX}"
fi

# -----------------------------------------------------------------------------
# 5. Python venv (~/venvs/opensees-mp) s mpi4py (Cray MPICH) + znanstveni paketi
# -----------------------------------------------------------------------------
if [[ ! -x "${VENV_DIR}/bin/python" ]]; then
  echo ">>> Kreiranje Python 3.12 venv-a u ${VENV_DIR} ..."
  python3 -m venv "${VENV_DIR}"
fi
PY_EXE="${VENV_DIR}/bin/python"
"${PY_EXE}" -m pip install --upgrade pip wheel setuptools
"${PY_EXE}" -m pip install numpy scipy h5py matplotlib
if ! "${PY_EXE}" -c "import mpi4py" >/dev/null 2>&1; then
  MPICC="${CRAY_CC}" CFLAGS="${ARCH_FLAGS}" "${PY_EXE}" -m pip install --no-binary=mpi4py mpi4py
fi

PY_INC="$("${PY_EXE}" -c 'import sysconfig; print(sysconfig.get_paths()["include"])')"
PY_LIB_DIR="/apps/utils/python/3.12.2/lib"
RPATH_DIRS="/opt/cray/pe/lib64:${CRAY_MPICH_DIR}/lib:${CRAY_LIBSCI_PREFIX_DIR}/lib:${CRAY_HDF5_PREFIX}/lib:/apps/libfabric/1.20.1/lib64:/opt/cray/pals/1.3.2/lib:${TCL_ROOT}/lib:/opt/rh/gcc-toolset-12/root/usr/lib64:${PY_LIB_DIR}"
if [[ "${USE_MKL}" == "1" ]]; then
  RPATH_DIRS="${MKL_LIB_DIR}:${RPATH_DIRS}"
fi

# -----------------------------------------------------------------------------
# 6. Konfiguracija i izgradnja paralelnog OpenSeesPy
# -----------------------------------------------------------------------------
echo ">>> [4/4] Izgradnja paralelnog OpenSeesPy (OPS_PARALLEL_PYTHON=ON, Cray MPICH) ..."
if [[ "${CLEAN_OPENSEES}" == "1" ]]; then
  rm -rf "${BUILD_DIR}"
fi

MUMPS_INC="${MUMPS_PREFIX}/include"
if [[ ! -f "${MUMPS_INC}/dmumps_c.h" ]]; then
  echo "GRESKA: dmumps_c.h nije pronadjen u ${MUMPS_INC}" >&2
  exit 1
fi
MUMPS_LIBS="${MUMPS_PREFIX}/lib/libdmumps.a;${MUMPS_PREFIX}/lib/libmumps_common.a;${MUMPS_PREFIX}/lib/libpord.a"

cmake -S "${REPO_ROOT}" -B "${BUILD_DIR}" \
  -DCMAKE_BUILD_TYPE=Release \
  -DOPS_PARALLEL_PYTHON=ON \
  -DCMAKE_C_COMPILER="${CRAY_CC}" \
  -DCMAKE_CXX_COMPILER="${CRAY_CXX}" \
  -DCMAKE_Fortran_COMPILER="${CRAY_FC}" \
  -DCMAKE_C_FLAGS="${ARCH_FLAGS}" \
  -DCMAKE_CXX_FLAGS="${ARCH_FLAGS}" \
  -DCMAKE_Fortran_FLAGS="${ARCH_FLAGS} -fallow-argument-mismatch" \
  -DCMAKE_PREFIX_PATH="${EIGEN_PREFIX};${METIS_PREFIX};${CRAY_HDF5_PREFIX};${TCL_ROOT}" \
  -DMETIS_DIR="${METIS_PREFIX}" \
  -DMUMPS_DIR="${MUMPS_PREFIX}" \
  -DMUMPS_INCLUDE_DIR="${MUMPS_INC}" \
  -DMUMPS_LIBRARIES="${MUMPS_LIBS}" \
  -DLAPACK_LIBRARIES="${LIBSCI_LIB}" \
  -DSCALAPACK_LIBRARIES="${SCALAPACK_LIB};${LIBSCI_LIB}" \
  -DPython_EXECUTABLE="${PY_EXE}" \
  -DPython3_EXECUTABLE="${PY_EXE}" \
  -DPython_INCLUDE_DIRS="${PY_INC}" \
  -DPython3_INCLUDE_DIRS="${PY_INC}" \
  -DPython_LIBRARIES="${PY_LIB_DIR}/libpython3.12.so" \
  -DPython_FOUND=TRUE \
  -DTCL_INCLUDE_PATH="${TCL_ROOT}/include" \
  -DTCL_LIBRARY="${TCL_ROOT}/lib/libtcl8.6.so" \
  -DTK_INCLUDE_PATH="${TCL_ROOT}/include" \
  -DTK_LIBRARY="${TCL_ROOT}/lib/libtcl8.6.so" \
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
export OPENSEESPY_VERSION="${OPS_VER}+supek.mp"
export OPENSEESPY_BUILD_DATE="$(date -u +%Y-%m-%d)"

"${PY_EXE}" -m pip install --force-reinstall --no-deps "${STAGE_PKG}/pkg"

echo ">>> Provjera povezanih biblioteka (ldd) i uvoza modula ..."
SO_PATH="$("${PY_EXE}" -c 'import openseespy.opensees as ops; print(ops.__file__)')"
echo "Instalirani modul: ${SO_PATH}"
ldd "${SO_PATH}" | grep -E "mpi|sci|hdf5|fabric|pals|gomp|not found" || true
"${PY_EXE}" -c "import mpi4py, openseespy.opensees as ops; print(f'IMPORT OK: mpi4py={mpi4py.__version__}, pid={ops.getPID()}/{ops.getNP()}')"

echo "======================================================================"
echo " GOTOVO! Paralelni OpenSeesPy-MP instaliran u: ${VENV_DIR}"
echo " Aktivacija:"
echo "   module purge"
echo "   module load PrgEnv-gnu/8.5.0 && module swap gcc-native/11.2 gcc-native/12.2"
echo "   module load craype-x86-milan cray-hdf5/1.14.3.5 cray-pals libs/tcl/8.6.13-gnu utils/python/3.12.2"
echo "   source ${VENV_DIR}/bin/activate"
echo "======================================================================"
