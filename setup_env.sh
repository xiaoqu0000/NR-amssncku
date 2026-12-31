#!/usr/bin/env bash
# Preflight checker for AMSS-NCKU. Verifies the build/run prerequisites and
# prints the exact install commands for whatever is missing.
# Read-only: this script never installs anything itself.
# For automatic installation run ./install_env.sh (supports --dry-run).

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

if [[ -f config.env ]]; then
    # shellcheck disable=SC1091
    source config.env
fi
COMPILER="${COMPILER:-auto}"

# Auto-detect the toolchain when COMPILER is 'auto': prefer Intel oneAPI +
# Intel MPI when the wrappers are on PATH, otherwise fall back to GCC + OpenMPI.
if [[ "$COMPILER" == "auto" ]]; then
    if command -v mpiicpx >/dev/null 2>&1 && command -v mpiifx >/dev/null 2>&1; then
        COMPILER=intel
    else
        COMPILER=gnu
    fi
fi

missing_apt=()
missing_pip=()
fatal=0
warnings=0

# NVIDIA apt repository tag for this OS release (e.g. ubuntu2204)
UBUNTU_TAG="ubuntu2204"
if [[ -r /etc/os-release ]]; then
    . /etc/os-release
    if [[ "${ID:-}" == "ubuntu" && -n "${VERSION_ID:-}" ]]; then
        UBUNTU_TAG="ubuntu${VERSION_ID//./}"
    fi
fi

check_cmd() {
    local cmd="$1" apt_pkg="$2" hint="${3:-}"
    if command -v "$cmd" >/dev/null 2>&1; then
        printf "  [ok]   %-16s -> %s\n" "$cmd" "$(command -v "$cmd")"
    else
        printf "  [MISS] %-16s (install: %s)%s\n" \
            "$cmd" "$apt_pkg" "${hint:+  $hint}"
        missing_apt+=("$apt_pkg")
        fatal=1
    fi
}

check_python_module() {
    local mod="$1" pip_pkg="${2:-$1}" optional="${3:-no}"
    if python3 -c "import $mod" 2>/dev/null; then
        printf "  [ok]   python:%-9s\n" "$mod"
    elif [[ "$optional" == "yes" ]]; then
        printf "  [opt]  python:%-9s missing (install: pip install %s)\n" "$mod" "$pip_pkg"
        missing_pip+=("$pip_pkg")
        warnings=1
    else
        printf "  [MISS] python:%-9s (install: pip install %s)\n" "$mod" "$pip_pkg"
        missing_pip+=("$pip_pkg")
        fatal=1
    fi
}

# 读取输入文件中的字符串设置 | read a string setting from the input file
input_setting() {
    local name="$1"
    [[ -f AMSS_NCKU_Input.py ]] || { echo ""; return; }
    sed -n "s/^[[:space:]]*${name}[[:space:]]*=[[:space:]]*[\"']\([^\"']*\)[\"'].*/\1/p" \
        AMSS_NCKU_Input.py | head -1
}

# 与项目构建脚本一致的 nvcc 检索 | nvcc detection matching the build scripts:
# CUDA_HOME/CUDA_PATH -> /usr/local/cuda -> /usr/local/cuda-* (newest first) -> PATH
find_nvcc() {
    local cand=() p
    [[ -n "${CUDA_HOME:-}" ]] && cand+=("$CUDA_HOME/bin/nvcc")
    [[ -n "${CUDA_PATH:-}" ]] && cand+=("$CUDA_PATH/bin/nvcc")
    cand+=("/usr/local/cuda/bin/nvcc")
    while IFS= read -r p; do
        [[ -n "$p" ]] && cand+=("$p")
    done < <(ls -d /usr/local/cuda-*/bin/nvcc 2>/dev/null | sort -Vr)
    p="$(command -v nvcc 2>/dev/null)"
    [[ -n "$p" ]] && cand+=("$p")
    for p in "${cand[@]}"; do
        [[ -x "$p" ]] && { echo "$p"; return 0; }
    done
    return 1
}

nvcc_version() {
    "$1" --version 2>/dev/null | sed -n 's/.*release \([0-9][0-9]*\.[0-9][0-9]*\).*/\1/p' | head -1
}

gcc_major() {
    local v
    v=$(gcc -dumpversion 2>/dev/null)
    echo "${v%%.*}"
}

GPU_CALC=$(input_setting GPU_Calculation)
BUILD_SYSTEM=$(input_setting Build_System)

echo "AMSS-NCKU environment preflight"
echo "==============================="
echo "Configured COMPILER=$COMPILER"
if [[ -n "$GPU_CALC" ]]; then
    echo "Input file: GPU_Calculation=$GPU_CALC  Build_System=${BUILD_SYSTEM:-auto}"
else
    echo "Input file: AMSS_NCKU_Input.py not found (CUDA checks are advisory)"
fi
echo
echo "Build tools:"
check_cmd make           build-essential
check_cmd python3        python3
if command -v cmake >/dev/null 2>&1; then
    cmake_ver=$(cmake --version 2>/dev/null | head -1 | sed 's/.*version //')
    cmake_major=${cmake_ver%%.*}
    cmake_minor=$(echo "$cmake_ver" | cut -d. -f2)
    if [[ "$cmake_major" =~ ^[0-9]+$ ]] && (( cmake_major > 3 || (cmake_major == 3 && cmake_minor >= 18) )); then
        printf "  [ok]   %-16s -> cmake %s\n" "cmake" "$cmake_ver"
    else
        printf "  [OLD]  %-16s %s (need >= 3.18, install: cmake)\n" "cmake" "$cmake_ver"
        missing_apt+=("cmake")
        fatal=1
    fi
else
    printf "  [MISS] %-16s (install: cmake)\n" "cmake"
    missing_apt+=("cmake")
    fatal=1
fi

if [[ "$COMPILER" == "gnu" ]]; then
    check_cmd gcc        build-essential
    check_cmd g++        build-essential
    check_cmd gfortran   gfortran
    check_cmd mpicxx     libopenmpi-dev   "or MPICH: libmpich-dev"
    check_cmd mpifort    libopenmpi-dev   "or MPICH: libmpich-dev"
elif [[ "$COMPILER" == "intel" ]]; then
    check_cmd icx        "intel-oneapi-compiler-dpcpp-cpp" \
        "see https://www.intel.com/content/www/us/en/developer/tools/oneapi/toolkits.html"
    check_cmd ifx        "intel-oneapi-compiler-fortran"
    check_cmd mpiicpx    "intel-oneapi-mpi-devel"
else
    echo "  [WARN] Unknown COMPILER='$COMPILER' (expected 'gnu' or 'intel')."
    warnings=1
fi

echo
echo "MPI launcher:"
if command -v mpirun >/dev/null 2>&1; then
    printf "  [ok]   %-16s -> %s\n" "mpirun" "$(command -v mpirun)"
    mpirun --version 2>&1 | head -1 | sed 's/^/         /'
else
    printf "  [MISS] %-16s (install: libopenmpi-dev or libmpich-dev)\n" "mpirun"
    missing_apt+=("libopenmpi-dev")
    fatal=1
fi

echo
echo "HDF5 dev library (required for compiling):"
# Decide by a reachable hdf5.h (serial/openmpi flavors): the bare
# /usr/include/hdf5 directory also exists when only openmpi is installed.
hdf5_flavor=""
if   [[ -f /usr/include/hdf5.h ]]; then
    hdf5_flavor="system"
elif [[ -f /usr/include/hdf5/serial/hdf5.h ]]; then
    hdf5_flavor="serial"
elif [[ -f /usr/include/hdf5/openmpi/hdf5.h ]]; then
    hdf5_flavor="openmpi"
fi
if [[ -n "$hdf5_flavor" ]]; then
    printf "  [ok]   %-16s (%s flavor)\n" "libhdf5" "$hdf5_flavor"
else
    printf "  [MISS] %-16s (install: libhdf5-dev, or libhdf5-openmpi-dev)\n" "libhdf5"
    missing_apt+=("libhdf5-dev")
    fatal=1
fi

echo
echo "zlib (HDF5 links against it, -lz):"
if [[ -f /usr/include/zlib.h ]] || ldconfig -p 2>/dev/null | grep -q "libz\.so"; then
    printf "  [ok]   %-16s\n" "zlib"
else
    printf "  [MISS] %-16s (install: zlib1g-dev)\n" "zlib"
    missing_apt+=("zlib1g-dev")
    fatal=1
fi

echo
echo "CUDA / nvcc (required when GPU_Calculation=yes):"
if nvcc_bin=$(find_nvcc); then
    nvcc_ver=$(nvcc_version "$nvcc_bin")
    printf "  [ok]   %-16s -> %s (CUDA %s)\n" "nvcc" "$nvcc_bin" "${nvcc_ver:-unknown}"
    nvcc_major=${nvcc_ver%%.*}
    if [[ "$nvcc_major" =~ ^[0-9]+$ ]] && (( nvcc_major < 11 )); then
        printf "  [WARN] nvcc %s is too old, the project needs >= 11.0\n" "$nvcc_ver"
        warnings=1
    fi
    # CUDA 11.x + GCC >= 11: known bug parsing <functional> (NCCL #650)
    gcc_ver_major=$(gcc_major)
    if [[ "$nvcc_major" == "11" && "$gcc_ver_major" =~ ^[0-9]+$ ]] && (( gcc_ver_major >= 11 )); then
        printf "  [WARN] CUDA 11.x with GCC %s is a known-broken combination for this code\n" "$(gcc_major)"
        printf "         (std_function.h 'parameter packs not expanded'); install CUDA 12.x instead\n"
        warnings=1
    fi
else
    if [[ "$GPU_CALC" == "yes" ]]; then
        printf "  [MISS] %-16s (GPU_Calculation=yes)\n" "nvcc"
        fatal=1
    else
        printf "  [opt]  %-16s not found (only needed for GPU_Calculation=yes)\n" "nvcc"
        warnings=1
    fi
fi

echo
echo "NVIDIA driver:"
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
    printf "  [ok]   %-16s -> %s\n" "nvidia-smi" "$(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null | head -1)"
else
    if [[ "$GPU_CALC" == "yes" ]]; then
        printf "  [WARN] %-16s not working; GPU runs need a driver (install: ubuntu-drivers install)\n" "nvidia-smi"
        warnings=1
    else
        printf "  [opt]  %-16s not found (only needed for GPU_Calculation=yes)\n" "nvidia-smi"
    fi
fi

echo
echo "Optional accelerator libraries (auto-detected by the build):"
for lib in hwloc numa; do
    if pkg-config --exists "$lib" 2>/dev/null; then
        printf "  [ok]   %-16s %s\n" "pkg-config:$lib" "$(pkg-config --modversion "$lib" 2>/dev/null)"
    else
        printf "  [opt]  %-16s missing (install: lib%s-dev)\n" "pkg-config:$lib" \
            "$([[ $lib == hwloc ]] && echo hwloc || echo numa)"
    fi
done
command -v pkg-config >/dev/null 2>&1 || printf "  [opt]  %-16s missing (install: pkg-config)\n" "pkg-config"

echo
echo "Python packages:"
check_python_module numpy
check_python_module scipy
check_python_module matplotlib
check_python_module sympy
check_python_module h5py
check_python_module cv2 opencv-python yes

echo
if (( fatal == 0 )); then
    echo "All required tools and packages are present."
    (( warnings == 0 )) || echo "Optional items above can be added later if needed."
    echo "Next: ./run.sh"
    exit 0
fi

echo "Some prerequisites are missing. Suggested install commands:"
if (( ${#missing_apt[@]} )); then
    apt_uniq=$(printf '%s\n' "${missing_apt[@]}" | awk '!seen[$0]++' | tr '\n' ' ')
    echo "  sudo apt-get install ${apt_uniq}"
fi
if (( ${#missing_pip[@]} )); then
    pip_uniq=$(printf '%s\n' "${missing_pip[@]}" | awk '!seen[$0]++' | tr '\n' ' ')
    echo "  python3 -m pip install ${pip_uniq}"
fi
if ! find_nvcc >/dev/null 2>&1; then
    echo
    echo "  # CUDA Toolkit (nvcc) from the NVIDIA apt repository:"
    echo "  wget https://developer.download.nvidia.com/compute/cuda/repos/${UBUNTU_TAG}/x86_64/cuda-keyring_1.1-1_all.deb"
    echo "  sudo dpkg -i cuda-keyring_1.1-1_all.deb && sudo apt-get update"
    echo "  v=\$(apt-cache pkgnames cuda-nvcc-12 | grep -E '^cuda-nvcc-12-[0-9]+\$' | sort -V | tail -1)"
    echo "  sudo apt-get install -y \"\$v\" \"cuda-cudart-dev-\${v#cuda-nvcc-}\""
    echo "  # adjust ubuntu2204 to match your OS release; prefer 12.x over 13.x for this code"
fi
echo
echo "Or run the automatic installer: ./install_env.sh [--with-cuda|--no-cuda] [--dry-run]"
exit 1
