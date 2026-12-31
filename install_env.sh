#!/usr/bin/env bash
# Automatic installer for AMSS-NCKU prerequisites (Ubuntu / Debian, GNU toolchain).
# Installs: build toolchain, MPI, HDF5, optional accelerator libs, Python packages,
# and (optionally) the CUDA Toolkit (nvcc + cudart, without touching the driver).
#
# Usage:
#   ./install_env.sh                     # apt + pip; CUDA follows GPU_Calculation in AMSS_NCKU_Input.py
#   ./install_env.sh --with-cuda         # force installing nvcc + cudart-dev (latest 12.x)
#   ./install_env.sh --no-cuda           # never install CUDA
#   ./install_env.sh --cuda-version=12-8 # pin a specific toolkit suffix
#   ./install_env.sh --with-driver       # also install the NVIDIA driver (needs reboot)
#   ./install_env.sh --skip-apt | --skip-pip
#   ./install_env.sh --dry-run           # print the commands without running them
#
# Run as a normal user (the script uses sudo for apt); do not run the whole
# script with sudo, otherwise pip would install into root's environment.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

DRY_RUN=0
WITH_CUDA=auto          # auto | yes | no
CUDA_VER=""
WITH_DRIVER=0
SKIP_APT=0
SKIP_PIP=0

for arg in "$@"; do
    case "$arg" in
        --with-cuda)      WITH_CUDA=yes ;;
        --no-cuda)        WITH_CUDA=no ;;
        --cuda-version=*) CUDA_VER="${arg#*=}" ;;
        --with-driver)    WITH_DRIVER=1 ;;
        --skip-apt)       SKIP_APT=1 ;;
        --skip-pip)       SKIP_PIP=1 ;;
        --dry-run)        DRY_RUN=1 ;;
        -h|--help)        sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "Unknown option: $arg (try --help)"; exit 2 ;;
    esac
done

if (( EUID == 0 )); then
    SUDO=""
    PIP_USER=""
    echo "WARNING: running as root; pip packages will be installed system-wide."
else
    SUDO="sudo"
    PIP_USER="--user"
fi

run() {
    if (( DRY_RUN )); then
        printf '  [dry-run]'
        printf ' %q' "$@"
        printf '\n'
    else
        "$@"
    fi
}

input_setting() {
    local name="$1"
    [[ -f AMSS_NCKU_Input.py ]] || { echo ""; return; }
    sed -n "s/^[[:space:]]*${name}[[:space:]]*=[[:space:]]*[\"']\([^\"']*\)[\"'].*/\1/p" \
        AMSS_NCKU_Input.py | head -1
}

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

# Ubuntu tag for the NVIDIA apt repository (e.g. ubuntu2204)
UBUNTU_TAG=""
if [[ -r /etc/os-release ]]; then
    # shellcheck disable=SC1091
    . /etc/os-release
    [[ "${ID:-}" == "ubuntu" && -n "${VERSION_ID:-}" ]] && UBUNTU_TAG="ubuntu${VERSION_ID//./}"
fi

echo "AMSS-NCKU automatic installer"
echo "============================="

##################################################################
# 1. apt packages
##################################################################

APT_PKGS=(
    build-essential gfortran cmake
    openmpi-bin libopenmpi-dev
    libhdf5-dev zlib1g-dev
    libhwloc-dev libnuma-dev pkg-config
    python3 python3-pip wget ca-certificates
)

if (( SKIP_APT )); then
    echo
    echo "[1/4] apt packages: skipped (--skip-apt)"
else
    if [[ -z "$SUDO" ]] || command -v sudo >/dev/null 2>&1; then :; else
        echo "ERROR: sudo not found and not running as root." >&2
        exit 1
    fi
    echo
    echo "[1/4] apt packages: ${APT_PKGS[*]}"
    run $SUDO apt-get update
    run $SUDO apt-get install -y "${APT_PKGS[@]}"
fi

##################################################################
# 2. Python packages
##################################################################

PIP_PKGS=(numpy scipy matplotlib sympy h5py opencv-python)

pip_install() {
    local log
    log=$(mktemp)
    # shellcheck disable=SC2086
    if python3 -m pip install $PIP_USER "$@" >"$log" 2>&1; then
        rm -f "$log"
        return 0
    fi
    if grep -qi "externally-managed" "$log"; then
        echo "  pip: PEP 668 environment detected, retrying with --break-system-packages"
        # shellcheck disable=SC2086
        python3 -m pip install $PIP_USER --break-system-packages "$@"
        rm -f "$log"
        return 0
    fi
    cat "$log" >&2
    rm -f "$log"
    return 1
}

if (( SKIP_PIP )); then
    echo
    echo "[2/4] Python packages: skipped (--skip-pip)"
else
    echo
    echo "[2/4] Python packages: ${PIP_PKGS[*]}"
    if (( DRY_RUN )); then
        echo "  [dry-run] python3 -m pip install ${PIP_USER:-<system>} ${PIP_PKGS[*]}"
    else
        pip_install "${PIP_PKGS[@]}"
    fi
fi

##################################################################
# 3. CUDA Toolkit (nvcc + cudart only; never installs the driver)
##################################################################

GPU_CALC=$(input_setting GPU_Calculation)
if [[ "$WITH_CUDA" == "auto" ]]; then
    if [[ "$GPU_CALC" == "yes" ]]; then
        WITH_CUDA=yes
    else
        WITH_CUDA=no
    fi
    echo
    echo "[3/4] CUDA: GPU_Calculation=${GPU_CALC:-<input file not found>} -> ${WITH_CUDA}"
else
    echo
    echo "[3/4] CUDA: ${WITH_CUDA} (command line)"
fi

install_cuda() {
    if [[ -z "$UBUNTU_TAG" ]]; then
        echo "ERROR: CUDA auto-install only supports Ubuntu (/etc/os-release has no ubuntu tag)." >&2
        echo "       Install the CUDA Toolkit manually, or rerun with --no-cuda." >&2
        exit 1
    fi

    # NVIDIA apt repository (keyring package), idempotent
    if ! dpkg -s cuda-keyring >/dev/null 2>&1; then
        local keyring="/tmp/cuda-keyring_1.1-1_all.deb"
        echo "  adding the NVIDIA apt repository"
        run wget -q "https://developer.download.nvidia.com/compute/cuda/repos/${UBUNTU_TAG}/x86_64/cuda-keyring_1.1-1_all.deb" -O "$keyring"
        run $SUDO dpkg -i "$keyring"
        run rm -f "$keyring"
        run $SUDO apt-get update
    fi

    local nvcc_pkg=""
    if [[ -n "$CUDA_VER" ]]; then
        case "$CUDA_VER" in
            cuda-nvcc-*) nvcc_pkg="$CUDA_VER" ;;
            *)           nvcc_pkg="cuda-nvcc-$CUDA_VER" ;;
        esac
    else
        nvcc_pkg=$(apt-cache pkgnames cuda-nvcc-12 2>/dev/null \
            | grep -E '^cuda-nvcc-12-[0-9]+$' | sort -V | tail -1)
        if [[ -z "$nvcc_pkg" ]]; then
            if (( DRY_RUN )); then
                nvcc_pkg="cuda-nvcc-12-<latest>"
            else
                echo "ERROR: no cuda-nvcc-12-* package found in the repository." >&2
                exit 1
            fi
        fi
    fi
    local cudart_pkg="cuda-cudart-dev-${nvcc_pkg#cuda-nvcc-}"
    echo "  installing: $nvcc_pkg $cudart_pkg"
    run $SUDO apt-get install -y "$nvcc_pkg" "$cudart_pkg"
}

if [[ "$WITH_CUDA" == "yes" ]]; then
    if nvcc_bin=$(find_nvcc); then
        current_ver=$("$nvcc_bin" --version 2>/dev/null | sed -n 's/.*release \([0-9][0-9]*\.[0-9][0-9]*\).*/\1/p' | head -1)
        if [[ -n "$CUDA_VER" ]]; then
            echo "  pinned version requested ($CUDA_VER); installing alongside $nvcc_bin (CUDA ${current_ver:-unknown})"
            install_cuda
        elif [[ "${current_ver%%.*}" =~ ^[0-9]+$ ]] && (( ${current_ver%%.*} >= 12 )); then
            echo "  CUDA ${current_ver} already available at $nvcc_bin; nothing to do"
        else
            echo "  found CUDA ${current_ver:-unknown} at $nvcc_bin (too old for this code); installing 12.x"
            install_cuda
        fi
    else
        install_cuda
    fi
else
    echo "  skipped"
fi

##################################################################
# 4. NVIDIA driver (opt-in: needs a reboot)
##################################################################

echo
echo "[4/4] NVIDIA driver:"
if [[ "$WITH_DRIVER" == "1" ]]; then
    if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
        echo "  a working driver is already present; nothing to do"
    else
        run $SUDO apt-get install -y ubuntu-drivers-common
        run $SUDO ubuntu-drivers install
        echo "  driver installed; reboot before running GPU simulations"
    fi
else
    echo "  skipped (use --with-driver to install; requires a reboot)"
fi

##################################################################
# Summary
##################################################################

echo
if (( DRY_RUN )); then
    echo "Dry run finished. Re-run without --dry-run to apply the changes."
    exit 0
fi

echo "Installation finished. Verifying the environment:"
echo
set +e
bash ./setup_env.sh
status=$?
set -e
echo
if (( status == 0 )); then
    echo "Environment is ready. Next: ./run.sh"
else
    echo "Some items are still missing; see the report above."
fi
exit "$status"
