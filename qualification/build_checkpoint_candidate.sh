#!/usr/bin/env bash
# Configure or build the full GROMACS H5MSM checkpoint candidate on Ixtlilton.
set -euo pipefail
umask 027

if [[ $# != 2 || ( $1 != --plan && $1 != --build ) ]]; then
    printf 'Usage: %s {--plan|--build} RUN_DIR\n' "$0" >&2
    exit 2
fi
mode=$1
run_dir=$(cd "$2" && pwd)
integration_checkout=$(cd "$(dirname "$0")/.." && pwd)
source_checkout="$run_dir/source"
prefix="$run_dir/installed"
toolchain="$run_dir/toolchain/usr"
tool_lib="$toolchain/lib/x86_64-linux-gnu"
revision=05a553da8ab70cec2657bb669adbc3927ba42d64

if [[ $mode == --build ]]; then
    cgroup=$(cut -d: -f3 /proc/self/cgroup)
    limits="/sys/fs/cgroup$cgroup"
    if [[ $(cat "$limits/cpu.max") != '400000 100000' \
          || $(cat "$limits/memory.high") != 10737418240 \
          || $(cat "$limits/memory.max") != 12884901888 \
          || $(cat "$limits/memory.swap.max") != 0 \
          || $(cat "$limits/pids.max") != 128 ]]; then
        printf 'Launch the build in the documented Ixtlilton four-core unit.\n' >&2
        exit 2
    fi
fi

test "$(git -C "$source_checkout" rev-parse HEAD)" = "$revision"
verify_dir=$(mktemp -d "$run_dir/.source-check.XXXXXXXX")
trap 'rm -r -- "$verify_dir"' EXIT
(
    export GIT_INDEX_FILE="$verify_dir/index"
    git -C "$source_checkout" read-tree "$revision"
    for name in output inventory restart; do
        patch="$integration_checkout/patches/766-h5msm-$name.patch"
        git -C "$source_checkout" apply --cached --whitespace=error "$patch"
    done
    if ! git -C "$source_checkout" diff --quiet -- \
            || [[ -n $(git -C "$source_checkout" ls-files --others --exclude-standard) ]]; then
        printf 'GROMACS source differs from the pinned commit with the three integration patches.\n' >&2
        exit 2
    fi
)
(
    cd "$integration_checkout"
    sha256sum patches/766-h5msm-{output,inventory,restart}.patch \
        qualification/ixtlilton-toolchain.json > "$run_dir/candidate-inputs.sha256"
)
printf '%s\n' "$revision" > "$run_dir/upstream-sha.txt"

export PATH="$toolchain/bin:/usr/bin:/bin"
export LD_LIBRARY_PATH="$tool_lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$run_dir/tmp"
export LC_ALL=C TMPDIR="$run_dir/tmp"
unset LD_PRELOAD CONDA_PREFIX CPATH CPLUS_INCLUDE_PATH CMAKE_PREFIX_PATH PKG_CONFIG_PATH

if ! cmake -S "$source_checkout" -B "$run_dir/build" -G Ninja \
    -DCMAKE_MAKE_PROGRAM="$toolchain/bin/ninja" \
    -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib \
    '-DCMAKE_INSTALL_RPATH=$ORIGIN;$ORIGIN/../lib' \
    -DBUILD_SHARED_LIBS=ON -DBUILD_TESTING=OFF \
    -DGMX_DOUBLE=ON -DGMX_GPU=OFF -DGMX_MPI=OFF -DGMX_THREAD_MPI=ON \
    -DGMX_OPENMP=ON -DGMX_HWLOC=OFF -DGMX_SIMD=AVX2_256 \
    -DGMXAPI=OFF -DGMX_FFT_LIBRARY=FFTW3 -DGMX_BUILD_OWN_FFTW=OFF \
    -DFFTW_INCLUDE_DIR="$toolchain/include" -DFFTW_LIBRARY="$tool_lib/libfftw3.so" \
    -DGMX_USE_HDF5=ON -DGMX_USE_SZ3=NONE \
    -DHDF5_NO_FIND_PACKAGE_CONFIG_FILE=ON -DHDF5_C_COMPILER_EXECUTABLE= \
    -DHDF5_C_INCLUDE_DIR="$toolchain/include/hdf5/serial" \
    -DHDF5_hdf5_LIBRARY_RELEASE=/usr/lib/x86_64-linux-gnu/libhdf5_serial.so.310 \
    > "$run_dir/configure.log" 2>&1; then
    tail -55 "$run_dir/configure.log" >&2
    exit 1
fi
grep -Eq '^GMX_USE_HDF5:BOOL=ON$' "$run_dir/build/CMakeCache.txt"

if [[ $mode == --plan ]]; then
    ninja -C "$run_dir/build" -n > "$run_dir/build-plan.log"
    tail -n 1 "$run_dir/build-plan.log"
    exit 0
fi

if ! cmake --build "$run_dir/build" --parallel 4 > "$run_dir/build.log" 2>&1; then
    tail -70 "$run_dir/build.log" >&2
    exit 1
fi
if ! cmake --install "$run_dir/build" > "$run_dir/install.log" 2>&1; then
    tail -45 "$run_dir/install.log" >&2
    exit 1
fi

install -m 0644 "$tool_lib/libfftw3.so.3.6.10" "$prefix/lib/"
ln -sfn libfftw3.so.3.6.10 "$prefix/lib/libfftw3.so.3"
install -D -m 0644 "$toolchain/share/doc/libfftw3-double3/copyright" \
    "$prefix/share/licenses/fftw3/copyright"
env -i PATH=/usr/bin:/bin LC_ALL=C "$prefix/bin/gmx_d" --version \
    | tee "$run_dir/gmx-version.txt"
env -i PATH=/usr/bin:/bin /usr/bin/ldd "$prefix/bin/gmx_d" \
    > "$run_dir/runtime-libraries.txt"
! grep -q 'not found' "$run_dir/runtime-libraries.txt"
grep -Fq 'libhdf5_serial.so.310' "$run_dir/runtime-libraries.txt"
(
    cd "$prefix"
    sha256sum bin/gmx_d lib/libgromacs_d.so > "$run_dir/candidate-binaries.sha256"
)
printf 'Built and staged %s\n' "$prefix"
