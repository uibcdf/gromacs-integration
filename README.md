# GROMACS integration for MolI

Use the [official GROMACS repository on GitLab](https://gitlab.com/gromacs/gromacs)
as the source for integration work. The first control compares TRR and H5MD
output for the same 187L model using an HDF5-enabled, double-precision build.
The control is tracked in [MolSysMT #766](https://git.uibcdf.org/MolI/molsysmt/issues/766).

## Shared build on Ixtlilton

Members of `moli-users` can use GROMACS `2028.0-dev` built from GitLab
revision [05a553da8](https://gitlab.com/gromacs/gromacs/-/commit/05a553da8ab70cec2657bb669adbc3927ba42d64).
The build uses CPU AVX2, thread-MPI, double precision, FFTW and HDF5 1.14.6.

```bash
gromacs_prefix=/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-hdf5-double
"$gromacs_prefix/bin/gmx_d" --version
# Optional in a Bash session
source "$gromacs_prefix/bin/GMXRC"
```

Run simulations in your own working directory. The shared installation
contains `qualification/187l/validation.json`, the trajectories, energy
controls, the selected H5MSM and the Recorda journals. The build options,
toolchain package digests and reproducer are under `qualification/`.
Verify the installed files with `(cd "$gromacs_prefix" && sha256sum --quiet -c SHA256SUMS)`.

The paired 187L runs used the same TPR on one CPU and wrote 38,280 atoms at
steps 0, 10 and 20. TRR and H5MD agreed exactly for positions, box, time,
forces and potential energy. This control contains no velocity series.
MolSysMT `847f5b107084b45d5ca35f8910c80a065563080a` on Python 3.14.10
also read the H5MD with the TPR and reopened the selection `[2, 0, 2]`
from H5MSM. The control compared force values in the source files and
Recorda recorded their omission from the MolSysMT structures.

See [MolI #107](https://git.uibcdf.org/MolI/MolI/issues/107),
[MolI-Infraestructura #17](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/17)
and [MolI-git #56](https://git.uibcdf.org/MolI/MolI-git/issues/56).

## Reproducing the 187L trajectory comparison

Use the shared double-precision executable above and the 187L TPR from
MolSysMT revision [35842b74e](https://git.uibcdf.org/MolI/molsysmt/src/commit/35842b74efcce0f2bf06016541404d91137b7e3d).
Run from an environment that imports that MolSysMT checkout with its Rust
extension, h5py and Recorda. Set the two checkout paths and use a private
scratch directory.

```bash
integration_checkout=/path/to/gromacs-integration
molsysmt_checkout=/path/to/molsysmt
gromacs_prefix=/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-hdf5-double
run_dir=$(mktemp -d "/fast_data_2/scratch/$(id -un)/gromacs-187l-io.XXXXXXXX")
mkdir "$run_dir/recorda" "$run_dir/tmp"
(
    cd "$molsysmt_checkout"
    export RECORDA_JOURNAL_DIR="$run_dir/recorda" TMPDIR="$run_dir/tmp"
    export PYTHONPATH="$molsysmt_checkout"
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -B "$integration_checkout/benchmarks/compare_187l_trajectory_formats.py" \
        "$gromacs_prefix/bin/gmx_d" molsysmt/data/gromacs/187l.tpr "$run_dir/results"
)
```

The comparison runs two ordered pairs of 200 steps on one CPU thread,
reversing the format order in the second pair. It compares all 21 saved
samples in each pair and measures warm-cache transfer into an uncompressed
H5MSM with the fixed TPR topology and chemical state. The H5MSM carries
positions, box, time and step. Forces are checked in the original
trajectories. The GROMACS wall-cycle output includes common trajectory work
such as XTC. Each writer uses its native buffering and each closed file
is synced in a separate measured operation.

The shared receipt is under
`/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-io-20261221`.
It includes the exact result JSON, GROMACS logs, the first pair of binary
trajectories, one H5MSM, Recorda journals and the pytest-receptor artifact.

## Direct H5MSM output experiment

Start from the pinned GitLab revision above. The full-precision dispatch in
[`mdoutf.cpp`](https://gitlab.com/gromacs/gromacs/-/blob/05a553da8ab70cec2657bb669adbc3927ba42d64/src/gromacs/mdlib/mdoutf.cpp)
owns the output file and receives already-collected whole-system positions,
the cell, the step and time. Use the full-precision output registry in
[`filetypes.cpp`](https://gitlab.com/gromacs/gromacs/-/blob/05a553da8ab70cec2657bb669adbc3927ba42d64/src/gromacs/fileio/filetypes.cpp)
to make that route explicit. The first file can contain the H5MSM 1.0
Structures layer alone and preserve the complete particle order. Use the same
coordinate-only TPR for both formats and reject requests to write forces or
velocities until those fields are supported. MolSysMT supplies the matching
TPR inventory in the receiving control.

For a first single-process experiment, create a new file and check public
iteration against its TRR control. Update the committed row count only after
all four datasets have been written. Check incomplete output and restart
with a fresh part first. Reject same-file append before changing existing
outputs in that experiment. The existing
[H5MD append path](https://gitlab.com/gromacs/gromacs/-/blob/05a553da8ab70cec2657bb669adbc3927ba42d64/src/gromacs/fileio/h5md/h5md.cpp)
reopens HDF5 datasets against the checkpoint step. H5MSM needs dataset-aware
rollback to a common row before it can support same-file restart.
[MolSysMT #766](https://git.uibcdf.org/MolI/molsysmt/issues/766).

## Getting a pinned GROMACS checkout

Run the following in Bash. It uses the clone in `~/repos@others/gromacs` if
present and creates a separate worktree for the selected revision. Set
`GROMACS_SOURCE_DIR` or `GROMACS_CHECKOUT_DIR` to choose other paths.

```bash
(
    set -euo pipefail

    gromacs_upstream=https://gitlab.com/gromacs/gromacs.git
    gromacs_source="${GROMACS_SOURCE_DIR:-$HOME/repos@others/gromacs}"
    if [ -n "${GROMACS_REVISION:-}" ]; then
        gromacs_sha="$GROMACS_REVISION"
    else
        gromacs_sha=$(git ls-remote --exit-code "$gromacs_upstream" refs/heads/main | cut -f1)
    fi

    if [ ! -e "$gromacs_source" ]; then
        mkdir -p "$(dirname "$gromacs_source")"
        git clone --filter=blob:none --no-checkout "$gromacs_upstream" "$gromacs_source"
    fi

    git -C "$gromacs_source" fetch --no-tags --no-write-fetch-head "$gromacs_upstream" "$gromacs_sha"
    test "$(git -C "$gromacs_source" rev-parse --verify "$gromacs_sha^{commit}")" = "$gromacs_sha"

    gromacs_checkout="${GROMACS_CHECKOUT_DIR:-$HOME/repos@others/gromacs-$gromacs_sha}"
    if [ ! -e "$gromacs_checkout" ]; then
        mkdir -p "$(dirname "$gromacs_checkout")"
        git -C "$gromacs_source" worktree add --detach "$gromacs_checkout" "$gromacs_sha"
    fi
    test "$(git -C "$gromacs_checkout" rev-parse --verify HEAD)" = "$gromacs_sha"
    test -z "$(git -C "$gromacs_checkout" status --porcelain)"
    printf 'GROMACS revision %s\nCheckout %s\n' "$gromacs_sha" "$gromacs_checkout"
)
```

Record the full SHA printed by the command. To reproduce a build, set
`GROMACS_REVISION` to that SHA before running the same recipe. Record the
selected SHA, build options and executable checksum with each validation.
Keep reusable build artifacts under the site's
`gromacs-integration/local_data/` directory.

The recipe was verified from a fresh clone and by repeating the checkout
at [revision 05a553da8](https://gitlab.com/gromacs/gromacs/-/commit/05a553da8ab70cec2657bb669adbc3927ba42d64).
