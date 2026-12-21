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
