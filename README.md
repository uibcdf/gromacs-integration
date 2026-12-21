# GROMACS integration for MolI

Use the [official GROMACS repository on GitLab](https://gitlab.com/gromacs/gromacs)
as the source for integration work. The first control compares TRR and H5MD
output for the same 187L model using an HDF5-enabled, double-precision build.
The control is tracked in [MolSysMT #766](https://git.uibcdf.org/MolI/molsysmt/issues/766).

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
