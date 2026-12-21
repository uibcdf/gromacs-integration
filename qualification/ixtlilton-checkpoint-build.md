# Rebuild and qualify GROMACS H5MSM checkpoint recovery on Ixtlilton

Use this procedure to build the complete GROMACS executable and library from
the three H5MSM patches. The [187L restart receipt](../README.md#restarting-the-same-h5msm-from-a-checkpoint)
covers the four rebuilt translation units linked against the shared library
of the same GitLab revision. The full installation remains pending until
the rebuilt executable passes the same control.

Use the [Ixtlilton coordination procedure](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/branch/main/operations/ixtlilton-local-ci.md)
for the build slot and its end time. Set the two checkout paths and use a
private scratch directory. The pinned package manifest describes the
Ixtlilton Ubuntu toolchain used by the earlier double-precision build. Its
HDF5 runtime is supplied by the host. Extract packages to scratch under the
operator's account.

## Prepare a new build directory

Skip this preparation when continuing an existing scratch build. The
build script checks the source contents against the pinned GitLab commit
and the three versioned patches on each invocation.

```bash
integration_checkout=/path/to/gromacs-integration
molsysmt_checkout=/path/to/molsysmt
run_dir=$(mktemp -d "/fast_data_2/scratch/$(id -un)/gromacs-h5msm-rebuild.XXXXXXXX")
upstream_sha=05a553da8ab70cec2657bb669adbc3927ba42d64
git init -q "$run_dir/source"
git -C "$run_dir/source" fetch --depth=1 --no-tags \
    https://gitlab.com/gromacs/gromacs.git "$upstream_sha"
git -C "$run_dir/source" checkout --detach "$upstream_sha"
for patch in output inventory restart; do
    git -C "$run_dir/source" apply --index --whitespace=error \
        "$integration_checkout/patches/766-h5msm-$patch.patch"
done
```

Download and check each package before extraction. The download artifacts
are disposable after the toolchain is ready.

```bash
/usr/bin/python3 -B - "$run_dir" "$integration_checkout/qualification/ixtlilton-toolchain.json" <<'PY'
from hashlib import file_digest
import json
from pathlib import Path
from shutil import copyfileobj
import subprocess
import sys
from urllib.request import urlopen

work = Path(sys.argv[1])
manifest = json.loads(Path(sys.argv[2]).read_text())
packages = work / "tool-packages"
packages.mkdir(exist_ok=True)
for package in manifest:
    path = packages / package["name"]
    with urlopen(package["url"], timeout=60) as response, path.open("wb") as output:
        copyfileobj(response, output)
    with path.open("rb") as archive:
        if (
            path.stat().st_size != package["bytes"]
            or file_digest(archive, "sha512").hexdigest() != package["sha512"]
        ):
            raise ValueError(f"Unexpected package bytes for {path.name}")
    subprocess.run(["dpkg-deb", "-x", str(path), str(work / "toolchain")], check=True)
PY
```

## Configure, build and check the independent executable

On 21 December 2026 the plan mode configured a fresh detached checkout
with the pinned toolchain and completed the Ninja dry run with 1,316
planned steps. The existing prepared build also passed plan mode. A
modified source file was rejected before configuration.

The `--plan` mode verifies the prepared source, runs CMake and records a
Ninja dry run. It creates no GROMACS installation. A complete build requires
the managed four-core unit.

```bash
bash "$integration_checkout/qualification/build_checkpoint_candidate.sh" --plan "$run_dir"

export XDG_RUNTIME_DIR="/run/user/$(id -u)"
export DBUS_SESSION_BUS_ADDRESS="unix:path=$XDG_RUNTIME_DIR/bus"
systemd-run --user --wait --collect --pipe \
    --property=CPUQuota=400% --property=MemoryHigh=10G --property=MemoryMax=12G \
    --property=MemorySwapMax=0 --property=TasksMax=128 \
    --property="RuntimeMaxSec=${build_seconds:?set the approved time remaining in seconds}" \
    --property=KillMode=control-group --working-directory="$run_dir" \
    /bin/bash "$integration_checkout/qualification/build_checkpoint_candidate.sh" --build "$run_dir"
```

Use the native MolSysMT build from [d851976808](https://git.uibcdf.org/MolI/molsysmt/src/commit/d8519768083827f10dd6fa58c9fd973d8fa209a8)
or a later compatible checkout with its Rust extension built. Use the same
TPX 140 input and template as the linked-library qualification. Run the
control with the exact staged binary and the MolSysMT development Python.

```bash
evidence=/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-h5msm-restart-20261221
(cd "$evidence" && sha256sum --quiet -c SHA256SUMS)
mkdir -p "$run_dir/recorda"
export PYTHONPATH="$molsysmt_checkout" RECORDA_JOURNAL_DIR="$run_dir/recorda"
export TMPDIR="$run_dir/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_PRELOAD -u LD_LIBRARY_PATH \
    python -B "$integration_checkout/qualification/verify_187l_h5msm_restart.py" \
    "$run_dir/installed/bin/gmx_d" "$evidence/coordinates.tpr" \
    "$evidence/coordinates.h5msm-template" \
    "$molsysmt_checkout/molsysmt/data/gromacs/187l.tpr" "$run_dir/qualification-restart"
```

The acceptance result requires all three continuations to preserve the
original H5MSM inode and match the uninterrupted TRR for steps 0, 10, 20,
30 and 40. The self-contained cases retain the topology, the 26,419 bonds
and state 0. The five negative cases must leave existing output bytes
unchanged.

Promote the qualified build as a distinct shared prefix. Preserve the
upstream and integration revisions, input and binary digests, toolchain
manifest, build and linkage records, the 187L qualification receipt and
Recorda journals. Verify the installed path and its checksum manifest and
record the exact prefix in the README and
[MolSysMT #766](https://git.uibcdf.org/MolI/molsysmt/issues/766). Remove the
private build, source, and disposable toolchain after the receipt and
shared prefix are verified.
