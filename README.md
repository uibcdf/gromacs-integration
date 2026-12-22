# GROMACS integration for MolI

Use the [official GROMACS repository on GitLab](https://gitlab.com/gromacs/gromacs)
as the source for integration work. The first control compares TRR and H5MD
output for the same 187L model using an HDF5-enabled, double-precision build.
The control is tracked in [MolSysMT #766](https://git.uibcdf.org/MolI/molsysmt/issues/766).

## Current qualification status

| Capability | Evidence |
| --- | --- |
| Shared GROMACS with HDF5 enabled | [Ixtlilton baseline](#shared-build-on-ixtlilton) |
| Self-contained H5MSM and three-route 187L comparison | [Producer, benchmark and MolSysViewer receiving](#three-routes-to-the-same-self-contained-h5msm) |
| Native TPX 140 from GitLab main | [Native reader and generated TPR](#native-tpx-140-receiving) |
| Same-file H5MSM restart | [Three successful continuations and five negative controls](#restarting-the-same-h5msm-from-a-checkpoint) with the complete rebuilt executable |
| Full patched GROMACS installation | [Qualified Ixtlilton prefix and receipt](#full-restart-build-on-ixtlilton) |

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

### Applying and qualifying the experimental patch

Apply [the H5MSM writer patch](patches/766-h5msm-output.patch) to a clean
checkout of `05a553da8ab70cec2657bb669adbc3927ba42d64`. Build GROMACS with
`GMX_USE_HDF5=ON` and `GMX_DOUBLE=ON` for the qualified profile. As with
the baseline build, keep the checkout and CMake build directory in private
scratch, and use the installed binary by its absolute path.

```bash
git -C "$gromacs_checkout" apply --check \
    "$integration_checkout/patches/766-h5msm-output.patch"
git -C "$gromacs_checkout" apply \
    "$integration_checkout/patches/766-h5msm-output.patch"

# Run with MolSysMT and its Rust backend on Python 3.14.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$molsysmt_checkout"
mkdir -p "$run_dir/recorda"
export RECORDA_JOURNAL_DIR="$run_dir/recorda"
python -B "$integration_checkout/qualification/verify_187l_h5msm_output.py" \
    "$patched_gromacs_prefix/bin/gmx_d" \
    "$molsysmt_checkout/molsysmt/data/gromacs" "$run_dir/verification"
```

For an ordinary one-rank dynamics run, set `nstxout > 0` and set both
`nstvout` and `nstfout` to zero. Use `mdrun -o trajectory.h5msm` for a
new trajectory. The file carries positions and the cell in nm, actual
signed 64-bit simulation steps, and time in ps. MolSysMT can read the
Structures layer alone or combine it with a matching TPR. Use
`-cpi run.cpt -noappend` to continue into a numbered part.

The writer flushes each completed row and advances the declared row count
after writing all four datasets. A recoverable write error attempts to roll
back all four extents. The receiver rejects files with inconsistent extents.
Same-file checkpoint append, topology inside this output, forces and velocities
remain outside this experiment.

### Ixtlilton qualification, 21 December 2026

The separate experimental build for members of `moli-users` is in
`/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-h5msm-766-double`.
Its `qualification/187l/receipt.json` pins the 187L control, and
`qualification/candidate-sha256.txt` identifies the patched shared library
as well as the launcher and patch.

The full H5MSM output preserved positions, cells, time and steps exactly
against TRR for the five samples and 38,280 particles. MolSysMT 93532a1bf
reopened `[4, 0, 4]` through its public APIs and recorded the composition
with the original TPR in Recorda. Restart with `-noappend` produced parts
with steps `[0, 10, 20]` and `[20, 30, 40]`, each exactly matching the
uninterrupted TRR. Step 20 occurs in both parts. The run preserved the first
part byte for byte. An append request, an existing target, a force-output
request and a shortened cell series were rejected. The 233 targeted
MolSysMT tests passed with pytest-receptor.

### Self-contained trajectories with a compiled inventory

Apply [the coordinate writer patch](patches/766-h5msm-output.patch) first
and then [the inventory patch](patches/766-h5msm-inventory.patch) to the
same upstream revision. This profile uses the H5MSM implementation of
MolSysMT to serialize the stable inventory and the single chemical state
from a supported TPR. The GROMACS process copies those layers once and
writes a row for each observed structure, including its chemical-state
index. It checks the complete TPR bytes against the template in bounded
blocks before creating the H5MSM. The result is a standard H5MSM 1.0 file
with Topology, ChemicalStates, Structures and their associations.

Use a coordinate-only TPR from a version supported by the MolSysMT
reader. The qualification used GROMACS 2026.3 for `grompp` and the
patched 2028.0-dev build for `mdrun`. The template command records the TPR
conversion through Recorda. Run the commands in your own working directory.

```bash
python -B "$integration_checkout/qualification/prepare_h5msm_template.py" \
    run.tpr run.h5msm-template

"$patched_gromacs_prefix/bin/gmx_d" mdrun \
    -s run.tpr -o run.h5msm -h5msm-template run.h5msm-template \
    -ntmpi 1 -ntomp 1
```

Open the final file by itself with `msm.convert("run.h5msm",
to_form="molsysmt.MolSys")`. Each part produced on a `-noappend` restart
carries its own inventory and state associations. Use the same template
for that restart. The supported profile has fixed chemistry. The compiled
force field and simulation settings remain in the TPR. Supplying just
`-o run.h5msm` uses the coordinate-only profile.

The qualified inventory build is available to `moli-users` under
`/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-h5msm-766-inventory-double`.
Its `qualification/187l/` includes the exact TPR, bound template, reference
TRR, self-contained output and restart parts. Inspect `receipt.json` there
and the input and output journals under `qualification/recorda/`.

In 187L, MolSysMT recovered 38,280 atoms, all 26,419 bonds from the compiled
inventory, and state index 0 on each of five frames by opening the H5MSM
alone. Coordinates, box, time and step matched TRR exactly. Each restart
part retained the topology and chemical state and matched its reference
rows. The first part kept its original bytes. The different-TPR, same-file
append and wrong-output-format controls were rejected. All 288 targeted
MolSysMT tests passed with pytest-receptor.

### Three routes to the same self-contained H5MSM

The qualified inventory build supplies the coordinate-only TPR and the exact
GROMACS executable for this comparison. Run the benchmark in private scratch
from the checked-out MolSysMT environment. Set `molsysmt_checkout`,
`integration_checkout` and `molsysviewer_checkout` to the source directories.

```bash
prefix=/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-h5msm-766-inventory-double
run_dir=$(mktemp -d "/fast_data_2/scratch/$(id -un)/187l-complete-io.XXXXXXXX")
mkdir "$run_dir/journal" "$run_dir/tmp"
export PYTHONPATH="$molsysmt_checkout:$integration_checkout/qualification"
export RECORDA_JOURNAL_DIR="$run_dir/journal" TMPDIR="$run_dir/tmp"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B "$integration_checkout/benchmarks/compare_187l_complete_h5msm.py" \
    benchmark "$prefix/bin/gmx_d" "$prefix/qualification/187l/187l.tpr" \
    "$integration_checkout/qualification/prepare_h5msm_template.py" \
    "$run_dir/results"
```

The benchmark rotates the order of TRR, H5MD and direct H5MSM across three
single-threaded runs per format. Each run has 200 steps and 21 saved samples.
The two transfer routes use an uncompressed geometry series and blocks of
four. The direct writer flushes each row. GROMACS's trajectory timing includes
common XTC output. End-to-end time includes the simulation, the final file
sync and any Python transfer process. It reports one-time template preparation
separately and also shows the total with a pre-existing template.
Public H5MSM readback is measured separately.

| Route | End-to-end median (s) | Median with an existing template (s) | Final H5MSM (bytes) |
| --- | ---: | ---: | ---: |
| TRR and transfer | 52.45 | 52.45 | 29,661,036 |
| H5MD and transfer | 53.64 | 53.64 | 29,661,036 |
| Direct H5MSM | 53.46 | 51.50 | 29,639,894 |

The three routes preserved exactly the stable inventory, bonds, chemical
state, steps, times, cells and coordinates of the 21 samples. Within each
round, the common XTC and potential-energy output were byte-identical.
All three paths used the coordinate-only profile. Template preparation
took a median of 2.06 s. First-use timings overlapped across the three
routes. The direct route produced a self-contained H5MSM without a
separate transfer.

The supplementary join control used the two previously qualified
`-noappend` parts. At their shared step 20 the positions, cell, time
and state association agreed exactly. Public `msm.append_structures`
with `attribute_policy="strict"` retained that step once. The new
H5MSM recovered steps 0, 10, 20, 30 and 40, matching the uninterrupted
file. The input parts kept their original bytes.

The shared dataset is
`/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-complete-io-20261221`.
It contains per-run metrics, logs, one set of source trajectories, exact
script revisions, package provenance and the Recorda journals.

The independent MolSysViewer check opens the five-structure output of the
inventory qualification through public `msm.view`. It compares the full
Python inventory, bonds and chemical-state map, exports a standalone HTML page
and verifies frame navigation and sampled atom positions in headless Chromium.

```bash
python -B "$integration_checkout/qualification/receive_187l_molsysviewer.py" \
    "$prefix/qualification/187l/complete.h5msm" "$run_dir/viewer"
node "$integration_checkout/qualification/receive_187l_chromium.mjs" \
    "$run_dir/viewer" "$molsysviewer_checkout" /usr/bin/google-chrome
```

Install Playwright in the MolSysViewer JavaScript checkout as for its existing
browser tests. The archived browser receipt identifies the source revisions,
the JavaScript runtime and the exact H5MSM input. With MolSysMT
`a04424bae` and MolSysViewer `5d9eab2d8`, Chromium 159 kept all 38,280
atoms through the five navigation requests `[0, 4, 0, 2, 0]`. The
maximum coordinate error on 16 witness atoms was 3.80 × 10⁻⁶ Å, with
zero page errors. The receiving checks in Python compared all 26,419
bonds and all five coordinate sets. All 17 targeted pytest-receptor
tests passed, with one deprecation warning from a legacy H5MSM control.

## Restarting the same H5MSM from a checkpoint

Apply `patches/766-h5msm-output.patch`, `patches/766-h5msm-inventory.patch`
and then [the restart patch](patches/766-h5msm-restart.patch) to the pinned
GitLab revision. Use a one-rank fixed-chemistry run with coordinate-only
output and the original TPR. When the patched GROMACS saves a checkpoint,
it flushes the H5MSM and includes the committed row count, the checksums of
the inputs and last retained row, and the trajectory creation timestamp in
its checkpoint. The trajectory keeps the regular H5MSM 1.0 root.

Continue with the same paths and `mdrun -cpi run.cpt -append`. The optional
inventory template already copied to the H5MSM may be omitted. GROMACS
checks the checkpoint, profile and H5MSM boundary before changing output,
then rolls back every aligned dataset and the state map to the checkpoint's
common prefix. Retrying a partial rollback retains that prefix. A repeated
boundary observation must agree with the stored geometry. Use `-noappend`
with checkpoints written before the restart patch or to create a new part.

The 187L test continued at steps 20 and 15, with an unmodified tail, with
an incomplete trailing coordinate row and without an inventory. All three
cases retained the original inode and produced steps 0, 10, 20, 30 and 40
with the exact coordinates, cell and times from the uninterrupted TRR.
The inventory profile retained 38,280 particles, 26,419 bonds and state 0.
The five negative controls covered a damaged retained row, a shortened
prefix, a substituted trajectory, a different TPR and a change of output
format. Each left the existing outputs byte for byte.

The first runtime qualification linked four rebuilt translation units
against the shared library for the same upstream revision and used its
original executable. That receipt preserves both libraries' identities,
the patch, the wrapper, one reference trajectory, one recovered output
and the Recorda journals. It remains available under
`/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-h5msm-restart-20261221`.

```bash
evidence=/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-h5msm-restart-20261221
export PYTHONPATH="$molsysmt_checkout"
mkdir -p "$run_dir/recorda"
export RECORDA_JOURNAL_DIR="$run_dir/recorda"
python -B "$integration_checkout/qualification/verify_187l_h5msm_restart.py" \
    "$evidence/gmx-restart-check" "$evidence/coordinates.tpr" \
    "$evidence/coordinates.h5msm-template" \
    "$molsysmt_checkout/molsysmt/data/gromacs/187l.tpr" "$run_dir/restart"
```

Run with a MolSysMT source build that accepts TPX 140. Follow the
[full rebuild and qualification procedure](qualification/ixtlilton-checkpoint-build.md)
to stage an independent executable. Pass the absolute path to its `bin/gmx_d` as the
first argument to the same control.

### Full restart build on Ixtlilton

On 21 December 2026 the complete executable and library were built from
GitLab `05a553da8ab70cec2657bb669adbc3927ba42d64` and the three patches
pinned in integration revision `bacef9ebbbe81288de51659388b07502d883a623`. The receiving run used
MolSysMT checkout `b4f7b18eb1432a79005c70446beb98e9ffa1987f` with the Rust extension
built from `e496305053fc2d3cbc035ecb9c5b560fe5dc3107` on Linux/Python 3.14.10. The
standalone executable passed all three continuations and five negative
controls described above. The three trajectories retained their inodes,
with exact positions, cells and times at every requested step. The two
self-contained outputs retained all 38,280 atoms, 26,419 bonds and state
0. The MolSysMT regression passed 1,571 tests with pytest-receptor.

Members of `moli-users` can use the independent CPU, double-precision
build with HDF5 1.14.6 in the versioned prefix.

```bash
gromacs_prefix=/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-h5msm-766-restart-double
env -i PATH=/usr/bin:/bin LC_ALL=C "$gromacs_prefix/bin/gmx_d" --version
(cd "$gromacs_prefix" && sha256sum --quiet -c SHA256SUMS)
```

The shared executable reports its own data prefix and resolves its
GROMACS and FFTW libraries there. This prefix uses the host HDF5 runtime.
The [build and receiving recipe](qualification/ixtlilton-checkpoint-build.md)
uses the same input TPR and template as the first run. The input hashes,
receipt, reference TRR, one recovered H5MSM, test reports and
relocated Recorda journal index are under
`/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-h5msm-full-restart-20261221`.
[MolSysMT #766](https://git.uibcdf.org/MolI/molsysmt/issues/766).

The local patch adds a compiled output type at the full-precision
`mdrun` dispatch and extends checkpoint bookkeeping for H5MSM. The
qualified scope is one CPU rank and a fixed chemical state with positions,
cell, time and step. The optional template supplies the stable topology
and projected bond/state inventory. Velocities, forces and the complete
TPR parameter tables remain outside this profile. Keep the three layers
versioned together and replay the reader and restart controls when moving
to another GitLab revision. Any upstream discussion should establish how
GROMACS wants to support additional trajectory formats and own their
checkpoint data.

## Native TPX 140 receiving

GitLab `main` at `05a553da8ab70cec2657bb669adbc3927ba42d64` generated
a release-tagged TPX 140, generation 29, with 8-byte reals. The probe
calls GROMACS `grompp` on the bundled topology and checks its `dump`
and `editconf` against MolSysMT's native reader.

```bash
prefix=/fast_data_2/MolI/gromacs-integration/local_data/builds/05a553da8-hdf5-double
export PYTHONPATH="$molsysmt_checkout"
mkdir -p "$run_dir/recorda"
export RECORDA_JOURNAL_DIR="$run_dir/recorda"
python -B "$integration_checkout/qualification/verify_gitlab_main_tpr.py" \
    "$prefix/bin/gmx_d" "$molsysmt_checkout/molsysmt/data/gromacs" "$run_dir/tpx140"
```

All 38,280 particle labels, 11,883 molecule occurrences and 26,419
chemical edges agreed with the independent references. The box and
coordinates agreed at GROMACS dump precision and the velocities were
identical. The portable parameter table and particle map matched their
fingerprints from the bundled release TPR. The full run settings remain
in the TPR.

The fixture, producer identities, commands, diagnostic log, Recorda
journal and pytest-receptor report are in
`/fast_data_2/MolI/gromacs-integration/local_data/benchmarks/187l-tpx140-native-20261221`.
The receipt and its manifest are verified by `SHA256SUMS`.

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
