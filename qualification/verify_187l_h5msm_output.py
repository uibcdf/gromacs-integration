"""Qualify direct GROMACS H5MSM output and a checkpoint restart into a new part."""

import argparse
import json
import os
import platform
import shutil
import subprocess
from hashlib import file_digest
from pathlib import Path

import h5py
import numpy as np
import recorda

import molsysmt as msm

CPU_OPTIONS = [
    "-ntmpi", "1", "-ntomp", "1", "-nb", "cpu", "-pme", "cpu", "-bonded", "cpu",
    "-update", "cpu", "-notunepme", "-reprod",
]
FIELDS = {"coordinates": "nm", "box": "nm", "time": "ps"}


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def gromacs(executable, directory, name, arguments, expected_error=None):
    directory.mkdir(parents=True, exist_ok=True)
    env = {
        "HOME": os.environ["HOME"], "PATH": "/usr/bin:/bin", "LC_ALL": "C",
        "OMP_NUM_THREADS": "1", "GMX_MAXBACKUP": "-1",
    }
    result = subprocess.run(
        [str(executable), *map(str, arguments)], cwd=directory, env=env,
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=100,
    )
    (directory / f"{name}.stdout").write_text(result.stdout)
    if expected_error is None:
        if result.returncode:
            raise RuntimeError(result.stdout[-6000:])
        if "LINCS WARNING" in result.stdout or "SETTLE WARNING" in result.stdout:
            raise AssertionError("GROMACS reported a constraint warning.")
    elif not result.returncode or expected_error not in " ".join(result.stdout.split()):
        raise AssertionError(result.stdout[-6000:])
    return result.returncode


def g96_labels(path):
    """Read the presented particle labels independently of the MolSysMT TPR adapter."""
    lines = path.read_text().splitlines()
    start = lines.index("POSITION") + 1
    stop = lines.index("END", start)
    return [tuple(line.split()[:-3]) for line in lines[start:stop]]


def prepare_coordinate_tpr(gmx, work, source):
    mdp = json.loads((source / "187l.json").read_text())["trajectory_mdp"]
    assert mdp.count("nstfout = 10\n") == mdp.count("nsteps = 20\n") == 1
    mdp = mdp.replace("nsteps = 20\n", "nsteps = 40\n")
    mdp = mdp.replace("nstfout = 10\n", "nstfout = 0\nnstvout = 0\n")
    work.mkdir()
    (work / "coordinates.mdp").write_text(mdp)
    original = source / "187l.tpr"
    gromacs(gmx, work, "editconf-source", ["editconf", "-f", original, "-o", "source.g96"])
    gromacs(
        gmx, work, "grompp",
        ["grompp", "-f", "coordinates.mdp", "-c", "source.g96", "-p", source / "187l.top",
         "-o", "coordinates.tpr", "-po", "effective.mdp"],
    )
    coordinate_tpr = work / "coordinates.tpr"
    gromacs(
        gmx, work, "editconf-compiled",
        ["editconf", "-f", coordinate_tpr, "-o", "compiled.g96"],
    )
    source_labels = g96_labels(work / "source.g96")
    assert len(source_labels) == 38280
    assert source_labels == g96_labels(work / "compiled.g96")
    return coordinate_tpr


def run_dynamics(gmx, work, tpr, output, nsteps, options=(), name="mdrun", error=None):
    duration = [] if nsteps is None else ["-nsteps", nsteps]
    return gromacs(
        gmx, work, name,
        ["mdrun", "-s", tpr, "-deffnm", "187l", "-o", output,
         *duration, *CPU_OPTIONS, *options],
        expected_error=error,
    )


def values(structures, field):
    return msm.pyunitwizard.get_value(getattr(structures, field), to_unit=FIELDS[field])


def compare_structures(left, right, *, tolerance=0):
    np.testing.assert_array_equal(
        np.asarray(left.structure_id, dtype=str), np.asarray(right.structure_id, dtype=str),
    )
    maximum = {}
    for field in FIELDS:
        current = values(left, field)
        expected = values(right, field)
        np.testing.assert_allclose(current, expected, rtol=0, atol=tolerance, err_msg=field)
        maximum[field] = float(np.max(np.abs(current - expected)))
    return maximum


def inspect_contract(path, count):
    with h5py.File(path, "r") as file:
        attrs = dict(file.attrs)
        assert attrs["type"] == "h5msm" and attrs["version"] == "1.0"
        assert attrs["creator"] == "GROMACS" and attrs["created_at"].endswith("Z")
        assert set(file) == {"structures"}
        structures = file["structures"]
        assert structures.attrs["schema_version"] == 1
        assert structures.attrs["n_atoms"] == 38280
        assert structures.attrs["n_structures"] == count
        assert set(structures) == {"coordinates", "box", "time", "structure_id"}
        assert structures["structure_id"].dtype == np.dtype("int64")
        for field, unit in FIELDS.items():
            dataset = structures[field]
            assert dataset.attrs["unit"] == unit and dataset.dtype == np.dtype("float64")
        assert structures["coordinates"].shape == (count, 38280, 3)
        assert structures["box"].shape == (count, 3, 3)
    return attrs


def check_public_replay(tpr, path, expected):
    rows = [expected.n_structures - 1, 0, expected.n_structures - 1]
    atoms = [38279, 0, 17]
    subset = msm.convert(
        path, to_form="molsysmt.Structures", selection=atoms, structure_indices=rows,
    )
    chunks = [
        dict(chunk)
        for chunk in msm.Iterator(
            path, selection=atoms, structure_indices=rows, chunk=2,
            coordinates=True, box=True, time=True, structure_id=True,
            output_type="dictionary",
        )
    ]
    assert len(chunks) == 2
    # Use named values from the iterator so field ordering is independent of the call site.
    for field, dataset in {**FIELDS, "structure_id": None}.items():
        entries = [chunk[field] for chunk in chunks]
        if dataset is None:
            actual = np.concatenate(entries)
            np.testing.assert_array_equal(actual, subset.structure_id)
        else:
            actual = np.concatenate([
                msm.pyunitwizard.get_value(entry, to_unit=dataset) for entry in entries
            ])
            np.testing.assert_array_equal(actual, values(subset, field))
    expected_positions = values(expected, "coordinates")[rows][:, atoms]
    np.testing.assert_array_equal(values(subset, "coordinates"), expected_positions)
    compound, view = msm.convert(
        [tpr, path], to_form="molsysmt.MolSys", structure_indices=rows, return_recorda=True,
    )
    original_topology = msm.convert(tpr, to_form="molsysmt.Topology")
    np.testing.assert_array_equal(compound.topology.atoms.atom_name, original_topology.atoms.atom_name)
    selected = msm.convert(path, to_form="molsysmt.Structures", structure_indices=rows)
    compare_structures(compound.structures, selected)
    evidence = recorda.inspect_operation(view.journal_path, view.operation_id)
    assert evidence.operations
    return {"structure_indices": rows, "atom_selection": atoms, "journal": str(view.journal_path)}


def snapshot_engine_outputs(directory):
    return {
        path.name: sha256(path)
        for path in directory.iterdir()
        if path.is_file() and path.suffix != ".stdout"
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gmx", type=Path)
    parser.add_argument("demo_dir", type=Path)
    parser.add_argument("workdir", type=Path)
    args = parser.parse_args()
    gmx = args.gmx.resolve()
    source = args.demo_dir.resolve()
    work = args.workdir.resolve()
    work.mkdir()
    tpr = prepare_coordinate_tpr(gmx, work / "preparation", source)
    original_tpr = source / "187l.tpr"

    run_dynamics(gmx, work / "reference", tpr, "trajectory.trr", None)
    run_dynamics(gmx, work / "direct", tpr, "trajectory.h5msm", None)
    trr = work / "reference/trajectory.trr"
    h5msm = work / "direct/trajectory.h5msm"
    reference = msm.convert(trr, to_form="molsysmt.Structures")
    direct = msm.convert(h5msm, to_form="molsysmt.Structures")
    np.testing.assert_array_equal(direct.structure_id, [0, 10, 20, 30, 40])
    exact = compare_structures(direct, reference)
    attrs = inspect_contract(h5msm, 5)
    replay = check_public_replay(original_tpr, h5msm, reference)

    restart_directory = work / "restart"
    run_dynamics(gmx, restart_directory, tpr, "trajectory.h5msm", 20)
    original_part = restart_directory / "trajectory.h5msm"
    first_hash = sha256(original_part)
    initial_outputs = snapshot_engine_outputs(restart_directory)
    add_options = ["-cpi", "187l.cpt"]
    append_exit = run_dynamics(
        gmx, restart_directory, tpr, "trajectory.h5msm", None,
        options=add_options, name="reject-append",
        error="H5MSM output requires -noappend when restarting from a checkpoint.",
    )
    assert snapshot_engine_outputs(restart_directory) == initial_outputs
    run_dynamics(
        gmx, restart_directory, tpr, "trajectory.h5msm", None,
        options=[*add_options, "-noappend"], name="resume",
    )
    assert sha256(original_part) == first_hash
    resumed_part, = restart_directory.glob("trajectory.part*.h5msm")
    restarted = {}
    for path in (original_part, resumed_part):
        part = msm.convert(path, to_form="molsysmt.Structures")
        inspect_contract(path, part.n_structures)
        steps = part.structure_id.tolist()
        assert steps and steps == sorted(set(steps))
        rows = [reference.structure_id.tolist().index(step) for step in steps]
        expected = msm.convert(trr, to_form="molsysmt.Structures", structure_indices=rows)
        restarted[path.name] = {
            "steps": steps, "max_abs_error": compare_structures(part, expected, tolerance=1e-11),
            "sha256": sha256(path),
        }
    initial_steps = restarted[original_part.name]["steps"]
    resumed_steps = restarted[resumed_part.name]["steps"]
    assert initial_steps == [0, 10, 20]
    assert resumed_steps in ([20, 30, 40], [30, 40])

    force_exit = run_dynamics(
        gmx, work / "force-rejected", original_tpr, "trajectory.h5msm", 20,
        error="H5MSM requires dynamics with nstxout > 0 and nstvout = nstfout = 0.",
    )
    assert not (work / "force-rejected/trajectory.h5msm").exists()
    existing_directory = work / "existing"
    existing_directory.mkdir()
    existing = existing_directory / "trajectory.h5msm"
    shutil.copyfile(h5msm, existing)
    existing_exit = run_dynamics(
        gmx, existing_directory, tpr, "trajectory.h5msm", 20,
        error="H5MSM output requires a new trajectory file.",
    )
    assert sha256(existing) == sha256(h5msm)
    assert not (existing_directory / "187l.log").exists()

    incomplete = work / "incomplete.h5msm"
    shutil.copyfile(h5msm, incomplete)
    with h5py.File(incomplete, "r+") as file:
        file["structures/box"].resize(4, axis=0)
    try:
        msm.convert(incomplete, to_form="molsysmt.Structures")
    except ValueError as error:
        assert "invalid shape" in str(error)
    else:
        raise AssertionError("MolSysMT accepted a truncated cell series.")

    report = {
        "binary_sha256": sha256(gmx),
        "molsysmt_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=Path(msm.__file__).resolve().parents[1], text=True,
        ).strip(),
        "python_version": platform.python_version(),
        "h5py_version": h5py.__version__,
        "root_attributes": attrs,
        "source_tpr_sha256": sha256(original_tpr), "coordinate_tpr_sha256": sha256(tpr),
        "n_atoms": direct.n_atoms, "steps": direct.structure_id.tolist(),
        "trr_sha256": sha256(trr), "h5msm_sha256": sha256(h5msm),
        "exact_control_max_abs_error": exact, "public_replay": replay,
        "restart_parts": restarted, "append_exit": append_exit, "force_exit": force_exit,
        "existing_file_exit": existing_exit, "incomplete_file_rejected": True,
    }
    (work / "receipt.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
