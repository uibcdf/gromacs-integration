"""Comparing GROMACS trajectory output and blockwise H5MSM transfer for 187L."""

import argparse
import json
import os
import platform
import re
import resource
import subprocess
from hashlib import file_digest
from pathlib import Path
from statistics import median
from time import perf_counter

import h5py
import numpy as np
import recorda

import molsysmt as msm
from molsysmt._private.h5msm_storage.trajectory import TrajectoryWriter
from molsysmt.native import Structures
from molsysmt.native.h5md_file_handler import H5mdFileHandler
from molsysmt.native.trr_file_handler import TrrFileHandler

FIELDS = {"structure_id": None, "time": "ps", "coordinates": "nm", "box": "nm"}
READERS = {"trr": TrrFileHandler, "h5md": H5mdFileHandler}


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def command(args, work, name, input_text=None):
    start = perf_counter()
    env = {
        "HOME": os.environ["HOME"], "PATH": "/usr/bin:/bin", "LC_ALL": "C",
        "GMX_MAXBACKUP": "-1", "OMP_NUM_THREADS": "1",
    }
    log = work / f"{name}.stdout"
    with log.open("w") as stream:
        result = subprocess.run(
            args, cwd=work, env=env, input=input_text, text=True, timeout=95,
            stdout=stream, stderr=subprocess.STDOUT,
        )
    elapsed = perf_counter() - start
    if result.returncode:
        raise RuntimeError(log.read_text()[-3500:])
    return elapsed


def produce(gmx, tpr, pair, kind, flags):
    work = pair / kind
    work.mkdir(parents=True)
    trajectory = work / f"187l.{kind}"
    run_seconds = command(
        ["/usr/bin/time", "-f", "%M", "-o", "gmx-max-rss-kib.txt",
         gmx, "mdrun", "-s", tpr, "-o", trajectory.name, *flags],
        work, "mdrun",
    )
    log = (work / "187l.log").read_text()
    assert "Using 1 MPI thread" in log and "Using 1 OpenMP thread" in log
    assert "LINCS WARNING" not in log and "SETTLE WARNING" not in log
    activity = re.search(
        r"^\s*Write traj\.\s+1\s+1\s+(\d+)\s+([\d.]+)\s+",
        log, re.MULTILINE,
    )
    if activity is None:
        raise RuntimeError(f"GROMACS did not report its trajectory write activity in {work}")
    start = perf_counter()
    with trajectory.open("rb") as stream:
        os.fsync(stream.fileno())
    sync = perf_counter() - start
    command(
        [gmx, "energy", "-f", "187l.edr", "-o", "potential.xvg", "-xvg", "none", "-dp"],
        work, "energy", "Potential\n0\n",
    )
    return trajectory, {
        "gmx_elapsed_s": run_seconds,
        "gmx_write_trajectory_activity_s": float(activity[2]),
        "gmx_write_trajectory_calls": int(activity[1]),
        "post_close_trajectory_fsync_s": sync,
        "gmx_peak_rss_kib": int((work / "gmx-max-rss-kib.txt").read_text()),
        "trajectory_bytes": trajectory.stat().st_size,
        "trajectory_sha256": digest(trajectory),
        "xtc_sha256": digest(work / "187l.xtc"),
        "potential_xvg_sha256": digest(work / "potential.xvg"),
    }


def values(structure, field, unit):
    data = getattr(structure, field)
    return data if unit is None else msm.pyunitwizard.get_value(data, to_unit=unit)


def check_structures(actual, expected, *, compare_id_labels=False):
    for field, unit in FIELDS.items():
        actual_values = values(actual, field, unit)
        expected_values = values(expected, field, unit)
        if compare_id_labels and field == "structure_id":
            actual_values = np.asarray(actual_values, dtype=str)
            expected_values = np.asarray(expected_values, dtype=str)
        np.testing.assert_array_equal(actual_values, expected_values, err_msg=field)


def compare_trajectories(paths, steps, n_atoms, chunks):
    with TrrFileHandler(paths["trr"]) as trr, H5mdFileHandler(paths["h5md"]) as h5md:
        assert trr.n_atoms == h5md.n_atoms == n_atoms
        assert len(trr) == len(h5md) == len(steps)
        with h5py.File(paths["h5md"]) as source:
            particles = next(iter(source["particles"].values()))
            force = particles["force/value"]
            np.testing.assert_array_equal(particles["force/step"][:], steps)
            assert particles["position/value"].dtype.itemsize == force.dtype.itemsize == 8
            for rows in chunks:
                left = trr.read_structures(structure_indices=rows)
                right = h5md.read_structures(structure_indices=rows)
                check_structures(left, right)
                np.testing.assert_array_equal(left.structure_id, steps[rows])
                assert left.velocities is None and right.velocities is None
                native = trr.read(rows)
                assert np.all(native["precision_bytes"] == 8)
                np.testing.assert_array_equal(
                    particles["force/time"][rows], values(left, "time", "ps"),
                )
                np.testing.assert_array_equal(force[rows], native["forces"])
    energies = [
        np.loadtxt(path.parent / "potential.xvg", ndmin=2) for path in paths.values()
    ]
    np.testing.assert_array_equal(energies[0], energies[1])
    assert len(energies[0]) == len(steps)


def transfer(kind, path, model, chunks, compression):
    target = path.parent / "187l.h5msm"
    start = perf_counter()
    writer = TrajectoryWriter(
        target, n_atoms=model.topology.n_atoms, fields=tuple(FIELDS),
        topology=model.topology, chemical_states=model.chemical_states,
        compression=compression,
    )
    initialization = perf_counter() - start
    decoding = writing = closing = verification = 0.0
    try:
        start = perf_counter()
        reader = READERS[kind](path)
        opening = perf_counter() - start
        with reader:
            for rows in chunks:
                start = perf_counter()
                block = reader.read_structures(structure_indices=rows)
                # Both transports hand the writer the same Structures fields.
                block = Structures(**{field: getattr(block, field) for field in FIELDS})
                decoding += perf_counter() - start
                start = perf_counter()
                writer.append(block)
                writing += perf_counter() - start
    finally:
        start = perf_counter()
        writer.close()
        closing = perf_counter() - start
    assert writer.n_structures == sum(map(len, chunks))
    start = perf_counter()
    with target.open("rb") as stream:
        os.fsync(stream.fileno())
    sync = perf_counter() - start
    with READERS[kind](path) as reader:
        for rows in chunks:
            start = perf_counter()
            actual = msm.convert(
                target, to_form="molsysmt.Structures", structure_indices=rows,
            )
            verification += perf_counter() - start
            check_structures(actual, reader.read_structures(structure_indices=rows))
    reopened = msm.convert(target, to_form="molsysmt.Topology")
    for field in ("atom_name", "group_index"):
        np.testing.assert_array_equal(
            reopened.atoms[field].to_numpy(), model.topology.atoms[field].to_numpy(),
        )
    return {
        "h5msm_initialization_s": initialization, "source_open_s": opening,
        "source_decode_s": decoding, "h5msm_append_flush_s": writing,
        "h5msm_close_s": closing, "post_close_h5msm_fsync_s": sync,
        "h5msm_public_read_s": verification, "h5msm_bytes": target.stat().st_size,
        "h5msm_sha256": digest(target),
    }


def record_control(paths, tpr, chunks):
    rows = [chunks[-1][-1], 0, chunks[-1][-1]]
    id_dtypes = {}
    for kind, path in paths.items():
        model, view = msm.convert(
            [tpr, path], structure_indices=rows,
            to_form="molsysmt.MolSys", return_recorda=True,
        )
        expected = msm.convert(path.parent / "187l.h5msm",
                               structure_indices=rows, to_form="molsysmt.Structures")
        check_structures(model.structures, expected, compare_id_labels=True)
        id_dtypes[kind] = str(np.asarray(model.structures.structure_id).dtype)
        entry = recorda.inspect_operation(view.journal_path, view.operation_id)
        assert entry.operations
        with READERS[kind](path) as reader:
            check_structures(
                model.structures, reader.read_structures(structure_indices=rows),
                compare_id_labels=True,
            )
    return rows, id_dtypes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gmx", type=Path)
    parser.add_argument("tpr", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--pairs", type=int, default=2)
    parser.add_argument("--chunk", type=int, default=4)
    args = parser.parse_args()
    if not (args.steps >= 20 and args.steps % 10 == 0 and 1 <= args.pairs <= 4 and args.chunk > 0):
        parser.error("Use a positive chunk, 1–4 pairs and at least 20 steps in multiples of 10.")
    tpr = args.tpr.resolve()
    gmx = args.gmx.resolve()
    work = args.work.resolve()
    work.mkdir()
    flags = [
        "-nsteps", str(args.steps), "-deffnm", "187l", "-ntmpi", "1", "-ntomp", "1",
        "-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu", "-notunepme",
        "-reprod",
    ]
    command([gmx, "--version"], work, "version")
    model = msm.convert(tpr, to_form="molsysmt.MolSys")
    steps = np.arange(0, args.steps + 1, 10)
    chunks = [list(range(start, min(start + args.chunk, len(steps))))
              for start in range(0, len(steps), args.chunk)]
    receipts = []
    for index in range(args.pairs):
        pair = work / f"pair-{index + 1}"
        order = ("trr", "h5md") if index % 2 == 0 else ("h5md", "trr")
        paths = {}
        stats = {}
        for kind in order:
            print(f"Pair {index + 1} {kind}: GROMACS", flush=True)
            paths[kind], stats[kind] = produce(gmx, tpr, pair, kind, flags)
            assert stats[kind]["gmx_write_trajectory_calls"] == len(steps)
        compare_trajectories(paths, steps, model.topology.n_atoms, chunks)
        assert stats["trr"]["xtc_sha256"] == stats["h5md"]["xtc_sha256"]
        for kind in order:
            print(f"Pair {index + 1} {kind}: H5MSM", flush=True)
            stats[kind].update(transfer(kind, paths[kind], model, chunks, compression=None))
        rows, id_dtypes = record_control(paths, tpr, chunks)
        receipts.append({
            "order": order, "formats": stats, "recorda_selected_rows": rows,
            "composed_structure_id_dtypes": id_dtypes,
        })
    first = receipts[0]["formats"]["trr"]
    metric_keys = [key for key, value in first.items() if isinstance(value, (int, float))]
    report = {
        "gromacs_sha256": digest(gmx), "tpr_sha256": digest(tpr),
        "molsysmt_source_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=Path(msm.__file__).resolve().parents[1], text=True,
        ).strip(),
        "molsysmt_rust_sha256": digest(Path(msm._rust.__file__)),
        "python": platform.python_version(), "h5py": h5py.__version__,
        "hdf5": h5py.version.hdf5_version, "numpy": np.__version__,
        "host": platform.node(), "kernel": platform.release(), "chunk": args.chunk,
        "n_particles": model.topology.n_atoms, "steps": steps.tolist(),
        "mdrun_flags": flags, "pairs": receipts,
        "python_peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "medians": {
            kind: {
                key: median(row["formats"][kind][key] for row in receipts)
                for key in metric_keys
            }
            for kind in READERS
        },
        "exact_parity": ["atom_order", "positions", "box", "step", "time", "force", "potential"],
        "transfer_fields": list(FIELDS), "transfer_compression": "none",
        "sampling": "Same TPR, 10 steps between observations, alternating format order",
        "timing": (
            "Native writer buffering, final fsync measured outside engine elapsed time. "
            "GROMACS Write traj. covers shared outputs including XTC. "
            "Transfer uses warm OS cache after parity validation and flushes each block."
        ),
    }
    (work / "benchmark.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report["medians"], indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
