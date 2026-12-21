"""Measure three GROMACS routes to the same self-contained 187L H5MSM."""

import argparse
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

import h5py
import numpy as np
import recorda
from compare_187l_trajectory_formats import (
    FIELDS,
    READERS,
    check_structures,
    digest,
    produce,
)
from verify_187l_h5msm_inventory import match_stored_group
from verify_187l_h5msm_output import CPU_OPTIONS

import molsysmt as msm
from molsysmt._private.h5msm_storage.trajectory import TrajectoryWriter
from molsysmt.native import Structures

FORMATS = ("trr", "h5md", "h5msm")


def sync(path):
    with path.open("rb") as stream:
        os.fsync(stream.fileno())


def transfer(tpr, input_path, output, block_size):
    """Project geometry into a file with the fixed inventory from the same TPR."""
    start = perf_counter()
    model = msm.convert(tpr, to_form="molsysmt.MolSys")
    inventory = perf_counter() - start
    start = perf_counter()
    writer = TrajectoryWriter(
        output, n_atoms=model.topology.n_atoms, fields=tuple(FIELDS), topology=model.topology,
        chemical_states=model.chemical_states, compression=None,
    )
    initialization = perf_counter() - start
    decoding = appending = 0.0
    try:
        with READERS[input_path.suffix[1:]](input_path) as reader:
            for first in range(0, len(reader), block_size):
                rows = list(range(first, min(first + block_size, len(reader))))
                start = perf_counter()
                data = reader.read_structures(structure_indices=rows)
                block = Structures(**{name: getattr(data, name) for name in FIELDS})
                decoding += perf_counter() - start
                start = perf_counter()
                writer.append(block)
                appending += perf_counter() - start
            assert writer.n_structures == len(reader)
    finally:
        writer.close()
    start = perf_counter()
    sync(output)
    print(json.dumps({
        "inventory_s": inventory, "initialize_s": initialization,
        "input_decode_s": decoding, "append_flush_s": appending, "fsync_s": perf_counter() - start,
    }))


def measure_python(work, name, script, arguments, *, timeout=90):
    rss_path = work / f"{name}.rss"
    stdout = work / f"{name}.json"
    command = [
        "/usr/bin/time", "-f", "%M", "-o", rss_path,
        sys.executable, "-B", script, *map(str, arguments),
    ]
    start = perf_counter()
    result = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    elapsed = perf_counter() - start
    stdout.write_text(result.stdout)
    (work / f"{name}.stderr").write_text(result.stderr)
    if result.returncode:
        raise RuntimeError(result.stderr[-4000:])
    return elapsed, int(rss_path.read_text()), json.loads(result.stdout)


def readback(output, template, expected, steps):
    start = perf_counter()
    model, journal = msm.convert(output, to_form="molsysmt.MolSys", return_recorda=True)
    elapsed = perf_counter() - start
    assert model.topology.n_atoms == 38280 and model.chemical_states.n_chemical_states == 1
    assert msm.get(model, n_bonds=True) == 26419
    check_structures(model.structures, expected, compare_id_labels=True)
    np.testing.assert_array_equal(np.asarray(model.structures.structure_id, dtype=int), steps)
    np.testing.assert_array_equal(
        msm.get(model, structure_chemical_state_index=True), np.zeros(len(steps), dtype=np.int64),
    )
    with h5py.File(template) as source, h5py.File(output) as target:
        for domain in ("topology", "chemical_states"):
            match_stored_group(source[domain], target[domain])
    assert recorda.inspect_operation(journal.journal_path, journal.operation_id).operations
    return elapsed, {"path": str(journal.journal_path), "operation_id": journal.operation_id}


def benchmark(args):
    gmx, tpr, work = (path.resolve() for path in (args.gmx, args.tpr, args.work))
    work.mkdir()
    prepare = args.prepare.resolve()
    steps = np.arange(0, args.steps + 1, 10)
    flags = ["-nsteps", str(args.steps), "-deffnm", "187l", *CPU_OPTIONS]
    repeats = []
    for run in range(args.repetitions):
        case = work / f"repeat-{run + 1}"
        case.mkdir()
        sequence = FORMATS[run:] + FORMATS[:run]
        template = case / "187l.h5msm-template"
        prepare_s, prepare_rss, prepared = measure_python(
            case, "template", prepare, [tpr, template],
        )
        assert prepared["tpr_sha256"] == digest(tpr)
        metrics = {}
        paths = {}
        for kind in sequence:
            print(f"Repeat {run + 1} {kind}: GROMACS", flush=True)
            options = ["-h5msm-template", str(template)] if kind == "h5msm" else []
            paths[kind], metrics[kind] = produce(gmx, tpr, case, kind, flags + options)
            assert metrics[kind]["gmx_write_trajectory_calls"] == len(steps)
        assert len({metric["xtc_sha256"] for metric in metrics.values()}) == 1
        assert len({metric["potential_xvg_sha256"] for metric in metrics.values()}) == 1
        for kind in sequence:
            original = paths[kind]
            measure = metrics[kind]
            final = original.with_suffix(".h5msm")
            conversion_s = conversion_rss = 0
            if kind != "h5msm":
                conversion_s, conversion_rss, transfer_phases = measure_python(
                    original.parent, "transfer", __file__,
                    ["transfer", tpr, original, final, args.block_size],
                )
                measure["transfer_phases"] = transfer_phases
            base_s = measure["gmx_elapsed_s"] + measure["post_close_trajectory_fsync_s"] + conversion_s
            measure.update(
                transfer_process_s=conversion_s, transfer_peak_rss_kib=conversion_rss,
                end_to_end_reused_template_s=base_s,
                end_to_end_first_run_s=base_s + (prepare_s if kind == "h5msm" else 0.0),
                final_h5msm_bytes=final.stat().st_size, final_h5msm_sha256=digest(final),
            )
        expected = msm.convert(paths["trr"], to_form="molsysmt.Structures")
        for kind in sequence:
            print(f"Repeat {run + 1} {kind}: H5MSM readback", flush=True)
            elapsed, journal = readback(paths[kind].with_suffix(".h5msm"), template, expected, steps)
            metrics[kind].update(public_readback_s=elapsed, readback_recorda=journal)
        repeats.append({
            "order": sequence, "template_process_s": prepare_s,
            "template_peak_rss_kib": prepare_rss, "template": prepared, "formats": metrics,
        })
    numeric = [key for key, value in repeats[0]["formats"]["h5msm"].items() if isinstance(value, (int, float))]
    medians = {
        kind: {key: median(row["formats"][kind][key] for row in repeats) for key in numeric}
        for kind in FORMATS
    }
    report = {
        "host": platform.node(), "python_version": platform.python_version(),
        "hdf5_version": h5py.version.hdf5_version,
        "molsysmt_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=Path(msm.__file__).resolve().parents[1], text=True,
        ).strip(),
        "gmx_sha256": digest(gmx), "libgromacs_d_sha256": digest(gmx.parent.parent / "lib/libgromacs_d.so"),
        "tpr_sha256": digest(tpr), "mdrun_flags": flags,
        "block_size": args.block_size, "n_atoms": 38280, "n_bonds": 26419,
        "steps": steps.tolist(), "exact_fields": list(FIELDS),
        "template_median_s": median(row["template_process_s"] for row in repeats),
        "repetitions": repeats, "medians": medians,
    }
    (work / "benchmark.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report["medians"], indent=2, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="operation", required=True)
    run = commands.add_parser("benchmark")
    for name in ("gmx", "tpr", "prepare", "work"):
        run.add_argument(name, type=Path)
    run.add_argument("--steps", type=int, default=200)
    run.add_argument("--repetitions", type=int, default=3, choices=range(1, 4))
    run.add_argument("--block-size", type=int, default=4)
    child = commands.add_parser("transfer")
    for name in ("tpr", "input", "output"):
        child.add_argument(name, type=Path)
    child.add_argument("block_size", type=int)
    parsed = parser.parse_args()
    if parsed.block_size <= 0:
        parser.error("The block size must be positive.")
    if parsed.operation == "transfer":
        transfer(parsed.tpr, parsed.input, parsed.output, parsed.block_size)
    elif parsed.steps >= 20 and parsed.steps % 10 == 0:
        benchmark(parsed)
    else:
        parser.error("Use at least 20 steps in multiples of 10.")
