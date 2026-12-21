"""Verify the 187L H5MSM inventory, geometry, chemical-state links and restart."""

import argparse
import json
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import recorda
from verify_187l_h5msm_output import (
    compare_structures,
    g96_labels,
    gromacs,
    run_dynamics,
    sha256,
    snapshot_engine_outputs,
)

import molsysmt as msm


def match_stored_group(template, output):
    """Compare every stored dataset and attribute in one copied domain."""
    assert set(template) == set(output)
    assert set(template.attrs) == set(output.attrs)
    for name, value in template.attrs.items():
        np.testing.assert_equal(output.attrs[name], value)
    for key, original in template.items():
        copied = output[key]
        assert type(original) is type(copied)
        if isinstance(original, h5py.Group):
            match_stored_group(original, copied)
        else:
            assert copied.dtype == original.dtype
            np.testing.assert_array_equal(copied[()], original[()])
            assert set(original.attrs) == set(copied.attrs)
            for name, value in original.attrs.items():
                np.testing.assert_equal(copied.attrs[name], value)


def check_inventory(path, template, original, geometry):
    # The receiver's only input is the H5MSM created by mdrun.
    model, journal = msm.convert(path, to_form="molsysmt.MolSys", return_recorda=True)
    reference = original.topology
    for name in ("atoms", "groups", "molecules", "entities", "chains"):
        pd.testing.assert_frame_equal(
            getattr(model.topology, name), getattr(reference, name), check_like=True,
        )
    assert model.chemical_states.n_chemical_states == original.chemical_states.n_chemical_states == 1
    assert model.chemical_states.n_atoms == reference.n_atoms == 38280
    bonds = msm.get(model, element="bond", bonded_atom_pairs=True)
    original_bonds = msm.get(original, element="bond", bonded_atom_pairs=True)
    np.testing.assert_array_equal(bonds, original_bonds)
    public_states = msm.get(model, structure_chemical_state_index=True)
    np.testing.assert_array_equal(public_states, np.zeros(model.structures.n_structures, dtype=int))
    differences = compare_structures(model.structures, geometry)
    with h5py.File(template, "r") as seed, h5py.File(path, "r") as written:
        assert set(written) == {"topology", "chemical_states", "structures", "associations"}
        for field in ("topology", "chemical_states"):
            match_stored_group(seed[field], written[field])
        state_link, = [
            link for link in written["associations"].values() if link.attrs["axis"] == "structure_state"
        ]
        assert state_link.attrs["source"] == "structures"
        assert state_link.attrs["target"] == "chemical_states"
        state_map = state_link["indices"]
        np.testing.assert_array_equal(state_map[:], public_states)
    recovered = recorda.inspect_operation(journal.journal_path, journal.operation_id)
    assert recovered.operations
    return {
        "sha256": sha256(path), "n_atoms": reference.n_atoms, "n_bonds": len(bonds),
        "steps": model.structures.structure_id.tolist(),
        "max_abs_difference": differences, "structure_to_state": list(map(int, public_states)),
        "read_journal": str(journal.journal_path), "read_operation_id": journal.operation_id,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gmx", type=Path)
    parser.add_argument("tpr", type=Path)
    parser.add_argument("template", type=Path)
    parser.add_argument("workdir", type=Path)
    args = parser.parse_args()
    gmx, tpr, template, work = [path.resolve() for path in (args.gmx, args.tpr, args.template, args.workdir)]
    work.mkdir()
    original = msm.convert(tpr, to_form="molsysmt.MolSys")
    opts = ["-h5msm-template", template]
    run_dynamics(gmx, work / "reference", tpr, "187l.trr", None)
    run_dynamics(gmx, work / "complete", tpr, "187l.h5msm", None, options=opts)
    trr = work / "reference/187l.trr"
    expected = msm.convert(trr, to_form="molsysmt.Structures")
    result = check_inventory(work / "complete/187l.h5msm", template, original, expected)
    assert result["steps"] == [0, 10, 20, 30, 40]

    # The old coordinate-only route remains available when no template is requested.
    run_dynamics(gmx, work / "coordinates-only", tpr, "187l.h5msm", 0)
    with h5py.File(work / "coordinates-only/187l.h5msm", "r") as file:
        assert set(file) == {"structures"}

    restart = work / "restart"
    run_dynamics(gmx, restart, tpr, "187l.h5msm", 20, options=opts)
    before = snapshot_engine_outputs(restart)
    suffix = ["-cpi", "187l.cpt"]
    append_exit = run_dynamics(
        gmx, restart, tpr, "187l.h5msm", None, options=[*opts, *suffix],
        name="append-rejected", error="H5MSM output requires -noappend when restarting from a checkpoint.",
    )
    assert before == snapshot_engine_outputs(restart)
    run_dynamics(
        gmx, restart, tpr, "187l.h5msm", None, options=[*opts, *suffix, "-noappend"],
        name="restart-new-part",
    )
    assert sha256(restart / "187l.h5msm") == before["187l.h5msm"]
    part, = restart.glob("187l.part*.h5msm")
    parts = {
        filename.name: check_inventory(
            filename, template, original,
            msm.convert(trr, to_form="molsysmt.Structures", structure_indices=rows),
        )
        for filename, rows in ((restart / "187l.h5msm", [0, 1, 2]), (part, [2, 3, 4]))
    }
    assert [entry["steps"] for entry in parts.values()] == [[0, 10, 20], [20, 30, 40]]

    wrong = work / "wrong"
    candidate = wrong / "same-particles-different-duration.tpr"
    gromacs(gmx, wrong, "convert-tpr", ["convert-tpr", "-s", tpr, "-o", candidate, "-nsteps", 30])
    assert sha256(candidate) != sha256(tpr)
    for name, input_tpr in (("original", tpr), ("candidate", candidate)):
        gromacs(gmx, wrong, f"editconf-{name}", ["editconf", "-f", input_tpr, "-o", f"{name}.g96"])
    assert g96_labels(wrong / "original.g96") == g96_labels(wrong / "candidate.g96")
    mismatch_exit = run_dynamics(
        gmx, wrong, candidate, "187l.h5msm", 0, options=opts,
        error="H5MSM template does not match the compiled TPR byte for byte.",
    )
    assert not (wrong / "187l.h5msm").exists()
    option_exit = run_dynamics(
        gmx, work / "wrong-format", tpr, "187l.trr", 0, options=opts,
        error="-h5msm-template requires -o with the .h5msm extension.",
    )
    assert not (work / "wrong-format/187l.trr").exists()

    summary = {
        "tpr_sha256": sha256(tpr), "template_sha256": sha256(template),
        "gromacs_sha256": sha256(gmx), "reference_trr_sha256": sha256(trr),
        "molsysmt_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=Path(msm.__file__).resolve().parents[1], text=True,
        ).strip(),
        "complete_h5msm": result, "restart": parts,
        "mismatch_exit": mismatch_exit, "append_exit": append_exit, "wrong_format_exit": option_exit,
    }
    (work / "receipt.json").write_text(json.dumps(summary, sort_keys=True, indent=2) + "\n")
    print(json.dumps(summary, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
