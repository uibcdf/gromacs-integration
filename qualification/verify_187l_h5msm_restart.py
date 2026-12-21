"""Replaying same-file GROMACS H5MSM recovery against uninterrupted 187L."""

import argparse
import json
import shutil
from pathlib import Path

import h5py
import numpy as np
from verify_187l_h5msm_inventory import check_inventory
from verify_187l_h5msm_output import (
    compare_structures,
    gromacs,
    run_dynamics,
    sha256,
    snapshot_engine_outputs,
)

import molsysmt as msm

NAME = "187l.h5msm"
CONTINUE = ["-cpi", "187l.cpt", "-append"]


def perturb_tail(trajectory):
    """Leaving an additional coordinate chunk without matching series or a row count."""
    with h5py.File(trajectory, "r+") as output:
        positions = output["structures/coordinates"]
        committed = output["structures"].attrs["n_structures"]
        assert positions.shape[0] == committed
        positions.resize(positions.shape[0] + 1, axis=0)
        positions[-1, 0] = np.nan


def lose_prefix(trajectory):
    with h5py.File(trajectory, "r+") as output:
        output["structures/coordinates"].resize(1, axis=0)


def check_rejection(
    gmx, work, initial, tpr, name, reason, *, modify=None, output=NAME, options=()
):
    clone = work / name
    shutil.copytree(initial, clone)
    if modify:
        modify(clone / NAME)
    original = snapshot_engine_outputs(clone)
    status = run_dynamics(
        gmx, clone, tpr, output, None, options=[*CONTINUE, *options],
        name="rejected", error=reason,
    )
    assert snapshot_engine_outputs(clone) == original
    return {"exit_code": status, "existing_outputs_unchanged": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("gmx", "tpr", "template", "other_tpr", "workdir"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    gmx, tpr, template, other_tpr, work = (
        getattr(args, name).resolve() for name in ("gmx", "tpr", "template", "other_tpr", "workdir")
    )
    work.mkdir()
    run_dynamics(gmx, work / "reference", tpr, "187l.trr", 40)
    reference = work / "reference/187l.trr"
    expected = msm.convert(reference, to_form="molsysmt.Structures")
    original = msm.convert(tpr, to_form="molsysmt.MolSys")
    assert expected.structure_id.tolist() == [0, 10, 20, 30, 40]

    initial = work / "initial"
    template_option = ["-h5msm-template", template]
    run_dynamics(gmx, initial, tpr, NAME, 20, options=template_option)
    original_cpt = sha256(initial / "187l.cpt")
    gromacs(gmx, initial, "checkpoint", ["dump", "-cp", "187l.cpt"])
    with h5py.File(initial / NAME, "r") as before:
        np.testing.assert_array_equal(before["structures/structure_id"][:], [0, 10, 20])

    accepted = {}
    for label, modify in (("clean", None), ("partial-tail", perturb_tail)):
        clone = work / label
        shutil.copytree(initial, clone)
        target = clone / NAME
        if modify:
            modify(target)
        stat = target.stat()
        initial_hash = sha256(target)
        run_dynamics(
            gmx, clone, tpr, NAME, None, options=[*CONTINUE, *template_option], name="resumed",
        )
        assert target.stat().st_ino == stat.st_ino
        assert sha256(target) != initial_hash
        assert not list(clone.glob("*.part*.h5msm"))
        accepted[label] = check_inventory(target, template, original, expected)
        accepted[label]["same_inode"] = True
        accepted[label]["before_sha256"] = initial_hash

    plain = work / "off-cadence-no-template"
    run_dynamics(gmx, plain, tpr, NAME, 15)
    plain_inode = (plain / NAME).stat().st_ino
    run_dynamics(gmx, plain, tpr, NAME, None, options=CONTINUE, name="resumed")
    assert (plain / NAME).stat().st_ino == plain_inode
    reopened = msm.convert(plain / NAME, to_form="molsysmt.Structures")
    accepted[plain.name] = {
        "steps": reopened.structure_id.tolist(), "same_inode": True,
        "max_abs_difference": compare_structures(reopened, expected),
    }

    def replace_trajectory(path):
        shutil.copyfile(work / "clean" / NAME, path)
        with h5py.File(path, "r+") as output:
            output.attrs.modify("created_at", "2026-12-21T00:00:00.000000000Z")

    def alter_boundary(path):
        with h5py.File(path, "r+") as output:
            steps = output["structures/structure_id"][:]
            assert steps.tolist() == [0, 10, 20]
            output["structures/coordinates"][1, 0, 0] += 0.01

    rejected = {
        "changed-boundary": check_rejection(
            gmx, work, initial, tpr, "changed-boundary", "retained boundary differs from the checkpoint",
            modify=alter_boundary,
        ),
        "incomplete-prefix": check_rejection(
            gmx, work, initial, tpr, "incomplete-prefix", "missing data from the committed checkpoint prefix",
            modify=lose_prefix,
        ),
        "different-trajectory": check_rejection(
            gmx, work, initial, tpr, "different-trajectory", "does not match the checkpoint",
            modify=replace_trajectory,
        ),
        "different-compiled-input": check_rejection(
            gmx, work, initial, other_tpr, "different-compiled-input", "does not match the checkpoint",
        ),
        "different-output-kind": check_rejection(
            gmx, work, initial, tpr, "different-output-kind", "disagree on H5MSM",
            output="wrong.trr",
        ),
    }
    assert sha256(initial / "187l.cpt") == original_cpt
    receipt = {
        "gromacs_sha256": sha256(gmx), "tpr_sha256": sha256(tpr),
        "template_sha256": sha256(template), "first_checkpoint_sha256": original_cpt,
        "reference_trr_sha256": sha256(reference), "accepted": accepted, "rejected": rejected,
    }
    (work / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
