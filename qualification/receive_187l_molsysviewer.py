"""Build a standalone MolSysViewer check from the GROMACS-written 187L H5MSM."""

import argparse
import json
import subprocess
from hashlib import file_digest
from pathlib import Path

import molsysviewer as msv
import numpy as np
import pandas as pd

import molsysmt as msm


def fingerprint(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def module_info(package):
    source = Path(package.__file__).resolve()
    found = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source.parent, text=True)
    return {"source": str(source), "git_revision": found.strip()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5msm", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    source = args.h5msm.resolve()
    args.work.mkdir()
    reference = msm.convert(source, to_form="molsysmt.MolSys")
    reference_xyz = msm.pyunitwizard.get_value(reference.structures.coordinates, to_unit="angstrom")
    rows = [reference.structures.n_structures - 1, 0, 2]
    witness = sorted(set(
        [0, 1, 38279, 38278] + np.argsort(
            np.max(np.abs(reference_xyz[rows] - reference_xyz[0]), axis=(0, 2))
        )[-12:].tolist()
    ))
    html = args.work / "187l.html"
    with msm.view(source) as view:
        received = view.molsys
        for field in ("atoms", "groups", "molecules", "chains", "entities"):
            pd.testing.assert_frame_equal(getattr(received.topology, field), getattr(reference.topology, field))
        target_pairs = msm.get(reference, element="bond", bonded_atom_pairs=True)
        np.testing.assert_array_equal(msm.get(received, element="bond", bonded_atom_pairs=True), target_pairs)
        assert msm.get(received, structure_chemical_state_index=True) == [0] * len(reference_xyz)
        np.testing.assert_array_equal(received.structures.structure_id, reference.structures.structure_id)
        np.testing.assert_array_equal(
            msm.pyunitwizard.get_value(received.structures.coordinates, to_unit="angstrom"), reference_xyz,
        )
        model_report = {
            "n_atoms": received.topology.n_atoms, "n_bonds": len(target_pairs),
            "steps": [int(value) for value in received.structures.structure_id],
            "n_structures": received.structures.n_structures,
        }
        view.export.html(html, include_popout=False)
    fixture = {
        "input_h5msm_sha256": fingerprint(source), "export_sha256": fingerprint(html),
        "molsysmt": module_info(msm), "molsysviewer": module_info(msv),
        "viewer_runtime_sha256": fingerprint(Path(msv.__file__).resolve().parent / "viewer.js"),
        "model": model_report,
        "witness_indices": witness,
        "navigation_order": [0, *rows, 0],
        "xyz_angstrom": {str(idx): reference_xyz[idx, witness].tolist() for idx in [0, *rows]},
    }
    (args.work / "fixture.json").write_text(json.dumps(fixture, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
