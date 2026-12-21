"""Comparing MolSysMT's native TPX 140 projection with GROMACS GitLab main."""

import argparse
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import recorda
from verify_187l_h5msm_output import g96_labels, prepare_coordinate_tpr, sha256

import molsysmt as msm
from molsysmt.native.tpr_file_handler import TprFileHandler


def dump_vectors(path):
    """Read displayed values and preserve their decimal rounding bounds."""
    entries = re.compile(r"^\s+(box|x|v)\[\s*(\d+)\]=\{([^}]+)\}$")
    rows = {key: [] for key in ("box", "x", "v")}
    bounds = {key: [] for key in rows}
    with path.open() as source:
        for line in source:
            match = entries.match(line)
            if match is None:
                continue
            name, index, vector = match.groups()
            fields = vector.split(",")
            assert int(index) == len(rows[name]) and len(fields) == 3
            rows[name].append([float(token) for token in fields])
            bounds[name].append([
                0.5 * 10.0 ** (int(token.strip().split("e")[1]) - 5) for token in fields
            ])
    return {key: (np.asarray(rows[key]), np.asarray(bounds[key])) for key in rows}


def verify(gmx, source, root):
    tpr = prepare_coordinate_tpr(gmx, root, source)
    dump = root / "dump.stdout"
    with dump.open("w") as stream, (root / "dump.stderr").open("w") as errors:
        subprocess.run(
            [str(gmx), "dump", "-s", str(tpr)], cwd=root, stdout=stream, stderr=errors,
            check=True, timeout=60,
        )
    header = TprFileHandler(tpr).read_header()
    assert (header["version"], header["generation"], header["precision_bytes"]) == (140, 29, 8)
    assert header["tag"] == "release" and "05a553d" in header["identifier"]

    model, journal = msm.convert(tpr, to_form="molsysmt.MolSys", return_recorda=True)
    assert recorda.inspect_operation(journal.journal_path, journal.operation_id).operations
    expected = msm.convert(source / "187l.tpr", to_form="molsysmt.MolSys")
    labels = g96_labels(root / "compiled.g96")
    atom_indices = model.topology.atoms["group_index"].to_numpy()
    np.testing.assert_array_equal(model.topology.atoms["atom_name"], [row[2] for row in labels])
    np.testing.assert_array_equal(
        model.topology.groups["group_name"].to_numpy()[atom_indices], [row[1] for row in labels],
    )
    for attribute in ("atoms", "groups", "molecules"):
        assert getattr(expected.topology, attribute).equals(getattr(model.topology, attribute))
    np.testing.assert_array_equal(
        msm.get(model, element="bond", bonded_atom_pairs=True),
        msm.get(expected, element="bond", bonded_atom_pairs=True),
    )
    native = model.structures
    shown = dump_vectors(dump)
    max_difference = {}
    for field, key, unit in (
        ("coordinates", "x", "nm"), ("velocities", "v", "nm/ps"), ("box", "box", "nm"),
    ):
        values = msm.pyunitwizard.get_value(getattr(native, field), to_unit=unit)[0]
        reference, bound = shown[key]
        assert values.shape == reference.shape
        difference = np.abs(values - reference)
        assert np.all(difference <= bound + 1e-15)
        max_difference[field] = float(difference.max())

    imported = msm.third_party.gromacs.import_tpr_parameters(tpr)
    baseline = msm.third_party.gromacs.import_tpr_parameters(source / "187l.tpr")
    mechanics = imported["report"]
    assert mechanics["tpr_version"] == 140
    assert mechanics["particle_parameters_sha256"] == baseline["report"]["particle_parameters_sha256"]
    assert mechanics["atom_map_sha256"] == baseline["report"]["atom_map_sha256"]
    receipt = {
        "gromacs_sha256": sha256(gmx), "release_tpr_sha256": sha256(source / "187l.tpr"),
        "new_tpr_sha256": sha256(tpr), "dump_sha256": sha256(dump), "header": header,
        "n_bonds": msm.get(model, n_bonds=True), "n_molecules": model.topology.n_molecules,
        "max_abs_difference_from_rounded_dump": max_difference,
        "read_journal": str(journal.journal_path), "read_operation_id": journal.operation_id,
        "mechanics": mechanics,
    }
    (root / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("gmx", "demo_data", "workdir"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    verify(args.gmx.resolve(), args.demo_data.resolve(), args.workdir.resolve())
