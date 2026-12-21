"""Prepare the static layers of a GROMACS H5MSM trajectory from its exact TPR."""

import argparse
import json
import os
import shutil
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

import molsysmt as msm
from molsysmt.native import Structures

LINKS = [
    dict(axis="atom", source="chemical_states", target="topology",
         source_name=None, target_name=None, indices="identity"),
    dict(axis="atom", source="structures", target="topology",
         source_name=None, target_name=None, indices="identity"),
    dict(axis="structure_state", source="structures", target="chemical_states",
         source_name=None, target_name=None, indices=np.empty(0, dtype=np.int64)),
]
BLOCK_BYTES = 64 * 1024


def sha256(source):
    with source.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def prepare_template(tpr, output):
    """Bind a single-state H5MSM inventory to one byte-exact TPR."""
    tpr, output = Path(tpr), Path(output)
    if output.suffix != ".h5msm-template":
        raise ValueError("The template filename must end in .h5msm-template.")
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(prefix=".h5msm-template-", dir=output.parent) as directory:
        private = Path(directory)
        snapshot = private / "source.tpr"
        shutil.copyfile(tpr, snapshot)
        model, journal = msm.convert(snapshot, to_form="molsysmt.MolSys", return_recorda=True)
        n_atoms = model.topology.n_atoms
        states = model.chemical_states
        if n_atoms < 1 or states.n_atoms != n_atoms or states.n_chemical_states != 1:
            raise ValueError("The compiled TPR must provide one chemical state on its particle axis.")
        empty = Structures(
            structure_id=np.empty(0, dtype=np.int64),
            time=msm.pyunitwizard.quantity(np.empty(0), "ps"),
            coordinates=msm.pyunitwizard.quantity(np.empty((0, n_atoms, 3)), "nm"),
            box=msm.pyunitwizard.quantity(np.empty((0, 3, 3)), "nm"),
        )
        projected = private / "template.h5msm"
        msm.h5msm.write_layers(
            projected, topology=model.topology, chemical_states=states,
            structures=empty, associations=LINKS,
        )
        # The envelope adds the byte binding; GROMACS copies only the canonical H5MSM layers.
        input_hash = sha256(snapshot)
        source_size = snapshot.stat().st_size
        with h5py.File(projected, "r+") as file, snapshot.open("rb") as stream:
            file.attrs["type"] = "molsysmt.gromacs_h5msm_template"
            file.attrs["version"] = "1"
            file.attrs["tpr_sha256"] = input_hash
            tpr_bytes = file.create_dataset(
                "compiled_tpr", shape=(source_size,), dtype="u1",
                chunks=(min(source_size, BLOCK_BYTES),), compression="gzip",
            )
            for start in range(0, source_size, BLOCK_BYTES):
                data = stream.read(BLOCK_BYTES)
                tpr_bytes[start : start + len(data)] = np.frombuffer(data, dtype=np.uint8)
        os.link(projected, output)
    return {
        "tpr_sha256": input_hash, "template_sha256": sha256(output), "n_atoms": n_atoms,
        "n_chemical_states": 1, "recorda_operation_id": journal.operation_id,
        "recorda_journal": str(journal.journal_path),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tpr", type=Path)
    parser.add_argument("template", type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare_template(args.tpr, args.template), sort_keys=True, indent=2))
