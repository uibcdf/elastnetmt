"""Checked experimental inputs shared by the paired representation diagnostics."""

from hashlib import sha256

import ackredit
import molsysmt as msm

HASHES = {
    "3UUO": "f83dcd5d9fd07bb30c0456affc79d9e57cdb20681001e71d022e77347f365af3",
    "181L": "77018feaaa65bb22dea47c784e8c059b0ccc09cd6dc7442b79cce83f3170985f",
    "1L83": "d1fd3cd5ab105ff799d84b8b08fa11ae7c94562ddbc73ac8af65730accd0774d",
}


def credit_structure(code):
    doi = f"10.2210/pdb{code}/pdb"
    key = "doi:" + doi
    with ackredit.scope("Deposited experimental structure"):
        ackredit.register_item(
            id=key, doi=doi, type="dataset", title="Protein Data Bank entry " + code
        )
        ackredit.track_item(
            key,
            roles=["experimental_structures"],
            context=dict(pdb=code, structure_index=0),
        )


def read_structure(directory, code):
    path = directory / f"{code}.pdb"
    if sha256(path.read_bytes()).hexdigest() != HASHES[code]:
        raise ValueError(f"Changed deposited input {code}")
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    credit_structure(code)
    return system
