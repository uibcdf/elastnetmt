"""Checked experimental inputs shared by the paired representation diagnostics."""

from hashlib import sha256

import ackredit
import molsysmt as msm

HASHES = {
    "1HCK": "69f780603cd713311a23b744ea79b3af207d8eecd782d7a5b4bcf76ae6a979cc",
    "1STP": "39c5922d3c24c9b9110fde936915d1904e51d5d929d561035a28f94b626c97a3",
    "3HS4": "318c38f8cac9a06b3a42f9f9b1017421668f895621300b8d20abb3cdb254b6bb",
    "3RY1": "5ae8c7cb2b2f8f4d19f8c55ec830e4c0932c610677c982bda24260264cfaf2ef",
    "3RY2": "74a7d7657a9fec5a49099c4b2bd7483b1a4f9bd9c48707098d4d6fb5644f5766",
    "1TCD": "6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d",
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
