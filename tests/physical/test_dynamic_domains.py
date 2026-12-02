"""Check a mechanically resolved partition and complete RTB node axes."""

from dataclasses import replace

import numpy as np
from molsysmt.native import MolSys, Structures

import elastnetmt as enm


def test_two_weakly_coupled_domains_and_rtb(tmp_path):
    tetrahedron = np.array(
        [[0.0, 0.0, 0.0], [2.4, 0.2, 0.1], [0.3, 1.8, 0.5], [0.7, 0.1, 2.1]]
    )
    xyz = np.vstack([tetrahedron, tetrahedron + [6.8, 2.3, 1.1]])
    system = MolSys(n_atoms=len(xyz))
    system.structures = Structures(
        coordinates=enm.pyunitwizard.quantity([xyz], "angstroms")
    )

    def weights(distances, atom_pairs):
        left, right = atom_pairs.T
        return np.where(left // 4 == right // 4, 8.0, 0.08)

    model = enm.AnisotropicNetworkModel(
        system, selection="all", cutoff="all", spring=weights, pbc=False
    )
    partition = enm.dynamic_domains(model, 2, cutoff="all")
    np.testing.assert_array_equal(partition.membership, [0, 0, 0, 0, 1, 1, 1, 1])
    automatic = enm.dynamic_domains(model, cutoff="all", max_domains=4)
    assert automatic.parameters["component_domain_counts"] == [2]
    assert automatic.agreement(partition) == 1
    assert (
        partition.agreement(replace(partition, membership=1 - partition.membership))
        == 1
    )
    assert partition.rigid_blocks(model).get_force_constant_matrix().shape == (12, 12)
    assert len(partition.interdomain_contacts) == 16
    assert np.all(np.isfinite(partition.within_domain_variance))
    disconnected = enm.dynamic_domains(model, [1, 1], cutoff="4 angstroms")
    np.testing.assert_array_equal(disconnected.membership, partition.membership)
    assert disconnected.parameters["n_components"] == 2
    path = tmp_path / "domains.npz"
    partition.save(path)
    reopened = enm.DynamicDomains.load(path)
    assert reopened.agreement(partition) == 1
    assert reopened.attribution == partition.attribution
