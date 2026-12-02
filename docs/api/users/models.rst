Models
======

.. autoclass:: elastnetmt.ElasticNetworkModel
   :members:

.. autoclass:: elastnetmt.GaussianNetworkModel
   :members:
   :inherited-members:

.. autoclass:: elastnetmt.AnisotropicNetworkModel
   :members:
   :inherited-members:

.. autoclass:: elastnetmt.SecondaryStructureSpring

.. py:class:: elastnetmt.SubsystemResponse

   Result of ``model.compare_subsystem_response(...)``. The fields ``full``,
   ``relaxed`` and ``isolated`` are portable PRS results on the same sources
   and receivers. ``retained_atoms`` gives the ordered original atom indices.
   ``responses`` exposes the three results by name and ``attribution`` records
   the scientific references for the comparison. ``fluctuations`` maps each
   context to the mean-square fluctuations on the complete retained atom axis.

.. autofunction:: elastnetmt.summarize_prs_robustness

.. py:class:: elastnetmt.PRSRobustness

   Holds paired ``deltas`` in configuration and reference receiver order,
   each member's atom indices, and the per-receiver range, median, sign
   counts, rank bounds and top-k counts. ``observed`` and ``undefined`` count
   finite and undefined receiver changes in complete pairs.
   ``unavailable_configurations`` lists pairs missing a response.
   ``rows()`` yields portable records.

.. autofunction:: elastnetmt.scan_residues

.. autofunction:: elastnetmt.compare_empirical_dynamics

.. autofunction:: elastnetmt.compare_spring_laws

.. autoclass:: elastnetmt.SpringLawComparison
   :members: mean_difference, save, load

.. autofunction:: elastnetmt.load_result

.. autofunction:: elastnetmt.scan_essa2

.. autofunction:: elastnetmt.scan_rotamers

.. autofunction:: elastnetmt.adaptive_anm

.. autofunction:: elastnetmt.sample_conformations

.. autofunction:: elastnetmt.family_signatures

.. py:class:: elastnetmt.FamilyDynamics

   Result of ``family_signatures`` in input-member order. The atom maps index
   each source system on the common homologous axis. The result includes
   member fluctuations, family summaries, pairwise similarities, and
   optional correlation statistics. ``parameters["member_spectra"]``
   contains the resolved solver and spectral information for each label.

.. autofunction:: elastnetmt.family_perturbation_response

.. py:class:: elastnetmt.FamilyPerturbationResponse

   Contains ``atom_maps`` for the common core and one portable PRS result in
   ``responses`` for each member. ``difference(member)`` subtracts the
   reference matrix from that member's matrix on the common axes.
