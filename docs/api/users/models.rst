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

.. autoclass:: elastnetmt.AtomicContactSpring

.. autoclass:: elastnetmt.AtomicDistanceSpring

.. autoclass:: elastnetmt.HinsenSpring
   :members: parameters, weights

.. autofunction:: elastnetmt.compare_configurational_work

.. autofunction:: elastnetmt.site_restraint_work

.. autoclass:: elastnetmt.ConfigurationalWork
   :members: structure_index, supported, work_rt, work, spectral_work, save, load

.. autoclass:: elastnetmt.FootprintSpring

.. autofunction:: elastnetmt.anchored_fluctuations

.. autoclass:: elastnetmt.AnchoredFluctuations
   :members: structure_index, normalized_determinant, complement, save, load

.. autofunction:: elastnetmt.scan_anchored_fluctuations

.. autoclass:: elastnetmt.AnchoredFluctuationScan
   :members: structure_index, normalized_determinant, complement, save, load

.. autofunction:: elastnetmt.compare_anchored_scans

.. autofunction:: elastnetmt.spanning_tree_statistics

.. autofunction:: elastnetmt.find_spanning_tree_paths

.. autoclass:: elastnetmt.SpanningTreeStatistics
   :members: structure_index, cycle_rank, edge_atoms, tree_entropy, path_nodes, path_atoms, path_search, path_probabilities, covered_probability, log_covered_probability, conditional_path_probabilities, conditional_path_entropy, save, load

.. autofunction:: elastnetmt.compare_spanning_tree_paths

.. autoclass:: elastnetmt.SpanningTreePathComparison
   :members: rows, summary, attribution, save, load

.. py:class:: elastnetmt.PerturbationResponse
   :canonical: elastnetmt._private.network_analysis.PerturbationResponse

   Response to a perturbation at each of the ``source_atoms`` (rows) measured
   at the ``receiver_atoms`` (columns). ``raw`` holds the unscaled response.
   When ``normalized`` is true, ``matrix`` divides each row by the response
   of the source to its own perturbation. The ``effectiveness`` and
   ``sensitivity`` profiles omit self-responses.

.. py:class:: elastnetmt.SubsystemResponse

   Result of ``model.compare_subsystem_response(...)``. The fields ``full``,
   ``relaxed`` and ``isolated`` are portable PRS results on the same sources
   and receivers. ``retained_atoms`` gives the ordered original atom indices.
   ``responses`` exposes the three results by name and ``attribution`` records
   the scientific references for the comparison. ``fluctuations`` maps each
   context to the mean-square fluctuations on the complete retained atom axis.

.. autofunction:: elastnetmt.compare_b_factors

.. autofunction:: elastnetmt.predict_b_factors

.. autofunction:: elastnetmt.compare_b_factor_errors

.. autoclass:: elastnetmt.BFactorComparison
   :members: predictor, structure_index, scale, predicted, correlation, rmse, rows, save, load

.. autoclass:: elastnetmt.BFactorPrediction
   :members: predictor, structure_index, scale, predicted, rows, save, load

.. autofunction:: elastnetmt.compare_partner_frequencies

.. autofunction:: elastnetmt.scan_interface_stiffness

.. autofunction:: elastnetmt.compare_partner_mobility

.. autoclass:: elastnetmt.PartnerMobility
   :members: structure_index, background_atoms, delta, centered_delta, origin_contribution, translation_variance_delta, translation_cross_delta, trace_share_delta, internal_delta, rows, save, load

.. autoclass:: elastnetmt.CartesianPartnerMobility
   :members: internal_delta, rotation_contribution

.. autofunction:: elastnetmt.match_reporter_controls

.. autofunction:: elastnetmt.compare_partner_response

.. autoclass:: elastnetmt.PartnerResponse
   :members: structure_index, background_atoms, source_atoms, receiver_atoms, delta, delta_sensitivity, paired_counts, save, load

.. autofunction:: elastnetmt.compare_partner_effects

.. autoclass:: elastnetmt.PartnerEffectComparison
   :members: source_atoms, receiver_atoms, variant_source_atoms, variant_receiver_atoms, delta, delta_sensitivity, paired_counts, rows, save, load

.. autofunction:: elastnetmt.compare_partner_representations

.. autoclass:: elastnetmt.PartnerRepresentationComparison
   :members: control, responses, structure_index, source_atoms, receiver_atoms, footprint_atoms, match_interface_weight, match_effective_stiffness, contacts, rows, paired_counts, delta_sensitivity, save, load

.. autofunction:: elastnetmt.compare_partner_fluctuations

.. autoclass:: elastnetmt.PartnerFluctuationComparison
   :members: atom_map, reference_atoms, variant_atoms, reference_effect, variant_effect, delta, paired_counts, rows, save, load

.. autofunction:: elastnetmt.compare_partner_mutation_cycle

.. autoclass:: elastnetmt.PartnerMutationCycle
   :members: reference_atoms, atom_maps, alignment_atoms, without_partner, with_partner, effects, without_partner_cycle, with_partner_cycle, effect_cycle, paired_counts, rows, spring_rows, save, load

.. autofunction:: elastnetmt.decompose_mutation_cycle

.. autofunction:: elastnetmt.summarize_mutation_sensitivity

.. autoclass:: elastnetmt.CycleStiffness
   :members: additive_operator, operator_cycle, observed_cycle, raw_contribution, relaxation_contribution, inversion_contribution, stiffness_contribution

.. autoclass:: elastnetmt.MutationCycleDecomposition
   :members: effect_cycle, raw_contribution, relaxation_contribution, inversion_contribution, stiffness_contribution, rows, save, load

.. autofunction:: elastnetmt.summarize_mutation_cycle_robustness

.. autoclass:: elastnetmt.MutationCycleRobustness
   :members: effect_cycle, unavailable_configurations, statistics, rows, save, load

.. autoclass:: elastnetmt.CycleMeasurements
   :members: observed_cycle, raw_contribution, relaxation_contribution, inversion_contribution, stiffness_contribution

.. autoclass:: elastnetmt.CycleStatistics
   :members: observed, changes_sign, has_zero_and_nonzero, rows

.. autofunction:: elastnetmt.compare_contact_changes

.. autofunction:: elastnetmt.perturb_contacts

.. autoclass:: elastnetmt.ContactChangeComparison
   :members: variant_atoms, rows, summary, changes, delta, save, load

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

.. autofunction:: elastnetmt.inspect_sampled_motion

.. autofunction:: elastnetmt.screen_sampled_geometry

.. autofunction:: elastnetmt.sample_torsional_directions

.. autofunction:: elastnetmt.summarize_sampled_access

.. autofunction:: elastnetmt.evaluate_pocket_localization

.. autofunction:: elastnetmt.compare_sampled_access

.. autofunction:: elastnetmt.compare_refinement_access

.. autoclass:: elastnetmt.SampledConformations
   :members: structure_indices, node_atom_indices, get_proposal_system, proposal_history, minimization_summary, minimization_by_generation, save, load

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
