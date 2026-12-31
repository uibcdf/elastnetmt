"""Independent enumeration and controls for weighted GNM spanning trees."""

import json
import math
from importlib.resources import as_file, files
from itertools import combinations, pairwise, permutations

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

FAN = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (1, 4), (2, 4)]
ROUTES = [[0, 4], [0, 1, 4], [0, 1, 2, 4], [0, 1, 2, 3, 4]]
TREE_DOI = "doi:10.1088/1478-3975/ae9e79"
PATH_DOI = "doi:10.1103/wsf9-5b8b"


def _graph(pairs, weights, *, nodes=5):
    # Remove the even source indices so that node positions cannot stand in for atoms.
    xyz = np.arange(6 * nodes, dtype=float).reshape(1, 2 * nodes, 3) / 100
    source = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    w = dict(zip(pairs, weights, strict=True))

    def springs(distances, atom_pairs):
        return [w.get(tuple(sorted(pair // 2)), 0.0) for pair in atom_pairs]

    return enm.GaussianNetworkModel(
        source,
        selection=f"atom_index in {list(range(1, nodes * 2, 2))}",
        cutoff="all",
        spring=springs,
        pbc=False,
    )


def _enumerate(weights):
    """Keep the four-edge subsets connecting all five nodes by direct reachability."""
    graph = dict(zip(FAN, weights, strict=True))
    trees = {}
    for edges in combinations(FAN, 4):
        reached = {0}
        for _ in range(4):
            for a, b in edges:
                if a in reached or b in reached:
                    reached.update([a, b])
        if len(reached) == 5:
            trees[frozenset(edges)] = math.prod(graph[edge] for edge in edges)
    return trees


@pytest.mark.parametrize("weights", [[1] * 7, [1, 0.25, 7, 5, 3, 2, 4]])
def test_five_node_tree_ensemble_by_enumeration(weights):
    model = _graph(FAN, weights)
    result = enm.spanning_tree_statistics(model, paths=ROUTES)
    trees = _enumerate(weights)
    assert len(trees) == 21
    assert result.cycle_rank == 3
    assert result.log_partition == pytest.approx(math.log(sum(trees.values())))
    dist = {edges: value / sum(trees.values()) for edges, value in trees.items()}
    assert result.tree_entropy == pytest.approx(
        -sum(p * math.log(p) for p in dist.values())
    )
    np.testing.assert_array_equal(result.node_atoms, [1, 3, 5, 7, 9])
    np.testing.assert_array_equal(result.edge_atoms, 2 * result.edge_nodes + 1)
    observed = [
        sum(p for edges, p in dist.items() if tuple(edge) in edges)
        for edge in result.edge_nodes
    ]
    np.testing.assert_allclose(result.edge_probabilities, observed)
    assert result.edge_probabilities.sum() == pytest.approx(4)
    i, j = result.edge_nodes.T
    np.testing.assert_allclose(
        result.edge_probabilities,
        result.weights * model.get_relative_fluctuations()[i, j],
    )
    probabilities = [
        sum(p for edges, p in dist.items() if set(pairwise(path)) <= edges)
        for path in ROUTES
    ]
    np.testing.assert_allclose(result.path_probabilities, probabilities)
    np.testing.assert_allclose(result.conditional_path_probabilities, probabilities)
    assert result.covered_probability == pytest.approx(1.0)
    assert result.conditional_path_entropy == pytest.approx(
        -sum(p * math.log(p) for p in probabilities)
    )
    assert result.path_atoms[1].tolist() == [1, 3, 9]


def test_triangle_partial_coverage_and_joint_probability():
    model = _graph([(0, 1), (1, 2), (0, 2)], [1, 1, 1], nodes=3)
    result = enm.spanning_tree_statistics(model, paths=[[2, 1, 0]])
    # The two springs co-occur in one of three trees. Marginal products give 4/9.
    np.testing.assert_allclose(result.edge_probabilities, 2 / 3)
    assert result.covered_probability == pytest.approx(1 / 3)
    assert result.log_covered_probability == pytest.approx(-math.log(3))
    assert result.conditional_path_probabilities.tolist() == [1]
    assert result.conditional_path_entropy == 0
    np.testing.assert_allclose(result.path_log_probabilities, [-math.log(3)])


def test_complete_graph_spans_edge_blocks_and_preserves_degenerate_modes():
    n = 24
    pairs = list(combinations(range(n), 2))
    model = _graph(pairs, [1] * len(pairs), nodes=n)
    result = enm.spanning_tree_statistics(model, paths=np.array([[0, 1]]))
    # Cayley's tree count and exchangeability of all 276 contacts.
    assert result.log_partition == pytest.approx((n - 2) * math.log(n))
    np.testing.assert_allclose(result.edge_probabilities, 2 / n)
    assert result.covered_probability == pytest.approx(2 / n)


def test_conditioning_preserves_paths_below_float_probability_range():
    # Two symmetric routes of weak springs on a graph with a strong hub.
    paths = [[0, *range(2, 32), 1], [0, *range(32, 62), 1]]
    pairs = [(i, 62) for i in range(62)]
    pairs += [tuple(sorted(edge)) for row in paths for edge in pairwise(row)]
    model = _graph(pairs, [1.0] * 62 + [1e-12] * 62, nodes=63)
    with np.errstate(under="raise"):
        result = enm.spanning_tree_statistics(model, paths=paths)
        assert np.all(result.path_log_probabilities < -750)
        assert np.isfinite(result.path_log_probabilities).all()
        assert result.covered_probability == 0
        assert result.log_covered_probability == pytest.approx(
            result.path_log_probabilities[0] + math.log(2)
        )
        np.testing.assert_allclose(result.conditional_path_probabilities, [0.5, 0.5])
        assert result.conditional_path_entropy == pytest.approx(math.log(2))
        found = enm.find_spanning_tree_paths(
            model, 0, 1, nodes=np.arange(62), max_path_nodes=32
        )
        comparison = enm.compare_spanning_tree_paths(found, found)
        assert comparison.summary()["reference"][
            "shared_conditional_entropy"
        ] == pytest.approx(math.log(2))
        assert all(
            r["log_ratio"] == 0 and r["status"] == "shared" for r in comparison.rows()
        )


@pytest.mark.parametrize("scale", [1e-80, 1e80])
def test_rescaling_and_edge_deletion(scale):
    model = _graph(FAN, [scale] * 7)
    result = enm.spanning_tree_statistics(model, paths=ROUTES[:2])
    assert result.log_partition == pytest.approx(math.log(21) + 4 * math.log(scale))
    assert result.tree_entropy == pytest.approx(math.log(21))
    removed = enm.spanning_tree_statistics(_graph(FAN[1:], [scale] * 6))
    edge = np.where((result.edge_nodes == [0, 1]).all(axis=1))[0][0]
    assert math.exp(removed.log_partition - result.log_partition) == pytest.approx(
        1 - result.edge_probabilities[edge]
    )
    reference = enm.spanning_tree_statistics(_graph(FAN, [1] * 7), paths=ROUTES[:2])
    np.testing.assert_allclose(result.path_probabilities, reference.path_probabilities)
    np.testing.assert_allclose(
        result.conditional_path_probabilities, reference.conditional_path_probabilities
    )
    assert result.covered_probability < 1


def test_chain_and_empty_query_round_trip(tmp_path):
    model = _graph(FAN[:4], [1, 2, 3, 4])
    result = enm.spanning_tree_statistics(model)
    np.testing.assert_allclose(result.edge_probabilities, 1)
    assert result.log_partition == pytest.approx(math.log(24))
    assert result.tree_entropy == pytest.approx(0, abs=1e-12)
    assert result.cycle_rank == 0
    assert result.log_covered_probability is None
    assert (
        result.covered_probability is None and result.conditional_path_entropy is None
    )
    assert not result.path_atoms and result.conditional_path_probabilities.size == 0
    assert PATH_DOI not in {ref["id"] for ref in result.attribution["references"]}
    path = tmp_path / "chain.npz"
    result.save(path)
    assert enm.load_result(path).path_probabilities.size == 0


@pytest.mark.parametrize(
    "paths",
    [
        [],
        [0, 4],
        [[1]],
        [[0, 0]],
        [[0, 1, 0, 4]],
        [[0, 4], [0, 4]],
        [[0, 4], [4, 0]],
        [[0, 4], [0, 1]],
        [[0, 2, 4]],
        [[-1, 4]],
        [[0, 5]],
        [[0, True]],
        [[0, 4.0]],
        [[0, "1", 4]],
        [np.array(1)],
        {"a": [0, 4]},
    ],
)
def test_path_contract_checked_before_solve(paths):
    model = _graph(FAN, [1] * 7)
    with pytest.raises(enm.ArgumentError):
        enm.spanning_tree_statistics(model, paths=paths)
    assert model.kirchhoff_matrix is None


def test_requires_connected_molecular_gnm():
    model = _graph(FAN[:3], [1] * 3)
    with pytest.raises(enm.DegenerateNetworkError):
        enm.spanning_tree_statistics(model)
    with pytest.raises(enm.ArgumentError):
        enm.spanning_tree_statistics(
            enm.AnisotropicNetworkModel(
                model.molecular_system, selection="all", cutoff="all", pbc=False
            )
        )


def test_weighted_protein_uses_actual_group_geometry():
    source = msm.systems["Trp-Cage"]["1l2y.pdb"]
    with enm.pyunitwizard.context(standard_units=["angstrom", "fs", "kcal/mol"]):
        model = enm.GaussianNetworkModel(
            source,
            cutoff="0.78 nm",
            pbc=False,
            spring=enm.MultiscaleSpring(("1 angstrom",), (1.0,), exponent=1),
        )
        result = enm.spanning_tree_statistics(model, paths=[[0, 2], [0, 1, 2]])
    distances = msm.structure.get_distances(
        model.molecular_system,
        selection=model.atom_indices,
        structure_indices=[0],
        pbc=False,
    )
    distances = enm.pyunitwizard.get_value(distances, to_unit="angstrom")[0]
    np.testing.assert_allclose(
        result.weights, np.exp(-distances[tuple(result.edge_nodes.T)])
    )
    np.testing.assert_allclose(
        result.path_probabilities, [0.17460932, 0.39368461], atol=1e-7
    )
    assert result.cycle_rank == 50
    assert result.edge_probabilities.sum() == pytest.approx(19)
    assert result.parameters["model"]["spring"]["length_scales"]["unit"] == "nm"


def _contracted_probabilities(weights, paths):
    # Trees containing a route correspond to trees of the contracted graph.
    # Delete the merged vertex to get a cofactor from the original Laplacian.
    laplacian = np.diag(weights.sum(axis=1)) - weights
    sign, log_z = np.linalg.slogdet(laplacian[1:, 1:])
    assert sign == 1
    probabilities = []
    for row in paths:
        keep = np.setdiff1d(np.arange(len(weights)), row)
        sign, log_minor = np.linalg.slogdet(laplacian[np.ix_(keep, keep)])
        assert sign == 1
        weight = math.prod(weights[a, b] for a, b in pairwise(row))
        probabilities.append(weight * math.exp(log_minor - log_z))
    return probabilities


@pytest.mark.parametrize(
    "spring", [1.0, enm.MultiscaleSpring(("1 angstrom",), (1.0,), exponent=1)]
)
def test_receptor_paths_with_and_without_peptide(spring):
    with as_file(files("molsysmt").joinpath("data/pdb/1atp.pdb")) as path:
        system = msm.convert(str(path), to_form="molsysmt.MolSys")
    nodes = (
        '(group_type=="amino acid" and atom_name=="CA") or group_name in ["ATP", "MN"]'
    )
    peptide = 'chain_id=="I"'
    # Chain E residues 50, 51 and 52 in the bundled 1ATP structure.
    atoms = [295, 299, 306]
    results = []
    graphs = []
    searches = []
    for selection in [f"({nodes}) and not ({peptide})", nodes]:
        model = enm.GaussianNetworkModel(
            system, selection=selection, cutoff="8 angstrom", pbc=False, spring=spring
        )
        positions = {atom: i for i, atom in enumerate(model.atom_indices)}
        a, b, c = [positions[atom] for atom in atoms]
        paths = [[a, c], [a, b, c]]
        result = enm.spanning_tree_statistics(model, paths=paths)
        np.testing.assert_array_equal(result.path_atoms[1], atoms)
        weights = model.contact_weights
        np.testing.assert_allclose(
            result.path_probabilities,
            _contracted_probabilities(weights, paths),
            rtol=1e-9,
            atol=0,
        )
        results.append(result)
        graphs.append(weights)
        searches.append(
            enm.find_spanning_tree_paths(
                model,
                a,
                c,
                max_path_nodes=5,
                nodes='chain_id=="E" and group_type=="amino acid"',
            )
        )

    deleted, bound = results
    assert (len(deleted.node_atoms), len(bound.node_atoms)) == (369, 389)
    assert (len(deleted.weights), len(bound.weights)) == (2314, 2434)
    bound_positions = {atom: i for i, atom in enumerate(bound.node_atoms)}
    retained = [bound_positions[atom] for atom in deleted.node_atoms]
    np.testing.assert_allclose(graphs[0], graphs[1][np.ix_(retained, retained)])
    node_map = bound.parameters["model"]["node_map"]
    triangle = [bound_positions[atom] for atom in atoms]
    assert [node_map["group_id"][i] for i in triangle] == ["50", "51", "52"]
    peptide_nodes = np.setdiff1d(np.arange(len(bound.node_atoms)), retained)
    assert np.any(graphs[1][np.ix_(triangle, peptide_nodes)] > 0)
    assert np.all(bound.path_probabilities < deleted.path_probabilities)
    comparison = enm.compare_spanning_tree_paths(
        *searches, atom_map={i: i for i in deleted.node_atoms}
    )
    assert comparison.summary()["shared"] == 107
    assert len(list(comparison.rows())) == 107
    for result, search in zip(results, searches, strict=True):
        observed = {
            tuple(p): q
            for p, q in zip(search.path_atoms, search.path_probabilities, strict=True)
        }
        np.testing.assert_allclose(
            [observed[tuple(p)] for p in result.path_atoms], result.path_probabilities
        )
    assert searches[0].covered_probability > searches[1].covered_probability


def test_later_structure_reuses_low_mode_input_without_truncation(tmp_path):
    model = enm.GaussianNetworkModel(
        msm.systems["Trp-Cage"]["1l2y.pdb"],
        structure_index=1,
        cutoff="7.8 angstrom",
        pbc=False,
    )
    model.get_low_modes(2)
    result = enm.spanning_tree_statistics(model)
    sign, log_z = np.linalg.slogdet(model.get_force_constant_matrix()[1:, 1:])
    assert sign == 1
    assert result.log_partition == pytest.approx(log_z)
    model.calculate_contacts(cutoff="12 angstrom")
    path = tmp_path / "source.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert restored.structure_index == 1
    assert restored.parameters["model"]["cutoff"]["value"] == pytest.approx(0.78)
    assert len(restored.weights) < int(model.contacts.sum()) // 2


def test_detached_credit_reuse_and_validation(tmp_path):
    ackredit = pytest.importorskip("ackredit")
    model = _graph(FAN, [1] * 7)
    path = tmp_path / "graph.npz"
    with ackredit.session("test routes"), enm.attribution():
        with ackredit.capture("compare results") as workflow:
            first = enm.spanning_tree_statistics(model, paths=ROUTES)
            result = enm.spanning_tree_statistics(model, paths=ROUTES[:2])
        for payload in [
            workflow.attribution.to_dict(),
            first.attribution["ackredit"],
            result.attribution["ackredit"],
        ]:
            assert {
                TREE_DOI,
                PATH_DOI,
                "doi:10.1214/aop/1176989121",
                "doi:10.1002/andp.18471481202",
            } <= {row["id"] for row in payload["items"]}
        result.save(path)
        with pytest.raises(FileExistsError):
            result.save(path)
        with ackredit.capture("reading") as reader:
            reopened = enm.load_result(path)
        assert reader.attribution.to_dict()["uses"] == []
        assert reopened.attribution == result.attribution
        assert reopened.parameters == result.parameters
        np.testing.assert_array_equal(
            reopened.path_probabilities, result.path_probabilities
        )

    with np.load(path, allow_pickle=False) as archive:
        original = dict(archive)
    meta = json.loads(original["metadata"].item())
    meta["parameters"]["paths"][0] = [0, 1, 2, 4]
    for key, changed in [
        ("metadata", np.array(json.dumps(meta))),
        ("edge_probabilities", result.edge_probabilities[::-1]),
        ("path_log_probabilities", result.path_log_probabilities - 2),
        ("weights", result.weights * 2),
        ("node_atoms", result.node_atoms[::-1]),
    ]:
        damaged = tmp_path / f"{key}.npz"
        np.savez(damaged, **{**original, key: changed})
        with pytest.raises(enm.ArgumentError):
            enm.load_result(damaged)


@pytest.mark.parametrize("broken", [False, True])
def test_credit_survives_provider_absence_and_failure(monkeypatch, broken):
    from elastnetmt import _ackredit

    def unavailable(name):
        raise ImportError(name)

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: broken)
    monkeypatch.setattr(_ackredit, "import_module", unavailable)
    with enm.attribution():
        result = enm.spanning_tree_statistics(_graph(FAN, [1] * 7), paths=ROUTES)
        auto = enm.find_spanning_tree_paths(
            _graph(FAN, [1] * 7), 0, 4, max_path_nodes=5
        )
    for data in (result, auto):
        assert "ackredit" not in data.attribution
        assert {TREE_DOI, PATH_DOI} <= {
            item["item_id"] for item in data.attribution["uses"]
        }
        assert data.covered_probability == pytest.approx(1)


def test_search_matches_all_five_node_graphs_by_permutation():
    from elastnetmt._private.tree_paths import bounded_paths

    pairs = list(combinations(range(5), 2))
    candidates = [
        [0, *middle, 4]
        for length in range(4)
        for middle in permutations([1, 2, 3], length)
    ]
    for mask in range(1 << len(pairs)):
        edges = [edge for i, edge in enumerate(pairs) if mask & (1 << i)]
        active = set(edges)
        for limit in range(2, 6):
            search = dict(
                source_node=0,
                target_node=4,
                max_path_nodes=limit,
                max_paths=16,
                nodes=list(range(5)),
            )
            expected = [
                row
                for row in candidates
                if len(row) <= limit
                and all(tuple(sorted(e)) in active for e in pairwise(row))
            ]
            assert bounded_paths(search, 5, np.asarray(edges)) == expected


@pytest.mark.parametrize("limit", [2, 3, 4, 5, 12])
def test_search_by_node_count_matches_enumeration(limit):
    model = _graph(FAN, [1] * 7)
    count = min(limit - 1, 4)
    result = enm.find_spanning_tree_paths(
        model, np.int64(0), 4, max_path_nodes=limit, max_paths=count
    )
    assert result.path_nodes == tuple(map(tuple, ROUTES[:count]))
    expected = np.array([13, 5, 2, 1])[:count] / 21
    np.testing.assert_allclose(result.path_probabilities, expected)
    assert result.covered_probability == pytest.approx(expected.sum())
    assert result.path_search["max_path_nodes"] == limit
    assert result.path_search["target_node"] == 4
    assert result.attribution["operation"] == "find_spanning_tree_paths"


def test_restriction_changes_routes_only_and_no_match_differs_from_no_query(tmp_path):
    model = _graph(FAN, [1] * 7)
    full = enm.find_spanning_tree_paths(model, 0, 4, max_path_nodes=5)
    result = enm.find_spanning_tree_paths(
        model, 0, 4, max_path_nodes=5, nodes="atom_index in [9, 3, 1]"
    )
    assert result.path_nodes == ((0, 4), (0, 1, 4))
    np.testing.assert_array_equal(
        result.path_probabilities, full.path_probabilities[:2]
    )
    np.testing.assert_array_equal(result.edge_nodes, full.edge_nodes)
    assert result.tree_entropy == full.tree_entropy
    empty = enm.find_spanning_tree_paths(model, 0, 3, max_path_nodes=2)
    assert empty.path_nodes == ()
    assert empty.covered_probability == 0
    assert empty.log_covered_probability == -math.inf
    assert empty.conditional_path_entropy is None
    assert enm.spanning_tree_statistics(model).covered_probability is None
    assert PATH_DOI not in {ref["id"] for ref in empty.attribution["references"]}
    path = tmp_path / "empty.npz"
    empty.save(path)
    reopened = enm.load_result(path)
    assert reopened.path_search == empty.path_search
    paired = enm.compare_spanning_tree_paths(path, empty)
    assert not list(paired.rows())
    assert paired.summary()["reference"]["shared_conditional_entropy"] is None


@pytest.mark.parametrize(
    "change",
    [
        {"source_node": -1},
        {"target_node": 5},
        {"source_node": 4},
        {"source_node": 0.0},
        {"target_node": True},
        {"max_path_nodes": 1},
        {"max_path_nodes": 2.0},
        {"max_paths": 0},
        {"max_paths": True},
        {"nodes": [1, 4]},
        {"nodes": [0, 1]},
        {"nodes": [0, 0, 4]},
        {"nodes": [0, True, 4]},
        {"nodes": [0, 4, 5]},
        {"max_paths": 3},
    ],
)
def test_bad_search_or_budget_fails_before_diagonalizing(change):
    model = _graph(FAN, [1] * 7)
    opts = dict(source_node=0, target_node=4, max_path_nodes=5)
    with pytest.raises(enm.ArgumentError):
        enm.find_spanning_tree_paths(model, **(opts | change))
    assert model.kirchhoff_matrix is None


def test_invalid_model_and_disconnected_search():
    with pytest.raises(enm.ArgumentError):
        enm.find_spanning_tree_paths([], 0, 4, max_path_nodes=2)
    with pytest.raises(enm.DegenerateNetworkError):
        enm.find_spanning_tree_paths(_graph(FAN[:2], [1, 1]), 0, 4, max_path_nodes=2)


def test_permuted_partial_map_preserves_missing_lost_gained_and_common_paths():
    # Both sides have four paths. The last goes through an unmatched site.
    base = [(0, 4), (0, 1), (1, 4), (0, 2), (0, 3), (0, 5), (4, 5)]
    order = [3, 4, 0, 5, 1, 2]
    changed = [tuple(sorted((order[a], order[b]))) for a, b in [*base, (3, 4)]]
    ref = _graph([*base, (2, 4)], [1] * 8, nodes=6)
    var = _graph(changed, [2, 1, 1, 1, 1, 1, 1, 1], nodes=6)
    first = enm.find_spanning_tree_paths(ref, 0, 4, max_path_nodes=3)
    second = enm.find_spanning_tree_paths(var, order[0], order[4], max_path_nodes=3)
    mapping = {2 * i + 1: 2 * order[i] + 1 for i in range(5)}
    comparison = enm.compare_spanning_tree_paths(first, second, atom_map=mapping)
    mapping.clear()
    rows = list(comparison.rows())
    assert [r["status"] for r in rows] == [
        "shared",
        "shared",
        "lost",
        "unmapped_reference",
        "unmapped_variant",
        "gained",
    ]
    assert rows[1]["reference_path"] == (1, 3, 9)
    assert rows[1]["variant_path"] == (7, 9, 3)
    assert rows[2]["variant_probability"] == 0
    assert rows[2]["delta"] == -rows[2]["reference_probability"]
    assert rows[2]["log_ratio"] == -math.inf
    assert rows[-1]["delta"] == rows[-1]["variant_probability"]
    assert rows[-1]["log_ratio"] == math.inf
    assert rows[3]["variant_path"] is None and rows[3]["delta"] is None
    assert rows[4]["reference_probability"] is None and rows[4]["log_ratio"] is None
    summary = comparison.summary()
    assert summary["shared"] == 2
    assert all(summary[r["status"]] == 1 for r in rows[2:])
    for role in ("reference", "variant"):
        p = np.array([row[f"{role}_probability"] for row in rows[:2]])
        assert summary[role]["shared_coverage"] == pytest.approx(p.sum())
        p /= p.sum()
        assert summary[role]["shared_conditional_entropy"] == pytest.approx(
            -p @ np.log(p)
        )
        assert summary[role]["unmapped_probability"] > 0
    assert rows[0]["log_ratio"] == pytest.approx(
        math.log(rows[0]["variant_probability"] / rows[0]["reference_probability"])
    )


def test_empty_side_means_absent_routes_when_mapping_is_known():
    ref = enm.find_spanning_tree_paths(_graph(FAN, [1] * 7), 0, 4, max_path_nodes=2)
    var = enm.find_spanning_tree_paths(_graph(FAN[:4], [1] * 4), 0, 4, max_path_nodes=2)
    comparison = enm.compare_spanning_tree_paths(ref, var)
    assert comparison.summary()["lost"] == 1
    assert comparison.summary()["reference"]["shared_conditional_entropy"] is None
    assert next(comparison.rows())["delta"] == pytest.approx(-13 / 21)


def test_unequal_graph_axes_require_explicit_map():
    left = enm.find_spanning_tree_paths(_graph(FAN, [1] * 7), 0, 4, max_path_nodes=3)
    right = enm.find_spanning_tree_paths(
        _graph([*FAN, (0, 5), (4, 5)], [1] * 9, nodes=6), 0, 4, max_path_nodes=3
    )
    with pytest.raises(enm.ArgumentError):
        enm.compare_spanning_tree_paths(left, right)
    result = enm.compare_spanning_tree_paths(
        left, right, atom_map={i: i for i in left.node_atoms}
    )
    assert result.summary()["unmapped_variant"] == 1
    assert result.summary()["gained"] == 0


def test_comparison_requires_matching_search_domains():
    model = _graph(FAN, [1] * 7)
    search = enm.find_spanning_tree_paths(model, 0, 4, max_path_nodes=3)
    for other in (
        model,
        enm.spanning_tree_statistics(model, paths=ROUTES[:2]),
        enm.find_spanning_tree_paths(model, 4, 0, max_path_nodes=3),
        enm.find_spanning_tree_paths(model, 0, 4, max_path_nodes=4),
        enm.find_spanning_tree_paths(model, 0, 4, max_path_nodes=3, nodes=[0, 1, 4]),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.compare_spanning_tree_paths(search, other)
    for mapping in ({1: 1}, {1: 1, 9: 1}, {1: 1, 9: 9, 2: 3}):
        with pytest.raises(enm.ArgumentError):
            enm.compare_spanning_tree_paths(search, search, atom_map=mapping)


def test_search_comparison_credits_and_integrity_without_recalculating(
    tmp_path, monkeypatch
):
    ackredit = pytest.importorskip("ackredit")
    from elastnetmt import spanning_trees

    def forbidden(*args, **kwargs):
        raise AssertionError("Unexpected search or solve")

    path = tmp_path / "both.npz"
    with ackredit.session("tree path changes"), enm.attribution():
        with ackredit.capture("calculate") as receipt:
            first = enm.find_spanning_tree_paths(
                _graph(FAN, [1] * 7), 0, 4, max_path_nodes=5
            )
            second = enm.find_spanning_tree_paths(
                _graph(FAN, [1, 1, 1, 1, 2, 3, 4]), 0, 4, max_path_nodes=5
            )
        for data in (
            receipt.attribution.to_dict(),
            first.attribution["ackredit"],
            second.attribution["ackredit"],
        ):
            assert {TREE_DOI, PATH_DOI} <= {item["id"] for item in data["items"]}
        first.save(tmp_path / "first.npz")
        monkeypatch.setattr(enm.GaussianNetworkModel, "_solve", forbidden)
        monkeypatch.setattr(spanning_trees, "bounded_paths", forbidden)
        with ackredit.capture("match and read") as reader:
            paired = enm.compare_spanning_tree_paths(tmp_path / "first.npz", second)
            paired.save(path)
            with pytest.raises(FileExistsError):
                paired.save(path)
            second.path_search["nodes"].clear()
            restored = enm.load_result(path)
            assert isinstance(restored, enm.SpanningTreePathComparison)
            assert restored.reference.attribution == first.attribution
            assert restored.variant.attribution == second.attribution
            assert restored.attribution == paired.attribution
            assert list(restored.rows()) == list(paired.rows())
            assert restored.summary() == paired.summary()
            assert restored.variant.path_search["nodes"] == list(range(5))
        assert not reader.attribution.to_dict()["uses"]
    with pytest.raises(enm.ArgumentError):
        enm.compare_spanning_tree_paths(first, second)
    with np.load(path, allow_pickle=False) as archive:
        raw = dict(archive)
    meta = json.loads(raw["metadata"].item())
    meta["reference"]["parameters"]["search"]["max_path_nodes"] = 3
    pairs = raw["atom_pairs"].copy()
    pairs[[1, 2], 1] = pairs[[2, 1], 1]
    for key, value in [
        ("atom_pairs", pairs),
        ("metadata", np.array(json.dumps(meta))),
        ("variant_path_log_probabilities", raw["reference_path_log_probabilities"]),
    ]:
        corrupt = tmp_path / f"{key}.npz"
        np.savez(corrupt, **{**raw, key: value})
        with pytest.raises(enm.ArgumentError):
            enm.load_result(corrupt)
