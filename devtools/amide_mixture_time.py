"""NH-R9. Replay signed mixtures and time each finite-inspection policy once."""

import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import amide_direction as direction
from . import amide_direction_score as labels
from . import amide_free as free
from . import amide_linear as linear
from . import amide_linear_study as previous
from . import amide_mixtures as mix
from . import amide_modal_score as modal_score
from . import amide_order_data as data
from . import amide_orientation as axes
from . import amide_screen as screen
from . import amide_screen_score as prior
from . import mbp_partner as mb

POLICIES = ("none", "batch", "all", "proposal")
PHASES = ("transfer", "linear", "rank", "prepare", "fit", "total")
GAPS = mix.BASE.with_name(mix.BASE.name + "-gaps.json.gz")
TIMES = mix.BASE.with_name(mix.BASE.name + "-times.json")


def read(path=mix.PRED):
    sources = (
        mix.PRED,
        mix.PROTOCOL,
        Path(mix.__file__),
        mix.old.BASE.with_suffix(".sha256"),
        mix.old.PRED,
        mix.modal.ARCHIVE,
        direction.ARCHIVE,
    )
    entries = [line.split("  ", 1) for line in mix.FREEZE.read_text().splitlines()]
    if [key for _, key in entries] != [
        str(p.relative_to(mix.BASE.parents[2])) for p in sources
    ]:
        raise ValueError("Invalid NH-R9 freeze")
    for (digest, _), p in zip(entries, (path, *sources[1:]), strict=True):
        if mb.digest(p) != digest:
            raise ValueError("Changed NH-R9 input " + p.name)
    pred = json.loads(gzip.decompress(path.read_bytes()))
    if (
        pred["inputs"] != mix.inputs()
        or pred["allocations"] != list(mix.ALLOCATIONS)
        or pred["directions"] != mix.directions().tolist()
        or pred["signs"] != list(mix.modal.SIGNS)
        or pred["budget"] != screen.BUDGET
        or pred["missed_cost"] != screen.MISSED_COST
        or pred["panel"].keys() != free.panel().keys()
    ):
        raise ValueError("Changed mixture axes")
    data.check_quantity(
        pred["threshold"], "degree", "screen.threshold", screen.THRESHOLD
    )
    np.testing.assert_allclose(
        modal_score.angstrom("mixtures", pred, "coefficients"),
        mix.coefficients(),
        atol=1e-12,
        rtol=0,
    )
    prior.verify_credits(pred)
    return pred


def draw(flags, allocation, rng):
    """Realize the shared budget while giving tied cases equal probability."""
    n, m = flags.shape
    if n * m % 20:
        raise ValueError("An integral batch budget is required")
    total = n * m // 20
    selected = flags == 2
    if allocation == "batch":
        ties = np.flatnonzero(flags == 1)
        selected.flat[rng.choice(ties, total - selected.sum(), replace=False)] = True
    elif allocation == "proposal":
        quota = np.full(n, m // 20)
        quota[rng.choice(n, total - quota.sum(), replace=False)] += 1
        for row, d, k in zip(selected, flags, quota, strict=True):
            row[rng.choice(np.flatnonzero(d == 1), k - row.sum(), replace=False)] = True
    else:
        raise ValueError("Unknown allocation")
    if selected.sum() != total:
        raise ValueError("Unequal timing budget")
    return selected


def vector(system, indices, triads):
    """Measure only the directed side indicator in the timed policy."""
    pairs = triads[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2)
    q = msm.structure.get_vectors(
        system,
        selection=pairs,
        pairs=True,
        structure_indices=np.r_[0, indices],
        pbc=False,
        num_threads=1,
    )
    edges = puw.get_value(q, to_unit="angstrom").reshape(
        len(indices) + 1, len(triads), 3, 3
    )
    return (
        np.linalg.norm(edges[1:] - edges[0], axis=-1)
        / np.linalg.norm(edges[0], axis=-1)
    ).max(axis=-1)


def evaluate(samples, xyz, triads, u, policy, seed):
    """Start after sampling and initial probe extraction. Stop after collecting gaps."""
    start = perf_counter()
    indices = samples.structure_indices[mix.SINGLES + 1 :]
    moves = mix.displacement(samples, indices)[:, triads]
    transferred = perf_counter()
    initial = xyz[triads]
    q = initial - initial.mean(axis=1, keepdims=True)
    approx = u + linear.tangent(q, moves, u)
    approx /= np.linalg.norm(approx, axis=-1, keepdims=True)
    estimated = perf_counter()
    flags = None
    if policy in mix.ALLOCATIONS:
        flags = mix.flag_rows(vector(samples.molecular_system, indices, triads), policy)
        selected = draw(
            flags,
            policy,
            np.random.default_rng([928, *seed, mix.ALLOCATIONS.index(policy)]),
        )
    else:
        selected = np.full(moves.shape[:2], policy == "all")
    ranked = perf_counter()
    gap = np.full(selected.shape, np.nan)
    prepare = fit = 0.0
    calls = 0
    for s in np.flatnonzero(selected.any(axis=0)):
        t0 = perf_counter()
        rows = np.flatnonzero(selected[:, s])
        points = np.concatenate([q[s : s + 1], q[s] + moves[rows, s]])
        system = axes.structures(points)
        t1 = perf_counter()
        rot = direction.rotations(system, np.arange(3), len(points))
        t2 = perf_counter()
        prepare += t1 - t0
        fit += t2 - t1
        calls += 1
        carried = rot.transpose(0, 2, 1) @ u[s]
        gap[rows, s] = direction.error(carried, approx[rows, s])
    stop = perf_counter()
    times = [
        transferred - start,
        estimated - transferred,
        ranked - estimated,
        prepare,
        fit,
        stop - start,
    ]
    if not np.array_equal(np.isfinite(gap), selected):
        raise ValueError("Missing finite estimate")
    return gap, flags, times, calls


def order(number, i):
    offset = (number + i) % len(POLICIES)
    return POLICIES[offset:] + POLICIES[:offset]


def measure(code, i, samples, xyz, triads, u, entry):
    number = list(free.panel()).index(code)
    results = {}
    for name in order(number, i):
        g, flags, times, calls = evaluate(samples, xyz, triads, u, name, (number, i))
        if name in mix.ALLOCATIONS:
            frozen = mix.decode(entry["flags"]["vector"][name], len(u))[mix.SINGLES :]
            np.testing.assert_array_equal(flags, frozen)
        results[name] = (g, times, calls)
    full = results["all"][0]
    for g, _, _ in results.values():
        selected = np.isfinite(g)
        np.testing.assert_allclose(
            g[selected], full[selected], atol=direction.ATOL, rtol=0
        )
    rounded = np.round(full, 6)
    if not np.array_equal(rounded >= screen.THRESHOLD, full >= screen.THRESHOLD):
        rounded = full
    label = f"mixtures.{code}.{i}"
    return dict(
        structure_index=i,
        **direction.archive_errors(label, dict(gap=rounded)),
        seconds=data.quantity(
            np.array([results[k][1] for k in POLICIES]), "second", label + ".times"
        ),
        calls=[results[k][2] for k in POLICIES],
        inspected=[int(np.isfinite(results[k][0]).sum()) for k in POLICIES],
        found=[int((results[k][0] >= screen.THRESHOLD).sum()) for k in POLICIES],
    )


def run(path, output, start, stop):
    import ackredit

    code = path.stem
    pred = read()
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    if pred["versions"] != versions:
        raise ValueError("Changed NH-R9 sampling environment")
    panel = pred["panel"][code]
    if not 0 <= start < stop <= len(panel["structures"]):
        raise ValueError("Invalid structure range")
    with (
        ackredit.capture("NH-R9 mixture fits", context=versions) as cap,
        enm.attribution(),
    ):
        screen.controls()
        initial = previous.previous()[code]
        mapping = direction.mappings()[code]
        system, ca, xyz, sites = mix.source(path, mapping)
        if (
            mapping["positions"] != panel["positions"]
            or initial["positions"] != panel["positions"]
        ):
            raise ValueError("Changed site axis")
        probes = direction.vectors(system, np.asarray(initial["pairs"]))["directions"]
        triads = sites[:, None] + np.arange(-1, 2)
        for i in range(start, stop):
            try:
                samples, d, _ = mix.proposals(system, i, ca, xyz[i])
                entry = panel["structures"][i]
                if (
                    i != entry["structure_index"]
                    or mix.digest(d) != entry["displacements"]
                ):
                    raise ValueError("Changed proposal coordinates")
                result = measure(code, i, samples, xyz[i], triads, probes[i], entry)
            except Exception as exc:
                raise ValueError(f"Unresolved {code} structure_index={i}") from exc
            target = output / f"{code}-{i}.json"
            target.write_text(
                json.dumps(result, separators=(",", ":"), allow_nan=False)
            )
            print(code, i, flush=True)
        record("NH-R9 coordinates and fits", [f"molsysmt:{msm.__version__}"])
        with ackredit.scope("NH-R9 reference panel and fits"):
            for ref, role, context in direction.credits():
                key = "doi:" + ref["doi"]
                ackredit.register_item(id=key, **{"type": "article", **ref})
                ackredit.track_item(key, roles=[role], context=context)
    metadata = dict(
        freeze=mb.digest(mix.FREEZE),
        versions=versions,
        attribution=cap.attribution.to_dict(),
    )
    labels.verify_credits(metadata)
    (output / f"{code}-{start}-{stop}-source.json").write_text(
        json.dumps(metadata, allow_nan=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("start", type=int)
    parser.add_argument("stop", type=int)
    args = parser.parse_args()
    run(args.coordinates, args.output, args.start, args.stop)
