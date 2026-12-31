"""NH-R9. Join the frozen priorities, finite fits and measured workflow times."""

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from statistics import fmean

import numpy as np
from pyunitwizard.record import QuantityRecord

from elastnetmt import pyunitwizard as puw

from . import amide_direction as direction
from . import amide_direction_score as labels
from . import amide_free as free
from . import amide_mixture_time as run
from . import amide_mixtures as mix
from . import amide_modal_score as modal_score
from . import amide_screen as screen
from . import amide_screen_score as prior
from . import mbp_partner as mb


def combine(directory):
    """Merge the bounded jobs, keeping deterministic labels and variable times separate."""
    meta = None
    panel, clock = {}, {}
    for code, case in free.panel().items():
        panel[code], clock[code] = [], []
        for i in range(case["n_structures"]):
            if i % 10 == 0:
                source = json.loads(
                    (directory / f"{code}-{i}-{i + 10}-source.json").read_text()
                )
                if meta is not None and source != meta:
                    raise ValueError("Inconsistent job attribution or freeze")
                meta = source
            r = json.loads((directory / f"{code}-{i}.json").read_text())
            if r["structure_index"] != i:
                raise ValueError("Changed job order")
            panel[code].append(dict(structure_index=i, gap=r.pop("gap")))
            clock[code].append(r)
    fits = dict(**meta, panel=panel)
    times = dict(
        freeze=meta["freeze"],
        policies=list(run.POLICIES),
        phases=list(run.PHASES),
        panel=clock,
    )
    return fits, times


def verify(pred, fits, times):
    if (
        fits["freeze"] != mb.digest(mix.FREEZE)
        or times["freeze"] != fits["freeze"]
        or fits["versions"] != pred["versions"]
        or times["policies"] != list(run.POLICIES)
        or times["phases"] != list(run.PHASES)
        or any(a["panel"].keys() != free.panel().keys() for a in (fits, times))
    ):
        raise ValueError("Changed evidence or timing axes")
    labels.verify_credits(fits)
    methods = {
        u["used_by"]
        for u in fits["attribution"]["uses"]
        if u["item_id"] == "doi:10.1016/S0006-3495(01)76033-X"
        and u["roles"] == ["scientific_criterion"]
    }
    if not {"solve", "sample_modes"} <= methods:
        raise ValueError("Missing mixture sampling credit")


def probabilities(flags, allocation):
    if allocation == "batch":
        return screen.probabilities(flags)
    if allocation == "proposal":
        return np.stack([screen.probabilities(row) for row in flags])
    raise ValueError("Unknown allocation")


def timing(code, i, r, flags, events):
    """Recreate the timed choices without consulting the stored case counts."""
    record = QuantityRecord.from_dict(r["seconds"])
    q = record.to_quantity(field=f"amide.mixtures.{code}.{i}.times", unit="second")
    seconds = np.asarray(puw.get_value(q, to_unit="second"))
    if (
        seconds.shape != (len(run.POLICIES), len(run.PHASES))
        or not np.isfinite(seconds).all()
        or np.any(seconds < 0)
        or np.any(seconds[:, -1] + 1e-9 < seconds[:, :-1].sum(axis=1))
        or any(
            len(r[key]) != len(run.POLICIES) for key in ("calls", "inspected", "found")
        )
    ):
        raise ValueError("Invalid elapsed times or count axes")
    number = list(free.panel()).index(code)
    for j, policy in enumerate(run.POLICIES):
        if policy in mix.ALLOCATIONS:
            rng = np.random.default_rng([928, number, i, mix.ALLOCATIONS.index(policy)])
            selected = run.draw(flags[policy], policy, rng)
        else:
            selected = np.full(events.shape, policy == "all")
        calls = int(selected.any(axis=0).sum())
        inspected = int(selected.sum())
        found = int(events[selected].sum())
        if (calls, inspected, found) != (
            r["calls"][j],
            r["inspected"][j],
            r["found"][j],
        ):
            raise ValueError("Timed decisions disagree with frozen labels")
        yield dict(
            code=code,
            structure_index=i,
            policy=policy,
            order=run.order(number, i).index(policy),
            inspections=inspected,
            calls=calls,
            found=found,
            misses=int(events.sum()) - found,
            time_unit="second",
            **dict(zip(run.PHASES, seconds[j].tolist(), strict=True)),
        )


def align(code, entry, mapping, old, fits, times):
    """Validate the single-mode controls and the order of every replayed axis."""
    n = free.panel()[code]["n_structures"]
    sites = np.asarray(entry["positions"])
    if (
        entry["positions"] != mapping["positions"]
        or old["positions"] != entry["positions"]
        or any(
            [r["structure_index"] for r in records] != list(range(n))
            for records in (old["structures"], entry["structures"], fits, times)
        )
    ):
        raise ValueError("Changed mixture axes")
    rms, peak = (
        modal_score.angstrom("mixtures." + code, entry, k) for k in ("rms", "peak")
    )
    expected = np.linalg.norm(mix.coefficients(), axis=1)
    np.testing.assert_allclose(rms, np.tile(expected, (n, 1)), atol=1e-8, rtol=0)
    if peak.shape != rms.shape or not np.all(
        (peak >= rms - 1e-8) & (peak <= np.sqrt(len(mapping["ca"])) * rms + 1e-8)
    ):
        raise ValueError("Inconsistent peak")
    np.testing.assert_allclose(peak[:, ::2], peak[:, 1::2], atol=1e-8, rtol=0)
    single, mixed, clock = [], [], []
    for i, (s, g, t, p) in enumerate(
        zip(old["structures"], fits, times, entry["structures"], strict=True)
    ):
        a = labels.degrees(f"modal.{code}.{i}", s, "gap")[:, 0].reshape(mix.SINGLES, -1)
        b = labels.degrees(f"mixtures.{code}.{i}", g, "gap")
        if (
            a.shape != (mix.SINGLES, len(sites))
            or b.shape != (mix.MIXED, len(sites))
            or not np.all((b >= 0) & (b <= 180))
            or set(p["flags"]) != set(screen.RULES)
        ):
            raise ValueError("Invalid mixture measurements")
        single.append(a >= screen.THRESHOLD)
        mixed.append(b >= screen.THRESHOLD)
        vector = {
            k: mix.decode(v, len(sites))[mix.SINGLES :]
            for k, v in p["flags"]["vector"].items()
        }
        clock.extend(timing(code, i, t, vector, mixed[-1]))
    return np.stack(single), np.stack(mixed), clock


def subsets(single):
    if single:
        yield "single", "all", "both", slice(None)
        return
    yield "mixture", "all", "both", slice(None)
    yield "pair", "all", "both", slice(0, 60)
    yield "triple", "all", "both", slice(60, None)
    grid = np.tile(np.repeat(mix.modal.GRID, 2), 10)
    signs = np.tile(mix.modal.SIGNS, 50)
    for sign in mix.modal.SIGNS:
        yield "mixture", "all", sign, signs == sign
    for level in mix.modal.GRID:
        yield "mixture", level, "both", grid == level


def entries(code, entry, single, mixed):
    """Stratify the original decisions without assigning fresh budgets."""
    positions = np.asarray(entry["positions"])
    parts = {"all": slice(None)}
    if code == "2LZJ":
        parts.update({8: slice(8, 9), 15: slice(15, 16)})
    policies = [(rule, kind) for rule in screen.RULES for kind in mix.ALLOCATIONS] + [
        ("all", "all"),
        ("none", "none"),
    ]
    for rule, allocation in policies:
        if allocation in mix.ALLOCATIONS:
            flags = [
                mix.decode(r["flags"][rule][allocation], len(positions))
                for r in entry["structures"]
            ]
        for is_single, events, axis in (
            (True, single, slice(0, mix.SINGLES)),
            (False, mixed, slice(mix.SINGLES, None)),
        ):
            if allocation in mix.ALLOCATIONS:
                weights = np.stack([probabilities(d[axis], allocation) for d in flags])
                np.testing.assert_allclose(
                    weights.mean(axis=(1, 2)), screen.BUDGET, atol=1e-12, rtol=0
                )
            else:
                weights = np.full(events.shape, float(rule == "all"))
            for index, sub in parts.items():
                for group, level, sign, mask in subsets(is_single):
                    if index != "all" and (
                        group != "mixture" or level != "all" or sign != "both"
                    ):
                        continue
                    metrics = prior.metrics(
                        events[sub][:, mask], weights[sub][:, mask], positions
                    )
                    metrics.pop("possible_missed_positions")
                    reviewed = metrics["inspections"]
                    yield dict(
                        code=code,
                        role="primary" if code in free.PRIMARY else "sensitivity",
                        structure_index=index,
                        group=group,
                        amplitude=level,
                        length_unit="angstrom",
                        sign=sign,
                        rule=rule,
                        allocation=allocation,
                        **metrics,
                        yield_fraction=(metrics["events"] - metrics["misses"])
                        / reviewed
                        if reviewed
                        else None,
                    )


def primary(table):
    base = [
        r
        for r in table
        if r["role"] == "primary"
        and r["structure_index"] == "all"
        and r["amplitude"] == "all"
        and r["sign"] == "both"
    ]
    out = {}
    for group in ("single", "mixture", "pair", "triple"):
        means = {}
        for rule, allocation in dict.fromkeys(
            (r["rule"], r["allocation"]) for r in base
        ):
            data = [
                r
                for r in base
                if r["group"] == group
                and r["rule"] == rule
                and r["allocation"] == allocation
            ]
            if [r["code"] for r in data] != list(free.PRIMARY):
                raise ValueError("Missing or repeated primary result")
            scores = {}
            for key in (
                "recall",
                "false_positive_rate",
                "yield_fraction",
                "cost_per_1000",
                "inspection_fraction",
            ):
                values = [r[key] for r in data]
                scores[key] = fmean(values) if None not in values else None
            means[rule + "_" + allocation] = scores
        out[group] = means
    scores = {
        (r["code"], r["allocation"]): r["recall"]
        for r in base
        if r["rule"] == "vector" and r["group"] == "mixture"
    }
    paired = {}
    for c in free.PRIMARY:
        b, p = scores[c, "batch"], scores[c, "proposal"]
        paired[c] = None if None in (b, p) else b - p

    def mean_excluding(exclude):
        values = [v for c, v in paired.items() if c != exclude]
        return None if None in values else fmean(values)

    return dict(
        means=out,
        batch_minus_proposal=mean_excluding(None),
        paired=paired,
        omit={c: mean_excluding(c) for c in free.PRIMARY},
    )


def summarize(pred, fits, times):
    verify(pred, fits, times)
    controls = modal_score.read()
    modal_score.validate(controls)
    maps = direction.mappings()
    table, clock = [], []
    for code, entry in pred["panel"].items():
        single, mixed, elapsed = align(
            code,
            entry,
            maps[code],
            controls["panel"][code],
            fits["panel"][code],
            times["panel"][code],
        )
        table.extend(entries(code, entry, single, mixed))
        clock.extend(elapsed)
    return table, clock, primary(table)


def read():
    return json.loads(gzip.decompress(run.GAPS.read_bytes())), json.loads(
        run.TIMES.read_text()
    )


def write_csv(rows, stream):
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument(
        "--combine",
        type=Path,
        help="Merge completed ten-structure jobs and export the evidence alongside them",
    )
    output.add_argument("--table", action="store_true")
    output.add_argument("--clock", action="store_true")
    output.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    pred = run.read()
    fits, times = combine(args.combine) if args.combine else read()
    if args.bibtex:
        verify(pred, fits, times)
        print(labels.bibliography(fits).strip())
    else:
        table, clock, results = summarize(pred, fits, times)
        if args.combine:
            base = args.combine / mix.BASE.name
            raw = json.dumps(fits, separators=(",", ":"), allow_nan=False).encode()
            (args.combine / run.GAPS.name).write_bytes(gzip.compress(raw, mtime=0))
            (args.combine / run.TIMES.name).write_text(
                json.dumps(times, separators=(",", ":"), allow_nan=False) + "\n"
            )
            base.with_suffix(".json").write_text(
                json.dumps(results, indent=2, allow_nan=False) + "\n"
            )
            base.with_suffix(".bib").write_text(
                labels.bibliography(fits).strip() + "\n"
            )
            with base.with_suffix(".csv").open("w", newline="") as stream:
                write_csv(table, stream)
            with base.with_name(base.name + "-clock.csv").open(
                "w", newline=""
            ) as stream:
                write_csv(clock, stream)
        elif args.table:
            write_csv(table, sys.stdout)
        elif args.clock:
            write_csv(clock, sys.stdout)
        else:
            print(json.dumps(results, indent=2, allow_nan=False))
