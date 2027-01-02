"""Record experimental PDZ3 peptide preference from the published Kd cube."""

import json
from math import log

import ackredit

DOI = "10.1371/journal.pcbi.1004771"
FIGURE = f"{DOI}.g002"
NEUTRAL = log(2)
# Figure 2B, in µM. Each entry is (mean, standard deviation).
KD = {
    "WT": {"CRIPT": (0.8, 0.09), "T-2F": (36.0, 2.1)},
    "G330T": {"CRIPT": (2.2, 0.33), "T-2F": (1.8, 0.33)},
    "H372A": {"CRIPT": (26.9, 6.3), "T-2F": (1.9, 0.3)},
    "G330T/H372A": {"CRIPT": (22.1, 2.6), "T-2F": (0.5, 0.05)},
}


def _preference(cript, t2f):
    if cript is None or t2f is None:
        return {"status": "unresolved", "reason": "Missing or censored measurement"}
    c, dc = cript
    f, df = t2f
    if min(c - dc, f - df) <= 0:
        return {"status": "unresolved", "reason": "Nonpositive lower Kd endpoint"}
    low, high = log((c - dc) / (f + df)), log((c + dc) / (f - df))
    if low > NEUTRAL:
        status = "T-2F"
    elif high < -NEUTRAL:
        status = "CRIPT"
    elif -NEUTRAL <= low <= high <= NEUTRAL:
        status = "within_twofold"
    else:
        status = "overlaps_threshold"
    return {"status": status, "log_ratio": log(c / f), "interval": [low, high]}


def run():
    with ackredit.capture("PDZ3 equilibrium binding reference") as cap:
        key = f"doi:{DOI}"
        ackredit.register_item(
            id=key,
            type="article",
            title="The Context-Dependence of Mutations: A Linkage of Formalisms",
            doi=DOI,
            authors=["Poelwijk, Frank J.", "Krishna, Vinod", "Ranganathan, Rama"],
            year=2016,
        )
        ackredit.track_item(key, roles=["experimental_data"], context={"figure": "2B"})
    return dict(
        figure=f"https://doi.org/{FIGURE}",
        measurement="Kd in µM (mean, standard deviation)",
        preference="ln(Kd_CRIPT / Kd_T-2F)",
        interval="Endpoint bounds from mean ± one published SD, without assuming independent errors",
        neutral_window=[-NEUTRAL, NEUTRAL],
        backgrounds={
            background: dict(
                kd_micromolar=values, **_preference(values["CRIPT"], values["T-2F"])
            )
            for background, values in KD.items()
        },
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
