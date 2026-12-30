#!/usr/bin/env python3
"""Optional NumPy analysis of the two bearing cohorts from data/rig_counts.csv.

Each row gives counts of healthy, inner-race and outer-race predictions for
one physical bearing under one method. Unit letters are local to a rig and
true class. The intervals condition on the observed programs and rigs.
"""
import csv
from pathlib import Path

try:
    import numpy as np
except ImportError:
    raise SystemExit("This optional analysis requires NumPy (tested with 2.2.6).")

SOURCE = Path(__file__).resolve().parent / "data" / "rig_counts.csv"
LABELS = "HIO"
METHODS = ["Vbest", "ProgramBest"] + [f"{a}{i}" for a in "FN" for i in range(1,9)]
STRATA = {"P": (2,5,7), "O": (5,5,5)}
SEED = 20261227
DRAWS = 10_000


def load_counts():
    """Check the complete cross product before sampling."""
    counts = {}
    with SOURCE.open(encoding="ascii", newline="") as stream:
        for r in csv.DictReader(stream):
            key = r["split"], r["truth"], r["unit"], r["method"]
            values = [int(r["pred_" + label]) for label in LABELS]
            n = {"P":20, "O":1}[r["split"]]
            if key in counts or min(values) < 0 or sum(values) != n:
                raise ValueError(f"Invalid counts or repeated key {key}")
            counts[key] = values
    expected = {(s, t, u, m) for s, sizes in STRATA.items()
                for t, n in zip(LABELS, sizes) for u in "ABCDEFG"[:n] for m in METHODS}
    if set(counts) != expected:
        raise ValueError("Missing or unexpected units or methods")
    return counts


def contrasts(cm):
    """File-level macro-F1 from tables ordered by method, truth, prediction."""
    twice_tp = 2*np.diagonal(cm, axis1=-2, axis2=-1)
    denom = cm.sum(axis=-1) + cm.sum(axis=-2)
    scores = np.divide(twice_tp, denom, out=np.zeros_like(denom, dtype=float),
                       where=denom > 0).mean(axis=-1)
    fixed = scores[...,0] - scores[...,1]
    feedback = (scores[...,2:10] - scores[...,10:18]).mean(axis=-1)
    return np.stack((fixed, feedback), axis=-1)


def evaluate(counts, split):
    """Return both point estimates and the two pairs of percentile limits in pp."""
    # Reset the same generator for each rig. All methods share the sampled units.
    rng = np.random.default_rng(SEED)
    original = np.empty((len(METHODS),3,3), dtype=int)
    boot = np.empty((DRAWS,len(METHODS),3,3), dtype=int)
    for row, (truth,n) in enumerate(zip(LABELS, STRATA[split])):
        by_unit = np.array([[counts[split,truth,u,m] for m in METHODS]
                            for u in "ABCDEFG"[:n]])
        original[:,row,:] = by_unit.sum(axis=0)
        # Sample whole bearings with replacement within each true class.
        draws = rng.integers(n, size=(DRAWS,n))
        boot[:,:,row,:] = by_unit[draws].sum(axis=1)
    limits = np.percentile(contrasts(boot), [2.5,97.5], axis=0)
    return 100*contrasts(original), 100*limits.T


def main():
    counts = load_counts()
    print("Rig  Contrast             Estimate (pp)       95% interval (pp)")
    for split in STRATA:
        effect, limits = evaluate(counts, split)
        for label, point, (lo,hi) in zip(("Vbest - ProgramBest", "Mean F - N"), effect, limits):
            print(f"{split:4} {label:20} {point:12.6f}    [{lo:10.6f}, {hi:10.6f}]")


if __name__ == "__main__":
    main()
