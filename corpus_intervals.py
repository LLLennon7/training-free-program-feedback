#!/usr/bin/env python3
"""Optional check of fixed-program corpus intervals with NumPy and Python 3.10+.

Run from any directory. Inputs are three adjacent data files, reported.csv,
corpus_retrieval.csv and corpus_boundaries.csv. No candidates are executed.
These intervals vary the corpus while the paired intervals in reproduce.py
vary the generated programs. Neither procedure estimates both sources at once.
"""
import csv
import random
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
STAGES = ("E1", "E3")
SEED, DRAWS, BATCH = 20261226, 20_000, 256


def read(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def retrieval(rows):
    # One row per connected component, in order of first encounter. Each sum
    # adds the mean paired score difference for each query in the component.
    # Keep the component sizes because the estimand averages over queries.
    sizes = np.array([int(r["queries"]) for r in rows], dtype=np.int64)
    totals = np.array([[float(r["e1_sum"]), float(r["e3_sum"])] for r in rows])
    check((sizes > 0).all(), "Empty query component")

    def evaluate(weights):
        sums = np.einsum("ij,jk->ik", weights, totals, optimize=False)
        counts = np.einsum("ij,j->i", weights, sizes, optimize=False)
        return sums / counts[:, None]

    return len(rows), evaluate


def boundaries(rows, n_pairs):
    # The two space-separated vectors in each row share a fixed anonymous
    # document order. Identical profiles need be evaluated only once. The
    # signed multiplicity is the count on the left minus the count on the
    # right, separately for each study. Profiles cancelling in both are absent.
    def matrix(key):
        return np.array([list(map(int, r[key].split())) for r in rows], dtype=np.int64)

    num, den = matrix("twice_tp"), matrix("denominator")
    net = np.array([[int(r["e1_net"]), int(r["e3_net"])] for r in rows])
    check(num.shape == den.shape and (den >= num).all() and (num >= 0).all(),
          "Invalid boundary counts")
    check((net.sum(axis=0) == 0).all() and (abs(net).sum(axis=0) <= 2*n_pairs).all(),
          "Invalid signed profile multiplicities")

    def evaluate(weights):
        # Pool document counts within each program before calculating F1.
        # All 20,000 draws were defined for every original endpoint.
        divisor = np.einsum("ij,kj->ik", weights, den)
        check((divisor > 0).all(), "Undefined micro F1 in a resampling draw")
        hits = np.einsum("ij,kj->ik", weights, num)
        diffs = np.einsum("ij,jk->ik", 100.0 * hits / divisor, net, optimize=False)
        return diffs / n_pairs

    return num.shape[1], evaluate


def replay(units, evaluate):
    # Restart the same stream for each corpus. Both studies shared the same
    # seed, so a single sequence of document or component draws suffices.
    observed = evaluate(np.ones((1, units), dtype=np.int64))[0]
    rng = random.Random(SEED)
    population = range(units)
    samples = np.empty((DRAWS, len(STAGES)))
    for start in range(0, DRAWS, BATCH):
        batch = samples[start:start+BATCH]
        weights = np.empty((len(batch), units), dtype=np.int64)
        for w in weights:
            w[:] = np.bincount(rng.choices(population, k=units), minlength=units)
        batch[:] = evaluate(weights)
    samples.sort(axis=0)
    # The original analysis trimmed 1/40 or 1/80 from each tail, with no
    # interpolation between the two nearest order statistics.
    return dict(delta=observed, corpus_lo=samples[500], corpus_hi=samples[-501],
                corpus_lo975=samples[250], corpus_hi975=samples[-251])


def main():
    reported = read("reported.csv")
    ir = read("corpus_retrieval.csv")
    sbd = read("corpus_boundaries.csv")
    worst = 0
    for task, domain, corpus in (("IR", "ID", "SciFact"), ("IR", "OOD", "NFCorpus"),
                                 ("SBD", "ID", "EWT"), ("SBD", "OOD", "GUM")):
        ref = [next(r for r in reported if (r["stage"], r["task"], r["domain"]) ==
                    (stage, task, domain)) for stage in STAGES]
        if task == "IR":
            units, evaluate = retrieval([r for r in ir if r["corpus"] == corpus])
        else:
            n_pairs = np.array([int(r["n"]) for r in ref])
            units, evaluate = boundaries([r for r in sbd if r["corpus"] == corpus], n_pairs)
        check(all(int(r["clusters"]) == units for r in ref), "Wrong resampling unit count")
        result = replay(units, evaluate)
        for i, stage in enumerate(STAGES):
            for key, values in result.items():
                err = abs(values[i] - float(ref[i][key]))
                check(err < 1e-9, f"Mismatch for {corpus} {stage} {key}")
                worst = max(worst, err)
            print(f"{corpus:8} {stage} units={units:3} delta={result['delta'][i]:+.7f} "
                  f"95% [{result['corpus_lo'][i]:+.7f}, {result['corpus_hi'][i]:+.7f}] "
                  f"97.5% [{result['corpus_lo975'][i]:+.7f}, {result['corpus_hi975'][i]:+.7f}]")
    print(f"All eight corpus contrasts verified. Maximum error against rounded CSV {worst:.3g}")


if __name__ == "__main__":
    main()
