#!/usr/bin/env python3
"""Recompute the preprint's summary statistics from the 13 core CSV files.

Run with Python 3.10+ from any directory. No third-party packages or network.
The script reads frozen scores. It never runs candidates or changes a file.
Paired intervals condition on the observed corpora. Corpus-resampling intervals
are checked separately by corpus_intervals.py with two additional CSV files.
"""
import csv
import math
import random
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from statistics import mean

DATA = Path(__file__).resolve().parent / "data"
SEED, DRAWS = 20261226, 20_000
# Ordering matters for the replay of the original pseudorandom stream.
CORPORA = {"SciFact": ("IR", "ID"), "EWT": ("SBD", "ID"),
           "NFCorpus": ("IR", "OOD"), "GUM": ("SBD", "OOD")}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y, label):
    # The published summary was rounded to nine places after the decimal.
    check(abs(x - float(y)) < 1e-9, f"{label} mismatch, calculated {x}, expected {y}")


def rows(name):
    with (DATA / (name + ".csv")).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def index(records, *fields):
    result = {}
    for r in records:
        key = tuple(r[field] for field in fields)
        check(key not in result, f"Duplicate key {key}")
        result[key] = r
    return result


def score(r):
    return float(r["deployed"])


def matched(records, corpus, n):
    """Return blocks in parent and numeric replicate order."""
    by_block = defaultdict(dict)
    for r in records:
        if r["corpus"] == corpus:
            cell = by_block[r["parent"], int(r["replicate"])]
            check(r["arm"] not in cell, "Duplicate treatment in block")
            cell[r["arm"]] = r
    prefix = "R" if CORPORA[corpus][0] == "IR" else "S"
    return [by_block[prefix + str(i), j] for i in range(1, 5) for j in range(1, n + 1)]


def paired(blocks, contrast, rng):
    a, b = contrast.split("-")
    left = [score(cell[a]) for cell in blocks]
    right = [score(cell[b]) for cell in blocks]
    diff = [x - y for x, y in zip(left, right)]
    n, k = len(diff), len(diff) // 4
    strata = [diff[i:i + k] for i in range(0, n, k)]
    obs = sum(diff) / n
    extreme, boot = 0, []
    # The two draws are interleaved, including on transfer corpora. Only
    # in-domain p-values are reported. Each sign acts on a complete pair.
    for _ in range(DRAWS):
        boot.append(sum(sum(rng.choices(cell, k=k)) for cell in strata) / n)
        null = sum(x if rng.getrandbits(1) else -x for x in diff) / n
        extreme += abs(null) >= abs(obs) - 1e-12
    boot.sort()
    return dict(n=n, left=mean(left), right=mean(right), delta=obs,
                lo=boot[500], hi=boot[-501], lo975=boot[250], hi975=boot[-251],
                wins=sum(x > 0 for x in diff), ties=diff.count(0),
                losses=sum(x < 0 for x in diff)), (extreme + 1) / (DRAWS + 1)


def primary(instructions, endpoints):
    print("\nPaired estimates, fixed corpora. W/T/L and 95% paired intervals")
    reported = index(rows("reported"), "stage", "task", "domain")
    for stage, data, n, contrast in (("E1", instructions, 24, "F-P"),
                                     ("E3", endpoints, 6, "V-H")):
        rng = random.Random(SEED)
        results = {}
        for corpus, (_, domain) in CORPORA.items():
            result, p = paired(matched(data, corpus, n), contrast, rng)
            if domain == "ID":
                result["raw_p"] = p
            results[corpus] = result
        # Holm step-down adjustment within each two-task in-domain family.
        ordered = sorted((r for r in results.values() if "raw_p" in r),
                         key=lambda r: r["raw_p"])
        adjusted = 0
        for k, r in enumerate(ordered):
            adjusted = max(adjusted, min(1, (len(ordered) - k) * r["raw_p"]))
            r["holm_p"] = adjusted
        for c, r in results.items():
            ref = reported.pop((stage, *CORPORA[c]))
            check(ref["contrast"] == contrast, "Unexpected contrast")
            for field, v in r.items():
                close(v, ref[field], f"{stage} {c} {field}")
            test = ""
            if "raw_p" in r:
                test = f" p={r['raw_p']:.8f} Holm={r['holm_p']:.8f}"
            print(f"{stage} {c:8} {contrast} n={r['n']:2} "
                  f"{r['left']:.6f} - {r['right']:.6f} = {r['delta']:+.6f} "
                  f"[{r['lo']:.6f}, {r['hi']:.6f}] "
                  f"{r['wins']}/{r['ties']}/{r['losses']}{test}")
    check(not reported, "Unused rows of reported.csv")
    print("Checked eight paired means, counts, 95% and 97.5% paired intervals, "
          "and four raw and adjusted p-values. Corpus intervals excluded.")


def instructions_report(data):
    print("\nE1 prompt diagnostics and E2 matched subset (exploratory)")
    for c in CORPORA:
        blocks = matched(data, c, 24)
        f = [b["F"] for b in blocks]
        same = sum(int(r["same_output_as_P"]) for r in f)
        ast = [r for r in f if r["same_ast_as_P"]]
        changed = [b["F"] for b in blocks if b["F"]["same_ast_as_P"] == "0"
                   and all(b[a]["status"] == "valid" for a in "FP")]
        tied = sum(int(r["same_output_as_P"]) for r in changed)
        print(f"{c} F and P identical outputs {same}/{len(f)}, identical ASTs "
              f"{sum(int(r['same_ast_as_P']) for r in ast)}/{len(ast)}, "
              f"identical outputs given valid different ASTs {tied}/{len(changed)}")
        # A strict change in the proposed direction is impossible at the
        # corresponding endpoint. All pairs remain in the overall analysis.
        eligible = [r for r in f if r["direction"] and min(int(r["n"]), int(r["guard_n"])) >= 20]
        limits = {"higher": 100, "lower": 0}
        blocked = Counter(r["slice_id"] for r in eligible
                          if float(r["parent_target"]) == limits[r["direction"]])
        print(f"  Direction at limit {sum(blocked.values())}/{len(eligible)} "
              f"by slice {dict(sorted(blocked.items()))}, unavailable {len(f)-len(eligible)}")
        subset = [b for b in blocks if "B" in b]
        check(len(subset) == 48 and all(int(b["B"]["replicate"]) <= 12 for b in subset),
              "Unexpected E2 subset")
        w = [b["W"] for b in subset if b["W"]["direction"] and int(b["W"]["n"]) >= 20]
        movement = [(float(r["target"]) - float(r["parent_target"])) *
                    (1 if r["direction"] == "higher" else -1) for r in w]
        print(f"  W moved in original/reversed direction "
              f"{sum(x > 1e-9 for x in movement)}/{sum(x < -1e-9 for x in movement)} "
              f"among {len(w)} evaluable proposals")
        # Reuse one stratified draw across all matched contrasts.
        contrasts = ("P-B", "F-Y", "F-W", "F-S", "Y-P", "F-P")
        deltas = {k: [score(b[k[0]]) - score(b[k[2]]) for b in subset] for k in contrasts}
        boot = defaultdict(list)
        rng = random.Random(SEED)
        for _ in range(DRAWS):
            ids = [j for i in range(0, 48, 12) for j in rng.choices(range(i, i+12), k=12)]
            for k, v in deltas.items():
                boot[k].append(math.fsum(v[j] for j in ids) / 48)
        for k, v in deltas.items():
            z = sorted(boot[k])
            print(f"  E2 {k} {mean(v):+.6f} [{z[500]:.6f}, {z[-501]:.6f}]")


def search(reference, selection, endpoints, pool):
    print("\nE3 search. Pool means include parent fallback. Selection gain = endpoint - pool")
    for c in CORPORA:
        baseline = {p: score(r) for (name, p), r in reference.items() if name == c}
        print(c, " ".join(f"{p}={s:.4f}" for p, s in baseline.items()))
        blocks = matched(endpoints, c, 6)
        means, pools = {}, {}
        for a in "RJHGV":
            candidates = [r for r in pool if r["corpus"] == c and r["arm"] == a]
            check(len(candidates) == 24 * 12, "Incorrect candidate count")
            means[a] = mean(score(b[a]) for b in blocks)
            pools[a] = mean(map(score, candidates))
            valid = sum(r["status"] == "valid" for r in candidates)
            tokens = sum(int(r["visible"] or 0) for r in candidates) / 24
            cost = "" if a == "R" else f" mean visible output={tokens:.1f}"
            print(f"  {a} pool={pools[a]:.6f} selected={means[a]:.6f} "
                  f"gain={means[a]-pools[a]:+.6f} valid={valid}/{len(candidates)}{cost}")
        gap = means["V"] - means["H"]
        diff = pools["V"] - pools["H"]
        print(f"  V-H {gap:+.6f} = pool {diff:+.6f} plus selection {gap-diff:+.6f}")
        path = []
        for point in ("1", "3", "6", "9", "12", "common"):
            cells = matched([r for r in selection if r["point"] == point], c, 6)
            path.append(f"{point}={mean(score(b['V'])-score(b['H']) for b in cells):+.5f}")
        print("  V-H by budget", *path)
        effects = [score(b["V"]) - score(b["H"]) for b in blocks]
        valid_pairs = [d for d, b in zip(effects, blocks)
                       if all(b[a]["status"] == "valid" for a in "VH")]
        print(f"  Both valid {len(valid_pairs)}/24 mean {mean(valid_pairs):+.6f}, "
              f"excluding first wave {mean(d for i,d in enumerate(effects) if i%6 >= 2):+.6f}")
        for i in range(0, 24, 6):
            parent = blocks[i]["V"]["parent"]
            values = effects[i:i+6]
            print(f"  {parent} V-H {mean(values):+.6f}, "
                  f"omit {parent} {mean(effects[:i]+effects[i+6:]):+.6f}, "
                  f"paired deltas " + " ".join(f"{v:+.3f}" for v in values))
            if c == "EWT" and parent == "S3":
                print(f"  S3 share of signed net difference {100*sum(values)/sum(effects):.2f}%")


def boundary_report(endpoints):
    print("\nSentence boundaries. Count differences sum six evaluations of the same documents")
    data = rows("boundaries")
    index(data, "corpus", "parent", "replicate", "arm", "genre")
    for c in ("EWT", "GUM"):
        blocks = matched(endpoints, c, 6)
        groups = defaultdict(list)
        diff = defaultdict(Counter)
        metrics = defaultdict(list)
        for r in data:
            if r["corpus"] == c:
                groups[r["parent"], r["replicate"], r["arm"]].append(r)
        for b in blocks:
            for a in "VH":
                p, j = b[a]["parent"], b[a]["replicate"]
                group = groups.pop((p, j, a))
                tp, fp, fn = (sum(int(r[k]) for r in group) for k in ("tp", "fp", "fn"))
                f1 = 200 * tp / (2*tp + fp + fn)
                close(f1, score(b[a]), f"{c} {p} {j} {a} micro F1")
                if p == "S3":
                    metrics[a].append((100*tp/(tp+fp), 100*tp/(tp+fn), f1))
                    for r in group:
                        for k in ("tp", "fp", "fn"):
                            diff[r["genre"]][k] += int(r[k]) * (1 if a == "V" else -1)
        check(not groups, "Unmatched boundary data")
        for a in "HV":
            print(f"{c} S3 {a} mean precision/recall/F1",
                  " ".join(f"{mean(x):.6f}" for x in zip(*metrics[a])))
        diff["total"] = Counter({k: sum(v[k] for v in diff.values()) for k in ("tp", "fp", "fn")})
        for genre, v in diff.items():
            print(f"  {genre:13} V-H   TP {v['tp']:+4}   FP {v['fp']:+4}   FN {v['fn']:+4}")
    print("Recomputed 96 selected endpoint micro F1 scores from genre counts.")


def bearings():
    fixed = rows("bearing_fixed")
    index(fixed, "split", "method")
    print("\nBearing classification. File-level macro F1 in points, rows are true classes")
    scores, sizes = {}, {}
    for r in fixed:
        split, method = r["split"], r["method"]
        m = [[int(r[t+p]) for p in "HIO"] for t in "HIO"]
        support = list(map(sum, m))
        predicted = list(map(sum, zip(*m)))
        check(sum(support) == int(r["files"]), "Incorrect confusion total")
        size = (int(r["bearings"]), int(r["files"]), support)
        check(sizes.setdefault(split, size) == size, "Inconsistent class totals")
        f1 = mean(200*m[i][i] / (support[i]+predicted[i]) for i in range(3))
        close(f1, r["macro_f1_pct"], f"{split} {method} macro F1")
        scores[split, method] = f1
        print(f"  {split:11} {method:12} {f1:9.5f} "
              f"fault called healthy {m[1][0]+m[2][0]}/{sum(support[1:])} "
              f"healthy called faulty {sum(m[0][1:])}/{support[0]}")
    for s in sizes:
        print(f"  {s} Vbest - ProgramBest {scores[s,'Vbest']-scores[s,'ProgramBest']:+.6f}")
    print(f"Checked {len(scores)} confusion tables. Main splits, bearings and files",
          *(sum(sizes[s][i] for s in ("T1", "T2", "P", "O")) for i in range(2)))
    pairs = index(rows("bearing_pairs"), "group", "split")
    print("Feedback comparison with one independent sign per shared draft")
    for label, domains in (("P", "P"), ("O", "O"), ("Equal rigs", "PO")):
        arm = {a: [mean(float(pairs[str(i), d][a]) for d in domains)
                   for i in range(1, 9)] for a in "SNF"}
        delta = [f-n for f, n in zip(arm["F"], arm["N"])]
        print(f"  {label} " + " ".join(f"{a}={mean(x):.6f}" for a, x in arm.items())
              + f" F-N={mean(delta):+.6f} wins={sum(d > 0 for d in delta)}/8")
    # The primary contrast averages the two rigs within each draft first.
    signs = product((-1, 1), repeat=len(delta))
    extreme = sum(abs(sum(s*d for s, d in zip(sign, delta))) >= abs(sum(delta))-1e-12
                  for sign in signs)
    size = 2**len(delta)
    print(f"  Equal rigs, exact two-sided sign-flip p={extreme}/{size}={extreme/size:.6f}")


def motion():
    cmu = index(rows("cmu"), "candidate", "action")
    actions = sorted({a for _, a in cmu})
    print("\nCMU. Equal action weights, millimeters, all and directly modeled joints")
    print("Windows", sum(int(cmu["Hold", a]["windows"]) for a in actions))
    averages = {}
    fields = ("E10_mm", "E25_mm", "modeled10_mm", "modeled25_mm")
    for m in ("Hold", "CV", "A", "PairLater", "MSRGCN"):
        averages[m] = [mean(float(cmu[m, a][k]) for a in actions) for k in fields]
        print(f"  {m:10}", " ".join(f"{x:9.4f}" for x in averages[m]))
    print("PairLater reductions from Hold at frames 10 and 25",
          *(f"{100*(1-p/h):.3f}%" for p, h in zip(averages["PairLater"][:2], averages["Hold"])))
    gaps = {a: [float(cmu["Hold", a][k])-float(cmu["PairLater", a][k]) for k in fields[:2]]
            for a in actions}
    print("Actions improving at both horizons", sum(min(x) > 0 for x in gaps.values()))
    print(f"Jumping E25 increase {-gaps['jumping'][1]:.4f} mm")
    print("Running plus walking share of net E25 reduction",
          f"{100*(gaps['running'][1]+gaps['walking'][1])/sum(x[1] for x in gaps.values()):.2f}%")

    lf = index(rows("lafan"), "candidate", "history", "subject", "frame")
    subjects = sorted({s for _, _, s, _ in lf})
    print("\nLaFAN1. Native units, windows",
          sum(int(lf["Hold", "10", s, "10"]["windows"]) for s in subjects))
    for h in ("10", "50"):
        wins = 0
        for s in subjects:
            x = {m: [float(lf[m, h, s, t]["native"]) for t in ("10", "25")]
                 for m in ("Hold", "A", "PairLater")}
            wins += all(a < b for a, b in zip(x["PairLater"], x["Hold"]))
            print(f"  history {h}, subject {s} " +
                  " ".join(f"{m} {v[0]:.4f}/{v[1]:.4f}" for m, v in x.items()))
        print(f"  PairLater improves on Hold at both horizons for {wins}/{len(subjects)} subjects")

    dev = {r["name"]: (float(r["E10"]), float(r["E25"])) for r in rows("motion_dev")}
    matrix = rows("matrix_dev")
    print("\nCMU development only, E10/E25")
    for m, v in dev.items():
        print(f"  {m} {v[0]:.4f}/{v[1]:.4f}")
    good = [r for r in matrix if all(float(r[k]) < min(dev["Hold"][i], dev["CV"][i])
                                    for i, k in enumerate(("E10", "E25")))]
    # Reconstruct action averages and Eq. (2) from file-level errors.
    files = index(rows("motion_files"), "model", "action", "file_number")
    by_action = {a: [k for k in files if k[:2] == ("Hold", a)] for a in actions}
    check(all(len(keys) == 5 for keys in by_action.values()), "Expected five files per action")
    check(sum(int(files[k]["windows"]) for ks in by_action.values() for k in ks) == 34212,
          "Incorrect number of development windows")
    def errors(name, h):
        result = {}
        for a, keys in by_action.items():
            z = [files[name, a, k[2]] for k in keys]
            check(all(r["windows"] == files[k]["windows"] for r,k in zip(z,keys)), "Unequal coverage")
            result[a] = [float(r[h]) for r in z]
        return result
    def average(err):
        return mean(sum(v*int(files[k]["windows"]) for v,k in zip(err[a],keys)) /
                    sum(int(files[k]["windows"]) for k in keys) for a,keys in by_action.items())
    for name, pair in dev.items():
        for h, expected in zip(("E10", "E25"), pair):
            close(average(errors(name,h)), expected, "Development summary")
    robust = []
    for r in matrix:
        gaps = []
        for h in ("E10","E25"):
            vals = errors(r["model"], h)
            close(average(vals), r[h], "Matrix error")
            for baseline in ("Hold","CV"):
                ref = errors(baseline,h)
                gaps.append(mean(max(x-y for x,y in zip(vals[a],ref[a])) for a in actions))
        close(max(gaps), r["worst_file_mix_gap"], "Eq. (2) gap")
        if max(gaps) < 0:
            robust.append(r)
    check(all(r in good for r in robust), "Inconsistent file-mixture gap")
    print(f"Fixed forward pass, {len(good)}/{len(matrix)} beat both baselines at both horizons, "
          f"{len(robust)} also have negative recomputed worst-case file-mixture gaps")
    best = min(good, key=lambda r: float(r["E10"]) + float(r["E25"]))
    print(f"  Lowest mean error {best['model']} {float(best['E10']):.4f}/{float(best['E25']):.4f}")


def main():
    instructions, selection, pool = map(rows, ("instructions", "selection", "pool"))
    reference = index(rows("reference"), "corpus", "procedure")
    endpoints = [r for r in selection if r["point"] == "12"]
    for data, extra in ((instructions, []), (selection, ["point"]), (pool, ["step"])):
        index(data, "corpus", "parent", "replicate", "arm", *extra)
        for r in data:
            base = score(reference[r["corpus"], r["parent"]])
            close(base, r["base"], "Parent score")
            if r["status"] != "valid":
                close(base, score(r), "Parent fallback")
    primary(instructions, endpoints)
    instructions_report(instructions)
    search(reference, selection, endpoints, pool)
    boundary_report(endpoints)
    bearings()
    motion()
    print("\nAll implemented checks passed.")


if __name__ == "__main__":
    main()
