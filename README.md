# When Do Development Scores Help Language Models Write Training-Free Programs?

Wenjie Liu, 30 December 2026

This companion reproduces numerical comparisons in the preprint from frozen scores and error counts. It contains 16 CSV files. No external service, original dataset or new inference is needed to check the statistics.

[Preprint and archived materials on Zenodo](https://doi.org/10.5281/zenodo.25791355)

Cite Wenjie Liu (2026), *When Do Development Scores Help Language Models Write Training-Free Programs?* Zenodo. DOI 10.5281/zenodo.25791355.

## Running the analyses

Unzip the whole directory. Use Python 3.10 or newer. The first command uses only the standard library. The next two use NumPy. They can be run in any order. The final command is optional and produces the three vector figures with ReportLab and the DejaVu Sans fonts distributed with Matplotlib.

    python3 reproduce.py
    python3 corpus_intervals.py
    python3 rig_intervals.py
    python3 figures.py figures

The statistical scripts print results and raise an error if their numerical checks fail. The checks used Python 3.11 and NumPy 2.2.6. Figure generation used ReportLab 4.4.10 and DejaVu Sans from Matplotlib 3.10.7. If Matplotlib is unavailable, set DEJAVU_DIR to a directory containing DejaVuSans.ttf and DejaVuSans-Bold.ttf.

## Language tasks

The study codes are E1 for the paired prompt comparison, E2 for the four additional prompt variants on the first twelve proposals per start, and E3 for score feedback. IR uses SciFact and NFCorpus. SBD uses EWT and GUM. ID means the source test corpus and OOD its transfer counterpart. Both tasks use scores on a 0 to 100 scale. Count a program once within a corpus. Its transfer result belongs to the same generated program. The two tasks have separate programs.

* templates.txt contains the common language task templates, interfaces, synthetic checks and eight initial functions. Individual requests and generated histories are omitted.
* reference.csv gives starting rules and fixed baselines. R1 through R4 are starting rankers. S1 through S4 are starting boundary detectors.
* instructions.csv records the score of each implementation or fallback. Replicate indexes the matched proposal within its start. P is neutral, F is the forecast with rejection, B has no ending, Y removes the rejection instruction, W reverses the forecast and S uses structured fields. The two same-as-P flags compare the deployed outputs and the available syntax trees with the neutral arm. Empty fields indicate unavailable diagnostics. The direction column gives the original proposal direction. The target subset number follows Appendix A.
* pool.csv gives all candidate scores. J makes fresh attempts, H sees history, V sees its own scores, G sees rotated scores and R samples structural combinations. Each block starts from one parent, with twelve attempts per strategy. Visible counts output tokens under the study tokenizer.
* selection.csv supplies the held-out result after selection at each checkpoint. The value common denotes the prefix constrained by the minimum visible output budget across the four model strategies. The deployed column already includes fallback to base for failed outcomes. The endpoint is point 12.
* boundaries.csv gives true positives, false positives and false negatives per genre for selected H and V programs. Sum counts before computing micro F1. A difference summed across six runs on the same documents does not count distinct additional boundaries.
* reported.csv stores the archived estimates, rounded to nine decimal places. The first analysis script checks paired estimates and the two families of Holm-adjusted tests. Each independent resampling run uses seed 20261226 and 20,000 draws. The main intervals hold the test corpus fixed. The second script holds programs fixed, reusing one component or document resample across all comparisons on the same corpus. The intervals answer separate questions.
* corpus_retrieval.csv contains component sizes and sums of query-level mean paired differences. corpus_boundaries.csv contains aligned vectors of twice the true-positive count and the F1 denominator. Identical document count profiles are merged. Net multiplicity is the number of appearances on the left minus the number on the right of each contrast. Profiles cancelling from both contrasts are unnecessary.

## Bearing diagnosis

* bearing_fixed.csv includes confusion counts by evaluation and method. H, I and O mean healthy, inner-race damage and outer-race damage. The first character gives truth and the second prediction. Macro-F1 is in percentage points. O_alternate uses different healthy recordings and reuses the ten faulty records in O. It adds no new faulty specimens.
* bearing_pairs.csv reports eight new drafts on each of P and O. S is the starting score, N the masked endpoint and F the visible endpoint. Average the two within-draft differences before enumerating all 256 signs.
* rig_counts.csv contains counts for each anonymous bearing within its rig and class. Unit letters restart within each stratum. The rig script uses the same physical-unit draw for all methods, stratifies on true class and recomputes macro-F1. It uses NumPy seed 20261227 and 10,000 draws.

## Motion forecasting

* cmu.csv reports test errors in mm for the 38-joint and 25-joint protocols. Take the mean across eight action rows. The rows refer to different numbers of overlapping windows.
* lafan.csv reports errors by subject in native units. Only the designated subject and within-subject signs are used for the transfer statements.
* motion_dev.csv, matrix_dev.csv and motion_files.csv give the development baselines, 78 eligible matrices and per-file errors. File numbers restart within each action. The main script reconstructs each action mean with window weights, then applies equal action weights. It also recomputes the worst file mixture in Equation (2).

## Scope

The archive supports statistical checks of the reported comparisons. It does not regenerate model responses, independently rescore raw predictions or reproduce timing measurements. The original generation services, controller logs, model weights, raw data, identifiers for individual requests, test text and sensor signals are excluded. The qualitative review of selected code and all cohort definitions are described in the manuscript and accompanying notes. The names and versions of source datasets refer to their original distributions. See the paper for citations.
