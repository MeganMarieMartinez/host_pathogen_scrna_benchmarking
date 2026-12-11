"""score_calls.py - score ONE tool's per-cell HIV calls against the Cell Ranger "truth"
"""

import argparse
import math
import os
import sys
from barcode_tables import load, check_universes

# column names of the output table, in the order the values
# are written in main()
COLS = ["tool", "label", "truth_min_umis", "call_min_umis",
        "n_shared_inf", "n_truthpos_inf", "TP", "FN", "sensitivity", "sens_lo", "sens_hi",
        "n_shared_uninf", "n_truthpos_uninf", "n_truthneg_uninf", "FP", "TN", "FPR", "fpr_lo", "fpr_hi",
        "FP_strict", "FPR_strict", "fprs_lo", "fprs_hi"]

# helper function for a confidence interval for a proportion
def wilson(k, n, z=1.96):
    """Return (p, low, high): the proportion k/n and its 95% Wilson confidence interval.

    Parameters
      k: number of "successes" (e.g. TP)             
      n: number of trials (e.g. TP + FN)
      z: 1.96 corresponds to a 95% confidence level
    Returns (None, None, None) if n is 0
    """
    if n == 0:
        return None, None, None
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, max(0.0, centre - half), min(1.0, centre + half)


def fmt(x):
    """Turn one value into text for the output table:
    None becomes "NA" and floats get 4 decimal places
    Everything else is converted with str()
    """
    return "NA" if x is None else (f"{x:.4f}" if isinstance(x, float) else str(x))


def main():
    """Read the command line, load the four tables, compute the scores for each truth threshold and print/append the results."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tool", required=True)
    ap.add_argument("--label", default="", help="free text, e.g. 25M_rep1")
    ap.add_argument("--truth-inf", required=True)
    ap.add_argument("--truth-uninf", required=True)
    ap.add_argument("--calls-inf", required=True)
    ap.add_argument("--calls-uninf", required=True)
    ap.add_argument("--truth-thresholds", type=int, nargs="+", default=[1, 2, 5])
    ap.add_argument("--call-min", type=int, default=1)
    ap.add_argument("--out", help="append rows to this file") # optional: results are appended to this file (in addition to being printed)
    ap.add_argument("--universe-check", choices=["error", "warn", "off"], default="error",
                help="what to do if a tool table's barcodes don't cover the truth barcodes")
    ap.add_argument("--min-truth-coverage", type=float, default=0.95,
                help="minimum fraction of truth barcodes the tool table must contain")
    a = ap.parse_args()

    # load the 4 tables as dictionaries {barcode: hiv_umis}
    # t = truth, c = calls (the tool)
    # i = infected sample, u = uninfected sample
    ti, tu = load(a.truth_inf), load(a.truth_uninf)
    ci, cu = load(a.calls_inf), load(a.calls_uninf)
    # compare each tool table with its truth table
    check_universes([("infected", ti, ci), ("uninfected", tu, cu)], a.universe_check, a.min_truth_coverage)
    # cells present in BOTH the truth and tool table
    shared_i = sorted(set(ti) & set(ci))
    shared_u = sorted(set(tu) & set(cu))
    print(f"shared barcodes: infected {len(shared_i)} (truth {len(ti)}, tool {len(ci)}); "
          f"uninfected {len(shared_u)} (truth {len(tu)}, tool {len(cu)})", file=sys.stderr)
    if not shared_i or not shared_u:
        sys.exit("ERROR: no shared barcodes: check that both tables use the same barcode format")

    # FPR_strict numerator: every shared uninfected cell where the tool found at least --call-min UMIs
    fp_strict = sum(1 for b in shared_u if cu[b] >= a.call_min)
    # Strict FPR with its 95% interval (S = strict)
    # It does not depend on the truth threshold
    pS, loS, hiS = wilson(fp_strict, len(shared_u))

    # list to save one output row per truth threshold
    rows = []
    # repeat scoring for each truth threshold (1, 2, and 5)
    for t in a.truth_thresholds:
        tp_cells = [b for b in shared_i if ti[b] >= t]
        tp = sum(1 for b in tp_cells if ci[b] >= a.call_min)
        fn = len(tp_cells) - tp
        neg_u = [b for b in shared_u if tu[b] < t]
        fp = sum(1 for b in neg_u if cu[b] >= a.call_min)
        tn = len(neg_u) - fp
        s, slo, shi = wilson(tp, len(tp_cells))
        f, flo, fhi = wilson(fp, len(neg_u))
        rows.append([a.tool, a.label, t, a.call_min,
                     len(shared_i), len(tp_cells), tp, fn, s, slo, shi,
                     len(shared_u), len(shared_u) - len(neg_u), len(neg_u), fp, tn, f, flo, fhi,
                     fp_strict, pS, loS, hiS])
    # turn each row into one text line
    lines = ["\t".join(fmt(x) for x in r) for r in rows]
    print("\t".join(COLS))
    print("\n".join(lines))
    # if --out was given, append the rows to the file too
    if a.out:
        # if a new (missing or empty) file, write header first
        new = not os.path.exists(a.out) or os.path.getsize(a.out) == 0
        with open(a.out, "a") as f:
            if new:
                f.write("\t".join(COLS) + "\n")
            f.write("\n".join(lines) + "\n")
        print(f"appended {len(lines)} rows to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()