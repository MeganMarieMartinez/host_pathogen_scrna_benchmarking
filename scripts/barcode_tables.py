"""Shared helpers used by the scoring scripts.
"""
import sys


def load(path):
    """Read a hiv_counts.py table into and return it as a dictionary {barcode: hiv_umis}. Remove "-1" suffix at the end of every barcode (appended by Cell Ranger originally) 

    Parameters
      path: path to the tab-separated table.
    Returns
      dict mapping barcode (str, no "-1") to its HIV UMI count (int).
    Stops the program with an error message if the header is not "barcode<TAB>hiv_umis".
    """
    # start with empty dictionary
    d = {}
    with open(path) as f:
        # read the header (first line), remove end of line whitespace and
        # split at tabs
        header = f.readline().rstrip("\n").split("\t")
        # check first two values are what we expect
        if header[:2] != ["barcode", "hiv_umis"]:
            sys.exit(f"ERROR: {path} does not look like a hiv_counts.py table (header: {header})")
        # loop over remaining lines
        for line in f:
            # split line into columns and keep the first two (barcode and HIV UMI count)
            b, v = line.rstrip("\n").split("\t")[:2]
            # remove the "-1", convert to int, store in dict
            d[b.split("-")[0]] = int(v)
    return d


def check_universes(items, mode, min_cov):
    """
    In scRNA-seq every cell gets its own short DNA tag, a barcode. The barcode universe of a table is the set of cell IDs it contains.
    To score a tool fairly, the tool's table and the Cell Ranger truth table must describe the same cells.
    If a tool only lists the cells where it found a virus, its negative cells are missing, and its FPR would look better than it is.
    
    This function checks that each tool table covers the same cells as the truth table, and report (or fail) if not.
    
    Parameters
        items:  a list of (label, truth, tool) tuples
        mode:    what to do when a problem is found:
                "error" - print an ERROR and stop the program (the default in the scoring scripts)
                "warn"  - print a WARNING and carry on
                "off"   - skip the check completely
        min_cov: the minimum fraction of truth barcodes that must also be in the tool table
    """
    # checking is switched off
    if mode == "off":
        return
    # remember if any table had a problem
    # so we can stop after all tables have been reported
    failed = False
    # check each (lavel, truth, tool) tuple
    for label, truth, tool in items:
        # find the barcodes in both truth and barcodes tables, count them
        shared = len(set(truth) & set(tool))
        # fraction of truth cells that the tool table also has
        cov = shared / len(truth) if truth else 0.0
        # count the tool rows who have an HIV UMI count of 0
        # i.e. cells the tool lists as negative
        n_zero = sum(1 for v in tool.values() if v == 0)

        print(f"barcode universe ({label}): truth {len(truth)}, tool {len(tool)}, shared {shared} "
              f"({cov:.1%} of truth), tool-only {len(tool) - shared}, tool rows with 0 UMIs {n_zero}",
              file=sys.stderr)
        # list of each problem found in this table
        problems = []
        # problem 1: too few truth cells are present in the tool table
        # missing cells are silently dropped from scoring, which can
        # distort sensitivity and FPR
        if cov < min_cov:
            problems.append(f"tool table covers only {cov:.1%} of the {len(truth)} truth barcodes "
                            f"(minimum {min_cov:.0%}); the {len(truth) - shared} missing truth cells "
                            f"are dropped from scoring")
        # problem 2: tool table is non-empty but has NO zero-count rows
        # a tool table where every cell has at least 1 UMI likely only lists positive cells
        # so negative cells are missing
        if tool and n_zero == 0:
            problems.append("tool table has no zero-count rows, so it probably lists only positive "
                            "cells and its negatives are missing")
        # loop over each problem and print it
        # label depending on mode   
        for p in problems:
            print(f"{'ERROR' if mode == 'error' else 'WARNING'} ({label}): {p}", file=sys.stderr)
        # True if there are problems (list isn't empty)
        failed = failed or bool(problems)
        
    if failed and mode == "error":
        sys.exit("Fix the tool table(s) (see hiv_counts.py) or rerun with --universe-check warn/off to override.")