"""hiv_counts.py - turn each tool's native output into ONE common table of HIV counts per cell.
"""

import argparse
import gzip
import os
import re
import sys
import pandas as pd

def opener(path):
    """
    Open a text file for reading.
    Files ending in .gz are decompressed.
    """
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def find_file(folder, stem):
    """Return the path of folder/stem or folder/stem.gz, whichever exists. Stops program if neither exists."""
    for name in (stem, stem + ".gz"):
        p = os.path.join(folder, name)
        if os.path.exists(p):
            return p
    sys.exit(f"ERROR: neither {stem} nor {stem}.gz found in {folder}")


def norm(bc):
    """ Remove whitespace and "-1" suffix added by Cell Ranger
    """
    
    return bc.strip().split("-")[0]


def write_table(path, barcodes, counts):
    """Write the two-column table (barcode, hiv_umis) to disk.
    
    Parameters
      path:     output file name
      barcodes: list of ALL cells to write, in order
      counts:   dict {barcode: HIV UMIs}
    """
    
    with open(path, "w") as out:
        # header
        out.write("barcode\thiv_umis\n")
        for b in barcodes:
            # returns the count for barcode b or 0 if the barcode isn't in the dict
            out.write(f"{b}\t{counts.get(b, 0)}\n")


def cmd_cellranger(a):
    """Subcommand "cellranger": HIV UMIs per cell from a Cell Ranger count matrix
    
    Finds the HIV genes, finds their rows in the matrix, and adds up their counts for every cell.

    Cell Ranger's filtered_feature_bc_matrix folder contains:
      features.tsv(.gz)  one line per gene 
      barcodes.tsv(.gz)  one line per cell
      matrix.mtx(.gz)    the counts table (only non-zero entries)
    """
    # 1. which genes are HIV: every gene_id on the HIV contig in the GTF the reference was built from
    hiv_ids = set()
    with opener(a.gtf) as f:
        for line in f:
            # Skip comments
            if line.startswith("#"):
                continue
            # split line into its columns
            c = line.rstrip("\n").split("\t")
            # skip incorrect lines and lines not on the HIV contig
            if len(c) < 9 or c[0] != a.contig:
                continue
            # pull out the text between the quotes after gene_id
            # e.g. gene_id "HIV-1_pNL4-3_gag"; ...
            m = re.search(r'gene_id "([^"]+)"', c[8])
            # m.group(1) is the text in the parentheses
            # e.g. gene id
            if m:
                hiv_ids.add(m.group(1))
    # if not HIV gebes found, possibly wrong --contig or --gtf            
    if not hiv_ids:
        sys.exit(f"ERROR: no genes on contig '{a.contig}' in {a.gtf} (check --contig and --gtf)")

    # 2. which matrix rows those are (features.tsv column 1 = gene_id, column 2 = gene name)
    # read as list of rows
    feats = [l.rstrip("\n").split("\t") for l in opener(find_file(a.matrix_dir, "features.tsv"))]
    # position and row of the HIV genes
    rows = {i + 1 for i, ft in enumerate(feats) if ft[0] in hiv_ids}
    # gene names of the HIV rows
    names = [ft[1] if len(ft) > 1 else ft[0] for i, ft in enumerate(feats) if (i + 1) in rows]
    # GTF has HIV genes but none of them are in this matrix
    # point to possible reference difference
    if not rows:
        sys.exit("ERROR: none of the HIV genes in the GTF are in features.tsv (wrong reference for this matrix?)")
    # print which HIV genes were found    
    print(f"HIV genes found in matrix: {len(rows)} of {len(hiv_ids)} in the GTF: {', '.join(names)}", file=sys.stderr)

    # 3. barcodes in the same order as the matrix columns
    # remove "-1" suffix
    barcodes = [norm(l) for l in opener(find_file(a.matrix_dir, "barcodes.tsv"))]

    # 4. stream matrix.mtx (MatrixMarket coordinate: row col value, 1-based), keep HIV rows only
    
    # dic to hold {barcode: total HIV UMIs}
    counts = {}
    # line by line read of matrix.mtx
    with opener(find_file(a.matrix_dir, "matrix.mtx")) as f:
        # False until we read line "rows columns entries"
        dims_seen = False
        for line in f:
            # skip comments
            if line.startswith("%"):
                continue
            # first non-comment line has matrix size )"n_rows n_cols n_entries")
            # check that it matches the features and barcodes files
            if not dims_seen:           
                nr, nc, _ = line.split()
                if int(nc) != len(barcodes) or int(nr) != len(feats):
                    sys.exit(f"ERROR: matrix is {nr}x{nc} but features/barcodes files give {len(feats)}x{len(barcodes)}")
                dims_seen = True
                continue
            # every other line is one entry (row number, column number, count)
            r, c, v = line.split()
            # only keep entries that belong to an HIV gene row
            if int(r) in rows:
                # column number -> barcode
                b = barcodes[int(c) - 1]
                # add this entry to the cell's running total
                counts[b] = counts.get(b, 0) + int(float(v))
    # write one row for EVERY barcode in the matrix
    # cells with no HIV entry get 0            
    write_table(a.out, barcodes, counts)
    # log: cells with at least 1 HIV UMI, and total UMIs
    pos = sum(1 for b in barcodes if counts.get(b, 0) > 0)
    print(f"{a.out}: {len(barcodes)} barcodes, {pos} with >=1 HIV UMI, {sum(counts.values())} HIV UMIs", file=sys.stderr)


def cmd_pathogentrack(a):
    """Subcommand "pathogentrack": HIV UMIs per cell from PathogenTrack's microbes.tsv
    """
    # compile pattern once
    rx = re.compile(a.taxon_regex, re.I)
    with open(a.microbes) as f:
        # first item in the header is the word "gene"
        # every other item is a cell barcode
        header = f.readline().rstrip("\n").split("\t")
        # strip -1 if it's there with norm()
        barcodes = [norm(b) for b in header[1:]]
        # counts = {barcode: HIV UMIs}
        # matched = names of the taxon rows that were added in
        counts, matched = {}, []
        for line in f:
            c = line.rstrip("\n").split("\t")
            # skip taxa that do not look like HIV
            if not rx.search(c[0]):
                continue
            matched.append(c[0])
            # zip to pair each barcode with its count from the same column
            # counts are added up over all matching taxa
            for b, v in zip(barcodes, c[1:]):
                counts[b] = counts.get(b, 0) + int(v)
    # No HIV row at all, so every cell gets a 0            
    if not matched:
        print("No taxon matching the HIV pattern in microbes.tsv: every cell is a negative.", file=sys.stderr)
    else:
        print(f"Taxa summed: {', '.join(matched)}", file=sys.stderr)
    write_table(a.out, barcodes, counts)
    pos = sum(1 for b in barcodes if counts.get(b, 0) > 0)
    print(f"{a.out}: {len(barcodes)} barcodes, {pos} with >=1 HIV UMI, {sum(counts.values())} HIV UMIs", file=sys.stderr)


def cmd_dvsc(a):
    """Subcommand "dvsc": HIV UMIs per cell from DVsc's *.countbyumi.filter.txt

    Each line of that file is: virus name, cell barcode, UMI count
    But ONLY for cells where DVsc found virus.
    The full list of cells DVsc looked at is the UMI-tools whitelist it was run with, so every whitelist cell missing from the countbyumi file is written with 0.
    """
    # cell list in whitelist order
    universe = []
    with open(a.whitelist) as f:
        for line in f:
            # skip blank lines
            # barcode is the first tab-separated column of each whitelist line
            if line.strip():
                universe.append(norm(line.split("\t")[0]))
    universe_set = set(universe)
    # compile pattern that recognizes the HIV rows by virus name
    rx = re.compile(a.virus_regex, re.I)
    # counts: {barcode: UMIs}
    # other: names of non-HIV viruses seen
    # outside: rows whose barcode is not in the whitelist
    # n_lines: rows read
    counts, other, outside, n_lines = {}, set(), 0, 0
    with open(a.countbyumi) as f:
        for line in f:
            c = line.split()
            # ignore lines that don't have all 3 columns
            if len(c) < 3:
                continue
            n_lines += 1
            # a row for a different virus
            # save its name and skip, report later
            if not rx.search(c[0]):
                other.add(c[0])
                continue
            b = norm(c[1])
            if b not in universe_set:
                outside += 1
            # add UMI count to this cell's total    
            counts[b] = counts.get(b, 0) + int(float(c[2]))
    # warn about rows that were ignored because they were for a different virus       
    if other:
        print(f"WARNING: rows for other viruses ignored (do not match --virus-regex): {', '.join(sorted(other))}", file=sys.stderr)
    if outside:
        print(f"WARNING: {outside} rows have a barcode that is not in the whitelist {a.whitelist}", file=sys.stderr)
    # final cell list:
    # first the whole whitelist, then any exyta barcodes that only appear
    # in the countbyumi file
    barcodes = universe + sorted(b for b in counts if b not in universe_set)
    write_table(a.out, barcodes, counts)
    pos = sum(1 for b in barcodes if counts.get(b, 0) > 0)
    print(f"{a.out}: {len(barcodes)} barcodes (whitelist {len(universe)}), {pos} with >=1 HIV UMI, "
          f"{sum(counts.values())} HIV UMIs (sum of column 3: check it is UMIs, not reads)", file=sys.stderr)


def cmd_scpathoquant(a):
   '''
   pathogen_al_counts.csv: col1 = cell_barcode, col2 = umi counts
   '''
   df = pd.read_csv(a.pathogen_al_counts).set_index('cell_barcode')
   df.index = df.index.str.split('-').str[0]
   counts = df['umi'].to_dict()
   universe = [norm(l) for l in opener(a.barcodes) if l.strip()]
   uset = set(universe)
   extra = sorted(b for b in counts if b not in uset)
   write_table(a.out, universe + extra, counts) 

def cmd_viraltrack(a):
    '''
    expression table from viral track is a tsv where columns = barcodes, rows = genes
    '''
    expression_table = a.expression_table
    hiv_dict = pd.read_csv(expression_table, sep='\t').set_index('gene').loc['HIV-1_pNL4-3_1'].to_dict()
    barcodes = hiv_dict.keys()
    write_table(a.out, barcodes, hiv_dict)
    

def main():
    """Build the command-line interface (one sub-command per tool), parse the command line and run the chosen converter."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    sub.required = True
    
    # each block below defines one subcommand
    d = sub.add_parser("dvsc")
    d.add_argument("--countbyumi", required=True, help="DVsc countbyumi file (virus, barcode, count)")
    d.add_argument("--whitelist", required=True, help="the UMI-tools whitelist DVsc was run with (defines the cells)")
    d.add_argument("--virus-regex", default="immunodeficiency|HIV|pNL43")
    d.add_argument("--out", required=True)
    d.set_defaults(fn=cmd_dvsc)
    c = sub.add_parser("cellranger")
    c.add_argument("--matrix-dir", required=True, help="Cell Ranger outs/filtered_feature_bc_matrix")
    c.add_argument("--gtf", required=True, help="genes.gtf(.gz) of the reference the matrix was made with")
    c.add_argument("--contig", default="HIV-1_pNL4-3")
    c.add_argument("--out", required=True)
    c.set_defaults(fn=cmd_cellranger)
    t = sub.add_parser("pathogentrack")
    t.add_argument("--microbes", required=True, help="PathogenTrack microbes.tsv")
    t.add_argument("--taxon-regex", default="immunodeficiency|HIV")
    t.add_argument("--out", required=True)
    t.set_defaults(fn=cmd_pathogentrack)
    s = sub.add_parser("scpathoquant")
    s.add_argument("--pathogen_al_counts", required=True, help="ScPathoQuant's pathogen_al_counts.csv file")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_scpathoquant)
    s.add_argument("--barcodes", required=True,
               help="Cell Ranger barcodes.tsv(.gz) that defines the cells (missing cells get 0)")
    v = sub.add_parser("viraltrack")
    v.add_argument("--expression_table", required=True, help="Expression Table.tsv")
    v.add_argument("--out", required=True)
    v.set_defaults(fn=cmd_viraltrack)
    a = p.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()