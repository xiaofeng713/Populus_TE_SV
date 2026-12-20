#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Build reconstructed TE elements for one assembly (FIG3-001).

Usage:
  python 01_build_te_elements.py --asm HR9_Plas_H1 --rule strict
  python 01_build_te_elements.py --asm HR9_Plas_H1 --rule loose

Writes 02_Source_Data/elements_<asm>_<rule>.tsv
"""
import argparse
import os
import sys
import csv
import collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import te_lib

ANN = r"A:/Populus_TE/03_TE/Annotations"
OUT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS/02_Source_Data"

COLS = ["seq", "start0", "end0", "strand", "model", "cls_fam", "group",
        "superfamily", "n_frag", "model_span", "gspan", "support_bp", "n_blocks"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--asm", required=True)
    ap.add_argument("--rule", choices=["strict", "loose"], default="strict")
    ap.add_argument("--outdir", default=OUT)
    a = ap.parse_args()

    path = os.path.join(ANN, a.asm, "genome.fa.out")
    if not os.path.exists(path):
        raise SystemExit("missing .out: " + path)

    els, frags, n_excl = te_lib.build_elements(path, rule=a.rule)
    os.makedirs(a.outdir, exist_ok=True)
    dst = os.path.join(a.outdir, "elements_%s_%s.tsv" % (a.asm, a.rule))
    with open(dst, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(COLS)
        for e in els:
            row = dict(e)
            row["n_blocks"] = len(e["blocks"])
            w.writerow([row.get(c, "") for c in COLS])

    n = len(els)
    merged = sum(1 for e in els if e["n_frag"] > 1)
    gs = sorted(e["gspan"] for e in els)
    groups = collections.Counter(e["group"] for e in els)
    sup = sum(e["support_bp"] for e in els)
    span = sum(e["gspan"] for e in els)
    print("assembly: %s   rule: %s" % (a.asm, a.rule))
    print("  fragments kept   : %d (%d RNA excluded)" % (len(frags), n_excl))
    print("  elements         : %d" % n)
    print("  merged (>1 frag) : %d (%.1f%%)" % (merged, 100 * merged / n))
    print("  median gspan     : %d bp" % gs[len(gs) // 2])
    print("  outer span bp    : %d" % span)
    print("  supported bp     : %d (%.2f%% of span)" % (sup, 100 * sup / span))
    print("  gap inside span  : %d bp" % (span - sup))
    print("  groups           :")
    for k, v in groups.most_common():
        print("     %-22s %8d (%.1f%%)" % (k, v, 100 * v / n))
    print("  -> %s" % dst)


if __name__ == "__main__":
    main()
