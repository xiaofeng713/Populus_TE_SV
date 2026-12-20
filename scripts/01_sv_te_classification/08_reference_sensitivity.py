#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Reference sensitivity for FIG3-001 v002.

Applies the same v002 pipeline (blocks, g / f_single, relative T, nesting,
exclusive group assignment) to two additional base references and compares the
five-class composition on the DEL/CXSV subset only, so the comparison is
reference-side vs reference-side and never mixes query-side annotations.

Sample counts differ between references (PlasH1 26, PtriH1 23, Pdav 22), so
only the direction and ordering are compared, not the absolute proportions.

Writes 02_Source_Data_v002/reference_sensitivity.tsv
"""
import argparse
import collections
import csv
import importlib.util
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, r"A:/Populus_TE/09_Analysis_Results/SV_DS/01_Scripts")
import te_lib
import classify as CL
from sv_common import MIN_SIZE

ANN = r"A:/Populus_TE/03_TE/Annotations"
ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data")
OUT = os.path.join(ROOT, "02_Source_Data_v002")
CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]


def _load_index():
    """Reuse the Index class from the main builder (module name starts with 0)."""
    spec = importlib.util.spec_from_file_location(
        "build02", os.path.join(HERE, "02_build_event_te.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.Index, m.find_files, m.seq_index


def run(ref, asm, events_path, rule="strict"):
    Index, find_files, seq_index = _load_index()
    out_p, map_p = find_files(asm)
    els, frags, excl = te_lib.build_elements(out_p, rule=rule)
    idx = Index(els, frags)
    smap = seq_index(map_p)
    print("%-8s elements=%7d fragments=%7d rna_excluded=%d sequences=%d"
          % (ref, len(els), len(frags), excl, len(smap)))

    cnt = collections.Counter()
    n = 0
    t0 = time.time()
    with open(events_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t = r["svtype"]
            if t not in ("DEL", "CXSV"):
                continue
            if int(r["n_carriers"]) <= 0:
                continue
            if t == "DEL" and int(r["size_bp"]) < MIN_SIZE:
                continue
            seq = smap.get(r["chrom"].split(".")[-1])
            if seq is None:
                continue
            n += 1
            s0, e0 = int(r["start0"]), int(r["end0"])
            cnt[CL.classify(s0, e0, idx.hits(seq, s0, e0, "el"))["class"]] += 1
    print("  DEL/CXSV records: %d  (%.1fs)" % (n, time.time() - t0))
    return n, cnt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rule", default="strict")
    a = ap.parse_args()
    jobs = [
        ("PlasH1", "HR9_Plas_H1", os.path.join(SD, "events_PlasH1.tsv")),
        ("PtriH1", "HR9_Ptri_H1", os.path.join(SD, "events_PtriH1.tsv")),
        ("Pdav", "superpangenome19__Pdav", os.path.join(SD, "events_Pdav.tsv")),
    ]
    rows = []
    for ref, asm, path in jobs:
        n, cnt = run(ref, asm, path, a.rule)
        row = [ref, n] + [cnt[c] for c in CLASSES] \
            + ["%.2f" % (100 * cnt[c] / n) for c in CLASSES]
        rows.append(row)

    hdr = ["reference", "n"] + ["n_" + c for c in CLASSES] \
        + ["pct_" + c for c in CLASSES]
    dst = os.path.join(OUT, "reference_sensitivity.tsv")
    with open(dst, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(hdr)
        w.writerows(rows)

    print("\n%-8s %8s " % ("ref", "n") + "".join("%10s" % c[:9] for c in CLASSES))
    for r in rows:
        print("%-8s %8d " % (r[0], r[1])
              + "".join("%9s%%" % x for x in r[2 + len(CLASSES):]))
    print("\n-> %s" % dst)


if __name__ == "__main__":
    main()
