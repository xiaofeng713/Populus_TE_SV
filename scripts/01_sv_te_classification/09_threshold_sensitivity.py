#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Threshold sensitivity for the five structure classes (FIG3-001 D4).

The class is a pure function of the stored intermediate values
(n_qual, g, f_single, delta_left, delta_right, seq_len), so every threshold
variant can be recomputed from the frozen event table without rebuilding
elements or re-querying annotations.

Variants
  main    g 0.95  f 0.95  T = min(500, max(20, 0.05*len))
  T100    g 0.95  f 0.95  T capped at 100 bp
  g90     g 0.90  f 0.95  T = 500
  f90     g 0.95  f 0.90  T = 500
  both90  g 0.90  f 0.90  T = 500

Writes 02_Source_Data_v002/threshold_sensitivity.tsv and
       .../threshold_sensitivity_by_type.tsv
"""
import collections
import csv
import os

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]
VARIANTS = [("main", 0.95, 0.95, 500),
            ("T100", 0.95, 0.95, 100),
            ("g90", 0.90, 0.95, 500),
            ("f90", 0.95, 0.90, 500),
            ("both90", 0.90, 0.90, 500)]


def tol(length, t_max):
    return min(t_max, max(20, 0.05 * length))


def recls(r, g_min, f_min, t_max):
    nq = int(r["n_qual_elements"] or 0)
    if nq == 0:
        return "no_te_detected"
    if nq >= 2:
        return "multi_element_segment"
    g = float(r["g"] or 0)
    f = float(r["f_single"] or 0)
    if g < g_min:
        return "element_partial"
    if f < f_min:
        return "te_within_larger_event"
    T = tol(int(r["seq_len"] or 1), t_max)
    if abs(int(r["delta_left"] or 0)) <= T and abs(int(r["delta_right"] or 0)) <= T:
        return "single_element_boundary"
    return "te_within_larger_event"


def main():
    rows = [r for r in csv.DictReader(open(os.path.join(SD, "event_te_strict.tsv")),
                                      delimiter="\t")
            if r["svtype"] != "INV" and r["resolution_status"] == "resolved"]
    n = len(rows)
    print("resolved non-INV records:", n)

    main_cls = [recls(r, 0.95, 0.95, 500) for r in rows]
    out, by_type = [], []
    for name, gmin, fmin, tmax in VARIANTS:
        cls = [recls(r, gmin, fmin, tmax) for r in rows]
        cnt = collections.Counter(cls)
        for c in CLASSES:
            out.append([name, c, cnt[c], "%.2f" % (100 * cnt[c] / n),
                        sum(1 for x, y in zip(main_cls, cls) if x != y)])
        for t in ("DEL", "INS", "CXSV"):
            idx = [i for i, r in enumerate(rows) if r["svtype"] == t]
            ct = collections.Counter(cls[i] for i in idx)
            by_type.append([name, t, len(idx)]
                           + [ct[c] for c in CLASSES]
                           + ["%.2f" % (100 * ct[c] / len(idx)) for c in CLASSES])

    with open(os.path.join(SD, "threshold_sensitivity.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["variant", "structure_class", "n", "pct", "n_changed_vs_main"])
        w.writerows(out)

    hdr = ["variant", "svtype", "n"] + ["n_" + c for c in CLASSES] \
        + ["pct_" + c for c in CLASSES]
    with open(os.path.join(SD, "threshold_sensitivity_by_type.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(hdr)
        w.writerows(by_type)

    print("\n%-8s %-26s %9s %7s %9s" % ("variant", "class", "n", "pct", "changed"))
    for r in out:
        print("%-8s %-26s %9d %6s%% %9d" % tuple(r))
    print("\n-> threshold_sensitivity.tsv, threshold_sensitivity_by_type.tsv")


if __name__ == "__main__":
    main()
