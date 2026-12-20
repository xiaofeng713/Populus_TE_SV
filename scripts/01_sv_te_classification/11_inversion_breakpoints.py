#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Inversion breakpoint metrics (FIG3-001 R1-007).

R1-007 found two different things being called "breakpoint in TE": an exact
single-base test and a +/-100 bp window test, reported under the same name and
against the same background.  They are separated here, together with the
distance field used by the B* analysis.

Coordinate convention (unified across SV types)
  p        base interspace of the breakpoint, 0-based half-open
  left     base p-1   (the base immediately left of the interspace)
  right    base p     (the base immediately right of the interspace)
  exact    left and right are both inside a TE element block
  window   [p-100, p+100) intersects any TE block
  dist     min(|p - start0|, |p - end0|) over all elements on the chromosome

An inversion has two breakpoints (p_left = start0, p_right = end0), so N
inversions give 2N breakpoints and the identity
    00 + 01 + 10 + 11 = N
holds for the per-inversion 2x2 table, with
    hit rate = (01 + 10 + 2*11) / (2N).

Writes 02_Source_Data_v002/inv_breakpoint_2x2.tsv
       02_Source_Data_v002/inv_breakpoint_metrics.tsv
"""
import bisect
import collections
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import te_lib

ANN = r"A:/Populus_TE/03_TE/Annotations"
ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")


def main():
    out_p = os.path.join(ANN, "HR9_Plas_H1", "genome.fa.out")
    els, _, _ = te_lib.build_elements(out_p, rule="strict")
    smap = {}
    for x in json.load(open(os.path.join(ANN, "HR9_Plas_H1", "sequence-map.json"),
                            encoding="utf-8")):
        import re
        m = re.search(r"(Chr\d+)$", x["original_id"])
        if m:
            smap[m.group(1)] = x["normalized_id"]

    # merged blocks per sequence: membership test and boundary array
    blocks = collections.defaultdict(list)
    bnd = collections.defaultdict(set)
    for e in els:
        for a, b in e["blocks"]:
            blocks[e["seq"]].append((a, b))
        bnd[e["seq"]].add(e["start0"])
        bnd[e["seq"]].add(e["end0"])
    merged, starts, ends = {}, {}, {}
    for s, v in blocks.items():
        m = te_lib.merge_blocks(v)
        merged[s] = m
        starts[s] = [a for a, _ in m]
        ends[s] = [b for _, b in m]
    bnd = {s: sorted(v) for s, v in bnd.items()}

    def inside(seq, p):
        if seq not in merged:
            return False
        i = bisect.bisect_right(starts[seq], p) - 1
        return i >= 0 and ends[seq][i] > p

    def overlaps(seq, a, b):
        if seq not in merged:
            return False
        i = bisect.bisect_left(ends[seq], a)
        return i < len(starts[seq]) and starts[seq][i] < b

    def dist(seq, p):
        arr = bnd.get(seq)
        if not arr:
            return None
        i = bisect.bisect_left(arr, p)
        cand = []
        if i < len(arr):
            cand.append(abs(arr[i] - p))
        if i > 0:
            cand.append(abs(arr[i - 1] - p))
        return min(cand)

    inv = []
    with open(os.path.join(SD, "breakpoints_strict.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["svtype"] != "INV":
                continue
            seq = smap.get(r["chrom"].replace("PlasH1.", ""))
            if seq is None:
                continue
            inv.append((r["record_id"], seq, int(r["p_left"]), int(r["p_right"])))
    print("inversions with coordinates: %d" % len(inv))

    c2x2 = collections.Counter()
    cwin = collections.Counter()
    rows = []
    for rid, seq, p1, p2 in inv:
        s = ""
        for p in (p1, p2):
            s += "1" if (inside(seq, p - 1) and inside(seq, p)) else "0"
        w = ""
        for p in (p1, p2):
            w += "1" if overlaps(seq, p - 100, p + 100) else "0"
        c2x2[s] += 1
        cwin[w] += 1
        rows.append([rid, seq, p1, p2,
                     int(inside(seq, p1 - 1) and inside(seq, p1)),
                     int(inside(seq, p2 - 1) and inside(seq, p2)),
                     int(overlaps(seq, p1 - 100, p1 + 100)),
                     int(overlaps(seq, p2 - 100, p2 + 100)),
                     dist(seq, p1), dist(seq, p2)])

    n = len(inv)
    keys = ["00", "01", "10", "11"]
    with open(os.path.join(SD, "inv_breakpoint_2x2.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["definition", "00", "01", "10", "11", "sum", "n_inversions",
                    "hit_rate"])
        for name, c in (("exact_point", c2x2), ("window_100bp", cwin)):
            tot = sum(c[k] for k in keys)
            hit = (c["01"] + c["10"] + 2 * c["11"]) / (2 * n)
            w.writerow([name] + [c[k] for k in keys] + [tot, n, "%.4f" % hit])

    with open(os.path.join(SD, "inv_breakpoint_metrics.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["record_id", "seq", "p_left", "p_right",
                    "exact_left", "exact_right", "win_left", "win_right",
                    "dist_left", "dist_right"])
        w.writerows(rows)

    print("\n%-14s %6s %6s %6s %6s %8s %10s" %
          ("definition", "00", "01", "10", "11", "hit_rate", "sum==N"))
    for name, c in (("exact_point", c2x2), ("window_100bp", cwin)):
        tot = sum(c[k] for k in keys)
        hit = (c["01"] + c["10"] + 2 * c["11"]) / (2 * n)
        print("%-14s %6d %6d %6d %6d %7.2f%% %10s"
              % (name, c["00"], c["01"], c["10"], c["11"], 100 * hit,
                 "yes" if tot == n else "NO (%d)" % tot))
    print("\n-> inv_breakpoint_2x2.tsv, inv_breakpoint_metrics.tsv")


if __name__ == "__main__":
    main()
