#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""B* breakpoint metric (FIG3-001 D4 / R1-009).

Replaces the binary "breakpoint inside a TE" indicator, which is constrained by
definition for single_element_boundary and te_within_larger_event, with a
continuous distance:

    p        = base interspace of a breakpoint
    dist(p)  = min over all TE element boundaries b of |p - b|

Element boundaries are the start0 and end0 of every reconstructed element on the
same chromosome.  A breakpoint sitting on a boundary has dist = 0; a breakpoint
in the middle of a 3 kb gap between two elements has dist = 1.5 kb.

Null model: a uniformly random base on the same chromosome.  Because the
boundaries are known exactly, the null distribution of dist is available in
closed form per chromosome:

    for a gap of length L between adjacent boundaries, the number of bases with
    dist <= d is min(L, 2d)

so with gaps sorted and prefix-summed, CDF(d) is O(log n) per d.  The null is
then mixed over chromosomes using each SV type's own chromosome composition.
Empirical p comes from 1,000 permutation rounds that resample positions.

Outputs (02_Source_Data_v002/):
  panelG_breakpoint_distance.tsv   per SV type: observed vs expected
  panelG_distance_ecdf.tsv         ECDF curves for plotting
  panelG_inside_te.tsv             descriptive composition, obs vs expected
  panelG_bstar_per_record.tsv      per record dist, for downstream use
"""
import argparse
import collections
import csv
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import te_lib

ANN = r"A:/Populus_TE/03_TE/Annotations"
ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
OUTDIR = os.path.join(ROOT, "02_Source_Data_v002")
SEED = 20261108
N_ROUND = 1000
THRESH = [50, 100, 500, 1000, 5000]
TYPES = ["DEL", "INS", "CXSV", "INV"]


def load_map(d="HR9_Plas_H1"):
    base = os.path.join(ANN, d)
    mp = os.path.join(base, "sequence-map.json")
    if not os.path.exists(mp):
        mp = [os.path.join(base, f) for f in os.listdir(base)
              if f.endswith("sequence-map.json")][0]
    out = os.path.join(base, "genome.fa.out")
    if not os.path.exists(out):
        out = [os.path.join(base, f) for f in os.listdir(base)
               if f.endswith(".out")][0]
    return out, mp


def boundaries(els):
    """{normalized_seq: sorted unique boundary array}"""
    d = collections.defaultdict(set)
    for e in els:
        d[e["seq"]].add(e["start0"])
        d[e["seq"]].add(e["end0"])
    return {k: np.array(sorted(v), dtype=np.int64) for k, v in d.items()}


class NullCDF:
    """Exact distribution of distance-to-nearest-boundary over uniform bases."""

    def __init__(self, bnd, chrom_len, grid):
        b = bnd
        edges = np.concatenate(([0], b, [chrom_len]))
        gaps = np.diff(edges)
        gaps = gaps[gaps > 0]
        self.n_base = int(chrom_len)
        self.n_boundary = int(len(b))
        # The leading segment [0, b0) is one-sided: dist(p) = b0 - p, so it holds
        # min(b0, d) bases within d.  The trailing segment is one-sided too but
        # excludes its left boundary base.  Interior gaps are two-sided and hold
        # min(L-1, 2d) bases within d.  Boundary bases themselves are at d = 0.
        self.lead = int(gaps[0])
        self.trail = int(gaps[-1] - 1)
        self.sorted = np.sort(gaps[1:-1] - 1)
        self.prefix = np.concatenate(([0], np.cumsum(self.sorted)))
        self.grid = grid
        self.cdf = self._cdf(grid)
        # exact mean over uniform bases: integral of min(x, L-x) over a gap of
        # length L is L^2/4
        # one-sided segments contribute L^2/2, two-sided gaps L^2/4
        self.mean = float(((self.sorted.astype(np.float64) + 1) ** 2).sum()
                          / (4.0 * self.n_base)
                          + (self.lead ** 2 + (self.trail + 1) ** 2)
                          / (2.0 * self.n_base))

    def _cdf(self, d):
        two_d = 2.0 * d
        k = np.searchsorted(self.sorted, two_d, side="right")
        cnt = (two_d * (len(self.sorted) - k) + self.prefix[k]
               + np.minimum(self.lead, d) + np.minimum(self.trail, d)
               + self.n_boundary)
        return np.clip(cnt / self.n_base, 0, 1)

    def sample(self, n, rng):
        u = rng.random(n)
        return np.interp(u, self.cdf, self.grid)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rule", default="strict")
    a = ap.parse_args()
    t0 = time.time()

    out_p, map_p = load_map()
    els, frags, _ = te_lib.build_elements(out_p, rule=a.rule)
    print("elements: %d (%.1fs)" % (len(els), time.time() - t0))

    smap = {}
    for x in json.load(open(map_p, encoding="utf-8")):
        import re
        m = re.search(r"(Chr\d+)$", x["original_id"])
        if m:
            smap[m.group(1)] = (x["normalized_id"], int(x["length"]))

    bnd = boundaries(els)

    # grid for the null CDF: 0 .. 20 Mb, dense at small distances
    grid = np.unique(np.concatenate((
        [0.0],
        np.geomspace(1, 20000, 600),
        np.arange(0, 20001, 5.0),
        np.geomspace(20000, 2e7, 300),
    )))
    nulls = {}
    for _chrom, (seq, ln) in smap.items():
        if seq in bnd:
            nulls[seq] = NullCDF(bnd[seq], ln, grid)
    print("null CDF for %d chromosomes (%.1fs)" % (len(nulls), time.time() - t0))

    # ---- observed distances -------------------------------------------------
    recs = []
    with open(os.path.join(OUTDIR, "breakpoints_%s.tsv" % a.rule)) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = r["chrom"].replace("PlasH1.", "")
            if key not in smap:
                continue
            seq = smap[key][0]
            if seq not in bnd:
                continue
            b = bnd[seq]
            dists = []
            for key in ("p_left", "p_right"):
                p = int(r[key])
                i = np.searchsorted(b, p)
                cand = []
                if i < len(b):
                    cand.append(abs(int(b[i]) - p))
                if i > 0:
                    cand.append(abs(int(b[i - 1]) - p))
                dists.append(min(cand) if cand else 10 ** 9)
            recs.append((r["record_id"], r["svtype"], seq,
                         int(r["p_left"]), int(r["p_right"]),
                         dists[0], dists[1]))
    print("records with breakpoints: %d (%.1fs)" % (len(recs), time.time() - t0))

    # per-record file
    with open(os.path.join(OUTDIR, "panelG_bstar_per_record.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["record_id", "svtype", "chrom", "p_left", "p_right",
                    "dist_left", "dist_right", "dist_min"])
        for x in recs:
            w.writerow(list(x) + [min(x[5], x[6])])

    # ---- observed statistics per type --------------------------------------
    by_type = collections.defaultdict(list)
    for x in recs:
        # (seq, dist_left, dist_right, p_left, p_right)
        by_type[x[1]].append((x[2], x[5], x[6], x[3], x[4]))

    smap_len = {seq: ln for _c, (seq, ln) in smap.items()}
    rng = np.random.default_rng(SEED)
    obs, exp, perm, local = {}, {}, {}, {}
    ecdf_rows = []
    for t in TYPES:
        v = by_type.get(t, [])
        if not v:
            continue
        chroms = np.array([y[0] for y in v])
        d = np.concatenate([[y[1] for y in v], [y[2] for y in v]])
        obs[t] = dict(n_bp=int(len(d)), n_rec=len(v),
                      median=float(np.median(d)),
                      mean=float(d.mean()))
        for th in THRESH:
            obs[t]["frac_le_%d" % th] = float((d <= th).mean())

        # expected: mixture of the exact per-chromosome CDFs
        counts = collections.Counter(chroms.tolist())
        n_all = len(chroms)
        mix = np.zeros_like(grid)
        for c, k in counts.items():
            if c in nulls:
                mix += nulls[c].cdf * (k / n_all)
        exp[t] = dict(median=float(np.interp(0.5, mix, grid)))
        m_mean = 0.0
        for c, k in counts.items():
            if c in nulls:
                m_mean += nulls[c].mean * (k / n_all)
        exp[t]["mean"] = m_mean
        for th in THRESH:
            exp[t]["frac_le_%d" % th] = float(np.interp(th, grid, mix))

        # permutation: resample positions on the same chromosome, 1,000 rounds
        cap = 120000
        sel = np.arange(len(v))
        if len(v) > cap:
            sel = rng.choice(len(v), cap, replace=False)
        ch_sel = chroms[sel]
        uniq, inv = np.unique(ch_sel, return_inverse=True)
        stat = np.empty((N_ROUND, 2 + len(THRESH)))
        for r in range(N_ROUND):
            dd = np.empty(len(sel))
            for j, c in enumerate(uniq):
                m = inv == j
                if c in nulls:
                    dd[m] = nulls[c].sample(int(m.sum()), rng)
                else:
                    dd[m] = np.nan
            dd = dd[~np.isnan(dd)]
            stat[r, 0] = np.median(dd)
            stat[r, 1] = dd.mean()
            for k, th in enumerate(THRESH):
                stat[r, 2 + k] = (dd <= th).mean()
        perm[t] = stat
        print("  %-5s n_bp=%7d  obs_median=%9.1f  exp_median=%9.1f  (%.1fs)"
              % (t, len(d), obs[t]["median"], exp[t]["median"], time.time() - t0))

        # ---- local null: +/-10 kb around the breakpoint -------------------
        # The uniform-chromosome null above ignores regional TE density.  This
        # one keeps each breakpoint in its own neighbourhood, so the test asks
        # "is the breakpoint closer to a TE edge than other bases nearby".
        W = 10000
        selb = np.arange(len(d))
        if len(d) > 40000:
            selb = rng.choice(len(d), 40000, replace=False)
        bp_chrom = np.concatenate([chroms, chroms])[selb]
        pos_all = np.concatenate([[y[3] for y in v], [y[4] for y in v]])
        bp_pos = pos_all[selb]
        uni, inv = np.unique(bp_chrom, return_inverse=True)
        lstat = np.empty((N_ROUND, 1 + len(THRESH)))
        for r in range(N_ROUND):
            off = rng.integers(-W, W + 1, size=len(bp_pos))
            p = bp_pos + off
            dd = np.empty(len(p))
            for j, c in enumerate(uni):
                m = inv == j
                b = bnd[c]
                pp = np.clip(p[m], 0, smap_len[c] - 1)
                i = np.searchsorted(b, pp)
                left = np.where(i > 0, pp - b[np.maximum(i - 1, 0)], 10 ** 9)
                right = np.where(i < len(b), b[np.minimum(i, len(b) - 1)] - pp, 10 ** 9)
                dd[m] = np.minimum(np.abs(left), np.abs(right))
            lstat[r, 0] = np.median(dd)
            for k, th in enumerate(THRESH):
                lstat[r, 1 + k] = (dd <= th).mean()
        local[t] = dict(median=float(np.median(lstat[:, 0])),
                        med_lo=float(np.percentile(lstat[:, 0], 2.5)),
                        med_hi=float(np.percentile(lstat[:, 0], 97.5)),
                        p_median=(1 + int((lstat[:, 0] <= obs[t]["median"]).sum()))
                        / (1 + N_ROUND))
        for k, th in enumerate(THRESH):
            local[t]["frac_le_%d" % th] = float(lstat[:, 1 + k].mean())
            local[t]["p_le_%d" % th] = (1 + int((lstat[:, 1 + k] >= obs[t]["frac_le_%d" % th]).sum())) \
                / (1 + N_ROUND)
        print("        local null median=%.1f [%.1f,%.1f]  p=%.4f"
              % (local[t]["median"], local[t]["med_lo"], local[t]["med_hi"],
                 local[t]["p_median"]))

        for g in np.unique(np.concatenate(([0.0], np.geomspace(1, 1e6, 400)))):
            ecdf_rows.append([t, "%.3f" % g,
                              "%.6f" % float((d <= g).mean()),
                              "%.6f" % float(np.interp(g, grid, mix))])

    # ---- write ---------------------------------------------------------------
    dst = os.path.join(OUTDIR, "panelG_breakpoint_distance.tsv")
    with open(dst, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        head = ["svtype", "n_records", "n_breakpoints",
                "obs_median_bp", "exp_median_bp", "median_ratio",
                "obs_mean_bp", "exp_mean_bp"]
        for th in THRESH:
            head += ["obs_frac_le_%d" % th, "exp_frac_le_%d" % th,
                     "ratio_le_%d" % th, "p_le_%d" % th]
        head += ["p_median_lower", "p_median_higher",
                 "local_null_median_bp", "local_median_2.5", "local_median_97.5",
                 "local_p_median"]
        for th in THRESH:
            head += ["local_frac_le_%d" % th, "local_p_le_%d" % th]
        w.writerow(head)
        for t in TYPES:
            if t not in obs:
                continue
            row = [t, obs[t]["n_rec"], obs[t]["n_bp"],
                   "%.1f" % obs[t]["median"], "%.1f" % exp[t]["median"],
                   "%.3f" % (obs[t]["median"] / exp[t]["median"]
                             if exp[t]["median"] else float("nan")),
                   "%.1f" % obs[t]["mean"], "%.1f" % exp[t]["mean"]]
            for k, th in enumerate(THRESH):
                o = obs[t]["frac_le_%d" % th]
                e = exp[t]["frac_le_%d" % th]
                col = perm[t][:, 2 + k]
                # one-sided: enrichment means MORE breakpoints near a boundary
                p_lo = (1 + int((col >= o).sum())) / (1 + N_ROUND)
                row += ["%.4f" % o, "%.4f" % e,
                        "%.3f" % (o / e if e else float("nan")), "%.4f" % p_lo]
            med = perm[t][:, 0]
            row += ["%.4f" % ((1 + int((med <= obs[t]["median"]).sum())) / (1 + N_ROUND)),
                    "%.4f" % ((1 + int((med >= obs[t]["median"]).sum())) / (1 + N_ROUND))]
            L2 = local[t]
            row += ["%.1f" % L2["median"], "%.1f" % L2["med_lo"],
                    "%.1f" % L2["med_hi"], "%.4f" % L2["p_median"]]
            for th in THRESH:
                row += ["%.4f" % L2["frac_le_%d" % th],
                        "%.4f" % L2["p_le_%d" % th]]
            w.writerow(row)

    with open(os.path.join(OUTDIR, "panelG_distance_ecdf.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["svtype", "distance_bp", "obs_ecdf", "exp_ecdf"])
        w.writerows(ecdf_rows)

    # ---- descriptive composition (replaces "inside TE") ---------------------
    inside = collections.defaultdict(lambda: collections.Counter())
    for x in recs:
        for dd in (x[5], x[6]):
            inside[x[1]]["n"] += 1
            if dd == 0:
                inside[x[1]]["on_boundary"] += 1
            elif dd <= 100:
                inside[x[1]]["le_100"] += 1
            elif dd <= 1000:
                inside[x[1]]["le_1000"] += 1
            else:
                inside[x[1]]["gt_1000"] += 1
    with open(os.path.join(OUTDIR, "panelG_inside_te.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["svtype", "n_breakpoints", "on_boundary", "pct_on_boundary",
                    "dist_1_100", "pct_1_100", "dist_101_1000", "pct_101_1000",
                    "dist_gt_1000", "pct_gt_1000"])
        for t in TYPES:
            c = inside.get(t)
            if not c:
                continue
            n = c["n"]
            w.writerow([t, n, c["on_boundary"], "%.4f" % (c["on_boundary"] / n),
                        c["le_100"], "%.4f" % (c["le_100"] / n),
                        c["le_1000"], "%.4f" % (c["le_1000"] / n),
                        c["gt_1000"], "%.4f" % (c["gt_1000"] / n)])

    print("\nwrote %s (%.1f min)" % (dst, (time.time() - t0) / 60))
    for t in TYPES:
        if t in obs:
            print("  %-5s obs_med=%8.1f exp_med=%8.1f  obs<=1kb=%.3f exp<=1kb=%.3f"
                  % (t, obs[t]["median"], exp[t]["median"],
                     obs[t]["frac_le_1000"], exp[t]["frac_le_1000"]))


if __name__ == "__main__":
    main()
