#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Matched permutation backgrounds (FIG3-001 R1-006, decision D3).

Fixes two defects in the first v002 attempt:
  * chromosome labels were compared against normalized U-numbers, so every
    stratum was skipped and the content null came out all zeros;
  * the boundary null averaged per-stratum rates instead of pooling hits and
    totals within a round, which inflated the null interval and destroyed power.

Design (unchanged from the approved plan)
  boundary : both breakpoints of an event move together by one offset drawn from
             U(-1 Mb, +1 Mb) on the same assembly and chromosome, so span and
             pairing are preserved.  1,000 rounds, all qualifying records.
  content  : per structure class, at most 5,000 events drawn as a fixed
             stratified sample (SV type x assembly x chromosome x length bin);
             each round shifts each window and recomputes the exclusive group
             composition.  1,000 rounds, observed and null on the same sample.

INS uses the TE annotation of its own query assembly; records are never copied
across assemblies.  Group composition is exact interval intersection, not 1 kb
binning.

Writes 02_Source_Data_v002/panelD_boundary.tsv
       02_Source_Data_v002/panelD_content.tsv
       02_Source_Data_v002/background_sample.json
"""
import collections
import csv
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import te_lib

ANN = r"A:/Populus_TE/03_TE/Annotations"
ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
ROUNDS = 1000
PER_CLASS = 5000
SHIFT = 1_000_000
SEED = 20261108
GROUPS = te_lib.GROUPS
CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event"]


def asm_dir(sample):
    m = re.match(r"^(P[a-z]+)H([12])$", sample)
    if m:
        return "HR9_%s_H%s" % (m.group(1), m.group(2))
    return "Palb" if sample == "Palb" else "superpangenome19__" + sample


def find_out(d):
    base = os.path.join(ANN, d)
    p = os.path.join(base, "genome.fa.out")
    if os.path.exists(p):
        return p
    return os.path.join(base, [f for f in os.listdir(base) if f.endswith(".out")][0])


def find_map(d):
    base = os.path.join(ANN, d)
    p = os.path.join(base, "sequence-map.json")
    if os.path.exists(p):
        return p
    return os.path.join(base, [f for f in os.listdir(base)
                               if f.endswith("sequence-map.json")][0])


class Assembly:
    """Merged total coverage plus an exact per-group interval index."""

    def __init__(self, d, rule="strict"):
        els, _, _ = te_lib.build_elements(find_out(d), rule=rule)
        cov = collections.defaultdict(list)
        per_group = collections.defaultdict(lambda: collections.defaultdict(list))
        self.length = {}
        for e in els:
            self.length[e["seq"]] = max(self.length.get(e["seq"], 0), e["end0"])
            for a, b in e["blocks"]:
                cov[e["seq"]].append((a, b))
                per_group[e["seq"]][e["group"]].append((a, b))
        self.cov = {s: te_lib.merge_blocks(v) for s, v in cov.items()}
        self.cst = {s: np.array([a for a, _ in v]) for s, v in self.cov.items()}
        self.cen = {s: np.array([b for _, b in v]) for s, v in self.cov.items()}

        self.gidx = {}
        for seq, d2 in per_group.items():
            st, en, gi, ln = [], [], [], []
            for k, g in enumerate(GROUPS):
                for a, b in te_lib.merge_blocks(d2.get(g, [])):
                    st.append(a)
                    en.append(b)
                    gi.append(k)
                    ln.append(b - a)
            if not st:
                continue
            order = np.argsort(np.array(st), kind="stable")
            st = np.array(st, dtype=np.int64)[order]
            en = np.array(en, dtype=np.int64)[order]
            gi_arr = np.array(gi, dtype=np.int16)[order]
            ln = np.array(ln, dtype=np.int64)[order]
            run = np.zeros((len(GROUPS), len(st) + 1), dtype=np.int64)
            for k in range(len(GROUPS)):
                run[k, 1:] = np.cumsum(np.where(gi_arr == k, ln, 0))
            self.gidx[seq] = (st, en, run, gi_arr)

        # chromosome label (Chr01) -> normalized id (U00000001)
        self.by_label = {}
        for x in json.load(open(find_map(d), encoding="utf-8")):
            m = re.search(r"(Chr\d+)$", x["original_id"])
            if m:
                self.by_label[m.group(1)] = x["normalized_id"]

    def resolve(self, chrom):
        return self.by_label.get(chrom.replace("PlasH1.", "").split(".")[-1])

    def in_te(self, seq, pos):
        st, en = self.cst.get(seq), self.cen.get(seq)
        if st is None:
            return np.zeros(len(pos), dtype=bool)
        i = np.searchsorted(st, pos, side="right") - 1
        out = np.zeros(len(pos), dtype=bool)
        ok = i >= 0
        out[ok] = en[i[ok]] > pos[ok]
        return out

    def composition(self, seq, s0, e0):
        """Exact per-group overlap in [s0, e0)."""
        if seq not in self.gidx:
            return np.zeros((len(GROUPS), len(s0)), dtype=np.int64)
        st, en, run, gi_arr = self.gidx[seq]
        n = len(s0)
        out = np.zeros((len(GROUPS), n), dtype=np.int64)
        i0 = np.searchsorted(en, s0, side="right")
        i1 = np.searchsorted(st, e0, side="left") - 1
        valid = i0 <= i1
        if not valid.any():
            return out
        i0v, i1v = i0[valid], i1[valid]
        s, e = s0[valid], e0[valid]
        inner = i1v - i0v - 1
        has = inner > 0
        acc = np.zeros((len(GROUPS), int(valid.sum())), dtype=np.int64)
        if has.any():
            g = np.where(has)[0]
            acc[:, g] = run[:, i0v[g] + 1 + inner[g]] - run[:, i0v[g] + 1]
        same = i0v == i1v
        for k in range(len(GROUPS)):
            m0 = gi_arr[i0v] == k
            if m0.any():
                acc[k, m0] += (np.minimum(e[m0], en[i0v[m0]])
                               - np.maximum(s[m0], st[i0v[m0]]))
            m1 = (gi_arr[i1v] == k) & ((~same) | (gi_arr[i0v] != k))
            if m1.any():
                acc[k, m1] += (np.minimum(e[m1], en[i1v[m1]])
                               - np.maximum(s[m1], st[i1v[m1]]))
        out[:, valid] = np.maximum(acc, 0)
        return out


def main():
    rng = np.random.default_rng(SEED)
    rows = list(csv.DictReader(open(os.path.join(SD, "event_te_strict.tsv")),
                               delimiter="\t"))
    bps = {r["record_id"]: r for r in csv.DictReader(
        open(os.path.join(SD, "breakpoints_strict.tsv")), delimiter="\t")}
    res = [r for r in rows if r["resolution_status"] == "resolved"]
    print("resolved records:", len(res))

    cache = {}

    def asm(d):
        if d not in cache:
            cache[d] = Assembly(d)
            print("  loaded %s (%d sequences)" % (d, len(cache[d].gidx)))
        return cache[d]

    # ---------------- boundary ----------------
    groups = collections.defaultdict(lambda: ([], []))
    for r in res:
        b = bps.get(r["record_id"])
        if not b:
            continue
        d = "HR9_Plas_H1" if r["sequence_side"] == "reference" \
            else asm_dir(r["query_assembly"])
        key = (r["structure_class"] or "inversion_branch", d, r["chrom"])
        groups[key][0].append(int(b["p_left"]))
        groups[key][1].append(int(b["p_right"]))
    print("boundary strata:", len(groups))

    hit = collections.defaultdict(lambda: np.zeros(ROUNDS))
    tot = collections.defaultdict(lambda: np.zeros(ROUNDS))
    obs_hit = collections.Counter()
    obs_tot = collections.Counter()
    BLOCK = 50
    for (cls, d, chrom), (pl, pr) in sorted(groups.items()):
        a = asm(d)
        seq = a.resolve(chrom)
        if seq is None:
            continue
        pl = np.array(pl, dtype=np.int64)
        pr = np.array(pr, dtype=np.int64)
        L = a.length[seq]
        n = len(pl)
        obs_hit[cls] += int(a.in_te(seq, pl).sum() + a.in_te(seq, pr).sum())
        obs_tot[cls] += 2 * n
        done = 0
        while done < ROUNDS:
            k = min(BLOCK, ROUNDS - done)
            off = rng.integers(-SHIFT, SHIFT + 1, size=(k, n))
            p1 = np.clip(pl[None, :] + off, 0, L - 1)
            p2 = np.clip(pr[None, :] + off, 0, L - 1)
            h = (a.in_te(seq, p1.ravel()).reshape(k, n).sum(axis=1)
                 + a.in_te(seq, p2.ravel()).reshape(k, n).sum(axis=1))
            hit[cls][done:done + k] += h
            tot[cls][done:done + k] += 2 * n
            done += k

    out = []
    for cls in CLASSES + ["inversion_branch"]:
        if obs_tot[cls] == 0:
            continue
        obs = obs_hit[cls] / obs_tot[cls]
        nl = hit[cls] / tot[cls]
        lo, hi = np.percentile(nl, [2.5, 97.5])
        p = (1 + int((nl >= obs).sum())) / (1 + ROUNDS)
        # three of the five classes are defined through the TE geometry itself,
        # so "is the breakpoint inside a TE" cannot be an independent test for
        # them: single_element_boundary puts both breakpoints at the element ends,
        # element_partial leaves the element extending past a breakpoint, and
        # te_within_larger_event keeps the element inside the event
        note = ("definition_constrained"
                if cls in ("single_element_boundary", "element_partial",
                           "te_within_larger_event")
                else "free")
        out.append([cls, obs_tot[cls] // 2, round(obs, 5), round(nl.mean(), 5),
                    round(lo, 5), round(hi, 5),
                    round(obs / nl.mean(), 4) if nl.mean() else "",
                    round(p, 4), note])
        print("  %-24s obs=%.4f null=%.4f [%.4f,%.4f] ratio=%.3f p=%.4f  %s"
              % (cls, obs, nl.mean(), lo, hi, obs / nl.mean() if nl.mean() else 0,
                 p, note))

    with open(os.path.join(SD, "panelD_boundary.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["structure_class", "n_events", "obs_rate", "null_mean",
                    "null_2.5", "null_97.5", "obs_over_null", "empirical_p", "note"])
        w.writerows(out)

    # ---------------- content ----------------
    by_cls = collections.defaultdict(list)
    for r in res:
        if r["structure_class"] in CLASSES:
            by_cls[r["structure_class"]].append(r)

    sample_ids, cont = {}, []
    for cls in CLASSES:
        evs = by_cls[cls]
        if not evs:
            continue
        strata = collections.defaultdict(list)
        for r in evs:
            a = "ref" if r["sequence_side"] == "reference" else r["query_assembly"]
            strata[(r["svtype"], a, r["chrom"], int(r["seq_len"]) // 10000)].append(r)
        take = min(PER_CLASS, len(evs))
        chosen, keys = [], sorted(strata)
        while len(chosen) < take:
            progressed = False
            for k in keys:
                if strata[k]:
                    chosen.append(strata[k].pop(rng.integers(0, len(strata[k]))))
                    progressed = True
                    if len(chosen) >= take:
                        break
            if not progressed:
                break
        sample_ids[cls] = [r["record_id"] for r in chosen]

        obs = np.zeros(len(GROUPS))
        obs_tot_bp = 0
        for r in chosen:
            for part in (r["group_excl_bp"] or "").split(";"):
                if part:
                    g, bp = part.rsplit(":", 1)
                    obs[GROUPS.index(g)] += int(bp)
                    obs_tot_bp += int(bp)
        obs_share = obs / obs_tot_bp if obs_tot_bp else obs

        plan = collections.defaultdict(list)
        for r in chosen:
            d = "HR9_Plas_H1" if r["sequence_side"] == "reference" \
                else asm_dir(r["query_assembly"])
            plan[(d, r["chrom"])].append(r)
        prep = []
        for (d, chrom), items in plan.items():
            a = asm(d)
            seq = a.resolve(chrom)
            if seq is None:
                continue
            prep.append((a, seq, a.length[seq],
                         np.array([int(r["pos"]) for r in items], dtype=np.int64),
                         np.array([int(r["seq_len"]) for r in items], dtype=np.int64)))

        R = np.zeros((ROUNDS, len(GROUPS)))
        for t in range(ROUNDS):
            acc = np.zeros(len(GROUPS))
            for a, seq, L, pos, ln in prep:
                off = rng.integers(-SHIFT, SHIFT + 1, size=len(pos))
                s0 = np.clip(pos + off, 0, np.maximum(L - ln, 0))
                acc += a.composition(seq, s0, s0 + ln).sum(axis=1)
            g = acc.sum()
            R[t] = acc / g if g else acc
        print("  content %-24s sample=%d of %d" % (cls, len(chosen), len(evs)))

        for gi, g in enumerate(GROUPS):
            lo, hi = np.percentile(R[:, gi], [2.5, 97.5])
            p = (1 + int((R[:, gi] >= obs_share[gi]).sum())) / (1 + ROUNDS)
            cont.append([cls, g, round(obs_share[gi], 5), round(R[:, gi].mean(), 5),
                         round(lo, 5), round(hi, 5),
                         round(obs_share[gi] / R[:, gi].mean(), 4)
                         if R[:, gi].mean() > 0 else "", round(p, 4)])

    with open(os.path.join(SD, "panelD_content.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["structure_class", "group", "obs_share", "null_mean",
                    "null_2.5", "null_97.5", "obs_over_null", "empirical_p"])
        w.writerows(cont)
    json.dump({"seed": SEED, "rounds": ROUNDS, "per_class": PER_CLASS,
               "sample_ids": sample_ids},
              open(os.path.join(SD, "background_sample.json"), "w"), indent=1)
    print("\n-> panelD_boundary.tsv, panelD_content.tsv, background_sample.json")


if __name__ == "__main__":
    main()
