#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Build the event x TE table, v002 (FIG3-001).

Implements review R1-001..R1-008 and decisions D1/D2:
  * structure class from classify.classify (g, f_single, relative T, nesting)
  * exclusive per-base group assignment among supporting fragments
    (assign_coverage), ambiguous bases reported separately
  * three base measures: net_len / seq_len / te_supported_bp
  * query coordinates and four independent resolution flags for INS
  * INV kept on its own branch (no differential sequence)

Outputs (02_Source_Data_v002/):
  event_te_<rule>.tsv     one row per record
  breakpoints_<rule>.tsv  p_left / p_right for the B* analysis
"""
import argparse
import bisect
import collections
import csv
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, r"A:/Populus_TE/09_Analysis_Results/SV_DS/01_Scripts")

import te_lib
import classify as CL
from sv_common import TYPES, MIN_SIZE

ANN = r"A:/Populus_TE/03_TE/Annotations"
ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
OUTDIR = os.path.join(ROOT, "02_Source_Data_v002")
EVENTS = r"A:/Populus_TE/09_Analysis_Results/SV_DS/02_Source_Data/events_26.tsv"

COLS = ["record_id", "chrom", "pos", "end", "svtype",
        "net_len", "seq_len", "n_carriers", "n_determinable",
        "sequence_side", "query_assembly", "query_chrom", "query_start0", "query_end0",
        "coord_recovered", "seq_verified", "annotation_available", "element_resolved",
        "resolution_status", "unresolved_reason",
        "n_elements", "n_qual_elements", "te_supported_bp", "te_frac",
        "g", "f_single", "delta_left", "delta_right", "T",
        "structure_class", "n_groups", "dominant_group", "group_excl_bp",
        "ambiguous_bp", "reconstruction_rule", "notes"]


def asm_dir(sample):
    m = re.match(r"^(P[a-z]+)H([12])$", sample)
    if m:
        return "HR9_%s_H%s" % (m.group(1), m.group(2))
    return "Palb" if sample == "Palb" else "superpangenome19__" + sample


def find_files(d):
    base = os.path.join(ANN, d)
    if not os.path.isdir(base):
        return None, None
    out = os.path.join(base, "genome.fa.out")
    mp = os.path.join(base, "sequence-map.json")
    if not os.path.exists(out):
        c = [f for f in os.listdir(base) if f.endswith(".out")]
        out = os.path.join(base, c[0]) if c else None
    if not os.path.exists(mp):
        c = [f for f in os.listdir(base) if f.endswith("sequence-map.json")]
        mp = os.path.join(base, c[0]) if c else None
    return out, mp


def seq_index(map_path):
    out = {}
    for x in json.load(open(map_path, encoding="utf-8")):
        m = re.search(r"(Chr\d+)$", x["original_id"])
        if m:
            out[m.group(1)] = x["normalized_id"]
    return out


class Index:
    def __init__(self, els, frags):
        self.el = collections.defaultdict(list)
        self.fr = collections.defaultdict(list)
        for e in els:
            self.el[e["seq"]].append(e)
        for f in frags:
            self.fr[f["seq"]].append(f)
        # prefix maximum of end coordinates bounds the backward scan
        self.el_st, self.el_pm = {}, {}
        self.fr_st, self.fr_pm = {}, {}
        for s, v in self.el.items():
            v.sort(key=lambda x: x["start0"])
            self.el_st[s] = [x["start0"] for x in v]
            pm, m = [], -1
            for x in v:
                m = max(m, x["end0"])
                pm.append(m)
            self.el_pm[s] = pm
        for s, v in self.fr.items():
            v.sort(key=lambda x: x["start0"])
            self.fr_st[s] = [x["start0"] for x in v]
            pm, m = [], -1
            for x in v:
                m = max(m, x["end0"])
                pm.append(m)
            self.fr_pm[s] = pm

    def hits(self, seq, s0, e0, which):
        store = self.el if which == "el" else self.fr
        st = self.el_st if which == "el" else self.fr_st
        pm = self.el_pm if which == "el" else self.fr_pm
        if seq not in store:
            return []
        v, starts, pmax = store[seq], st[seq], pm[seq]
        i = bisect.bisect_left(starts, e0)
        j = i
        while j > 0 and pmax[j - 1] > s0:
            j -= 1
        return [v[k] for k in range(j, i) if v[k]["end0"] > s0]


def load_all(path):
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t = r["svtype"]
            if t not in TYPES or int(r["n_carriers"]) <= 0:
                continue
            size = int(r["size_bp"])
            if t in ("DEL", "INS") and size < MIN_SIZE:
                continue
            yield dict(id=r["id"], chrom=r["chrom"], pos=int(r["pos"]),
                       end=int(r["end"]), svtype=t, start0=int(r["start0"]),
                       end0=int(r["end0"]), size=size,
                       ref_len=int(r["ref_allele_len"]),
                       alt_len=int(r["alt_allele_len"]),
                       n_car=int(r["n_carriers"]),
                       n_det=int(r["n_determinable"]))


def base_row(e, rule):
    return {"record_id": e["id"], "chrom": e["chrom"], "pos": e["pos"],
            "end": e["end"], "svtype": e["svtype"], "net_len": e["size"],
            "seq_len": "", "n_carriers": e["n_car"], "n_determinable": e["n_det"],
            "sequence_side": "", "query_assembly": "", "query_chrom": "",
            "query_start0": "", "query_end0": "",
            "coord_recovered": 0, "seq_verified": "not_checked",
            "annotation_available": 0, "element_resolved": 0,
            "resolution_status": "unresolved", "unresolved_reason": "",
            "n_elements": "", "n_qual_elements": "", "te_supported_bp": "",
            "te_frac": "", "g": "", "f_single": "", "delta_left": "",
            "delta_right": "", "T": "", "structure_class": "",
            "n_groups": "", "dominant_group": "", "group_excl_bp": "",
            "ambiguous_bp": "", "reconstruction_rule": rule, "notes": ""}


def fill(row, s0, e0, idx, seq):
    hits_el = idx.hits(seq, s0, e0, "el")
    hits_fr = idx.hits(seq, s0, e0, "fr")
    cls = CL.classify(s0, e0, hits_el)
    by, amb, tot = te_lib.assign_coverage(hits_fr, s0, e0)
    L = max(1, e0 - s0)
    row.update(seq_len=L, te_supported_bp=tot, te_frac=round(tot / L, 6),
               n_elements=len(hits_el), n_qual_elements=cls["n_qual"],
               g=cls["g"], f_single=cls["f_single"],
               delta_left=cls["delta_left"], delta_right=cls["delta_right"],
               T=cls["T"], structure_class=cls["class"],
               n_groups=len(by), ambiguous_bp=amb,
               dominant_group=(max(by, key=by.get) if by else ""),
               group_excl_bp=";".join("%s:%d" % (g, by[g])
                                      for g in sorted(by, key=lambda g: -by[g])))
    row["element_resolved"] = 1
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rule", choices=["strict", "loose"], default="strict")
    a = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)
    t0 = time.time()

    out_p, map_p = find_files("HR9_Plas_H1")
    els, frags, excl = te_lib.build_elements(out_p, rule=a.rule)
    ref = Index(els, frags)
    ref_seq = seq_index(map_p)
    print("reference: %d elements, %d fragment blocks, %d RNA fragments excluded (%.1fs)"
          % (len(els), len(frags), excl, time.time() - t0))

    rows, bps = [], []
    ins_by = collections.defaultdict(list)
    for e in load_all(EVENTS):
        if e["svtype"] == "INS":
            m = re.match(r"^([^.]+)\.([^_]+)_(\d+)_(\d+)_(\d+)$", e["id"])
            ins_by[m.group(1) if m else None].append((e, m))
            continue
        row = base_row(e, a.rule)
        row["sequence_side"] = "reference"
        seq = ref_seq.get(e["chrom"].replace("PlasH1.", ""))
        if seq is None:
            row["unresolved_reason"] = "chrom_unmapped"
        else:
            row["coord_recovered"] = 1
            row["annotation_available"] = 1
            if e["svtype"] == "INV":
                row["notes"] = "no_differential_sequence"
                row["element_resolved"] = 1
                row["resolution_status"] = "resolved"
                row["structure_class"] = "inversion_branch"
            else:
                ok = (e["ref_len"] - e["alt_len"] == e["size"]) if e["svtype"] == "DEL" \
                    else (e["ref_len"] == e["size"])
                fill(row, e["start0"], e["end0"], ref, seq)
                if not ok:
                    row["unresolved_reason"] = "length_mismatch"
                    row["resolution_status"] = "unresolved"
                else:
                    row["resolution_status"] = "resolved"
                if e["svtype"] == "CXSV":
                    row["notes"] = "cxsv_query_side_not_assessed"
        rows.append(row)
        # every SV type contributes two breakpoints; INV differs only in that it
        # has no differential sequence
        bps.append([e["id"], e["svtype"], e["chrom"], e["start0"], e["end0"], 2])

    print("non-INS done: %d (%.1fs)" % (len(rows), time.time() - t0))

    for sample, items in sorted(ins_by.items(), key=lambda kv: -len(kv[1])):
        if sample is None:
            for e, _ in items:
                r = base_row(e, a.rule)
                r["sequence_side"] = "query"
                r["unresolved_reason"] = "id_unparsed"
                rows.append(r)
            continue
        d = asm_dir(sample)
        op, mp = find_files(d) if d else (None, None)
        if not op or not mp:
            for e, _ in items:
                r = base_row(e, a.rule)
                r["sequence_side"] = "query"
                r["query_assembly"] = sample
                r["unresolved_reason"] = "annotation_missing"
                rows.append(r)
            print("  %-8s no annotation -> %d unresolved" % (sample, len(items)))
            continue
        e2, f2, _ = te_lib.build_elements(op, rule=a.rule)
        idx = Index(e2, f2)
        smap = seq_index(mp)
        for e, m in items:
            r = base_row(e, a.rule)
            r["sequence_side"] = "query"
            r["query_assembly"] = sample
            chrom = m.group(2)
            s0, e0 = int(m.group(3)), int(m.group(4))
            r.update(query_chrom=chrom, query_start0=s0, query_end0=e0)
            seq = smap.get(chrom)
            r["annotation_available"] = 1
            if seq is None:
                r["unresolved_reason"] = "query_chrom_unmapped"
                rows.append(r)
                continue
            r["coord_recovered"] = 1
            ok = (e["alt_len"] - e["ref_len"] == e["size"])
            fill(r, s0, e0, idx, seq)
            if e["ref_len"] > 1:
                r["notes"] = "ins_with_ref_replacement"
            if not ok:
                r["unresolved_reason"] = "length_mismatch"
                r["resolution_status"] = "unresolved"
            else:
                r["resolution_status"] = "resolved"
            rows.append(r)
            # an insertion has one breakpoint in the reference; the two ends of
            # the inserted sequence itself are a different object (R1-009)
            bps.append([e["id"], "INS", e["chrom"], e["start0"], e["start0"], 1])
        print("  %-8s elements=%7d INS=%6d (%.1fs)"
              % (sample, len(e2), len(items), time.time() - t0))

    dst = os.path.join(OUTDIR, "event_te_%s.tsv" % a.rule)
    with open(dst, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(COLS)
        for r in rows:
            w.writerow([r.get(c, "") for c in COLS])
    with open(os.path.join(OUTDIR, "breakpoints_%s.tsv" % a.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["record_id", "svtype", "chrom", "p_left", "p_right", "n_breakpoints"])
        w.writerows(bps)

    print("\nrows: %d -> %s  (%.1f min)" % (len(rows), dst, (time.time() - t0) / 60))
    cls = collections.Counter(r["structure_class"] for r in rows)
    for k, v in cls.most_common():
        print("  %-26s %8d" % (k or "(unresolved)", v))
    print("  resolution:", dict(collections.Counter(r["resolution_status"] for r in rows)))


if __name__ == "__main__":
    main()
