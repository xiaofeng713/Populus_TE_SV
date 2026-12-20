#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""TE fragment parsing, element reconstruction and per-base group assignment.

Revised for FIG3-001 v002 (review R1-001, R1-002, R1-004).

Key changes from v001
---------------------
* Complete label map for all 31 labels found in the reference `.out`; RNA
  entries (rRNA / tRNA / snRNA) are excluded from TE instead of falling into
  "Unclassified", and LTR/Caulimovirus gets its own group.
* Elements keep the **actual supporting blocks**, not just the outer span, so
  gaps between merged fragments are never counted as TE.
* Competing fragments are resolved per overlapping base: a lower-scoring
  fragment loses only the conflicting part, its non-overlapping extension is
  kept.
* No cross-model "same family" merge: family identity cannot be mapped
  reliably, so the branch is not implemented (v001's was unreachable anyway).
* `assign_coverage` gives an exclusive per-base group assignment among the
  supporting fragments (D2 modified-A).
"""

# ---------------------------------------------------------------- label map
# group=None means "not a TE"; such fragments are excluded from all TE counts.
LABELS = {
    "LTR/Gypsy": ("LTR", "Gypsy"),
    "LTR/Copia": ("LTR", "Copia"),
    "LTR/unknown": ("LTR", "unknown"),
    "LTR/Caulimovirus": ("Caulimovirus", "Caulimovirus"),
    "LINE/L1": ("LINE", "L1"),
    "LINE/RTE-X": ("LINE", "RTE-X"),
    "LINE/RTE-BovB": ("LINE", "RTE-BovB"),
    "SINE/unknown": ("SINE", "unknown"),
    "DNA/Helitron": ("Helitron", "Helitron"),
    "RC/Helitron": ("Helitron", "Helitron"),
    "DNA/DTM": ("Other DNA transposon", "DTM"),
    "DNA/DTC": ("Other DNA transposon", "DTC"),
    "DNA/DTH": ("Other DNA transposon", "DTH"),
    "DNA/DTA": ("Other DNA transposon", "DTA"),
    "DNA/DTT": ("Other DNA transposon", "DTT"),
    "DNA/MULE-MuDR": ("Other DNA transposon", "MULE-MuDR"),
    "DNA/CMC-EnSpm": ("Other DNA transposon", "CMC-EnSpm"),
    "DNA/PIF-Harbinger": ("Other DNA transposon", "PIF-Harbinger"),
    "DNA/hAT-Tip100": ("Other DNA transposon", "hAT-Tip100"),
    "DNA/hAT-Tag1": ("Other DNA transposon", "hAT-Tag1"),
    "DNA/hAT-Ac": ("Other DNA transposon", "hAT-Ac"),
    "DNA/TcMar-Pogo": ("Other DNA transposon", "TcMar-Pogo"),
    "MITE/DTM": ("Other DNA transposon", "DTM"),
    "MITE/DTH": ("Other DNA transposon", "DTH"),
    "MITE/DTC": ("Other DNA transposon", "DTC"),
    "MITE/DTA": ("Other DNA transposon", "DTA"),
    "MITE/DTT": ("Other DNA transposon", "DTT"),
    "unknown": ("Unclassified TE", "unknown"),
    "rRNA": (None, None),
    "tRNA": (None, None),
    "snRNA": (None, None),
}

GROUPS = ["LTR", "LINE", "SINE", "Helitron", "Other DNA transposon",
          "Unclassified TE", "Caulimovirus"]
TE_GROUPS6 = ["LTR", "LINE", "SINE", "Helitron", "Other DNA transposon",
              "Unclassified TE"]


class UnknownLabel(Exception):
    pass


def label_info(label):
    if label not in LABELS:
        raise UnknownLabel("unmapped RepeatMasker label: %r" % label)
    return LABELS[label]


def is_te(label):
    return label_info(label)[0] is not None


# ---------------------------------------------------------------- parsing
def parse_out(path):
    """Yield fragments with score and divergence.

    RepeatMasker `.out` shifts columns because the "(left)" fields are only
    printed when non-zero; the strand token is located first.
    """
    with open(path, "r", errors="ignore") as f:
        for line in f:
            p = line.split()
            if len(p) < 15 or not p[0].isdigit():
                continue
            i = 8
            while i < len(p) and p[i] not in ("+", "C"):
                i += 1
            if i + 2 >= len(p):
                continue
            strand = p[i]
            model, label = p[i + 1], p[i + 2]
            nums = [t for t in p[i + 3:] if t.isdigit()]
            if len(nums) < 2:
                continue
            ms, me = int(nums[0]), int(nums[1])
            if ms > me:
                ms, me = me, ms
            grp, sf = label_info(label)
            yield dict(seq=p[4], start0=int(p[5]) - 1, end0=int(p[6]),
                       strand=strand, model=model, label=label,
                       group=grp, superfamily=sf,
                       mstart=ms, mend=me, score=int(p[0]),
                       div=float(p[1]))


# ---------------------------------------------------------------- helpers
def _subtract(pieces, cut):
    """Remove interval `cut` from a list of disjoint [a,b) pieces."""
    ca, cb = cut
    out = []
    for a, b in pieces:
        if b <= ca or a >= cb:
            out.append((a, b))
            continue
        if a < ca:
            out.append((a, ca))
        if b > cb:
            out.append((cb, b))
    return out


def merge_blocks(blocks):
    blocks = sorted(blocks)
    out = []
    for a, b in blocks:
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


# ---------------------------------------------------------------- elements
def build_elements(path, rule="strict", genome_gap=100, model_gap=20,
                   loose_gap=500):
    """Reconstruct elements with supporting blocks.

    strict: same model+strand, model coordinates advance 0..model_gap,
            genomic gap <= genome_gap
    loose : same model+strand, genomic gap <= loose_gap (no model constraint)

    Returns (elements, n_excluded_fragments).
    """
    by_key = {}
    excluded = 0
    for fr in parse_out(path):
        if fr["group"] is None:          # rRNA / tRNA / snRNA
            excluded += 1
            continue
        by_key.setdefault((fr["seq"], fr["model"], fr["strand"]), []).append(fr)
    els, frags = build_from_fragments(by_key, rule=rule, genome_gap=genome_gap,
                                      model_gap=model_gap, loose_gap=loose_gap)
    return els, frags, excluded


def build_from_fragments(by_key, rule="strict", genome_gap=100, model_gap=20,
                         loose_gap=500):
    """Same as build_elements but takes a dict keyed by (seq, model, strand).

    Returns (elements, kept_fragments). The fragments carry the per-base
    assignment inputs (score, divergence, group) required by D2.
    """
    elements = []
    all_frags = []
    for (seq, model, strand), frags in by_key.items():
        # --- competition: higher score wins the overlapping bases
        frags.sort(key=lambda f: (-f["score"], -(f["end0"] - f["start0"])))
        kept = []
        for fr in frags:
            pieces = [(fr["start0"], fr["end0"])]
            for k in kept:
                if k["end0"] <= fr["start0"] or k["start0"] >= fr["end0"]:
                    continue
                pieces = _subtract(pieces, (k["start0"], k["end0"]))
            if not pieces:
                continue
            fr = dict(fr)
            fr["blocks"] = pieces
            fr["trimmed"] = (fr["end0"] - fr["start0"]) - sum(b - a for a, b in pieces)
            kept.append(fr)
        kept.sort(key=lambda f: f["start0"])
        for f in kept:
            for a, b in f["blocks"]:
                all_frags.append({"seq": f["seq"], "start0": a, "end0": b,
                                  "group": f["group"], "score": f["score"],
                                  "div": f["div"], "label": f["label"],
                                  "model": f["model"], "strand": f["strand"]})

        # --- merge into elements
        cur = None
        for fr in kept:
            if cur is None:
                cur = _new_element(fr)
                continue
            gap = fr["start0"] - cur["end0"]
            delta = (fr["mstart"] - cur["_mend"]) if strand == "+" \
                else (cur["_mstart"] - fr["mend"])
            ok = (gap <= genome_gap and 0 <= delta <= model_gap) if rule == "strict" \
                else (gap <= loose_gap)
            if ok:
                cur["end0"] = max(cur["end0"], fr["end0"])
                cur["_mstart"] = min(cur["_mstart"], fr["mstart"])
                cur["_mend"] = max(cur["_mend"], fr["mend"])
                cur["blocks"].extend(fr["blocks"])
                cur["n_frag"] += 1
                cur["trimmed_bp"] += fr["trimmed"]
            else:
                elements.append(_finish(cur))
                cur = _new_element(fr)
        if cur is not None:
            elements.append(_finish(cur))
    return elements, all_frags


def _new_element(fr):
    return dict(seq=fr["seq"], start0=fr["start0"], end0=fr["end0"],
                strand=fr["strand"], model=fr["model"], label=fr["label"],
                group=fr["group"], superfamily=fr["superfamily"],
                blocks=list(fr["blocks"]), n_frag=1,
                trimmed_bp=fr["trimmed"],
                _mstart=fr["mstart"], _mend=fr["mend"])


def _finish(c):
    blocks = merge_blocks(c["blocks"])
    support = sum(b - a for a, b in blocks)
    return dict(seq=c["seq"], start0=c["start0"], end0=c["end0"],
                strand=c["strand"], model=c["model"], label=c["label"],
                group=c["group"], superfamily=c["superfamily"],
                blocks=blocks, support_bp=support,
                gspan=c["end0"] - c["start0"],
                n_frag=c["n_frag"], trimmed_bp=c["trimmed_bp"])


# ---------------------------------------------------------------- coverage
def assign_coverage(frags, s0, e0):
    """Exclusive per-base group assignment among supporting fragments (D2).

    Only the overlapping part is considered. Rule: highest alignment score
    wins; tie -> longer support; tie within one group -> that group; tie
    across groups -> ambiguous.
    """
    ivs = []
    for f in frags:
        a, b = max(f["start0"], s0), min(f["end0"], e0)
        if b > a:
            ivs.append((a, b, f["group"], f["score"]))
    if not ivs:
        return {}, 0, 0
    cuts = sorted({a for a, _, _, _ in ivs} | {b for _, b, _, _ in ivs})
    by, amb, total = {}, 0, 0
    for i in range(len(cuts) - 1):
        a, b = cuts[i], cuts[i + 1]
        if b <= a:
            continue
        cover = [x for x in ivs if x[0] <= a and x[1] >= b]
        if not cover:
            continue
        total += b - a
        best = max(cover, key=lambda x: (x[3], x[1] - x[0]))
        tied = [x for x in cover
                if x[3] == best[3] and (x[1] - x[0]) == (best[1] - best[0])]
        groups = {x[2] for x in tied}
        if len(groups) == 1:
            g = groups.pop()
            by[g] = by.get(g, 0) + (b - a)
        else:
            amb += b - a
    return by, amb, total


def assign_coverage_divergence(frags, s0, e0):
    """Sensitivity rule for D2: lowest divergence wins instead of score."""
    ivs = []
    for f in frags:
        a, b = max(f["start0"], s0), min(f["end0"], e0)
        if b > a:
            ivs.append((a, b, f["group"], f.get("div", 100.0), f["score"]))
    if not ivs:
        return {}, 0, 0
    cuts = sorted({a for a, _, _, _, _ in ivs} | {b for _, b, _, _, _ in ivs})
    by, amb, total = {}, 0, 0
    for i in range(len(cuts) - 1):
        a, b = cuts[i], cuts[i + 1]
        if b <= a:
            continue
        cover = [x for x in ivs if x[0] <= a and x[1] >= b]
        if not cover:
            continue
        total += b - a
        best = min(cover, key=lambda x: (x[3], -x[4]))
        tied = [x for x in cover if x[3] == best[3]]
        groups = {x[2] for x in tied}
        if len(groups) == 1:
            g = groups.pop()
            by[g] = by.get(g, 0) + (b - a)
        else:
            amb += b - a
    return by, amb, total
