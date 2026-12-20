#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Structure classification for FIG3-001 v002 (review R1-003, decision D1).

Two coverage ratios are kept separate:

  g        = element bases inside the event / element support bases
             (how much of the element the event covers)
  f_single = event bases covered by THIS element's blocks / event length
             (how much of the event this one element explains)

`f_single` is per element on purpose: a second element must not help the first
one reach a threshold.

Decision tree (mutually exclusive)
----------------------------------
    no qualifying element                          -> no_te_detected
    >= 2 qualifying elements                       -> multi_element_segment
    1 element, g < g_min                           -> element_partial
    1 element, g >= g_min, f_single < f_min        -> te_within_larger_event
    1 element, g >= g_min, f_single >= f_min,
        both boundary gaps <= T                    -> single_element_boundary
    otherwise                                      -> te_within_larger_event

T = min(500, max(20, 0.05 * event length))   (decision D1, T-a)

A qualifying element must have inside_bp >= max(50 bp, 10% of its support), so
a 1-bp edge touch never becomes a contained element.

Nesting: when one qualifying element fully contains another and the event lies
inside the inner one, the outer element is dropped - the event changes only the
inner element (review R1-003).
"""

CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]


def boundary_tolerance(event_len, t_max=500, t_min=20, t_frac=0.05):
    return min(t_max, max(t_min, t_frac * event_len))


def _overlap(a, b, s0, e0):
    lo, hi = max(a, s0), min(b, e0)
    return hi - lo if hi > lo else 0


def element_inside(el, s0, e0):
    """Bases of the element's supporting blocks inside [s0, e0)."""
    return sum(_overlap(a, b, s0, e0) for a, b in el["blocks"])


def event_covered_by(el, s0, e0):
    """Bases of [s0, e0) covered by this element's blocks (union)."""
    spans = sorted((max(a, s0), min(b, e0)) for a, b in el["blocks"]
                   if min(b, e0) > max(a, s0))
    tot, cs, ce = 0, None, None
    for a, b in spans:
        if cs is None:
            cs, ce = a, b
        elif a <= ce:
            ce = max(ce, b)
        else:
            tot += ce - cs
            cs, ce = a, b
    if cs is not None:
        tot += ce - cs
    return tot


def classify(s0, e0, elements, g_min=0.95, f_min=0.95,
             min_support_bp=50, min_support_frac=0.10, t_max=500):
    """Return a dict describing the decision, including intermediate values."""
    L = max(1, e0 - s0)
    T = boundary_tolerance(L, t_max=t_max)

    qual = []
    for el in elements:
        inside = element_inside(el, s0, e0)
        need = max(min_support_bp, min_support_frac * el["support_bp"])
        if inside < need:
            continue
        g = inside / el["support_bp"] if el["support_bp"] else 0.0
        qual.append({"el": el, "inside": inside, "g": g})

    # --- nesting: drop an element that fully contains another qualifying one
    #     when the event sits inside the inner element
    if len(qual) >= 2:
        keep = []
        for q in qual:
            outer = q["el"]
            swallowed = False
            for o in qual:
                if o is q:
                    continue
                inner = o["el"]
                if inner is outer:
                    continue
                contains = (outer["start0"] <= inner["start0"]
                            and outer["end0"] >= inner["end0"])
                event_in_inner = (s0 >= inner["start0"] and e0 <= inner["end0"])
                if contains and event_in_inner and \
                        outer["support_bp"] > inner["support_bp"]:
                    swallowed = True
                    break
            if not swallowed:
                keep.append(q)
        qual = keep

    res = {"n_qual": len(qual), "T": T, "g": "", "f_single": "",
           "delta_left": "", "delta_right": "", "class": ""}

    if not qual:
        res["class"] = "no_te_detected"
        return res

    if len(qual) >= 2:
        best = max(qual, key=lambda q: q["inside"])
        res["class"] = "multi_element_segment"
        res["g"] = round(best["g"], 4)
        res["f_single"] = round(event_covered_by(best["el"], s0, e0) / L, 4)
        res["delta_left"] = abs(s0 - best["el"]["start0"])
        res["delta_right"] = abs(e0 - best["el"]["end0"])
        return res

    q = qual[0]
    el = q["el"]
    g = q["g"]
    f_single = event_covered_by(el, s0, e0) / L
    dl = abs(s0 - el["start0"])
    dr = abs(e0 - el["end0"])
    res.update(g=round(g, 4), f_single=round(f_single, 4),
               delta_left=dl, delta_right=dr)

    if g < g_min:
        res["class"] = "element_partial"
    elif f_single < f_min:
        res["class"] = "te_within_larger_event"
    elif dl <= T and dr <= T:
        res["class"] = "single_element_boundary"
    else:
        res["class"] = "te_within_larger_event"
    return res
