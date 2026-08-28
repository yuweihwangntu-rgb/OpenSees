# -*- coding: utf-8 -*-
"""Score the pin reproduction and diff the two kernel states.

    python score_pin.py            # scores results/PIN_pre and results/PIN_post
    python score_pin.py TAG1 TAG2  # any two tags
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
RES = HERE / "results"
SCHEMA = (HERE / ".." / ".." / ".." / "EXAMPLES" / "RIVASand" / "golden_data"
          / "state_schema.json").resolve()


def score(tag):
    fp = RES / f"{tag}.csv"
    if not fp.exists():
        return None
    a = np.genfromtxt(fp, delimiter=",", names=True, invalid_raise=False)
    if a.size < 5:
        return None
    cyc, gam, ru = a["cyc"], a["gamma"], a["ru"]
    gnet = np.abs(gam - gam[0])
    i = np.flatnonzero(gnet >= 0.03)
    n3 = float(cyc[i[0]]) if i.size else None
    amps = []
    for k in range(0, int(max(cyc[-1], 1))):
        m = (cyc > k) & (cyc <= k + 1)
        if m.sum() >= 20:
            amps.append(float(np.max(ru[m]) - np.min(ru[m])))
    return dict(n3=n3, ru_max=float(np.nanmax(ru)),
                osc=float(np.median(amps)) if amps else None,
                gam_max=float(np.nanmax(gnet) * 100),
                end_cycle=float(cyc[-1]))


def field_map():
    if not SCHEMA.exists():
        return {}
    s = json.loads(SCHEMA.read_text())
    off, m = 0, {}
    for f in s["fields"]:
        comps = f.get("components")
        n = len(comps) if comps else 1
        for k in range(n):
            m[off + k] = f.get("name", "?") + (f" {comps[k]}" if comps else "")
        off += n
    return m


def read_state(tag):
    fp = RES / f"{tag}_state.txt"
    if not fp.exists():
        return None
    d = {}
    for line in fp.read_text().splitlines():
        k, _, v = line.partition(":")
        d[k.strip()] = [float(x) for x in v.split()]
    return d


t1, t2 = (sys.argv[1], sys.argv[2]) if len(sys.argv) > 2 else ("PIN_pre",
                                                               "PIN_post")
print(f"{'':26s} {'N3':>8s} {'ru_max':>8s} {'osc':>7s} {'gam_max%':>9s} "
      f"{'end cyc':>8s}")
print("-" * 72)
print(f"{'LAB (GWU2022 a.375 CSR.27)':26s} {5.20:8.2f} {0.39:8.2f} "
      f"{0.28:7.2f} {'~10':>9s} {'-':>8s}")
for tag, name in ((t1, "bias BEFORE activation"), (t2, "bias AFTER activation")):
    r = score(tag)
    if not r:
        print(f"{name:26s}   (no results/{tag}.csv)")
        continue

    def f(x, p=2):
        return "-" if x is None else f"{x:.{p}f}"
    print(f"{name:26s} {f(r['n3']):>8s} {r['ru_max']:8.3f} {f(r['osc'],3):>7s} "
          f"{r['gam_max']:9.2f} {r['end_cycle']:8.1f}")

s1, s2 = read_state(t1), read_state(t2)
if s1 and s2:
    fm = field_map()
    print(f"\nstress before cycling (identical by construction):")
    print(f"  {t1:10s} " + " ".join(f"{x:8.3f}" for x in s1["stress"]))
    print(f"  {t2:10s} " + " ".join(f"{x:8.3f}" for x in s2["stress"]))
    print(f"\nstate variables that differ:")
    print(f"  {'idx':>4s} {'field':38s} {t1:>14s} {t2:>14s}")
    for i, (x, y) in enumerate(zip(s1["state"], s2["state"])):
        if abs(x - y) > 1e-9 * max(1.0, abs(x), abs(y)):
            print(f"  {i:4d} {fm.get(i, '?'):38s} {x:14.6g} {y:14.6g}")
