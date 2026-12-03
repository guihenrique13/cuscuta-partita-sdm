#!/usr/bin/env python3
"""
Convert a CLIMEX/DYMEX species parameter file (.cxp) into the JSON
schema consumed by run_climex.py (ClimexParams fields, see
params_template.json).

.cxp format (reverse-engineered, DYMEX Parameter Version 2.1): plain
text, CRLF, one quoted-token statement per line, nested blocks:

    "Begin Process" "Cold Stress" ["Unused"]
      "Begin Action" "Minimum Temperature"
        "Begin Parameter" "Cold Stress Temperature Threshold" "2"
        "End Parameter"
      "End Action"
    "End Process"

A third token "Unused" on a Process line disables that process.  Rates
for cold/dry stresses are stored with a NEGATIVE sign in the file (the
sign encodes direction of the stress function); climex_engine expects
positive accumulation rates, so absolute values are taken.

Usage:
    cxp_to_params.py --cxp "Species/Chromolaena odorata.cxp" --out chromolaena.json
    cxp_to_params.py --list "Species/"
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

TOKEN_RE = re.compile(r'"((?:[^"\\]|\\.)*)"')

# (process, parameter name) -> ClimexParams field
PARAM_MAP = {
    ("Temperature Index", "Limiting low temperature"): "DV0",
    ("Temperature Index", "Lower optimal temperature"): "DV1",
    ("Temperature Index", "Upper optimal temperature"): "DV2",
    ("Temperature Index", "Limiting high temperature"): "DV3",
    ("Moisture Index", "Limiting low moisture"): "SM0",
    ("Moisture Index", "Lower optimal moisture"): "SM1",
    ("Moisture Index", "Upper optimal moisture"): "SM2",
    ("Moisture Index", "Limiting high moisture"): "SM3",
    ("Radiation Index", "Limiting low radiation value"): "RV0",
    ("Radiation Index", "Lower optimal radiation value"): "RV1",
    ("Radiation Index", "Upper optimal radiation value"): "RV2",
    ("Radiation Index", "Limiting high radiation value"): "RV3",
    ("Light Index", "Daylength at no growth"): "LT1",
    ("Light Index", "Daylength at maximum growth"): "LT0",
    ("Diapause Index", "Diapause Induction Daylength"): "DPD0",
    ("Diapause Index", "Diapause Induction Temperature"): "DPT0",
    ("Diapause Index", "Diapause Termination Temperature"): "DPT1",
    ("Diapause Index", "Diapause Development Days"): "DPD",
    ("Diapause Index", "Summer/Winter Diapause Indicator"): "DPSW",
    ("Cold Stress", "Cold Stress Temperature Threshold"): "TTCS",
    ("Cold Stress", "Cold Stress Temperature Rate"): "THCS",
    (None, "Cold Stress DD Threshold Temperature"): "DVCS",
    (None, "Heat Stress DD Threshold Temperature"): "DVHS",
    ("Cold Stress", "Cold Stress Degree-day Threshold"): "DTCS",
    ("Cold Stress", "Cold Stress Degree-day Rate"): "DHCS",
    ("Cold Stress", "Cold Stress Temperature Threshold (Average)"): "TTCSA",
    ("Cold Stress", "Cold Stress Temperature Rate (Average)"): "THCSA",
    ("Heat Stress", "Heat Stress Temperature Threshold"): "TTHS",
    ("Heat Stress", "Heat Stress Temperature Rate"): "THHS",
    ("Heat Stress", "Heat Stress Degree-day Threshold"): "DTHS",
    ("Heat Stress", "Heat Stress Degree-day Rate"): "DHHS",
    ("Dry Stress", "Dry Stress Threshold"): "SMDS",
    ("Dry Stress", "Dry Stress Rate"): "HDS",
    ("Wet Stress", "Wet Stress Threshold"): "SMWS",
    ("Wet Stress", "Wet Stress Rate"): "HWS",
    ("Cold-Dry Stress", "Cold-Dry Degree-day Threshold"): "DTCD",
    ("Cold-Dry Stress", "Cold-Dry Moisture Threshold"): "MTCD",
    ("Cold-Dry Stress", "Cold-Dry Stress Rate"): "PCD",
    ("Hot-Dry Stress", "Hot-Dry Temperature Threshold"): "TTHD",
    ("Hot-Dry Stress", "Hot-Dry Moisture Threshold"): "MTHD",
    ("Hot-Dry Stress", "Hot-Dry Stress Rate"): "PHD",
    ("Cold-Wet Stress", "Cold-Wet Degree-day Threshold"): "DTCW",
    ("Cold-Wet Stress", "Cold-Wet Moisture Threshold"): "MTCW",
    ("Cold-Wet Stress", "Cold-Wet Stress Rate"): "PCW",
    ("Hot-Wet Stress", "Hot-Wet Temperature Threshold"): "TTHW",
    ("Hot-Wet Stress", "Hot-Wet Moisture Threshold"): "MTHW",
    ("Hot-Wet Stress", "Hot-Wet Stress Rate"): "PHW",
    (None, "Degree-days per Generation"): "PDD",
    # 2-species "(Competition)" files place DV0/DV3 outside the Temperature Index block
    (None, "Limiting low temperature"): "DV0",
    (None, "Limiting high temperature"): "DV3",
}

RATE_FIELDS = {"THCS", "DHCS", "THCSA", "THHS", "DHHS", "HDS", "HWS", "PCD", "PHD", "PCW", "PHW"}
USE_FLAGS = {"Radiation Index": "use_radiation", "Light Index": "use_light", "Diapause Index": "use_diapause"}
INTERACTION_RATES = {"Cold-Dry Stress": "PCD", "Hot-Dry Stress": "PHD", "Cold-Wet Stress": "PCW", "Hot-Wet Stress": "PHW"}


def _num(s: str):
    try:
        f = float(s)
        return int(f) if f.is_integer() and "." not in s else f
    except ValueError:
        return s


def parse_cxp(path: str) -> dict:
    """Return {'name', 'params': {field: value}, 'unused': set(process),
    'unmapped': {key: value}, 'raw': [(process, action, param, value)]}."""
    text = Path(path).read_text(encoding="latin-1")
    name = None
    process = None
    action = None
    unused = set()
    seen = set()
    raw = []
    in_comment = False

    for line in text.splitlines():
        toks = TOKEN_RE.findall(line)
        if in_comment:
            if toks and toks[0] == "End Comment":
                in_comment = False
            continue
        if not toks:
            continue
        head = toks[0]
        if head == "Begin Comment":
            in_comment = True
        elif head == "Name" and len(toks) > 1 and name is None:
            name = toks[1]
        elif head == "Begin Process":
            process = toks[1] if len(toks) > 1 else None
            seen.add(process)
            if len(toks) > 2 and toks[2].lower() == "unused":
                unused.add(process)
        elif head == "End Process":
            process = None
        elif head == "Begin Action":
            action = toks[1] if len(toks) > 1 else None
        elif head == "End Action":
            action = None
        elif head == "Begin Parameter" and len(toks) >= 3:
            raw.append((process, action, toks[1], _num(toks[2])))

    params = {}
    unmapped = {}
    for proc, act, pname, val in raw:
        field = PARAM_MAP.get((proc, pname)) or PARAM_MAP.get((None, pname))
        if field is None:
            key = " / ".join(x for x in (proc, act, pname) if x)
            unmapped[key] = val
            continue
        if field in RATE_FIELDS and isinstance(val, (int, float)):
            val = abs(val)
        params[field] = val

    return {"name": name or Path(path).stem, "params": params, "unused": unused,
            "seen": seen, "unmapped": unmapped}


def to_climex_params(parsed: dict) -> dict:
    p = dict(parsed["params"])
    unused = parsed["unused"]
    notes = []

    # Disable whole processes flagged "Unused"
    for proc, flag in USE_FLAGS.items():
        p[flag] = proc in parsed["seen"] and proc not in unused
    if "Diapause Index" not in unused and p.get("DPD0", 0) in (0, 0.0):
        p["use_diapause"] = False
    for proc, rate in INTERACTION_RATES.items():
        if proc in unused:
            p[rate] = 0.0
    for proc, fields in {
        "Cold Stress": ("THCS", "DHCS", "THCSA"),
        "Heat Stress": ("THHS", "DHHS"),
        "Dry Stress": ("HDS",),
        "Wet Stress": ("HWS",),
    }.items():
        if proc in unused:
            for f in fields:
                p[f] = 0.0

    # "auto": engine sums every sub-model whose rate > 0, matching .cxp files
    # that enable e.g. both temperature and degree-day cold stress at once.
    p["cold_stress_mode"] = "auto"
    p["heat_stress_mode"] = "auto"

    unmapped = dict(parsed["unmapped"])

    out = {"_comment": f"Converted from CLIMEX .cxp: {parsed['name']}", "_source_name": parsed["name"]}
    out.update(p)
    if unused:
        out["_unused_processes"] = sorted(unused)
    if unmapped:
        out["_unmapped"] = unmapped
    if notes:
        out["_notes"] = notes
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cxp", help="Input .cxp file")
    ap.add_argument("--out", help="Output JSON path")
    ap.add_argument("--list", metavar="DIR", help="Print one-line summary of every .cxp in DIR")
    args = ap.parse_args()

    if args.list:
        for f in sorted(Path(args.list).glob("*.cxp")):
            try:
                p = parse_cxp(str(f))["params"]
                g = lambda k: p.get(k, "-")
                print(f"{f.stem:55s} DV0-3={g('DV0')},{g('DV1')},{g('DV2')},{g('DV3')}  "
                      f"SM0-3={g('SM0')},{g('SM1')},{g('SM2')},{g('SM3')}")
            except Exception as e:
                print(f"{f.stem:55s} ERROR {e}")
        return

    if not (args.cxp and args.out):
        ap.error("--cxp and --out are required (or use --list DIR)")
    parsed = parse_cxp(args.cxp)
    out = to_climex_params(parsed)
    Path(args.out).write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"Wrote {args.out} ({parsed['name']}); unused={sorted(parsed['unused'])}; "
          f"unmapped={len(parsed['unmapped'])}", file=sys.stderr)
    for n in out.get("_notes", []):
        print(f"  note: {n}", file=sys.stderr)


if __name__ == "__main__":
    main()
