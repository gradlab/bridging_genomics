#!/usr/bin/env python3
"""Pull GTR rates, base frequencies and gamma alpha out of an IQ-TREE report.

    python3 -I extract_iqtree_params.py <prefix.iqtree> <out.json>

Reads the human-readable .iqtree report and writes the three quantities as
JSON. If a quantity is not found it is recorded as null and named in
"missing" rather than guessed at.
"""

import json
import re
import sys


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    report_path, out_path = sys.argv[1:3]

    with open(report_path) as fh:
        text = fh.read()

    out = {
        "source_report": report_path,
        "base_frequencies": {},
        "gtr_rates": {},
        "gamma_shape_alpha": None,
        "gamma_categories": {},
        "missing": [],
    }

    # Base frequencies:  "pi(A) = 0.2471"
    for base in "ACGT":
        m = re.search(rf"pi\({base}\)\s*=\s*([0-9.eE+-]+)", text)
        if m:
            out["base_frequencies"][base] = float(m.group(1))
        else:
            out["missing"].append(f"pi({base})")

    # GTR exchangeabilities:  "A-C: 1.2345"
    for pair in ("A-C", "A-G", "A-T", "C-G", "C-T", "G-T"):
        m = re.search(rf"^\s*{pair}:\s*([0-9.eE+-]+)", text, re.MULTILINE)
        if m:
            out["gtr_rates"][pair] = float(m.group(1))
        else:
            out["missing"].append(pair)

    # Gamma shape:  "Gamma shape alpha: 0.4321"
    m = re.search(r"Gamma shape alpha:\s*([0-9.eE+-]+)", text)
    if m:
        out["gamma_shape_alpha"] = float(m.group(1))
    else:
        out["missing"].append("Gamma shape alpha")

    # Per-category relative rates and proportions, if present.
    for m in re.finditer(
        r"^\s*(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s*$", text, re.MULTILINE
    ):
        cat, rate, prop = m.groups()
        try:
            r, p = float(rate), float(prop)
        except ValueError:
            continue
        if 0.0 <= p <= 1.0 and r >= 0.0:
            out["gamma_categories"][cat] = {"relative_rate": r, "proportion": p}

    # Model string and likelihood, useful context for the methods sentence.
    m = re.search(r"Model of substitution:\s*(\S+)", text)
    if m:
        out["model"] = m.group(1)
    m = re.search(r"Log-likelihood of the tree:\s*(-?[0-9.eE+-]+)", text)
    if m:
        out["log_likelihood"] = float(m.group(1))

    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)

    # Echo to the terminal so the run is readable without opening the file.
    print("  base frequencies:")
    for b in "ACGT":
        v = out["base_frequencies"].get(b)
        print(f"    pi({b})  = {v if v is not None else 'NOT FOUND'}")
    print("  GTR rates (relative, G-T fixed at 1):")
    for pair in ("A-C", "A-G", "A-T", "C-G", "C-T", "G-T"):
        v = out["gtr_rates"].get(pair)
        print(f"    {pair}    = {v if v is not None else 'NOT FOUND'}")
    print(f"  gamma shape alpha = {out['gamma_shape_alpha']}")

    if out["missing"]:
        print("\n  WARNING: not found in the report: " + ", ".join(out["missing"]))
        print("  Open the .iqtree file and read them off by hand.")

    print(f"\n  wrote {out_path}")


if __name__ == "__main__":
    main()
