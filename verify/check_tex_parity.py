"""Automated parity and hygiene checker between paper/main.tex and verify/cert_summary.json."""

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEX_PATH = os.path.join(ROOT, "paper", "main.tex")
CERT_PATH = os.path.join(ROOT, "verify", "cert_summary.json")


def main():
    with open(TEX_PATH, "r", encoding="utf-8") as fh:
        tex = fh.read()
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        cert = json.load(fh)

    # 1. Zero-dash check in public prose
    for bad, label in [("--", "double-hyphen"), ("\u2014", "em-dash"), ("\u2013", "en-dash")]:
        assert bad not in tex, f"Forbidden {label} found in paper/main.tex"

    # 2. Canonical author check (Lluis Eriksson, zero accent)
    assert "Lluis Eriksson" in tex, "Missing canonical author 'Lluis Eriksson'"
    for bad_author in ["Llu\u00eds", "Llu\\'i", "Llu\\'{\\i}"]:
        assert bad_author not in tex, f"Forbidden accented author spelling '{bad_author}' in paper/main.tex"

    # 3. Honest Lean scope check (no 'axiom-free' or 'no axioms' claims)
    for bad_phrase in ["axiom-free", "axiom free", "no axioms"]:
        assert bad_phrase not in tex.lower(), f"Forbidden overclaim '{bad_phrase}' in paper/main.tex"

    # 4. Exact rational witness parity
    for c_str, info in cert["hc_witnesses"].items():
        for field in ["r", "h_r", "h_inv_r", "ratio", "deficit"]:
            val = info[field]
            assert val in tex, f"Missing exact witness h_{c_str}.{field} = {val} in paper/main.tex"
    for r_str, ratio in cert["harmonic_witnesses"].items():
        assert ratio in tex, f"Missing harmonic witness r={r_str} ratio={ratio} in paper/main.tex"
    assert cert["binom_32_3"] in tex, f"Missing binom_32_3 = {cert['binom_32_3']} in paper/main.tex"

    # 5. Digit-for-digit parity of ALL 12-digit FLINT-Arb numbers appearing in paper/main.tex
    # Collect all certified 12-digit strings from cert_summary.json
    valid_12digit = set()

    def collect(obj):
        if isinstance(obj, dict):
            for v in obj.values():
                collect(v)
        elif isinstance(obj, str) and re.fullmatch(r"\d+\.\d{11}", obj):
            valid_12digit.add(obj)

    collect(cert)

    # Verify every 12-digit decimal in main.tex matches an exact certified value
    tex_decimals = re.findall(r"\b\d+\.\d{11}\b", tex)
    assert len(tex_decimals) >= 80, f"Expected >= 80 certified 12-digit numbers in main.tex, found {len(tex_decimals)}"
    for num in tex_decimals:
        assert num in valid_12digit, f"Decimal {num} in paper/main.tex does not match verify/cert_summary.json"

    # Verify every n=3 table entry from cert_summary.json appears in paper/main.tex
    for m in ["binom_half", "op_p_2_3", "log_mean", "stolarsky_3_2", "rational_c4"]:
        for k in ["1", "2", "3"]:
            entry = cert["theorem1_noncommuting"][m]["n=3"][k]
            assert entry["left_ratio"] in tex
            assert entry["right_ratio"] in tex
    for m in ["harmonic", "op_p_m1_2", "op_p_m2_3", "wgeo_1_4"]:
        for k in ["1", "2", "3"]:
            entry = cert["theorem2_noncommuting"][m]["n=3"][k]
            assert entry["s_over_du"] in tex
            assert entry["dd_over_s"] in tex
    for m in ["op_p_2_3", "rational_c4"]:
        for p in ["t_over_1pt", "log_1pt", "t_1mt", "sin_pi_t"]:
            entry = cert["theorem3_noncommuting"][m][p]["n=3"]
            for fld in ["det_ratio", "m1_ratio", "m2_ratio", "kf2_ratio"]:
                assert entry[fld] in tex

    print(f"TEX_PARITY_PASS (checked {len(tex_decimals)} certified 12-digit entries, 0 dashes, canonical author OK)")


if __name__ == "__main__":
    main()
