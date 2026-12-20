"""Verify fresh B02 evidence against the immutable historical reference.

The original and observed payload SHA256 pins are verified independently.
Only computed floating-point diagnostics may differ within the field-specific
bounds, well below the unchanged identity/contamination thresholds.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

REFERENCE_PIN = "5a25b289a0d875b338c31cda6f5297838634705ca690f806cd6848d02ea80ae9"
A = "B02A_EXACT_IDENTITY_T31"
B = "B02B_CONTRACTIVE_LEDGER_T41"
C = "B02C_CLEAN_DECODER_ADEQUACY"
D = "B02D_CONTAMINATION_LOCALIZATION"


def payload_pin(cert):
    return hashlib.sha256(json.dumps(
        {k: v for k, v in cert.items() if k != "_pin"},
        sort_keys=True, allow_nan=False
    ).encode()).hexdigest()


def load_json(path):
    def unique(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key}")
            out[key] = value
        return out
    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=unique)


def verify_replay(expected, actual):
    if expected.get("_pin") != REFERENCE_PIN or payload_pin(expected) != REFERENCE_PIN:
        raise ValueError("historical B02 reference pin changed")
    if actual.get("_pin") != payload_pin(actual):
        raise ValueError("fresh B02 payload pin invalid")
    count = 0

    def compare(a, b, path=()):
        nonlocal count
        name = ".".join(path)
        if type(a) is not type(b):
            raise ValueError(f"{name}: type changed")
        if isinstance(a, dict):
            if a.keys() != b.keys():
                raise ValueError(f"{name}: fields changed")
            for key in a:
                compare(a[key], b[key], path + (key,))
        else:
            count += 1
            if isinstance(b, float) and not math.isfinite(b):
                raise ValueError(f"{name}: nonfinite")
            if path == ("_pin",):
                return  # both pins have already been independently verified
            if path in ((A, "max_relative_residual"), (B, "max_relative_residual")):
                ok = abs(a-b) <= 1e-14
            elif path in ((C, "transverse_share"), (D, "clean_transverse_share")):
                ok = abs(a-b) <= 1e-24
            elif path == (C, "captured_share") or (
                len(path) == 4 and path[:2] == (D, "cases")
                and path[3] in ("captured_share", "transverse_share")
            ) or (
                len(path) == 5 and path[:2] == (D, "cases")
                and path[3] == "pair_squares_normalized"
            ):
                ok = math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-24)
            else:
                ok = a == b
            if not ok:
                raise ValueError(f"{name}: replay deviation {a!r} -> {b!r}")
    compare(expected, actual)

    # Preserve all original scientific gates and enforce recorded ledger
    # consistency, normalization and contamination fingerprints independently.
    if any(actual[k]["status"] != "PASS_CONTROL" for k in (A, B, C, D)):
        raise ValueError("B02 rung failed")
    if not all(0 <= actual[k]["max_relative_residual"] < 1e-12 for k in (A, B)):
        raise ValueError("B02 identity failed")
    beta = actual[B]["beta_declared"]
    clean = actual[C]
    if not (0 <= clean["transverse_share"] < 1e-12
            and abs(clean["captured_share"] - beta) < 1e-9
            and actual[D]["clean_transverse_share"] == clean["transverse_share"]):
        raise ValueError("B02 clean decoder failed")
    for label, case in actual[D]["cases"].items():
        p = case["pair_squares_normalized"]
        if not (case["transverse_share"] > 1e-6
                and 0 <= case["captured_share"] <= beta + 1e-12
                and abs(case["captured_share"] + case["transverse_share"] - beta) < 1e-12
                and all(0 <= x <= 1 for x in p.values())
                and abs(sum(p.values()) - 1) < 1e-12
                and case["dominant_pair"] == max(p, key=p.get)):
            raise ValueError(f"B02 contamination ledger failed: {label}")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expected", type=Path)
    parser.add_argument("actual", type=Path)
    args = parser.parse_args()
    n = verify_replay(load_json(args.expected), load_json(args.actual))
    print(f"PASS B02 bounded replay | {n} leaf fields | original payload pin {REFERENCE_PIN}")


if __name__ == "__main__":
    main()
