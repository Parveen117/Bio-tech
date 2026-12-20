import copy
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "campaigns/B02_CUT_SQUARE_RESPONSE"))
from verify_b02_replay import A, B, C, D, load_json, payload_pin, verify_replay
REFERENCE = ROOT / "results/B02_CERTIFICATE.json"


def resign(cert):
    cert["_pin"] = payload_pin(cert)
    return cert


def test_small_roundoff_is_accepted_with_fresh_pin():
    ref = load_json(REFERENCE)
    obs = copy.deepcopy(ref)
    obs[C]["captured_share"] += 3e-16
    obs[D]["cases"]["BATCH_AGING_2K"]["pair_squares_normalized"]["13"] += 2e-30
    resign(obs)
    assert obs["_pin"] != ref["_pin"]
    assert verify_replay(ref, obs) > 50


@pytest.mark.parametrize("mutation", [
    lambda o: o[C].__setitem__("captured_share", 0.951),
    lambda o: o[C].__setitem__("transverse_share", 1e-9),
    lambda o: o[A].__setitem__("events", 35),
    lambda o: o[B].__setitem__("max_relative_residual", 1e-10),
    lambda o: o[C].__setitem__("status", "FAIL_CONTROL"),
    lambda o: o[D]["cases"]["BATCH_AGING_2K"].__setitem__("dominant_pair", "34"),
    lambda o: o[D]["cases"]["BATCH_AGING_2K"]["pair_squares_normalized"].pop("13"),
    lambda o: o[D]["cases"]["BATCH_AGING_2K"]["pair_squares_normalized"].__setitem__("12", 0.2),
    lambda o: o["_meta"]["protocol_step"].__setitem__("dT_K", 0.500001),
    lambda o: o["_meta"].__setitem__("extra", "unexpected"),
    lambda o: o[A].__setitem__("events", True),
])
def test_rehashed_modified_evidence_still_rejected(mutation):
    ref = load_json(REFERENCE)
    obs = copy.deepcopy(ref)
    mutation(obs)
    with pytest.raises(ValueError):
        verify_replay(ref, resign(obs))


def test_pin_tamper_and_historical_reference_rejected():
    ref = load_json(REFERENCE)
    obs = copy.deepcopy(ref)
    obs[C]["captured_share"] += 3e-16
    with pytest.raises(ValueError, match="fresh B02 payload pin"):
        verify_replay(ref, obs)
    with pytest.raises(ValueError, match="reference pin changed"):
        verify_replay(resign(obs), obs)


def test_nonfinite_and_duplicate_keys_rejected(tmp_path):
    ref = load_json(REFERENCE)
    obs = copy.deepcopy(ref)
    obs[C]["captured_share"] = float("nan")
    with pytest.raises(ValueError):
        verify_replay(ref, obs)
    file = tmp_path / "dup.json"
    file.write_text('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="duplicate"):
        load_json(file)
