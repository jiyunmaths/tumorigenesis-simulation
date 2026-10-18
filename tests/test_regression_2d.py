"""2D behaviour must stay bit-identical while the code is generalised to 3D.

The reference was recorded at revision e0f36ae, the code that produced every 2D result in
the README. If this test fails, a change altered 2D dynamics: either fix the change, or —
if the change is intended — regenerate the reference (python -m tests.fingerprint) and
rerun the 2D experiments the README reports.
"""
import json
from pathlib import Path

from tests.fingerprint import DAYS, fingerprint, scenario

REFERENCE = Path(__file__).parent / "data" / "fingerprint_2d.json"


def test_2d_dynamics_are_bit_identical_to_the_reference():
    sim = scenario()
    sim.run(DAYS * 24)
    got = fingerprint(sim)
    want = json.loads(REFERENCE.read_text())
    differing = {k: (want[k], got.get(k)) for k in want if got.get(k) != want[k]}
    assert not differing, f"2D dynamics changed: {differing}"
