import base64
import json
import threading
import time
import urllib.request
from http.server import ThreadingHTTPServer

import numpy as np

from tumorsim.gui.server import Controller, make_handler


def _wait(cond, timeout=60.0):
    end = time.time() + timeout
    while time.time() < end:
        if cond():
            return True
        time.sleep(0.05)
    return False


def test_controller_step_run_pause_reset():
    ctrl = Controller()
    ctrl.control("speed", hours_per_tick=1.0)
    ctrl.control("step", hours=2.0)
    assert _wait(lambda: ctrl.status == "paused" and ctrl.sim.t >= 2.0 - 1e-9)
    assert abs(ctrl.sim.t - 2.0) < 1e-9                    # a step stops where it should

    ctrl.control("run")
    assert _wait(lambda: ctrl.sim.t > 3.0)
    ctrl.control("pause")
    time.sleep(0.3)
    t_paused = ctrl.sim.t
    time.sleep(0.5)
    assert ctrl.sim.t == t_paused                           # paused means paused

    ctrl.control("reset", scenario="lynch", seed=3, initial_genotype=["APC", "KRAS"],
                 initial_crypt=2, immune=False)
    assert ctrl.sim.t == 0.0 and ctrl.settings.scenario == "lynch"
    assert not ctrl.sim.cfg.immune.enabled
    state = ctrl.state()
    stage = np.frombuffer(base64.b64decode(state["layers"]["stage"]), dtype=np.int8)
    assert stage.size == ctrl.sim.tissue.ny * ctrl.sim.tissue.nx
    assert (stage == 3).sum() == 3                          # APC+KRAS stem cells at the base
    assert state["milestones"]["APC+KRAS cell"] == 0.0


def test_http_api_serves_page_state_and_commands():
    ctrl = Controller()
    server = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(ctrl))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_address[1]}"
    try:
        page = urllib.request.urlopen(base + "/").read().decode()
        assert "<title>tumorsim</title>" in page
        static = json.loads(urllib.request.urlopen(base + "/api/static").read())
        assert static["nx"] * static["ny"] == len(base64.b64decode(static["types"]))
        req = urllib.request.Request(base + "/api/control", data=json.dumps({"action": "step",
                                     "hours": 1}).encode(), headers={"Content-Type": "application/json"})
        assert json.loads(urllib.request.urlopen(req).read())["ok"]
        assert _wait(lambda: ctrl.status == "paused" and ctrl.sim.t >= 1.0 - 1e-9)
        state = json.loads(urllib.request.urlopen(base + "/api/state?since=0").read())
        assert state["series_len"] == len(state["series"]["t"]) and state["t"] >= 1.0 - 1e-9
        for body in (b'{"action": "explode"}', b'{"action": "speed", "hours_per_tick": NaN}'):
            bad = urllib.request.Request(base + "/api/control", data=body,
                                         headers={"Content-Type": "application/json"})
            try:
                urllib.request.urlopen(bad)
                raise AssertionError(f"bad command accepted: {body!r}")
            except urllib.error.HTTPError as err:
                assert err.code == 400
    finally:
        server.shutdown()


def test_three_d_state_lists_cells_and_slices_the_field():
    ctrl = Controller()
    ctrl.control("reset", dim=3, initial_genotype=["APC", "KRAS"], initial_crypt=4, immune=False)
    sim = ctrl.sim
    assert sim.tissue.ndim == 3
    static = ctrl.static()
    assert static["ndim"] == 3 and static["n_crypts"] == 9
    assert static["crypts_by_dim"] == {2: 8, 3: 9}
    caps = np.frombuffer(base64.b64decode(static["capillaries"]), dtype=np.int16).reshape(-1, 3)
    assert len(caps) > 0 and (caps.max(axis=0) < np.array(sim.tissue.shape)).all()

    state = ctrl.state(0, field="o2", axis="x", index=7)
    cells = state["cells"]
    pos = np.frombuffer(base64.b64decode(cells["pos"]), dtype=np.int16).reshape(-1, 3)
    stage = np.frombuffer(base64.b64decode(cells["stage"]), dtype=np.int8)
    assert len(pos) == len(stage) == len(sim.pop.live())
    assert all(sim.grid[tuple(p)] >= 0 for p in pos[:50])           # positions are real cells
    assert (stage == 3).sum() == len(sim.tissue.crypts[4].base_slots)  # seeded niche

    sl = state["slice"]
    values = np.frombuffer(base64.b64decode(sl["values"]), dtype=np.float32)
    assert (sl["rows"], sl["cols"]) == (sim.tissue.shape[0], sim.tissue.shape[1])
    np.testing.assert_allclose(values.reshape(sl["rows"], sl["cols"]), sim.micro.o2[:, :, 7], rtol=1e-6)

    depth = ctrl.state(0, field="vegf", axis="depth", index=10 ** 6)  # clipped to the grid
    assert depth["slice"]["index"] == sim.tissue.shape[0] - 1
    assert ctrl.state(0, axis="bogus")["slice"]["axis"] == "y"       # bad input falls back
