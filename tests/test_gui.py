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
        bad = urllib.request.Request(base + "/api/control", data=b'{"action": "explode"}',
                                     headers={"Content-Type": "application/json"})
        try:
            urllib.request.urlopen(bad)
            raise AssertionError("bad action accepted")
        except urllib.error.HTTPError as err:
            assert err.code == 400
    finally:
        server.shutdown()
