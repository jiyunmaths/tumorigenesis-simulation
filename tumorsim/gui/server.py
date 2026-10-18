"""Local web GUI: run, pause, step and reset a simulation from the browser.

    python -m scripts.gui            # then open http://localhost:8765

Standard library only. The simulation advances in a worker thread; the page polls
/api/state and posts commands to /api/control.
"""
from __future__ import annotations

import base64
import json
import threading
import time
from dataclasses import dataclass, field
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np

from .. import genotype
from ..config import Config
from ..simulation import Simulation

STATIC = Path(__file__).parent / "static"

# tumour stage shown on the map (highest stage that applies)
STAGES = ("not transformed", "other oncogenic driver", "APC⁻/⁻", "APC⁻/⁻ + KRAS*",
          "invasive (SMAD4⁻/⁻ TP53⁻/⁻)", "immune-evasive (B2M / PD-L1)")
SERIES = ("t", "dysplastic_cells", "free_lumen", "free_stroma", "t_cells", "nk_cells",
          "t_exhausted", "o2_off_layer_mean", "vegf_max", "new_vessel_sites",
          "tumour_immunogenicity_mean")


def stage_of(keys: np.ndarray, alleles: np.ndarray) -> np.ndarray:
    bit = lambda g: 1 << genotype.GENE_INDEX[g]                      # noqa: E731
    has = lambda g: (keys & bit(g)) > 0                                 # noqa: E731
    stage = np.where(genotype.dysplastic(alleles), 1, 0)
    stage = np.where(has("APC"), 2, stage)
    stage = np.where(has("APC") & has("KRAS"), 3, stage)
    stage = np.where(genotype.invasive(alleles), 4, stage)
    evasive = (genotype.mhc_class_i(alleles) == 0) | (genotype.pd_l1(alleles) > 0)
    return np.where(evasive & (stage >= 2), 5, stage).astype(np.int8)


def _b64(arr: np.ndarray) -> str:
    return base64.b64encode(np.ascontiguousarray(arr).tobytes()).decode()


@dataclass
class Settings:
    scenario: str = "fap"
    seed: int = 1
    mutation: bool = True
    angiogenesis: bool = True
    immune: bool = True
    initial_genotype: list = field(default_factory=list)
    initial_crypt: int = 3
    hours_per_tick: float = 2.0      # simulated hours advanced per worker tick

    def config(self) -> Config:
        cfg = Config()
        cfg.mutation.scenario = self.scenario
        if not self.mutation:
            cfg.mutation.mu = 0.0
        cfg.angiogenesis.enabled = self.angiogenesis
        cfg.immune.enabled = self.immune
        return cfg


class Controller:
    def __init__(self):
        self.lock = threading.Lock()
        self.settings = Settings()
        self.running = False
        self.status = "starting"
        self.sim: Simulation | None = None
        self.wall_per_day = float("nan")
        self.pending_hours = 0.0            # a "step" queued for the worker
        self.reset()
        threading.Thread(target=self._worker, daemon=True).start()

    # ---------------------------------------------------------------- commands
    def reset(self, **changes) -> None:
        with self.lock:
            self.running = False
            self.pending_hours = 0.0
            for k, v in changes.items():
                if hasattr(self.settings, k):
                    setattr(self.settings, k, type(getattr(self.settings, k))(v)
                            if not isinstance(getattr(self.settings, k), list) else list(v))
            s = self.settings
            initial = {s.initial_crypt: s.initial_genotype} if s.initial_genotype else None
            self.status = "building"
            self.sim = Simulation(s.config(), seed=s.seed, initial_genotypes=initial)
            self.status = "paused"

    def control(self, action: str, **kw) -> None:
        if action == "run":
            self.running, self.status = True, "running"
        elif action == "pause":
            self.running, self.status = False, "paused"
        elif action == "step":                       # one simulated day, then pause
            self.running = False
            self.pending_hours += float(kw.get("hours", 24.0))
            self.status = "stepping"
        elif action == "reset":
            self.reset(**kw)
        elif action == "speed":
            self.settings.hours_per_tick = float(kw.get("hours_per_tick", 2.0))
        else:
            raise ValueError(f"unknown action {action!r}")

    def _worker(self) -> None:
        """Advance in short chunks so the page can read the state between them."""
        while True:
            if not (self.running or self.pending_hours > 0):
                time.sleep(0.05)
                continue
            with self.lock:
                hours = self.settings.hours_per_tick
                if not self.running:
                    hours = min(hours, self.pending_hours)
                if hours > 0 and (self.running or self.pending_hours > 0):
                    t0 = time.perf_counter()
                    self.sim.run(hours)
                    self.wall_per_day = (time.perf_counter() - t0) * 24.0 / hours
                    if not self.running:
                        self.pending_hours = max(0.0, self.pending_hours - hours)
                        if self.pending_hours < 1e-9:
                            self.status = "paused"
            time.sleep(0.01)                         # let the page grab the lock

    # ---------------------------------------------------------------- state
    def static(self) -> dict:
        with self.lock:
            tissue = self.sim.tissue
            return dict(ny=tissue.ny, nx=tissue.nx, dx=tissue.dx,
                        types=_b64(tissue.types.astype(np.int8)),
                        genes=list(genotype.GENES), stages=list(STAGES),
                        scenarios=["sporadic", "fap", "lynch"],
                        n_crypts=len(tissue.crypts), settings=self.settings.__dict__)

    def state(self, since: int = 0) -> dict:
        with self.lock:
            sim = self.sim
            pop, shape = sim.pop, sim.tissue.shape
            idx = pop.live()
            r, c = pop.row[idx], pop.col[idx]
            keys = genotype.genotype_key(pop.alleles[idx])
            key = np.full(shape, -1, np.int16)
            stage = np.full(shape, -1, np.int8)
            phase = np.full(shape, -1, np.int8)
            tmb = np.zeros(shape, np.int32)
            free = np.zeros(shape, np.int8)
            key[r, c] = keys
            stage[r, c] = stage_of(keys, pop.alleles[idx])
            phase[r, c] = pop.phase[idx]
            tmb[r, c] = pop.tmb[idx]
            free[r, c] = pop.slot[idx] < 0
            new = sim.vasc.new_vessels()
            vr, vc = np.nonzero(new)
            perf = sim.vasc.perfused(sim.t)[vr, vc]
            im = sim.immune.live()
            immune = [[int(sim.immune.row[i]), int(sim.immune.col[i]), int(sim.immune.kind[i])]
                      for i in im]
            series = sim.recorder.series
            n = len(series.get("t", []))
            since = min(max(since, 0), n)
            delta = {k: [_num(v) for v in series[k][since:]] for k in SERIES if k in series}
            delta["cells"] = [int(np.sum(v)) for v in series["cells"][since:]]
            delta["killed"] = [int(np.sum(a) + np.sum(b)) for a, b in
                               zip(series["killed_by_T"][since:], series["killed_by_NK"][since:])]
            return dict(
                status=self.status, t=sim.t, day=sim.t / 24, wall_per_day=_num(self.wall_per_day),
                layers=dict(key=_b64(key), stage=_b64(stage), phase=_b64(phase), tmb=_b64(tmb),
                            free=_b64(free), o2=_b64(sim.micro.o2.astype(np.float32)),
                            vegf=_b64(sim.vasc.vegf.astype(np.float32)),
                            chemokine=_b64(sim.immune.chemokine.astype(np.float32))),
                vessels=[[int(a), int(b), bool(p)] for a, b, p in zip(vr, vc, perf)],
                immune=immune,
                stats=dict(cells=int(len(idx)), dysplastic=int(genotype.dysplastic(pop.alleles[idx]).sum()),
                           off_layer_lumen=int(series["free_lumen"][-1]),
                           stroma=int(series["free_stroma"][-1]),
                           t_cells=int(series["t_cells"][-1]), nk_cells=int(series["nk_cells"][-1]),
                           new_vessels=int(new.sum()),
                           killed=int(sim.counts["killed_by_T"].sum() + sim.counts["killed_by_NK"].sum())),
                milestones={k: round(v / 24, 2) for k, v in sim.milestones.items()},
                series=delta, series_len=n, settings=self.settings.__dict__)


def _num(v):
    v = float(v)
    return None if np.isnan(v) else round(v, 4)


def make_handler(ctrl: Controller):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):        # keep the terminal quiet
            pass

        def _send(self, code: int, body: bytes, ctype: str) -> None:
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _json(self, obj, code: int = 200) -> None:
            self._send(code, json.dumps(obj).encode(), "application/json")

        def do_GET(self):
            path, _, query = self.path.partition("?")
            if path in ("/", "/index.html"):
                self._send(200, (STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
            elif path == "/api/static":
                self._json(ctrl.static())
            elif path == "/api/state":
                params = dict(p.split("=", 1) for p in query.split("&") if "=" in p)
                self._json(ctrl.state(int(params.get("since", 0))))
            else:
                self._send(404, b"not found", "text/plain")

        def do_POST(self):
            if self.path != "/api/control":
                return self._send(404, b"not found", "text/plain")
            length = int(self.headers.get("Content-Length", 0))
            try:
                body = json.loads(self.rfile.read(length) or b"{}")
                action = body.pop("action")
                ctrl.control(action, **body)
                self._json({"ok": True, "status": ctrl.status})
            except Exception as exc:                          # report errors to the page
                self._json({"ok": False, "error": str(exc)}, 400)

    return Handler


def serve(port: int = 8765, host: str = "127.0.0.1") -> None:
    ctrl = Controller()
    server = ThreadingHTTPServer((host, port), make_handler(ctrl))
    print(f"tumorsim GUI on http://{host}:{port}  (Ctrl+C to stop)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
