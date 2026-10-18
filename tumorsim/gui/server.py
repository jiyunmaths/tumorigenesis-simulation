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
from ..geometry import VESSEL
from ..simulation import Simulation

STATIC = Path(__file__).parent / "static"
STATIC_FILES = {"view3d.js": "text/javascript; charset=utf-8"}   # served by exact name only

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
    dim: int = 2                     # 2 = section, 3 = 3 × 3 crypt patch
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
        cfg.geometry.dim = int(self.dim)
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
            self.pending_hours += _hours(kw.get("hours", 24.0))
            self.status = "stepping"
        elif action == "reset":
            self.reset(**kw)
        elif action == "speed":
            self.settings.hours_per_tick = _hours(kw.get("hours_per_tick", 2.0))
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
            out = dict(ndim=tissue.ndim, shape=list(tissue.shape), dx=tissue.dx,
                       ny=tissue.shape[0], nx=tissue.shape[-1],
                       types=_b64(tissue.types.astype(np.int8)),
                       surface_row=tissue.surface_row, base_row=tissue.base_row,
                       genes=list(genotype.GENES), stages=list(STAGES),
                       scenarios=["sporadic", "fap", "lynch"],
                       n_crypts=len(tissue.crypts), settings=self.settings.__dict__,
                       crypts_by_dim={2: Config().geometry.n_crypts,
                                      3: Config().geometry.grid_crypts ** 2})
            if tissue.ndim == 3:
                out["capillaries"] = _b64(np.argwhere(tissue.types == VESSEL).astype(np.int16))
                out["crypt_centres"] = [list(c.centre) for c in tissue.crypts]
            return out

    def state(self, since: int = 0, field: str = "o2", axis: str = "y",
              index: int | None = None) -> dict:
        with self.lock:
            if self.sim.tissue.ndim == 3:
                return self._state_3d(since, field, axis, index)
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


    def _common(self, since: int) -> dict:
        """Status, statistics, milestones and the new part of each time series."""
        sim, pop = self.sim, self.sim.pop
        idx = pop.live()
        series = sim.recorder.series
        n = len(series.get("t", []))
        since = min(max(since, 0), n)
        delta = {k: [_num(v) for v in series[k][since:]] for k in SERIES if k in series}
        delta["cells"] = [int(np.sum(v)) for v in series["cells"][since:]]
        delta["killed"] = [int(np.sum(a) + np.sum(b)) for a, b in
                           zip(series["killed_by_T"][since:], series["killed_by_NK"][since:])]
        return dict(
            status=self.status, t=sim.t, day=sim.t / 24, wall_per_day=_num(self.wall_per_day),
            stats=dict(cells=int(len(idx)), dysplastic=int(genotype.dysplastic(pop.alleles[idx]).sum()),
                       off_layer_lumen=int(series["free_lumen"][-1]),
                       stroma=int(series["free_stroma"][-1]),
                       t_cells=int(series["t_cells"][-1]), nk_cells=int(series["nk_cells"][-1]),
                       new_vessels=int(sim.vasc.new_vessels().sum()),
                       killed=int(sim.counts["killed_by_T"].sum() + sim.counts["killed_by_NK"].sum())),
            milestones={k: round(v / 24, 2) for k, v in sim.milestones.items()},
            series=delta, series_len=n, settings=self.settings.__dict__)

    def _state_3d(self, since: int, field: str, axis: str, index: int | None) -> dict:
        """3D: cells as a sparse list, plus one slice of one field at the viewer's cut."""
        sim, pop, tissue = self.sim, self.sim.pop, self.sim.tissue
        idx = pop.live()
        keys = genotype.genotype_key(pop.alleles[idx])
        fields = {"o2": sim.micro.o2, "vegf": sim.vasc.vegf, "chemokine": sim.immune.chemokine}
        grid = fields.get(field, sim.micro.o2)
        n0, n1, n2 = tissue.shape
        axis = axis if axis in ("x", "y", "depth") else "y"
        axis_len = {"x": n2, "y": n1, "depth": n0}[axis]
        index = axis_len // 2 if index is None else int(np.clip(index, 0, axis_len - 1))
        plane = np.take(grid, index, axis={"depth": 0, "y": 1, "x": 2}[axis])
        new = sim.vasc.new_vessels()
        vpos = np.argwhere(new)
        perf = sim.vasc.perfused(sim.t)[new]
        out = self._common(since)
        out.update(
            cells=dict(pos=_b64(pop.pos[idx].astype(np.int16)), stage=_b64(stage_of(keys, pop.alleles[idx])),
                       phase=_b64(pop.phase[idx].astype(np.int8)), key=_b64(keys.astype(np.int16)),
                       tmb=_b64(pop.tmb[idx].astype(np.int32)),
                       free=_b64((pop.slot[idx] < 0).astype(np.int8))),
            vessels=dict(pos=_b64(vpos.astype(np.int16)), perfused=_b64(perf.astype(np.int8))),
            immune=_b64(sim.immune.positions().astype(np.int16)),
            slice=dict(field=field, axis=axis, index=index, rows=int(plane.shape[0]),
                       cols=int(plane.shape[1]), values=_b64(plane.astype(np.float32))))
        return out


def _hours(v) -> float:
    """A positive, finite number of simulated hours (NaN would stall the worker)."""
    h = float(v)
    if not (np.isfinite(h) and 0 < h <= 24 * 365):
        raise ValueError(f"hours must be positive and finite, got {v!r}")
    return h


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
                index = params.get("index")
                self._json(ctrl.state(int(params.get("since", 0)), params.get("field", "o2"),
                                      params.get("axis", "y"),
                                      None if index in (None, "") else int(index)))
            elif path.lstrip("/") in STATIC_FILES:
                name = path.lstrip("/")
                self._send(200, (STATIC / name).read_bytes(), STATIC_FILES[name])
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
