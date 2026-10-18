"""Bit-exact fingerprint of a 2D run, used to prove refactors leave 2D behaviour unchanged.

The scenario switches every process on at once: Lynch germline + new mutations, a seeded
MSI tumour (escape, invasion, CD8/NK killing), and angiogenesis made to trigger within days.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np

from tumorsim.config import Config
from tumorsim.simulation import Simulation

DAYS = 8.0


def scenario() -> Simulation:
    cfg = Config()
    cfg.mutation.scenario = "lynch"
    cfg.angiogenesis.o2_vegf = 12.0               # trigger vessels within the test window
    cfg.angiogenesis.sprout_threshold = 0.004
    cfg.angiogenesis.perfusion_delay_h = 2.0
    return Simulation(cfg, seed=11,
                      initial_genotypes={3: ["APC", "KRAS", "TP53", "SMAD4", "MLH1"]})


def _digest(*arrays) -> str:
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a)
        h.update(str(a.dtype).encode() + str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()[:16]


def fingerprint(sim: Simulation) -> dict:
    pop = sim.pop
    idx = pop.live()
    order = np.argsort(pop.uid[idx])
    idx = idx[order]
    pos = np.stack([pop.row[idx], pop.col[idx]], axis=1)
    im = sim.immune.live()
    imm = np.array([[sim.immune.row[i], sim.immune.col[i], sim.immune.kind[i]] for i in im],
                   dtype=np.int64).reshape(-1, 3)
    laid = np.nan_to_num(sim.vasc.laid_at, nan=-1.0)
    return dict(
        t=round(sim.t, 9), live=int(len(idx)),
        cells=_digest(pop.uid[idx], pos, pop.slot[idx], pop.alleles[idx], pop.tmb[idx],
                      pop.phase[idx], pop.clone[idx]),
        state=_digest(np.round(pop.x[idx], 9), np.round(pop.timer[idx], 9),
                      np.round(pop.damage[idx], 9)),
        counts={k: int(v.sum()) for k, v in sorted(sim.counts.items())},
        tumour_counts={k: int(v.sum()) for k, v in sorted(sim.counts_tumour.items())},
        milestones={k: round(v, 6) for k, v in sorted(sim.milestones.items())},
        vessels=_digest(laid), new_vessel_sites=int(sim.vasc.new_vessels().sum()),
        immune=_digest(imm), immune_live=int(len(im)),
        o2=_digest(np.round(sim.micro.o2, 6)),
        mutations=len(sim.mutation_log),
        mutation_log=hashlib.sha256(json.dumps(sim.mutation_log, sort_keys=True,
                                               default=float).encode()).hexdigest()[:16])


if __name__ == "__main__":                                 # regenerate the reference
    sim = scenario()
    sim.run(DAYS * 24)
    fp = fingerprint(sim)
    with open("tests/data/fingerprint_2d.json", "w") as fh:
        json.dump(fp, fh, indent=2)
    print(json.dumps(fp, indent=2))
