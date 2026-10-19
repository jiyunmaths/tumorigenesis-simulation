"""Time series, crypt-height profiles and spatial snapshots of a running simulation."""
from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import genotype
from .cells import G1, PHASE_NAMES
from .geometry import EPITHELIUM, LUMEN, STROMA

if TYPE_CHECKING:
    from .simulation import Simulation


class Recorder:
    # tumour milestones count only once the threshold has held for milestone_persistence_h
    SUSTAINED = ("adenoma", "carcinoma")

    def __init__(self, sim: "Simulation"):
        self.sim = sim
        self._streak_start: dict[str, float] = {}
        # extra endpoints, kept out of sim.milestones so the milestone record (and the 2D
        # regression fingerprint built from it) is unchanged
        self.endpoints: dict[str, float] = {}
        sp = sim.cfg.simulation
        self.record_interval, self.snapshot_interval = sp.record_interval_h, sp.snapshot_interval_h
        self._next_record, self._next_snapshot = 0.0, 0.0
        self.series: dict[str, list] = {}
        self.snapshots: list[dict] = []
        n_heights = max(int(c.height.max()) for c in sim.tissue.crypts) + 1
        self.profile_cycling = np.zeros(n_heights)
        self.profile_total = np.zeros(n_heights)
        self.profile_start = 0.0
        self.update_milestones()
        self.maybe_record()

    def reset_profiles(self) -> None:
        self.profile_cycling[:] = 0
        self.profile_total[:] = 0
        self.profile_start = self.sim.t

    def maybe_record(self) -> None:
        eps = 1e-9
        if self.sim.t + eps >= self._next_record:
            self._record()
            self._next_record += self.record_interval
        if self.sim.t + eps >= self._next_snapshot:
            self.snapshots.append(self.snapshot())
            self._next_snapshot += self.snapshot_interval

    def record_now(self) -> None:
        """Take a sample at the current time unless one was already taken then."""
        times = self.series.get("t", [])
        if not times or abs(times[-1] - self.sim.t) > 1e-9:
            self._record()

    def _append(self, key: str, value) -> None:
        self.series.setdefault(key, []).append(value)

    def _record(self) -> None:
        sim, pop = self.sim, self.sim.pop
        idx = pop.live()
        n_crypts = len(sim.tissue.crypts)
        crypt = pop.crypt[idx]
        phase = pop.phase[idx]

        self._append("t", sim.t)
        self._append("cells", np.bincount(crypt, minlength=n_crypts))
        self._append("phase", np.bincount(phase, minlength=len(PHASE_NAMES)))
        self._append("clones", np.array([len(np.unique(pop.clone[idx[crypt == k]]))
                                         for k in range(n_crypts)]))
        for key, arr in sim.counts.items():
            self._append(key, arr.copy())
        for key, arr in sim.counts_tumour.items():
            self._append(f"tumour_{key}", arr.copy())
        keys = genotype.genotype_key(pop.alleles[idx])
        self._append("genotypes", np.bincount(keys, minlength=2 ** genotype.N_GENES))
        self._append("mutant_cells", int((keys > 0).sum()))
        dysplastic = genotype.dysplastic(pop.alleles[idx])
        self._append("dysplastic_cells", int(dysplastic.sum()))
        site = sim.tissue.types[pop.coords(idx)]
        free = pop.slot[idx] < 0
        self._append("free_lumen", int((free & (site == LUMEN)).sum()))
        self._append("free_stroma", int((free & (site == STROMA)).sum()))
        epi = sim.tissue.types == EPITHELIUM
        self._append("o2_epi_mean", float(sim.micro.o2[epi].mean()))
        self._append("o2_epi_min", float(sim.micro.o2[epi].min()))
        new = sim.vasc.new_vessels()
        self._append("new_vessel_sites", int(new.sum()))
        self._append("perfused_new_sites", int((sim.vasc.perfused(sim.t) & new).sum()))
        self._append("tips", len(sim.vasc.tips))
        self._append("vegf_max", float(sim.vasc.vegf.max()))
        tumour = free & dysplastic
        o2_cells = sim.micro.o2[pop.coords(idx)]
        self._append("o2_off_layer_mean", float(o2_cells[tumour].mean()) if tumour.any() else np.nan)
        for key, n in sim.immune.counts().items():
            self._append(key, n)
        self._append("chemokine_max", float(sim.immune.chemokine.max()))
        cells = idx[dysplastic]
        imm_p = sim.cfg.immune
        self._append("tumour_tmb_mean", float(pop.tmb[cells].mean()) if len(cells) else np.nan)
        self._append("tumour_immunogenicity_mean", float(genotype.immunogenicity(
            pop.tmb[cells], imm_p.neoantigen_half).mean()) if len(cells) else np.nan)
        self._append("mhc_loss_fraction", float((genotype.mhc_class_i(pop.alleles[cells]) == 0)
                                                .mean()) if len(cells) else np.nan)
        self._append("pdl1_fraction", float(genotype.pd_l1(pop.alleles[cells]).mean())
                     if len(cells) else np.nan)

        on_chain = ~free
        heights = np.array([sim.tissue.crypts[k].height[s] for k, s in
                            zip(crypt[on_chain], pop.slot[idx[on_chain]])], dtype=int)
        np.add.at(self.profile_total, heights, 1)
        np.add.at(self.profile_cycling, heights, (phase[on_chain] != G1).astype(float))

    def update_milestones(self) -> None:
        """Check milestones against the current state. Called every simulation step, so
        tumour persistence does not depend on how often samples are recorded."""
        sim, pop, esc = self.sim, self.sim.pop, self.sim.cfg.escape
        idx = pop.live()
        keys = genotype.genotype_key(pop.alleles[idx])
        site = sim.tissue.types[pop.coords(idx)]
        free = pop.slot[idx] < 0
        apc = 1 << genotype.GENE_INDEX["APC"]
        kras = 1 << genotype.GENE_INDEX["KRAS"]
        apc_null = (keys & apc) > 0

        def crypt_converted(base_and_walls: bool = False) -> bool:
            """Some crypt's whole epithelium (chain or sheet, surface included) is
            APC-null; or, with `base_and_walls`, its slots below the surface row are."""
            for k, chain in enumerate(sim.chains):
                if base_and_walls:
                    chain = chain[sim.tissue.crypts[k].slots[:, 0] > sim.tissue.surface_row]
                cells = chain[chain >= 0]
                if len(cells) and not genotype.tsg_function(pop.alleles[cells], "APC").any():
                    return True
            return False

        # Same criterion in 2D and 3D. The whole-epithelium milestone can lag in 3D, where
        # surface corners (four ridges meeting) are fed by one neighbour and keep old cells.
        name = "APC-null crypt base and walls"
        if name not in self.endpoints and crypt_converted(base_and_walls=True):
            self.endpoints[name] = sim.t

        reached = {
            "APC-null cell": lambda: apc_null.any(),
            "APC-null crypt": crypt_converted,
            "APC+KRAS cell": lambda: ((keys & (apc | kras)) == (apc | kras)).any(),
            "adenoma": lambda: (free & (site == LUMEN)).sum() >= esc.adenoma_cells,
            "carcinoma": lambda: (free & (site == STROMA)).sum() >= esc.carcinoma_cells,
            "angiogenesis": lambda: (sim.vasc.perfused(sim.t) & sim.vasc.new_vessels()).any(),
            "immune escape": lambda: self._evasive_cells(idx, keys) >= sim.cfg.immune.escape_cells,
        }
        for name, check in reached.items():
            if name in sim.milestones:
                continue
            hit = bool(check())
            if name not in self.SUSTAINED:
                if hit:
                    sim.milestones[name] = sim.t
            elif not hit:
                self._streak_start.pop(name, None)
            else:
                start = self._streak_start.setdefault(name, sim.t)
                if sim.t - start >= esc.milestone_persistence_h - 1e-9:
                    sim.milestones[name] = start     # onset of the sustained period

    def _immune_positions(self) -> np.ndarray:
        """(n, ndim + 1) array of coordinates and kind (0 = CD8 T, 1 = NK)."""
        return self.sim.immune.positions()

    def _evasive_cells(self, idx, keys) -> int:
        """Dysplastic cells that have lost MHC-I (B2M) or gained PD-L1 (CD274)."""
        cells = idx[genotype.dysplastic(self.sim.pop.alleles[idx])]
        if not len(cells):
            return 0
        alleles = self.sim.pop.alleles[cells]
        return int(((genotype.mhc_class_i(alleles) == 0) | (genotype.pd_l1(alleles) > 0)).sum())

    def snapshot(self) -> dict:
        sim, pop = self.sim, self.sim.pop
        idx = pop.live()
        at = pop.coords(idx)
        clone = np.full(sim.tissue.shape, -1, dtype=np.int64)
        phase = np.full(sim.tissue.shape, -1, dtype=np.int8)
        hits = np.full(sim.tissue.shape, -1, dtype=np.int8)
        clone[at] = pop.clone[idx]
        phase[at] = pop.phase[idx]
        hits[at] = genotype.driver_hits(pop.alleles[idx])
        key = np.full(sim.tissue.shape, -1, dtype=np.int64)
        key[at] = genotype.genotype_key(pop.alleles[idx])
        free = np.zeros(sim.tissue.shape, dtype=bool)
        free[at] = pop.slot[idx] < 0
        return dict(t=sim.t, clone=clone, phase=phase, hits=hits, genotype=key, free=free,
                    new_vessels=sim.vasc.new_vessels(), perfused=sim.vasc.perfused(sim.t),
                    vegf=sim.vasc.vegf.copy(), chemokine=sim.immune.chemokine.copy(),
                    immune=self._immune_positions(),
                    o2=sim.micro.o2.copy(), glucose=sim.micro.glucose.copy())

    def snapshot_at(self, t: float) -> dict | None:
        """Earliest stored snapshot taken at or after time `t`, if any."""
        later = [s for s in self.snapshots if s["t"] >= t - 1e-9]
        return min(later, key=lambda s: s["t"]) if later else None

    def arrays(self) -> dict[str, np.ndarray]:
        return {k: np.asarray(v) for k, v in self.series.items()}

    def labelling_index(self) -> np.ndarray:
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.profile_cycling / self.profile_total
