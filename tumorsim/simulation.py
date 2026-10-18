"""Main simulation loop: fields → intracellular ODEs → cell-cycle phases → death → division.

Epithelial cells live either on a crypt's chain (the polarised monolayer) or as free
cells off the chain (slot = −1): in the lumen after a misoriented division, or in the
stroma once invasive. Free cells die by anoikis unless KRAS protects them, divide into
the nearest free site (pushing other free cells) and feel contact inhibition.
"""
from __future__ import annotations

import numpy as np

from . import genotype
from . import intracellular as ic
from .cells import G1, G2, M, S, CellPopulation
from .config import Config
from .geometry import LUMEN, STROMA, Tissue
from .microenvironment import Microenvironment
from .recorder import Recorder
from .vasculature import Vasculature
from .immune import ImmuneSystem


_OFFSETS = np.array([(dr, dc) for dr in (-1, 0, 1) for dc in (-1, 0, 1) if dr or dc])


def sample_competing_risks(rates: np.ndarray, dt: float, rng: np.random.Generator):
    """Competing risks over one step for (K causes, N cells) hazard rates.

    A cell dies with probability 1 − exp(−Σ_k h_k dt); the cause is k with probability
    h_k / Σ h. Returns the death mask (N,) and the cause index of each death.
    """
    total = rates.sum(axis=0)
    dies = rng.random(rates.shape[1]) < -np.expm1(-total * dt)
    cum = np.cumsum(rates[:, dies], axis=0)
    cause = (rng.random(int(dies.sum())) * total[dies] >= cum).sum(axis=0)
    return dies, np.minimum(cause, len(rates) - 1)          # guard rounding at the top


class Simulation:
    def __init__(self, cfg: Config | None = None, seed: int | None = None,
                 initial_genotypes: dict[int, list[str]] | None = None,
                 initial_tmb: int | None = None):
        """`initial_genotypes` maps crypt index → driver losses given to its base (stem)
        cells before anything is recorded, e.g. {3: ["APC", "KRAS"]}. `initial_tmb` sets
        the mutation burden those cells start with; by default each altered allele counts
        (see `set_stem_genotype`)."""
        self.cfg = cfg or Config()
        self.rng = np.random.default_rng(self.cfg.simulation.seed if seed is None else seed)
        self.tissue = Tissue(self.cfg.geometry)
        self.micro = Microenvironment(self.tissue, self.cfg.fields)
        self.vasc = Vasculature(self.tissue, self.cfg.angiogenesis, self.rng)
        self.immune = ImmuneSystem(self.tissue, self.cfg.immune, self.rng)
        self.pop = CellPopulation()
        self.grid = np.full(self.tissue.shape, -1, dtype=np.int64)
        self.chains = [np.full(len(c), -1, dtype=np.int64) for c in self.tissue.crypts]
        self.n_steps = 0               # time is n_steps·dt, so it never drifts
        self.t = 0.0
        event_kinds = ("births", "shed", "apoptosis", "necrosis", "anoikis", "blocked",
                       "killed_by_T", "killed_by_NK")
        self.counts = {k: np.zeros(len(self.tissue.crypts), dtype=np.int64)
                       for k in event_kinds}
        # the same events restricted to transformed (dysplastic) cells, so tumour turnover
        # is never conflated with the normal tissue's much larger birth and shedding flux
        self.counts_tumour = {k: np.zeros(len(self.tissue.crypts), dtype=np.int64)
                              for k in event_kinds}
        self.mutation_log: list[dict] = []
        self.initial_tmb = 0
        self.milestones: dict[str, float] = {}
        self._seed_epithelium()
        for k, genes in (initial_genotypes or {}).items():
            self.set_stem_genotype(k, genes, tmb=initial_tmb)
        self.micro.update(self.grid >= 0)
        self._next_field_update = self.cfg.fields.update_interval_h
        self.recorder = Recorder(self)

    # ------------------------------------------------------------------ setup
    def _seed_epithelium(self) -> None:
        wt = genotype.germline(1, self.cfg.mutation.scenario)[0]
        for crypt in self.tissue.crypts:
            x0 = ic.quiescent_state(len(crypt))
            for s, (r, c) in enumerate(crypt.slots):
                i = self.pop.add(r, c, crypt.index, s, x0[s], wt, self.t)
                self._place(i, crypt.index, s)

    def set_stem_genotype(self, k: int, genes: list[str], tmb: int | None = None) -> int:
        """Give the cells on crypt k's base these driver losses (KRAS and CD274: one
        activating hit). Returns the mutation burden they start with.

        These stand for *somatic* events, so by default each altered allele counts toward
        the cell's mutation burden, exactly as an acquired hit would (`_mutate`). Without
        this the engineered cells would be invisible to T cells while evolved cells of the
        same genotype are not. Pass `tmb` to set the burden explicitly, e.g. 0 for an
        engineered line carrying no accompanying passenger load. Germline hits from
        `mutation.scenario` are present in every cell, so they are self and never counted.

        To start a run this way, pass `initial_genotypes` to the constructor so the first
        record already includes them."""
        crypt = self.tissue.crypts[k]
        for gene in genes:
            if gene not in genotype.GENE_INDEX:
                raise ValueError(f"unknown gene '{gene}'; use {list(genotype.GENES)}")
        burden = 0
        for s in range(crypt.base_lo, crypt.base_hi + 1):
            i = self.chains[k][s]
            before = int(self.pop.alleles[i].sum())
            for gene in genes:
                g = genotype.GENE_INDEX[gene]
                self.pop.alleles[i, g, 0] = True
                if gene not in genotype.ONCOGENES:
                    self.pop.alleles[i, g, 1] = True
            burden = int(self.pop.alleles[i].sum()) - before if tmb is None else int(tmb)
            self.pop.tmb[i] = burden
            self._note_lineage(i)
        self.initial_tmb = burden
        return burden

    def _place(self, i: int, k: int, s: int) -> None:
        r, c = self.tissue.crypts[k].slots[s]
        self.pop.row[i], self.pop.col[i], self.pop.slot[i] = r, c, s
        self.chains[k][s] = i
        self.grid[r, c] = i

    # ------------------------------------------------------------------ step
    def run(self, hours: float, progress: bool = False) -> None:
        n_steps = int(round(hours / self.cfg.simulation.dt))
        for n in range(n_steps):
            self.step()
            if progress and (n + 1) % int(round(24 / self.cfg.simulation.dt)) == 0:
                print(f"  day {self.t / 24:5.1f}: {len(self.pop.live())} cells")

    def step(self) -> None:
        dt = self.cfg.simulation.dt
        if self.t >= self._next_field_update:
            # VEGF from the current O2 → sprouting / perfusion → O2 with the new vessels
            self.vasc.update(self, self.cfg.fields.update_interval_h)
            self.micro.update(self.grid >= 0)
            self.immune.update_fields(self)
            self._next_field_update += self.cfg.fields.update_interval_h

        idx = self.pop.live()
        inp = self.inputs(idx)
        mod = genotype.modifiers(self.pop.alleles[idx])
        self.pop.x[idx] = ic.integrate(self.pop.x[idx], inp, mod, self.cfg.intracellular, dt)

        self._update_damage(idx, dt)
        dividing = self._advance_phases(idx, dt)
        died = self._apply_deaths(idx, inp, mod, dt)
        for i in self.rng.permutation(np.setdiff1d(dividing, died)):
            if self.pop.alive[i]:               # may have been shed by an earlier division
                self._divide(i)
        self.immune.step(self, dt)

        self.n_steps += 1
        self.t = self.n_steps * dt
        self._maybe_compact()
        self.recorder.update_milestones()
        self.recorder.maybe_record()

    def inputs(self, idx: np.ndarray) -> ic.Inputs:
        r, c = self.pop.row[idx], self.pop.col[idx]
        free = self.pop.slot[idx] < 0
        contact = np.zeros(len(idx))
        if free.any():
            contact[free] = self._crowding(idx[free])
        return ic.Inputs(wnt=self.micro.wnt[r, c], egf=self.micro.egf[r, c],
                         bmp=self.micro.bmp[r, c], o2=self.micro.o2[r, c],
                         glucose=self.micro.glucose[r, c], contact=contact,
                         damage=self.pop.damage[idx])

    def _crowding(self, cells: np.ndarray) -> np.ndarray:
        """Contact signal for off-layer cells: the occupied fraction of the neighbouring
        sites each cell could grow into (lumen; also stroma when invasive). Walls of
        epithelium and stroma a cell cannot enter do not count as crowding; a cell with
        no enterable neighbour is fully confined (1)."""
        ny, nx = self.tissue.shape
        rr = self.pop.row[cells][:, None] + _OFFSETS[:, 0]
        cc = (self.pop.col[cells][:, None] + _OFFSETS[:, 1]) % nx
        inside = (rr >= 0) & (rr < ny)
        rr = np.clip(rr, 0, ny - 1)
        site = self.tissue.types[rr, cc]
        invasive = genotype.invasive(self.pop.alleles[cells])[:, None]
        enterable = inside & ((site == LUMEN) | (invasive & (site == STROMA)))
        occupied = enterable & (self.grid[rr, cc] >= 0)
        n_enterable = enterable.sum(axis=1)
        return np.where(n_enterable > 0, occupied.sum(axis=1) / np.maximum(n_enterable, 1), 1.0)

    def _draw_duration(self, base: float, n: int) -> np.ndarray:
        cv = self.cfg.cell_cycle.duration_cv
        return base * self.rng.lognormal(-0.5 * cv**2, cv, size=n)

    def _update_damage(self, idx: np.ndarray, dt: float) -> None:
        cc = self.cfg.cell_cycle
        dmg = self.pop.damage[idx] * np.exp(-cc.repair_rate * dt)
        in_s = self.pop.phase[idx] == S
        hit = in_s & (self.rng.random(len(idx)) < cc.damage_rate_s * dt)
        self.pop.damage[idx] = dmg + hit

    def _advance_phases(self, idx: np.ndarray, dt: float) -> np.ndarray:
        cc, pop = self.cfg.cell_cycle, self.pop
        phase = pop.phase[idx]

        in_g1 = idx[phase == G1]
        pop.g1_time[in_g1] += dt
        commit = in_g1[pop.x[in_g1, ic.E2F] > cc.e2f_commit]

        held = (phase == G2) & (pop.damage[idx] > cc.g2_damage_threshold)
        running = idx[(phase != G1) & ~held]
        pop.timer[running] -= dt
        done = running[pop.timer[running] <= 0]

        done_phase = pop.phase[done]           # phases before this step's transitions
        pop.phase[commit] = S
        pop.timer[commit] = self._draw_duration(cc.s_duration, len(commit))
        pop.g1_time[commit] = 0.0
        for frm, to, dur in ((S, G2, cc.g2_duration), (G2, M, cc.m_duration)):
            sel = done[done_phase == frm]
            pop.phase[sel] = to
            pop.timer[sel] = self._draw_duration(dur, len(sel))
        return done[done_phase == M]

    def _apply_deaths(self, idx: np.ndarray, inp: ic.Inputs, mod: ic.Modifiers,
                      dt: float) -> np.ndarray:
        cc, esc = self.cfg.cell_cycle, self.cfg.escape
        starving = (inp.o2 < cc.necrosis_o2) | (inp.glucose < cc.necrosis_glucose)
        free = self.pop.slot[idx] < 0
        hazards = {
            "apoptosis": cc.apoptosis_base + cc.apoptosis_p53_max * ic.hill(
                self.pop.x[idx, ic.P53], cc.K_p53_apoptosis, 4),
            "necrosis": np.where(starving, cc.necrosis_rate, 0.0),
            "anoikis": np.where(free, esc.anoikis_rate
                                * (1.0 - esc.kras_anoikis_protection * mod.kras_active), 0.0),
        }
        dies, cause_idx = sample_competing_risks(np.vstack(list(hazards.values())), dt, self.rng)
        died = idx[dies]
        causes = list(hazards)
        for i, c in zip(died, cause_idx):
            self._remove(i, causes[c])
        return died

    # ------------------------------------------------------------------ events
    def _count(self, cause: str, i: int) -> None:
        """Record an event for cell i, in the tissue-wide and the tumour-only ledger."""
        k = self.pop.crypt[i]
        self.counts[cause][k] += 1
        if genotype.dysplastic(self.pop.alleles[i: i + 1])[0]:
            self.counts_tumour[cause][k] += 1

    def _remove(self, i: int, cause: str) -> None:
        pop = self.pop
        k = pop.crypt[i]
        self._count(cause, i)
        pop.alive[i] = False
        self.grid[pop.row[i], pop.col[i]] = -1
        if pop.slot[i] >= 0:
            self.chains[k][pop.slot[i]] = -1

    def _divide(self, i: int) -> None:
        pop = self.pop
        if pop.slot[i] >= 0:
            apc_lost = genotype.tsg_function(pop.alleles[i: i + 1], "APC")[0] == 0
            esc = self.cfg.escape
            p_off = esc.p_off_plane_apc if apc_lost else esc.p_off_plane_wt
            if self.rng.random() < p_off and self._divide_free(i):
                return
            self._divide_on_chain(i)
        elif not self._divide_free(i):
            self._count("blocked", i)                  # no room: mitosis fails
            self._exit_mitosis(i)

    def _divide_on_chain(self, i: int) -> None:
        """Daughter takes the neighbouring chain slot; the column is pushed toward the
        nearer extrusion point and stops at the first gap. Cells pushed off the end are shed."""
        pop, k = self.pop, self.pop.crypt[i]
        crypt, occ = self.tissue.crypts[k], self.chains[k]
        s = pop.slot[i]
        d = crypt.push_direction(s, self.rng)
        target = s + d
        self._count("births", i)
        self._exit_mitosis(i)
        if not 0 <= target < len(occ):          # dividing at the extrusion point
            self._count("shed", i)
            self._mutate(i)
            return

        j = target
        while 0 <= j < len(occ) and occ[j] >= 0:
            j += d
        if not 0 <= j < len(occ):               # no gap: the end cell is extruded
            j -= d
            self._remove(occ[j], "shed")
        lo, hi = sorted((target, j))
        moved = occ[lo: hi + 1].copy()
        occ[lo: hi + 1] = np.roll(moved, d)
        for s_new in range(lo, hi + 1):
            if occ[s_new] >= 0:
                self._place(occ[s_new], k, s_new)

        r, c = crypt.slots[target]
        child = pop.add(r, c, k, target, pop.x[i].copy(), pop.alleles[i].copy(), self.t, parent=i)
        pop.phase[child] = G1
        self._place(child, k, target)
        self._mutate(i)
        self._mutate(child)

    def _divide_free(self, i: int) -> bool:
        """Place the daughter off the chain in the nearest free site; False if none."""
        pop = self.pop
        path = self._find_space(pop.row[i], pop.col[i], self._can_invade(i))
        if path is None:
            return False
        self._shift_along(path)
        k = pop.crypt[i]
        self._count("births", i)
        self._exit_mitosis(i)
        r, c = path[0]
        child = pop.add(r, c, k, -1, pop.x[i].copy(), pop.alleles[i].copy(), self.t, parent=i)
        pop.phase[child] = G1
        self.grid[r, c] = child
        self._mutate(i)
        self._mutate(child)
        return True

    def _can_invade(self, i: int) -> bool:
        return bool(genotype.invasive(self.pop.alleles[i: i + 1])[0])

    def _find_space(self, r0: int, c0: int, invasive: bool) -> list[tuple[int, int]] | None:
        """Shortest 8-connected path from (r0, c0) through free cells to an empty site the
        cell may enter (lumen; also stroma when invasive), within `push_radius` steps.
        Returns the path excluding the start, ending at the empty site."""
        types, grid, pop = self.tissue.types, self.grid, self.pop
        ny, nx = self.tissue.shape
        goal_types = (LUMEN, STROMA) if invasive else (LUMEN,)
        frontier, parent = [(r0, c0)], {(r0, c0): None}
        offsets = [(dr, dc) for dr in (-1, 0, 1) for dc in (-1, 0, 1) if dr or dc]
        for _ in range(self.cfg.escape.push_radius):
            nxt = []
            for r, c in frontier:
                for o in self.rng.permutation(len(offsets)):
                    rr, cc = r + offsets[o][0], (c + offsets[o][1]) % nx
                    if not 0 <= rr < ny or (rr, cc) in parent:
                        continue
                    occupant = grid[rr, cc]
                    if occupant < 0 and types[rr, cc] in goal_types:
                        parent[(rr, cc)] = (r, c)
                        path = [(rr, cc)]
                        while parent[path[-1]] != (r0, c0):
                            path.append(parent[path[-1]])
                        return path[::-1]
                    if occupant >= 0 and pop.slot[occupant] < 0:
                        parent[(rr, cc)] = (r, c)
                        nxt.append((rr, cc))
            frontier = nxt
        return None

    def _shift_along(self, path: list[tuple[int, int]]) -> None:
        """Move each free cell on the path one site toward its empty end."""
        for a in range(len(path) - 1, 0, -1):
            (r_from, c_from), (r_to, c_to) = path[a - 1], path[a]
            i = self.grid[r_from, c_from]
            self.grid[r_to, c_to] = i
            self.pop.row[i], self.pop.col[i] = r_to, c_to
            self.grid[r_from, c_from] = -1

    def _mutate(self, i: int) -> None:
        pop, mp = self.pop, self.cfg.mutation
        mmr = mp.mmr_factor if pop.alleles[i, genotype.GENE_INDEX["MLH1"]].all() else 1.0
        passengers = self.rng.poisson(mp.passenger_rate * mmr
                                      * (1.0 + mp.damage_factor * pop.damage[i]))
        drivers = genotype.mutate(pop.alleles[i], pop.damage[i], mp, self.rng)
        pop.tmb[i] += passengers + len(drivers)
        self._note_lineage(i)
        for gene, allele in drivers:
            self.mutation_log.append(dict(t=self.t, uid=int(pop.uid[i]), clone=int(pop.clone[i]),
                                          crypt=int(pop.crypt[i]), free=bool(pop.slot[i] < 0),
                                          gene=gene, allele=allele))

    def _note_lineage(self, i: int) -> None:
        """Stamp when this lineage first became immune-evasive or invasion-capable."""
        pop, one = self.pop, self.pop.alleles[i: i + 1]
        if np.isinf(pop.escape_time[i]) and (genotype.mhc_class_i(one)[0] == 0
                                             or genotype.pd_l1(one)[0] > 0):
            pop.escape_time[i] = self.t
        if np.isinf(pop.invasive_time[i]) and genotype.invasive(one)[0]:
            pop.invasive_time[i] = self.t

    def _exit_mitosis(self, i: int) -> None:
        pop = self.pop
        pop.phase[i], pop.timer[i], pop.g1_time[i] = G1, 0.0, 0.0
        ic.reset_after_mitosis(pop.x[i: i + 1])

    def _maybe_compact(self) -> None:
        n_alive = int(self.pop.alive[: self.pop.n].sum())
        if self.pop.n < 4096 or self.pop.n < 2 * n_alive:
            return
        remap = self.pop.compact()
        for arr in [self.grid, *self.chains]:
            mask = arr >= 0
            arr[mask] = remap[arr[mask]]
