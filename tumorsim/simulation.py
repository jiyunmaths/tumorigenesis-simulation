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
from .geometry import LUMEN, STROMA, Crypt, make_tissue
from .microenvironment import Microenvironment
from .recorder import Recorder
from .vasculature import Vasculature
from .immune import ImmuneSystem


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
        self.tissue = make_tissue(self.cfg.geometry)
        self.micro = Microenvironment(self.tissue, self.cfg.fields)
        ref = self.cfg.geometry.cap_reference_sites
        self.cap_scale = self.tissue.types.size / ref if ref else 1.0
        self.vasc = Vasculature(self.tissue, self.cfg.angiogenesis, self.rng, self.cap_scale)
        self.immune = ImmuneSystem(self.tissue, self.cfg.immune, self.rng, self.cap_scale)
        self.pop = CellPopulation(ndim=self.tissue.ndim)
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
            for s, slot in enumerate(crypt.slots):
                i = self.pop.add(tuple(int(v) for v in slot), crypt.index, s, x0[s], wt, self.t)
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
        for s in crypt.base_slots:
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
        site = tuple(int(v) for v in self.tissue.crypts[k].slots[s])
        self.pop.move(i, site)
        self.pop.slot[i] = s
        self.chains[k][s] = i
        self.grid[site] = i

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
        at = self.pop.coords(idx)
        free = self.pop.slot[idx] < 0
        contact = np.zeros(len(idx))
        if free.any():
            contact[free] = self._crowding(idx[free])
        return ic.Inputs(wnt=self.micro.wnt[at], egf=self.micro.egf[at],
                         bmp=self.micro.bmp[at], o2=self.micro.o2[at],
                         glucose=self.micro.glucose[at], contact=contact,
                         damage=self.pop.damage[idx], niche=self.micro.niche[at])

    def _crowding(self, cells: np.ndarray) -> np.ndarray:
        """Contact signal for off-layer cells: the occupied fraction of the neighbouring
        sites each cell could grow into (lumen; also stroma when invasive). Walls of
        epithelium and stroma a cell cannot enter do not count as crowding; a cell with
        no enterable neighbour is fully confined (1)."""
        shape = self.tissue.shape
        offsets = np.array(self.tissue.offsets)                      # (K, ndim)
        nb = np.stack(self.pop.coords(cells), axis=1)[:, None, :] + offsets[None]
        inside = (nb[..., 0] >= 0) & (nb[..., 0] < shape[0])
        nb[..., 0] = np.clip(nb[..., 0], 0, shape[0] - 1)
        for a in range(1, len(shape)):                                # periodic axes
            nb[..., a] %= shape[a]
        at = tuple(nb[..., a] for a in range(len(shape)))
        site = self.tissue.types[at]
        invasive = genotype.invasive(self.pop.alleles[cells])[:, None]
        enterable = inside & ((site == LUMEN) | (invasive & (site == STROMA)))
        occupied = enterable & (self.grid[at] >= 0)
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
        self.grid[pop.site(i)] = -1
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
            if isinstance(self.tissue.crypts[pop.crypt[i]], Crypt):
                self._divide_on_chain(i)
            else:
                self._divide_on_sheet(i)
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
        rep = self.cfg.geometry.niche_replacement
        if rep >= 0 and crypt.height[s] <= crypt.niche_height:
            lo, hi = crypt.niche_bounds
            gaps = lo + np.flatnonzero(occ[lo: hi + 1] < 0)
            if len(gaps):
                # a niche cell was lost: the daughter fills the space (replacement by loss)
                d = 1 if gaps[np.argmin(np.abs(gaps - s))] > s else -1
                target = s + d
            elif self.rng.random() >= rep:
                # asymmetric division: the daughter leaves at the niche edge on side d and
                # pushes the wall above; the niche cells, the mother included, stay put
                target = lo - 1 if d < 0 else hi + 1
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

        site = tuple(int(v) for v in crypt.slots[target])
        child = pop.add(site, k, target, pop.x[i].copy(), pop.alleles[i].copy(), self.t, parent=i)
        pop.phase[child] = G1
        self._place(child, k, target)
        self._mutate(i)
        self._mutate(child)

    def _divide_on_sheet(self, i: int) -> None:
        """3D epithelium. The daughter takes a neighbouring sheet slot — up the crypt, or
        sideways with probability `lateral_division` — and pushes cells along a random path
        of rising height until a gap, or until the extrusion ridge between crypts, where the
        cell at the end of the path is shed."""
        pop, k = self.pop, self.pop.crypt[i]
        sheet, occ = self.tissue.crypts[k], self.chains[k]
        h, s = sheet.height, pop.slot[i]
        nb = sheet.neighbours[s]
        up, side = nb[h[nb] > h[s]], nb[h[nb] == h[s]]
        self._count("births", i)
        self._exit_mitosis(i)
        lateral = self.cfg.geometry.lateral_division
        if len(up) and not (len(side) and self.rng.random() < lateral):
            target = int(self.rng.choice(up))
        elif len(side):
            target = int(self.rng.choice(side))
        else:                                       # an isolated slot: the daughter is shed
            self._count("shed", i)
            self._mutate(i)
            return

        path, seen, cur = [target], {int(s), target}, target
        while occ[cur] >= 0:                        # walk until a gap opens
            nbc = sheet.neighbours[cur]
            nxt = [int(j) for j in nbc[h[nbc] > h[cur]] if int(j) not in seen]
            if not nxt and not sheet.extrusion[cur]:
                nxt = [int(j) for j in nbc[h[nbc] == h[cur]] if int(j) not in seen]
            if not nxt:                             # the ridge (or a dead end): shed
                self._remove(occ[cur], "shed")
                break
            cur = int(self.rng.choice(nxt))
            seen.add(cur)
            path.append(cur)
        for a in range(len(path) - 1, 0, -1):       # every cell moves one step along
            moving = occ[path[a - 1]]
            occ[path[a]] = moving
            if moving >= 0:
                self._place(moving, k, path[a])
        occ[target] = -1

        site = tuple(int(v) for v in sheet.slots[target])
        child = pop.add(site, k, target, pop.x[i].copy(), pop.alleles[i].copy(), self.t, parent=i)
        pop.phase[child] = G1
        self._place(child, k, target)
        self._mutate(i)
        self._mutate(child)

    def _divide_free(self, i: int) -> bool:
        """Place the daughter off the chain in the nearest free site; False if none."""
        pop = self.pop
        path = self._find_space(pop.site(i), self._can_invade(i))
        if path is None:
            return False
        self._shift_along(path)
        k = pop.crypt[i]
        self._count("births", i)
        self._exit_mitosis(i)
        site = path[0]
        child = pop.add(site, k, -1, pop.x[i].copy(), pop.alleles[i].copy(), self.t, parent=i)
        pop.phase[child] = G1
        self.grid[site] = child
        self._mutate(i)
        self._mutate(child)
        return True

    def _can_invade(self, i: int) -> bool:
        return bool(genotype.invasive(self.pop.alleles[i: i + 1])[0])

    def _find_space(self, start: tuple, invasive: bool) -> list[tuple] | None:
        """Shortest path from `start` through free cells (8-connected in 2D, 26 in 3D) to an
        empty site the cell may enter (lumen; also stroma when invasive), within
        `push_radius` steps. Returns the path excluding the start, ending at the empty site."""
        types, grid, pop, tissue = self.tissue.types, self.grid, self.pop, self.tissue
        goal_types = (LUMEN, STROMA) if invasive else (LUMEN,)
        offsets = tissue.offsets
        frontier, parent = [start], {start: None}
        for _ in range(self.cfg.escape.push_radius):
            nxt = []
            for site in frontier:
                for o in self.rng.permutation(len(offsets)):
                    nb = tissue.wrap(tuple(a + b for a, b in zip(site, offsets[o])))
                    if nb is None or nb in parent:
                        continue
                    occupant = grid[nb]
                    if occupant < 0 and types[nb] in goal_types:
                        parent[nb] = site
                        path = [nb]
                        while parent[path[-1]] != start:
                            path.append(parent[path[-1]])
                        return path[::-1]
                    if occupant >= 0 and pop.slot[occupant] < 0:
                        parent[nb] = site
                        nxt.append(nb)
            frontier = nxt
        return None

    def _shift_along(self, path: list[tuple]) -> None:
        """Move each free cell on the path one site toward its empty end."""
        for a in range(len(path) - 1, 0, -1):
            src, dst = path[a - 1], path[a]
            i = self.grid[src]
            self.grid[dst] = i
            self.pop.move(i, dst)
            self.grid[src] = -1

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
