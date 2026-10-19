"""Model parameters, grouped by subsystem. Times in hours, lengths in µm."""
from __future__ import annotations

from dataclasses import dataclass, field, fields, is_dataclass

import yaml


@dataclass
class GeometryParams:
    dim: int = 2                 # 2 = longitudinal section, 3 = voxel tissue patch
    dx_um: float = 10.0
    n_crypts: int = 8            # 2D: crypts along the section
    crypt_pitch: int = 12        # sites between neighbouring crypt centres (even)
    lumen_half_width: int = 1    # crypt lumen is 2*hw+1 sites wide
    crypt_depth: int = 40        # rows from the surface row to the base row
    gut_lumen_rows: int = 30       # 300 µm of lumen above the surface for polyps
    submucosa_rows: int = 10     # rows below the crypt base
    vessel_spacing: int = 8      # rows between pericryptal capillaries
    wnt_source_radius: int = 2   # stroma sites within this distance of the base secrete Wnt
    bmp_source_rows: int = 12    # intercrypt stroma rows below the surface that secrete BMP
    # EGF-family ligands come from the lower crypt (deep secretory cells, pericryptal
    # fibroblasts): only stroma more than this many rows below the surface secretes EGF.
    # 0: all stroma (the original rule).
    egf_source_skip_rows: int = 0
    # 2D stem-cell niche: the base plus this many slots up each wall (0: the base only, the
    # original rule; 2 gives the 7 functional stem cells of human colon, Nicholson 2018)
    niche_height: int = 0
    # Probability that a niche division may displace niche neighbours (the original chain
    # push). Otherwise the daughter leaves the niche at its edge and niche cells stay put,
    # so stem cells are replaced far less often than they divide. Negative: the original
    # rule for every division (each division can displace neighbours).
    niche_replacement: float = -1.0
    # 3D only
    grid_crypts: int = 3         # crypts per side of the square patch (3 → 3 × 3)
    lumen_radius: float = 1.5    # crypt lumen = sites closer than this to the crypt axis
    lateral_division: float = 0.25   # chance a wall daughter goes sideways, not up
    # rows between vessel sites along each 3D capillary. Calibrated so the low tail of
    # epithelial O2 matches 2D (minimum 6.9 mmHg, none below the 5 mmHg hypoxia threshold);
    # O2 above 5 mmHg changes no cell behaviour, so the higher 3D mean is immaterial.
    vessel_spacing_3d: int = 4
    # Domain size on which the absolute caps (immune.max_cells, angiogenesis.max_tips) were
    # calibrated: the default 2D section, 81 × 96 sites. Other domains scale the caps by
    # their number of sites, so the 3D patch (13.5× larger) is not starved of immune cells
    # and sprouts. 0 keeps the caps fixed.
    cap_reference_sites: int = 7776


@dataclass
class FieldParams:
    update_interval_h: float = 0.5
    # "auto": scipy in 2D (the reference path, bit-exact with earlier results) and the
    # matrix-free numba solver in 3D; "matrix_free": the numba solver in 2D as well, much
    # faster on large 2D grids (a 2D grid is solved as a 3D grid one site thick)
    solver: str = "auto"
    vessel_exchange: float = 5.0         # Robin coefficient at capillary sites (grid units)
    o2_blood: float = 40.0               # mmHg
    o2_length_cell_um: float = 100.0
    o2_length_stroma_um: float = 250.0
    o2_length_lumen_um: float = 30.0
    glucose_blood: float = 5.0           # mM
    glucose_length_cell_um: float = 300.0
    glucose_length_stroma_um: float = 800.0
    glucose_length_lumen_um: float = 1e6
    wnt_length_um: float = 200.0
    bmp_length_um: float = 80.0
    egf_length_um: float = 100.0
    # short-range stem-cell niche signal from the Wnt-secreting stroma at the crypt base;
    # 0 switches it off (see IntracellularParams.egfr_restraint)
    niche_length_um: float = 0.0


@dataclass
class IntracellularParams:
    # upstream signalling
    k_bcat: float = 0.5          # β-catenin turnover (1/h)
    r_destruction: float = 6.0   # APC destruction-complex strength
    # Largest fraction of APC-driven β-catenin destruction that Wnt can block. 1: full Wnt
    # reaches the APC-null level. Below 1, physiological Wnt leaves β-catenin well short
    # of the APC-null level, as in real crypts.
    wnt_max_inhibition: float = 1.0
    k_erk: float = 1.0
    K_egf: float = 1.0
    # LRIG1-like restraint of EGFR signalling by the niche signal: effective EGF is
    # egf · (1 − egfr_restraint · niche). Stem cells then cycle more slowly than transit
    # cells, and oncogenic KRAS, which bypasses EGFR, escapes it (Powell et al. 2012 Cell;
    # Wong et al. 2012 Nat Cell Biol). 0: off.
    egfr_restraint: float = 0.0
    w_bcat: float = 1.0          # weight of β-catenin in mitogenic drive S
    w_erk: float = 0.1           # weight of ERK in S
    o2_hypoxic: float = 5.0      # mmHg; below this the drive is scaled down linearly
    glucose_low: float = 0.5     # mM
    # Rb–E2F switch (Yao et al. 2008, Rb phosphorylation re-tuned)
    kE: float = 0.4
    kM: float = 1.0
    kCD: float = 0.03
    kCDS: float = 0.45
    kR: float = 0.18
    kRE: float = 180.0
    kb: float = 0.003
    KS: float = 0.5
    kCE: float = 0.35
    dM: float = 0.7
    dE: float = 0.25
    dCD: float = 1.5
    dCE: float = 1.0
    dR: float = 0.06
    dRP: float = 0.06
    dRE: float = 0.03
    kP1: float = 30.0
    kP2: float = 30.0
    kDP: float = 1.8
    KM: float = 0.15
    KE: float = 0.15
    KCD: float = 0.92
    KCE: float = 0.92
    KRP: float = 0.01
    K_I: float = 0.5             # CKI inhibition constant
    # differentiation arm (Wnt-repressed KLF4 → p21)
    k_klf4: float = 0.25
    d_klf4: float = 0.25
    K_klf4_bcat: float = 0.18
    k21_klf4: float = 0.5
    # p53 arm and CKIs
    k53_0: float = 0.05
    k53_dmg: float = 1.0
    k53_arf: float = 0.5
    k53_hypoxia: float = 1.0       # p53 induction at full hypoxia
    K_arf: float = 1.3           # MYC level that triggers ARF (oncogenic stress)
    d53: float = 0.5
    k21_0: float = 0.0
    k21: float = 0.5
    d21: float = 0.5
    k27_0: float = 0.0
    k27_c: float = 0.5
    K_contact: float = 0.8           # occupied-neighbour fraction for half-maximal p27
    n_contact: int = 6               # contact inhibition engages near confluence
    d27: float = 0.25
    k15: float = 0.5
    d15: float = 0.5
    dt_ode: float = 0.0025


@dataclass
class CellCycleParams:
    e2f_commit: float = 0.5
    s_duration: float = 8.0
    g2_duration: float = 4.0
    m_duration: float = 1.0
    duration_cv: float = 0.15
    damage_rate_s: float = 0.01      # damage events per hour in S phase
    repair_rate: float = 0.3         # 1/h
    g2_damage_threshold: float = 0.5
    apoptosis_base: float = 2e-4     # 1/h
    apoptosis_p53_max: float = 0.1   # 1/h
    K_p53_apoptosis: float = 1.5
    necrosis_o2: float = 0.5         # mmHg
    necrosis_glucose: float = 0.1    # mM
    necrosis_rate: float = 0.5       # 1/h
    quiescent_after_h: float = 24.0  # G1 longer than this is reported as G0


@dataclass
class MutationParams:
    scenario: str = "sporadic"       # sporadic | fap (germline APC hit) | lynch (germline MLH1 hit)
    mu: float = 1e-3                 # point-mutation probability per allele per division
    loh_factor: float = 10.0         # loss of the remaining allele: loh_factor·mu per division
    oncogene_factor: float = 0.05    # activating KRAS hits are rarer than inactivating ones
    mmr_factor: float = 100.0        # point-mutation rate multiplier when MLH1 is lost
    damage_factor: float = 10.0      # rate multiplier per unit of unrepaired DNA damage
    # MLH1 at 0.2: with equal rates every simulated carcinoma went through MMR loss,
    # whereas MSI accounts for about 15 % of colorectal cancers
    gene_rates: dict = field(default_factory=lambda: {
        "APC": 1.0, "KRAS": 1.0, "TP53": 1.0, "SMAD4": 1.0, "MLH1": 0.2, "RB1": 0.0,
        "B2M": 1.0, "CD274": 1.0})          # CD274 gain uses oncogene_factor, like KRAS
    passenger_rate: float = 0.05     # passenger mutations per division (× MMR, damage)


@dataclass
class EscapeParams:
    p_off_plane_wt: float = 0.01     # chance a chain division places the daughter out of the layer
    p_off_plane_apc: float = 0.2     # APC loss misorients the spindle
    anoikis_rate: float = 0.5        # 1/h, death of cells detached from the basement membrane
    kras_anoikis_protection: float = 0.99
    push_radius: int = 3             # free cells push neighbours at most this far to make room
    adenoma_cells: int = 30          # milestone: cells growing out of the layer
    carcinoma_cells: int = 10        # milestone: cells invading the stroma
    milestone_persistence_h: float = 48.0  # tumour milestones must hold this long


@dataclass
class AngiogenesisParams:
    enabled: bool = True
    o2_vegf: float = 5.0              # mmHg; cells below this secrete VEGF (HIF active)
    vegf_length_um: float = 150.0     # VEGF diffusion–decay length
    sprout_threshold: float = 0.02    # VEGF at a perfused site to sprout (≈ 50 hypoxic cells nearby)
    sprout_rate: float = 0.02         # 1/h per eligible vessel site
    min_tip_spacing: int = 4          # sites; no new tip this close to another (Dll4–Notch)
    max_tips: int = 40
    tip_speed_um_h: float = 15.0      # endothelial tip-cell migration speed
    chemotaxis: float = 40.0          # bias up the VEGF gradient
    persistence: float = 1.0          # bias to keep the previous direction
    tip_stop_vegf: float = 0.008      # a tip retires when VEGF falls below this
    max_tip_age_h: float = 120.0
    perfusion_delay_h: float = 12.0   # new segment carries blood after this delay


@dataclass
class ImmuneParams:
    enabled: bool = True
    neoantigen_half: float = 50.0     # mutation burden giving half-maximal immunogenicity
    chemokine_length_um: float = 100.0
    chemokine_base: float = 0.2       # secretion by dysplastic cells, plus immunogenicity
    recruit_rate: float = 1.0         # 1/h per perfused vessel site at chemokine = 1
    recruit_threshold: float = 0.005
    max_cells: int = 400
    t_cell_fraction: float = 0.75     # of recruits; the rest are NK cells
    speed_um_h: float = 300.0         # ~5 µm/min
    chemotaxis: float = 60.0
    lifespan_h: float = 72.0
    kill_rate_t: float = 2.0          # 1/h at full immunogenicity, MHC-I and no PD-L1
    kill_rate_nk: float = 1.0         # 1/h for a stressed cell without MHC-I
    pdl1_block: float = 0.8           # fraction of T-cell killing blocked by PD-L1
    exhaustion_per_kill: float = 0.15
    exhaustion_pdl1_rate: float = 0.1  # 1/h next to PD-L1+ tumour cells
    escape_cells: int = 30            # milestone: tumour cells with B2M loss or PD-L1 gain


@dataclass
class SimulationParams:
    dt: float = 0.1
    seed: int = 1
    record_interval_h: float = 1.0
    snapshot_interval_h: float = 24.0


@dataclass
class Config:
    geometry: GeometryParams = field(default_factory=GeometryParams)
    fields: FieldParams = field(default_factory=FieldParams)
    intracellular: IntracellularParams = field(default_factory=IntracellularParams)
    cell_cycle: CellCycleParams = field(default_factory=CellCycleParams)
    mutation: MutationParams = field(default_factory=MutationParams)
    escape: EscapeParams = field(default_factory=EscapeParams)
    angiogenesis: AngiogenesisParams = field(default_factory=AngiogenesisParams)
    immune: ImmuneParams = field(default_factory=ImmuneParams)
    simulation: SimulationParams = field(default_factory=SimulationParams)

    @classmethod
    def from_yaml(cls, path: str) -> "Config":
        with open(path) as fh:
            overrides = yaml.safe_load(fh) or {}
        cfg = cls()
        _apply(cfg, overrides)
        return cfg


def as_dict(obj) -> dict:
    """The fully resolved configuration, for recording alongside results."""
    out = {}
    for f in fields(obj):
        v = getattr(obj, f.name)
        out[f.name] = as_dict(v) if is_dataclass(v) else (dict(v) if isinstance(v, dict) else v)
    return out


def _apply(obj, overrides: dict) -> None:
    names = {f.name for f in fields(obj)}
    for key, value in overrides.items():
        if key not in names:
            raise KeyError(f"unknown parameter '{key}' in {type(obj).__name__}")
        current = getattr(obj, key)
        if is_dataclass(current):
            _apply(current, value)
        elif isinstance(current, dict):
            unknown = set(value) - set(current)
            if unknown:
                raise KeyError(f"unknown entries {sorted(unknown)} in {key}")
            current.update({k: type(current[k])(v) for k, v in value.items()})
        else:
            setattr(obj, key, type(current)(value))
