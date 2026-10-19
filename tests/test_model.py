import numpy as np
import pytest
from scipy.integrate import solve_ivp

from tumorsim import genotype
from tumorsim import intracellular as ic
from tumorsim.config import Config, IntracellularParams
from tumorsim.geometry import EPITHELIUM, Tissue
from tumorsim.microenvironment import Microenvironment, neg_laplacian, solve_steady
from tumorsim.simulation import Simulation


# ---------------------------------------------------------------- microenvironment
def test_laplacian_conserves_mass():
    lap = neg_laplacian(5, 7)
    assert np.allclose(lap.sum(axis=1), 0)
    assert np.allclose(lap.sum(axis=0), 0)


def test_field_without_sinks_equals_blood_level():
    lap = neg_laplacian(6, 8)
    exch = np.zeros((6, 8))
    exch[2, 3] = 5.0
    c = solve_steady(lap, np.zeros((6, 8)), exch, 40.0, np.zeros((6, 8)))
    assert np.allclose(c, 40.0)


def test_oxygen_is_highest_at_vessels_and_positive():
    cfg = Config()
    tissue = Tissue(cfg.geometry)
    micro = Microenvironment(tissue, cfg.fields)
    micro.update(tissue.types == EPITHELIUM)
    assert micro.o2.min() > 0
    assert micro.o2.max() <= cfg.fields.o2_blood
    assert np.isclose(micro.wnt[tissue.types == EPITHELIUM].max(), 1.0)


# ---------------------------------------------------------------- intracellular
def _inputs(n, wnt=1.0, egf=1.0, bmp=0.0):
    full = lambda v: np.full(n, float(v))
    return ic.Inputs(wnt=full(wnt), egf=full(egf), bmp=full(bmp), o2=full(20),
                     glucose=full(5), contact=full(0), damage=full(0))


def _e2f_after(hours, inp, mod, x=None):
    p = IntracellularParams()
    x = ic.quiescent_state(1) if x is None else x
    return ic.integrate(x, inp, mod, p, hours)


@pytest.mark.parametrize("wnt,expect_on", [(1.0, True), (0.1, False)])
def test_restriction_point_follows_wnt(wnt, expect_on):
    x = _e2f_after(72, _inputs(1, wnt=wnt), ic.Modifiers.wild_type(1))
    assert (x[0, ic.E2F] > 0.5) == expect_on


def _commit_times_reference(inp, mod, p, x0, t_max):
    """Radau (tight tolerance) time for E2F to cross 0.5, one cell at a time."""
    times = []
    for k in range(len(x0)):
        one = lambda arr: arr[k:k + 1]
        inp_k = ic.Inputs(**{f: one(getattr(inp, f)) for f in inp.__dataclass_fields__})
        mod_k = ic.Modifiers(**{f: one(getattr(mod, f)) for f in mod.__dataclass_fields__})

        def rhs(_, y):
            P, L = ic.production_loss(y[None, :], inp_k, mod_k, p)
            return (P - L * y[None, :])[0]
        crossing = lambda _, y: y[ic.E2F] - 0.5
        crossing.terminal, crossing.direction = True, 1
        sol = solve_ivp(rhs, (0, t_max), x0[k], method="Radau", rtol=1e-8, atol=1e-10,
                        events=crossing)
        times.append(sol.t_events[0][0] if len(sol.t_events[0]) else np.inf)
    return np.array(times)


def _commit_times_scheme(inp, mod, p, x0, t_max):
    """Default integrator, all cells at once; crossing found by linear interpolation."""
    x, t, h = x0.copy(), 0.0, p.dt_ode
    times = np.full(len(x0), np.inf)
    while t < t_max and np.isinf(times).any():
        nxt = ic.integrate(x, inp, mod, p, h)
        new = np.isinf(times) & (nxt[:, ic.E2F] > 0.5)
        frac = (0.5 - x[new, ic.E2F]) / (nxt[new, ic.E2F] - x[new, ic.E2F])
        times[new] = t + h * frac
        x, t = nxt, t + h
    return times


def _crypt_wall_inputs():
    """Real field values at every wall slot from the crypt base up to 200 µm."""
    cfg = Config()
    tissue = Tissue(cfg.geometry)
    micro = Microenvironment(tissue, cfg.fields)
    micro.update(tissue.types == EPITHELIUM)
    crypt = tissue.crypts[0]
    slots = np.arange(crypt.base_lo, crypt.base_lo - 21, -1)
    r, c = crypt.slots[slots, 0], crypt.slots[slots, 1]
    n = len(slots)
    inp = ic.Inputs(wnt=micro.wnt[r, c], egf=micro.egf[r, c], bmp=micro.bmp[r, c],
                    o2=micro.o2[r, c], glucose=micro.glucose[r, c],
                    contact=np.zeros(n), damage=np.zeros(n))
    return inp, ic.Modifiers.wild_type(n), cfg.intracellular


@pytest.mark.parametrize("start", ["quiescent", "post_mitotic"])
def test_default_integrator_matches_reference_along_crypt(start):
    inp, mod, p = _crypt_wall_inputs()
    n, t_max = len(inp.wnt), 120.0
    x0 = ic.quiescent_state(n)
    if start == "post_mitotic":                  # cycled once at the base, then reset
        base = ic.Inputs(**{f: np.full(n, getattr(inp, f)[0]) for f in inp.__dataclass_fields__})
        x0 = ic.integrate(x0, base, mod, p, 17.5)
        ic.reset_after_mitosis(x0)
    ref = _commit_times_reference(inp, mod, p, x0, t_max)
    got = _commit_times_scheme(inp, mod, p, x0, t_max)
    commits = np.isfinite(ref)
    assert commits.sum() >= 8                    # the proliferative zone is covered
    assert np.array_equal(np.isfinite(got), commits)
    np.testing.assert_allclose(got[commits], ref[commits], rtol=0.05)


def test_switch_is_bistable():
    mod = ic.Modifiers.wild_type(1)
    on = _e2f_after(72, _inputs(1, wnt=1.0), mod)
    still_on = _e2f_after(48, _inputs(1, wnt=0.1), mod, x=on)
    assert still_on[0, ic.E2F] > 0.3       # memory once committed


def test_bmp_blocks_proliferation_through_smad4():
    alleles = genotype.wild_type(1)
    inp = _inputs(1, wnt=0.55, bmp=1.0)     # mid-crypt Wnt: BMP is the deciding brake
    wt = _e2f_after(96, inp, genotype.modifiers(alleles))
    alleles[0, genotype.GENE_INDEX["SMAD4"]] = True
    smad4_null = _e2f_after(96, inp, genotype.modifiers(alleles))
    assert wt[0, ic.E2F] < 0.5 < smad4_null[0, ic.E2F]


def test_apc_loss_makes_bcatenin_wnt_independent():
    alleles = genotype.wild_type(1)
    alleles[0, genotype.GENE_INDEX["APC"]] = True
    x = _e2f_after(48, _inputs(1, wnt=0.0, bmp=0.0), genotype.modifiers(alleles))
    assert x[0, ic.BCAT] > 0.95
    assert x[0, ic.E2F] > 0.5


def test_single_apc_hit_is_silent_but_kras_hit_is_dominant():
    alleles = genotype.wild_type(1)
    alleles[0, genotype.GENE_INDEX["APC"], 0] = True
    alleles[0, genotype.GENE_INDEX["KRAS"], 1] = True
    mod = genotype.modifiers(alleles)
    assert mod.apc[0] == 1.0 and mod.kras_active[0] == 1.0
    assert genotype.driver_hits(alleles)[0] == 1


def test_damage_induces_p21_only_with_tp53():
    alleles = genotype.wild_type(2)
    alleles[1, genotype.GENE_INDEX["TP53"]] = True
    inp = _inputs(2)
    inp.damage[:] = 1.0
    x = ic.integrate(ic.quiescent_state(2), inp, genotype.modifiers(alleles),
                     IntracellularParams(), 12)
    assert x[0, ic.P21] > 1.0 and x[1, ic.P21] < 0.05


# ---------------------------------------------------------------- tissue mechanics
def _chain_consistent(sim):
    for k, occ in enumerate(sim.chains):
        for s, i in enumerate(occ):
            if i >= 0:
                assert sim.pop.alive[i] and sim.pop.crypt[i] == k and sim.pop.slot[i] == s
                assert sim.grid[sim.pop.row[i], sim.pop.col[i]] == i


def test_division_pushes_toward_surface_and_sheds():
    sim = Simulation(seed=0)
    crypt, occ = sim.tissue.crypts[0], sim.chains[0]
    before = occ.copy()
    sim._divide(occ[10])                    # left wall: pushes toward slot 0
    assert sim.counts["shed"][0] == 1
    assert not sim.pop.alive[before[0]]
    assert np.array_equal(occ[:9], before[1:10])
    assert sim.pop.parent_uid[occ[9]] == sim.pop.uid[before[10]]
    assert (occ >= 0).all()
    _chain_consistent(sim)


def test_division_fills_nearest_gap_without_shedding():
    sim = Simulation(seed=0)
    occ = sim.chains[1]
    sim._remove(occ[80], "apoptosis")       # right wall gap
    sim._divide(occ[70])                    # pushes toward the end, stops at the gap
    assert sim.counts["shed"][1] == 0
    assert (occ >= 0).all()
    _chain_consistent(sim)


def test_wild_type_tissue_is_homeostatic():
    cfg = Config()
    cfg.mutation.mu = 0.0
    sim = Simulation(cfg, seed=3)
    sim.run(5 * 24)
    a = sim.recorder.arrays()
    n0 = a["cells"][0].sum()
    lost = a["shed"][-1] + a["apoptosis"][-1] + a["necrosis"][-1] + a["anoikis"][-1]
    assert a["cells"][-1].sum() == n0 + a["births"][-1].sum() - lost.sum()
    assert np.all(np.abs(a["cells"][-24:] - a["cells"][0]) <= 5)
    assert a["necrosis"][-1].sum() == 0
    li = sim.recorder.labelling_index()
    assert li[:5].mean() > 0.3 and np.nanmean(li[30:]) < 0.05
    _chain_consistent(sim)


@pytest.mark.parametrize("override", [{"bmp_source_rows": 0}, {"wnt_source_radius": 0}])
def test_disabled_signal_source_gives_zero_field_not_nan(override):
    cfg = Config()
    for k, v in override.items():
        setattr(cfg.geometry, k, v)
    sim = Simulation(cfg, seed=0)
    sim.run(1.0)
    assert np.isfinite(sim.pop.x[sim.pop.live()]).all()
    field = sim.micro.bmp if "bmp_source_rows" in override else sim.micro.wnt
    assert not field.any()


def test_snapshot_lookup_by_time():
    sim = Simulation(seed=0)
    assert sim.recorder.snapshot_at(0.0)["t"] == 0.0
    assert sim.recorder.snapshot_at(24.0) is None


# ---------------------------------------------------------------- CLI summary
def _run_cli(tmp_path, monkeypatch, capsys, *args, yaml_text=None):
    import sys
    from tumorsim.cli import run_homeostasis
    argv = ["run_homeostasis", "--out", str(tmp_path / "out"), *args]
    if yaml_text:
        (tmp_path / "cfg.yaml").write_text(yaml_text)
        argv += ["--config", str(tmp_path / "cfg.yaml")]
    monkeypatch.setattr(sys, "argv", argv)
    run_homeostasis.main()
    return capsys.readouterr().out


def test_time_is_exact_multiple_of_step():
    sim = Simulation(seed=0)
    sim.run(24.0)
    assert sim.t == sim.n_steps * sim.cfg.simulation.dt


def test_summary_with_sparse_recording(tmp_path, monkeypatch, capsys):
    out = _run_cli(tmp_path, monkeypatch, capsys, "--burn-in", "0.05", "--days", "1.1",
                   yaml_text="simulation:\n  record_interval_h: 48\n")
    assert "events/day" in out


def test_summary_for_exactly_one_day(tmp_path, monkeypatch, capsys):
    out = _run_cli(tmp_path, monkeypatch, capsys, "--burn-in", "0.3", "--days", "1")
    assert "events/day" in out and "need at least" not in out


def test_iterative_field_solve_matches_direct_solve():
    cfg = Config()
    tissue = Tissue(cfg.geometry)
    micro = Microenvironment(tissue, cfg.fields)
    occupied = tissue.types == EPITHELIUM
    occupied[tissue.surface_row - 3: tissue.surface_row, :20] = True   # a "polyp"
    sink = np.where(occupied, micro._a(cfg.fields.o2_length_cell_um), micro._a(250.0))
    args = (micro.lap, sink, micro.exchange, cfg.fields.o2_blood, np.zeros(tissue.shape))
    direct = solve_steady(*args)
    iterative = solve_steady(*args, guess=np.zeros(tissue.shape))
    assert np.abs(iterative - direct).max() < 1e-5


def test_numba_kernel_matches_numpy_integrator():
    if ic._kernel is None:
        pytest.skip("numba not installed")
    rng = np.random.default_rng(0)
    n = 64
    inp = ic.Inputs(*(rng.random(n) for _ in range(3)), rng.random(n) * 25,
                    5 * rng.random(n) + 0.1, rng.random(n), rng.random(n) * 0.5)
    alleles = genotype.wild_type(n)
    alleles[:] = rng.random(alleles.shape) < 0.3
    mod = genotype.modifiers(alleles)
    x0 = ic.quiescent_state(n)
    p = IntracellularParams()
    a = ic.integrate(x0, inp, mod, p, 12.0, use_numba=False)
    b = ic.integrate(x0, inp, mod, p, 12.0, use_numba=True)
    np.testing.assert_allclose(b, a, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("use_numba", [False, True])
@pytest.mark.parametrize("layout", ["single_cell", "fortran", "c"])
def test_integrate_never_modifies_its_input(use_numba, layout):
    if use_numba and ic._kernel is None:
        pytest.skip("numba not installed")
    n = {"single_cell": 1, "fortran": 3, "c": 3}[layout]
    x0 = ic.quiescent_state(n)
    if layout == "fortran":
        x0 = np.asfortranarray(x0)
    before = x0.copy()
    inp, mod, p = _inputs(n), ic.Modifiers.wild_type(n), IntracellularParams()
    first = ic.integrate(x0, inp, mod, p, 1.0, use_numba=use_numba)
    kept = first.copy()
    second = ic.integrate(x0, inp, mod, p, 1.0, use_numba=use_numba)
    np.testing.assert_array_equal(x0, before)        # input untouched
    np.testing.assert_array_equal(first, kept)       # earlier result untouched
    np.testing.assert_allclose(second, first, rtol=1e-12)   # same start → same answer


def test_cli_refuses_to_overwrite_an_earlier_run(tmp_path, monkeypatch, capsys):
    import pytest
    out = tmp_path / "out"
    out.mkdir()
    (out / "timeseries.npz").write_bytes(b"earlier run")
    (out / "notes.txt").write_text("not ours")
    with pytest.raises(SystemExit, match="--overwrite"):
        _run_cli(tmp_path, monkeypatch, capsys, "--burn-in", "0.05", "--days", "0.1")
    assert (out / "timeseries.npz").read_bytes() == b"earlier run"
    _run_cli(tmp_path, monkeypatch, capsys, "--burn-in", "0.05", "--days", "0.1", "--overwrite")
    assert (out / "timeseries.npz").read_bytes() != b"earlier run"
    assert (out / "notes.txt").exists()                      # only our own files are replaced


def test_evolution_run_names_include_dimension(monkeypatch):
    """A 3D run must not land in the directory of the same 2D experiment."""
    import sys
    from tumorsim.cli import run_evolution

    seen = {}

    def stop(out, products, overwrite):
        seen["out"] = str(out)
        raise SystemExit(0)

    monkeypatch.setattr(run_evolution, "prepare_output", stop)
    for cfg in ("configs/3d.yaml", None):
        argv = ["run_evolution", "--scenario", "fap", "--seed", "4"]
        monkeypatch.setattr(sys, "argv", argv + (["--config", cfg] if cfg else []))
        try:
            run_evolution.main()
        except SystemExit:
            pass
        seen[cfg] = seen.pop("out")
    assert seen["configs/3d.yaml"] == "outputs/evolution/fap_seed4_3d"
    assert seen[None] == "outputs/evolution/fap_seed4"


def test_run_records_code_state_from_its_start(tmp_path, monkeypatch, capsys):
    """run.json pins the code as the run started: revision, dirty flag and a hash of the
    model sources, plus whether that changed before the run finished."""
    import json
    import sys
    from tumorsim.cli import run_evolution

    out = tmp_path / "run"
    monkeypatch.setattr(sys, "argv", ["run_evolution", "--days", "1", "--seed", "1",
                                      "--snapshot-every", "100", "--out", str(out)])
    run_evolution.main()
    meta = json.loads((out / "run.json").read_text())
    code = meta["code"]
    assert len(code["source_sha256"]) == 64 and code["captured"] < meta["written"]
    assert meta["code_changed_during_run"] is False
    assert code == {**code, "source_sha256": run_evolution.code_state()["source_sha256"]}


def test_wild_type_modifiers_are_independent_arrays():
    mod = ic.Modifiers.wild_type(3)
    mod.tp53[:] = 0.0
    assert mod.apc.tolist() == [1, 1, 1] and mod.smad4.tolist() == [1, 1, 1]
    assert mod.rb1.tolist() == [1, 1, 1]
