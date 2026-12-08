"""mdcif.remd core: MBAR reweighting on synthetic runs with exact answers."""

import numpy as np
import pytest

pytest.importorskip("pymbar")

from mdcif import remd  # noqa: E402
from mdcif.remd import generic, prompt  # noqa: E402
from mdcif.remd.run import KB, EnergyTable, FrameTable, RemdRun, Section, ThermoState  # noqa: E402

KJ = KB["kJ/mol"]


def oscillator_trem(temps=(300.0, 330.0, 363.0, 400.0), n=2000, k=1.0, seed=1):
    """1-D harmonic oscillator U = k x^2 / 2 (kJ/mol) sampled exactly at each temperature."""
    rng = np.random.default_rng(seed)
    x, state = [], []
    for i, t in enumerate(temps):
        x.append(rng.normal(0.0, np.sqrt(KJ * t / k), n))
        state.append(np.full(n, i))
    x, state = np.concatenate(x), np.concatenate(state)
    run = generic.from_arrays(kind="T-REMD", state=state, temperatures=temps,
                              potential=0.5 * k * x ** 2, energy_unit="kJ/mol",
                              file=np.zeros(len(x), dtype=int), frame=np.arange(len(x)),
                              step=np.tile(np.arange(n), len(temps)))
    return run, x


def weighted_mean_and_error(w, a):
    w = w / w.sum()
    m = float(np.dot(w, a))
    ess = 1.0 / float(np.dot(w, w))
    return m, float(np.sqrt(np.dot(w, (a - m) ** 2) / ess))


def test_trem_unsampled_temperature_matches_analytic():
    run, x = oscillator_trem()
    rw = remd.reweight(run, temperature=315.0, verbose=False)
    x_frames = x[rw.frames.energy]
    m, err = weighted_mean_and_error(rw.weights, x_frames ** 2)
    exact = KJ * 315.0
    assert abs(m - exact) < 3 * err + 1e-12
    assert rw.target["temperature_K"] == 315.0 and rw.target["state"] is None
    assert np.isclose(rw.weights.sum(), 1.0)
    assert not [f for f in rw.findings if f.severity == "error"]


def test_trem_sampled_target_gives_its_own_state_weight():
    run, _ = oscillator_trem()
    rw = remd.reweight(run, temperature=300.0, verbose=False)
    assert rw.target["state"] == 1
    # the reweighted fraction of weight carried by each state is positive, decreasing with T
    by_state = np.bincount(rw.frames.state, weights=rw.weights)
    assert np.all(np.diff(by_state) < 0)


def test_verbose_shows_pymbar_log():
    run, _ = oscillator_trem(n=300)
    rw, text = remd.core.capture(remd.reweight, run, temperature=310.0)
    assert "pymbar |" in text and "N_k" in text
    assert "Target: 310 K" in text
    assert text.strip().splitlines()[-1] in rw.log


def test_hrem_free_energy_two_springs():
    rng = np.random.default_rng(3)
    kappa = np.array([1.0, 2.0, 4.0])          # reduced spring constants (kT units)
    xs = [rng.normal(0, 1 / np.sqrt(kk), 4000) for kk in kappa]
    x = np.concatenate(xs)
    state = np.repeat(np.arange(3), 4000)
    reduced = 0.5 * kappa[None, :] * x[:, None] ** 2
    run = generic.from_arrays(kind="H-REMD", state=state, reduced=reduced, energy_unit="kT",
                              file=np.zeros(len(x), dtype=int), frame=np.arange(len(x)))
    rw = remd.reweight(run, target_state=3, verbose=False)
    sec = rw.sections[0]
    exact = 0.5 * np.log(kappa / kappa[0])
    assert np.all(np.abs(np.array(sec.f_k) - exact) < 3 * np.array(sec.df_k) + 1e-9)
    m, err = weighted_mean_and_error(rw.weights, x[rw.frames.energy] ** 2)
    assert abs(m - 1 / kappa[2]) < 3 * err


def fake_meld(ramp_end=0, n=1500, seed=5):
    """Two constant-alpha sections; state (T, kappa); alpha 0 = (300 K, kappa 1) in both."""
    rng = np.random.default_rng(seed)
    secs = [((0.0, 300.0, 1.0), (0.5, 400.0, 0.5), (1.0, 500.0, 0.2)),
            ((0.0, 300.0, 1.0), (0.4, 380.0, 0.6), (1.0, 500.0, 0.2))]
    states, cols = [], []
    for s, ladder in enumerate(secs):
        for a, t, kap in ladder:
            states.append(ThermoState(len(states), t, alpha=a, section=s))
            cols.append((t, kap))
    K = len(states)
    x, st, sec, step = [], [], [], []
    for s, ladder in enumerate(secs):
        for j, (_a, t, kap) in enumerate(ladder):
            k = 3 * s + j
            x.append(rng.normal(0, np.sqrt(KJ * t / kap), n))
            st.append(np.full(n, k))
            sec.append(np.full(n, s))
            step.append(np.arange(n) + s * n)
    x, st, sec, step = map(np.concatenate, (x, st, sec, step))
    reduced = np.full((len(x), K), np.nan)
    for k, (t, kap) in enumerate(cols):
        mine = sec == states[k].section
        reduced[mine, k] = 0.5 * kap * x[mine] ** 2 / (KJ * t)
    table = EnergyTable.build(st, section=sec, step=step, walker=st % 3, reduced=reduced)
    frames = FrameTable.build(np.zeros(len(x), dtype=int), np.arange(len(x)),
                              np.arange(len(x)), table)
    sections = [Section(0, 0, n, [0, 1, 2]), Section(1, n, 2 * n, [3, 4, 5])]
    run = RemdRun(kind="MELD", engine="test", states=states, energies=table, frames=frames,
                  energy_unit="kT", kB=None, energy_source="synthetic", sections=sections,
                  ramp_end=ramp_end)
    return run, x


def test_meld_sections_combined_estimate_the_shared_target():
    run, x = fake_meld()
    rw = remd.reweight(run, burn_in=0, verbose=False)
    assert [s.index for s in rw.sections] == [0, 1]           # default: the last 2
    assert np.isclose(sum(s.coefficient for s in rw.sections), 1.0)
    m, err = weighted_mean_and_error(rw.weights, x[rw.frames.energy] ** 2)
    assert abs(m - KJ * 300.0) < 3 * err
    assert not [f for f in rw.findings if f.code == "RW039"]
    assert rw.target["alpha"] == 0.0 and rw.target["temperature_K"] == 300.0


def test_meld_ramp_steps_are_never_used():
    run, _ = fake_meld(ramp_end=600)
    rw = remd.reweight(run, burn_in=0, assume_yes=True, verbose=False)
    s0 = rw.sections[0]
    assert s0.first_step == 600 and s0.ramp_dropped == 600
    assert rw.frames.step.min() >= 600


def test_meld_ramp_question_asked(monkeypatch):
    run, _ = fake_meld(ramp_end=600)
    answers = iter(["p", "2"])            # pick other sections, then section 2 only
    monkeypatch.setattr("builtins.input", lambda q="": next(answers))
    rw = remd.reweight(run, burn_in=0, prompt_mode=True, verbose=False)
    assert [s.index for s in rw.sections] == [1]


def test_meld_section_entirely_in_ramp_is_skipped_with_yes():
    run, _ = fake_meld(ramp_end=1600)
    rw = remd.reweight(run, burn_in=0, assume_yes=True, verbose=False)
    assert [s.index for s in rw.sections] == [1]
    assert rw.sections[0].first_step == 1600


def test_temperature_is_asked(monkeypatch):
    run, _ = oscillator_trem(n=300)
    monkeypatch.setattr("builtins.input", lambda q="": "315")
    rw = remd.reweight(run, prompt_mode=True, verbose=False)
    assert rw.target["temperature_K"] == 315.0


def test_no_terminal_no_flag_raises():
    run, _ = oscillator_trem(n=300)
    with pytest.raises(prompt.PromptError, match="--temperature"):
        remd.reweight(run, prompt_mode=False, verbose=False)
    with pytest.raises(prompt.PromptError, match="--temperature"):   # --yes does not choose it
        remd.reweight(run, assume_yes=True, verbose=False)


def test_outside_ladder_needs_confirmation(monkeypatch):
    run, _ = oscillator_trem(n=300)
    monkeypatch.setattr("builtins.input", lambda q="": "n")
    with pytest.raises(remd.ReweightError, match="RW009"):
        remd.reweight(run, temperature=250.0, prompt_mode=True, verbose=False)
    rw = remd.reweight(run, temperature=250.0, assume_yes=True, verbose=False)
    assert any(f.code == "RW009" for f in rw.findings)


def test_identical_states_are_merged():
    rng = np.random.default_rng(0)
    x = rng.normal(0, 1, 3000)
    state = np.repeat([0, 1, 2], 1000)
    reduced = np.column_stack([0.5 * x ** 2, 0.5 * x ** 2, 0.25 * x ** 2])
    run = generic.from_arrays(kind="H-REMD", state=state, reduced=reduced, energy_unit="kT",
                              file=np.zeros(3000, dtype=int), frame=np.arange(3000))
    rw = remd.reweight(run, target_state=1, verbose=False)
    assert rw.sections[0].groups == [[0, 1], [2]]


def test_save_load_round_trip(tmp_path):
    run, _ = oscillator_trem(n=300)
    rw = remd.reweight(run, temperature=320.0, verbose=False)
    path = rw.save(tmp_path / "w.npz")
    back = remd.load(path)
    assert np.array_equal(back.weights, rw.weights)
    assert np.array_equal(back.frames.energy, rw.frames.energy)
    assert back.target == rw.target and back.kind == "T-REMD"
    assert back.sections[0].f_k == rw.sections[0].f_k
    assert back.sections[0].overlap.shape == (4, 4)


def test_table_input(tmp_path):
    run, x = oscillator_trem(n=200)
    e = run.energies
    path = tmp_path / "energies.csv"
    with open(path, "w") as fh:
        fh.write("file,frame,state,energy,step\n")
        for i in range(len(e)):
            fh.write(f"{1 + e.state[i]},{i % 200},{e.state[i] + 1},{float(e.potential[i])!r},"
                     f"{e.step[i]}\n")
    trajs = [f"rep{i}.dcd" for i in range(4)]
    run2 = remd.open_run(energies=path, temperatures=(300.0, 330.0, 363.0, 400.0),
                         trajectories=trajs, energy_unit="kJ/mol")
    assert run2.kind == "T-REMD" and len(run2.frames) == len(e)
    assert np.array_equal(run2.frames.file, e.state)
    a = remd.reweight(run, temperature=320.0, verbose=False)
    b = remd.reweight(run2, temperature=320.0, verbose=False)
    assert np.allclose(np.sort(a.weights), np.sort(b.weights))


def test_table_energies_need_a_unit(tmp_path):
    """Energies from a table or arrays need their unit stated: no kJ/mol default (kcal/mol
    energies read as kJ/mol would give wrong weights without any error); reduced energies
    (u_K columns, kT) need none."""
    run, _ = oscillator_trem(n=50)
    e = run.energies
    path = tmp_path / "energies.csv"
    with open(path, "w") as fh:
        fh.write("file,frame,state,energy\n")
        for i in range(len(e)):
            fh.write(f"1,{i},{e.state[i] + 1},{float(e.potential[i])!r}\n")
    temps = (300.0, 330.0, 363.0, 400.0)
    with pytest.raises(prompt.PromptError, match="--energy-unit"):
        remd.open_run(energies=path, temperatures=temps, trajectories=["r.dcd"])
    with pytest.raises(prompt.PromptError, match="energy_unit="):
        remd.reweight(None, energies=path, temperatures=temps, trajectories=["r.dcd"],
                      temperature=300.0, verbose=False)
    with pytest.raises(prompt.PromptError):
        generic.from_arrays(kind="T-REMD", state=e.state, temperatures=temps,
                            potential=e.potential)
    kj = remd.open_run(energies=path, temperatures=temps, trajectories=["r.dcd"],
                       energy_unit="kJ/mol")
    kcal = remd.open_run(energies=path, temperatures=temps, trajectories=["r.dcd"],
                         energy_unit="kcal/mol")
    assert kj.energy_unit == "kJ/mol" and kcal.energy_unit == "kcal/mol"
    assert np.isclose(kj.kB / kcal.kB, 4.184)
    reduced = tmp_path / "reduced.csv"
    with open(reduced, "w") as fh:
        fh.write("frame,state,u_1,u_2\n0,1,0.5,1.0\n1,2,0.25,0.5\n")
    r = remd.open_run(energies=reduced, trajectories=["r.dcd"])
    assert r.kind == "H-REMD" and r.energy_unit == "kT"
