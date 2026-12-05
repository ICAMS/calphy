"""Golden command-stream tests (Part 2).

Each test drives one calphy method with a RecordingRunner (no LAMMPS binary) and
snapshots the emitted command stream against tests/golden/<name>.txt.

Loops that converge on data (pressure, spring constant) are forced to converge on
the first cycle by loosening the convergence tolerances -- the tolerances are a
Python-side check and never appear in the command stream, so this does not change
the recorded commands, only the number of cycles (the multi-cycle repetition is
exercised with real LAMMPS in Part 6).  The pre-set box/spring values used for the
integration / sweep methods stand in for what run_averaging would have measured.
"""
import os

import pytest

from calphy.solid import Solid
from calphy.liquid import Liquid
from calphy.alchemy import Alchemy

from conftest import assert_golden

# Loosen convergence so the static avg.dat/msd.dat fixtures converge on cycle 1.
LOOSE_TOL = {"tolerance": {"pressure": 1e12, "spring_constant": 1e12}}

# Deterministic stand-ins for values run_averaging would set on the job.
BOX = 18.075
KSPRING = [2.0]


def _set_state(job, box=BOX, k=None):
    job.lx = job.ly = job.lz = box
    if k is not None:
        job.k = k


# --------------------------------------------------------------------------- #
# Solid fe: averaging (three equilibration paths) + integration
# --------------------------------------------------------------------------- #
def test_solid_fe_averaging(make_calc, recorded_job):
    calc = make_calc("B1", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc, fixtures=["avg.dat", "msd.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "solid_fe_averaging")


def test_solid_fe_averaging_finite_p(make_calc, recorded_job):
    calc = make_calc("B2", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc, fixtures=["avg.dat", "msd.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "solid_fe_averaging_finite_p")


def test_solid_fe_averaging_fixlattice(make_calc, recorded_job):
    calc = make_calc("B3", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc, fixtures=["avg.dat", "msd.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "solid_fe_averaging_fixlattice")


def test_solid_fe_integration(make_calc, recorded_job):
    calc = make_calc("B1", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job, k=KSPRING)
    job.run_integration(iteration=1)
    assert_golden(rec.commands, "solid_fe_integration")


# --------------------------------------------------------------------------- #
# Liquid fe: averaging (melt cycle / rattle) + integration
# --------------------------------------------------------------------------- #
def test_liquid_fe_averaging_meltcycle(make_calc, recorded_job):
    calc = make_calc("B4", **LOOSE_TOL)
    # solid-fraction sequence forces the melt loop to iterate 3 times (2 "still
    # solid" then a melted reading that breaks the loop).
    n = calc._natoms
    job, rec = recorded_job(
        Liquid, calc, fixtures=["avg.dat"], solid_fraction_seq=[n, n, 0]
    )
    job.run_averaging()
    assert_golden(rec.commands, "liquid_fe_averaging_meltcycle")


def test_liquid_fe_averaging_rattle(make_calc, recorded_job):
    calc = make_calc("B5", **LOOSE_TOL)
    job, rec = recorded_job(Liquid, calc, fixtures=["avg.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "liquid_fe_averaging_rattle")


def test_liquid_fe_integration(make_calc, recorded_job):
    calc = make_calc("B4", **LOOSE_TOL)
    job, rec = recorded_job(Liquid, calc)
    _set_state(job)
    job.run_integration(iteration=1)
    assert_golden(rec.commands, "liquid_fe_integration")


# --------------------------------------------------------------------------- #
# ts (reversible scaling): forward / backward
# --------------------------------------------------------------------------- #
def test_ts_forward_solid(make_calc, recorded_job):
    calc = make_calc("B6", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job)
    job._reversible_scaling_forward(iteration=1)
    assert_golden(rec.commands, "ts_forward_solid")


def test_ts_backward_solid(make_calc, recorded_job):
    calc = make_calc("B6", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job)
    job._reversible_scaling_backward(iteration=1)
    assert_golden(rec.commands, "ts_backward_solid")


# --------------------------------------------------------------------------- #
# tscale / pscale
# --------------------------------------------------------------------------- #
def test_tscale(make_calc, recorded_job):
    calc = make_calc("B8", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job)
    job.temperature_scaling(iteration=1)
    assert_golden(rec.commands, "tscale")


def test_pscale(make_calc, recorded_job):
    calc = make_calc("B9", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job)
    job.pressure_scaling(iteration=1)
    assert_golden(rec.commands, "pscale")


# --------------------------------------------------------------------------- #
# alchemy
# --------------------------------------------------------------------------- #
def test_alchemy_averaging(make_calc, recorded_job):
    calc = make_calc("B10", **LOOSE_TOL)
    job, rec = recorded_job(Alchemy, calc, fixtures=["avg.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "alchemy_averaging")


def test_alchemy_integration(make_calc, recorded_job):
    calc = make_calc("B10", **LOOSE_TOL)
    job, rec = recorded_job(Alchemy, calc)
    _set_state(job)
    job.run_integration(iteration=1)
    assert_golden(rec.commands, "alchemy_integration")


# --------------------------------------------------------------------------- #
# QTB (fe-qtb): averaging + integration.  Command recording needs no QTB binary.
# --------------------------------------------------------------------------- #
def test_qtb_averaging(make_calc, recorded_job):
    calc = make_calc("B11", **LOOSE_TOL)
    assert calc._qtb is True and calc.mode == "fe"
    job, rec = recorded_job(Solid, calc, fixtures=["avg.dat", "msd.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "qtb_averaging")


def test_qtb_integration(make_calc, recorded_job):
    calc = make_calc("B11", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job, k=KSPRING)
    job.run_integration(iteration=1)
    assert_golden(rec.commands, "qtb_integration")


# --------------------------------------------------------------------------- #
# Overlay potential (hybrid/overlay of two component pair styles)
# --------------------------------------------------------------------------- #
OVERLAY = {
    "pair_mode": "overlay",
    "pair_style": ["eam/alloy", "eam/alloy"],
    "pair_coeff": [
        "* * tests/Cu01.eam.alloy Cu",
        "* * tests/Cu01.eam.alloy Cu",
    ],
}


def test_overlay_potential(make_calc, recorded_job):
    calc = make_calc("B1", **OVERLAY, **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc, fixtures=["avg.dat", "msd.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "overlay_potential")


# --------------------------------------------------------------------------- #
# ts with Monte Carlo swaps (forward integration, two swap types)
# --------------------------------------------------------------------------- #
def test_ts_mc_swaps(make_calc, recorded_job):
    calc = make_calc(
        "B6",
        monte_carlo={
            "n_swaps": 5,
            "n_steps": 100,
            "forward_swap_types": [1, 2],
            "reverse_swap_types": [1, 2],
        },
        **LOOSE_TOL,
    )
    job, rec = recorded_job(Solid, calc)
    _set_state(job)
    job._reversible_scaling_forward(iteration=1)
    assert_golden(rec.commands, "ts_mc_swaps")


# --------------------------------------------------------------------------- #
# Prescan (phase_transition_detection).  Records the diagnostic-ramp command
# stream; the RangeScan analysis (calphy.range_scan) runs against the recorded
# prescan.forward.dat when present and is skipped gracefully in dry-run.
# --------------------------------------------------------------------------- #
def test_prescan(make_calc, recorded_job):
    calc = make_calc("B12")
    job, rec = recorded_job(Solid, calc)
    _set_state(job)
    job.scan_temperature_range()
    assert_golden(rec.commands, "prescan")


# --------------------------------------------------------------------------- #
# fe integration: chained iterations
# --------------------------------------------------------------------------- #
def test_solid_fe_integration_chained(make_calc, recorded_job, tmp_path):
    """Iteration 2 starts from the configuration the previous backward leg
    wrote (conf.fe.backward_1.data) rather than from conf.equilibration.data."""
    calc = make_calc("B1", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    _set_state(job, k=KSPRING)
    open(os.path.join(str(tmp_path), "conf.fe.backward_1.data"), "w").close()
    job.run_integration(iteration=2)
    assert_golden(rec.commands, "solid_fe_integration_chained")


def test_integration_start_configuration_fallback(make_calc, recorded_job, tmp_path):
    """Without the chained file a later iteration falls back to the
    equilibration configuration; iteration 1 never looks for one."""
    calc = make_calc("B1", **LOOSE_TOL)
    job, rec = recorded_job(Solid, calc)
    equil = os.path.join(str(tmp_path), "conf.equilibration.data")
    assert job._integration_start_configuration(1) == equil
    assert job._integration_start_configuration(3) == equil
    chained = os.path.join(str(tmp_path), "conf.fe.backward_2.data")
    open(chained, "w").close()
    assert job._integration_start_configuration(3) == chained
    assert job._integration_start_configuration(2) == equil   # backward_1 missing


def _seeds(commands):
    """(velocity seed, thermostat seed) drawn by one integration iteration."""
    vel = [c for c in commands if c.startswith("velocity all create")]
    therm = [c for c in commands if c.startswith("fix") and " langevin " in c]
    assert vel and therm
    return int(vel[-1].split()[4]), int(therm[-1].split()[7])


@pytest.mark.parametrize("JobClass, scenario, kwargs",
                         [(Solid, "B1", {"k": KSPRING}), (Liquid, "B4", {})])
def test_iterations_draw_fresh_seeds(make_calc, recorded_job, tmp_path, JobClass, scenario, kwargs):
    """Chained iterations reuse positions, so their independence rests on every
    iteration drawing new velocity and thermostat seeds from the job's stream."""
    calc = make_calc(scenario, **LOOSE_TOL)
    job, rec = recorded_job(JobClass, calc)
    _set_state(job, **kwargs)
    seen = []
    for it in (1, 2, 3):
        open(os.path.join(str(tmp_path), "conf.fe.backward_%d.data" % (it - 1)), "w").close()
        job.run_integration(iteration=it)
        seen.append(_seeds(rec.commands))
    vel, therm = zip(*seen)
    assert len(set(vel)) == 3, "velocity seeds repeat across iterations: %s" % (vel,)
    assert len(set(therm)) == 3, "thermostat seeds repeat across iterations: %s" % (therm,)


# --------------------------------------------------------------------------- #
# composition_scaling: the potential is rewritten into an initial and a final
# composition; with pair_mode overlay every component is carried along.
# --------------------------------------------------------------------------- #
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ZRCU = os.path.join(REPO, "examples", "example_10", "ZrCu.data")


def _composition_scaling_job(make_calc, recorded_job, fixtures=(), **overrides):
    from calphy.composition_transformation import CompositionTransformation
    from calphy.routines import set_composition_scaling_potential

    # the transformation reads the real structure, so pin the sentinel afterwards
    calc = make_calc("B13", lattice_sentinel=None, lattice=ZRCU, **LOOSE_TOL, **overrides)
    comp = CompositionTransformation(calc)
    set_composition_scaling_potential(calc, comp)
    calc.element = comp.pair_list_old
    calc.lattice = "structure.data"
    return recorded_job(Alchemy, calc, fixtures=fixtures)


def test_composition_scaling_overlay_averaging(make_calc, recorded_job):
    job, rec = _composition_scaling_job(make_calc, recorded_job, fixtures=["avg.dat"])
    job.run_averaging()
    assert_golden(rec.commands, "composition_scaling_overlay_averaging")


def test_composition_scaling_overlay_integration(make_calc, recorded_job):
    job, rec = _composition_scaling_job(make_calc, recorded_job)
    _set_state(job)
    job.run_integration(iteration=1)
    assert_golden(rec.commands, "composition_scaling_overlay_integration")


def _switching_dumps(commands):
    """(dump, run, undump) triples around the switching runs, in order."""
    out = []
    for i, c in enumerate(commands):
        if c.startswith("dump d1 "):
            out.append((c, commands[i + 1], commands[i + 2]))
    return out


def test_alchemy_switching_dumps(make_calc, recorded_job):
    """n_print_steps > 0 records both switching runs (traj.alchemy.*), and only them."""
    calc = make_calc("B10", n_print_steps=50, **LOOSE_TOL)
    job, rec = recorded_job(Alchemy, calc)
    _set_state(job)
    job.run_integration(iteration=2)
    dumps = _switching_dumps(rec.commands)
    assert [d[0] for d in dumps] == [
        "dump d1 all custom 50 traj.alchemy.%s_2.dat id type mass x y z vx vy vz" % d
        for d in ("forward", "backward")]
    for _, run, undump in dumps:
        assert run == "run %d" % calc._n_switching_steps
        assert undump == "undump d1"


def test_composition_scaling_switching_dumps(make_calc, recorded_job):
    job, rec = _composition_scaling_job(
        make_calc, recorded_job, pair_mode=None, pair_style="eam/fs",
        pair_coeff="* * examples/potentials/ZrCu.eam.fs Zr Cu", n_print_steps=100)
    _set_state(job)
    job.run_integration(iteration=1)
    assert [d[0].split()[5] for d in _switching_dumps(rec.commands)] == [
        "traj.alchemy.forward_1.dat", "traj.alchemy.backward_1.dat"]


def test_alchemy_coupling_switching_dumps(make_calc, recorded_job):
    calc = make_calc("B10", alchemy_coupling=True, pair_mode="overlay",
                     pair_style=["eam/alloy", "zero 5.0"],
                     pair_coeff=["* * eam/alloy tests/Cu01.eam.alloy Cu", "* * zero"],
                     n_print_steps=25, **LOOSE_TOL)
    job, rec = recorded_job(Alchemy, calc)
    _set_state(job)
    job.run_integration(iteration=1)
    dumps = _switching_dumps(rec.commands)
    assert [d[0].split()[5] for d in dumps] == ["traj.alchemy.forward_1.dat", "traj.alchemy.backward_1.dat"]
    for _, run, undump in dumps:
        assert run == "run %d" % calc._n_switching_steps and undump == "undump d1"


def test_alchemy_no_switching_dumps_by_default(make_calc, recorded_job):
    calc = make_calc("B10", **LOOSE_TOL)
    job, rec = recorded_job(Alchemy, calc)
    _set_state(job)
    job.run_integration(iteration=1)
    assert not any(c.startswith(("dump d1", "undump d1")) for c in rec.commands)


def test_composition_scaling_integration(make_calc, recorded_job):
    """Plain (single component) potential: the pre-overlay command stream."""
    job, rec = _composition_scaling_job(
        make_calc, recorded_job,
        pair_mode=None,
        pair_style="eam/fs",
        pair_coeff="* * examples/potentials/ZrCu.eam.fs Zr Cu",
    )
    _set_state(job)
    job.run_integration(iteration=1)
    assert_golden(rec.commands, "composition_scaling_integration")
