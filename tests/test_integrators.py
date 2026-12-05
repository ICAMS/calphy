import pytest
from calphy.integrators import *

def test_ideal_gas():
	a = get_ideal_gas_fe(1000, 0.07, 1000, [26], [1])
	assert np.abs(a+0.8900504315410337) < 1E-5

def test_uf():
	a = get_uhlenbeck_ford_fe(1000, 0.07, 50, 2)
	assert np.abs(a-5.37158083028874) < 1E-5


def test_integrate_rs_reports_the_worst_iteration(tmp_path):
    # Two sweeps of a constant potential energy U; the second has a backward
    # offset of 0.01 eV/atom, so max |wf - wb| / (2 lambda) = 0.005 at lambda
    # = 0.5.  The dissipation flag must see the bad sweep, not the clean one.
    import numpy as np

    lam = np.linspace(1.0, 0.5, 101)
    U = -3.0
    for i, offset in [(1, 0.0), (2, 0.01)]:
        fwd = np.column_stack((lam * U, 0 * lam, 1000 + 0 * lam, lam))
        bwd = np.column_stack((lam * (U + offset), 0 * lam, 1000 + 0 * lam, lam))[::-1]
        np.savetxt(tmp_path / ("ts.forward_%d.dat" % i), fwd)
        np.savetxt(tmp_path / ("ts.backward_%d.dat" % i), bwd)

    _, ediss = integrate_rs(str(tmp_path), -3.5, 400.0, 100, p=0, nsims=2,
                            scale_energy=True)
    assert ediss == pytest.approx(0.005)


def _einstein_calc(temp, counts, masses):
    from types import SimpleNamespace
    elements = ["X%d" % i for i in range(len(counts))]
    return SimpleNamespace(
        _temperature=temp,
        element=elements,
        _element_dict={e: {"count": c, "mass": m} for e, c, m in zip(elements, counts, masses)},
    )


def test_einstein_cm_correction_uses_wigner_seitz_volume():
    # One species, one atom per primitive cell: the centre-of-mass term is
    # Polson et al. (2000) Eq. 15, (kT/N) ln[(N/V) (2 pi kT / (N k))^(3/2)],
    # with the volume of one Wigner-Seitz cell, V/N, and not the total V.
    kb_eV, kb_J = 8.617333262e-5, 1.380649e-23
    T, N, vol, k = 1000.0, 500, 500 * 16.6, 2.0
    calc = _einstein_calc(T, [N], [26.98])
    _, fcm = get_einstein_crystal_fe(calc, vol, [k], return_contributions=True)
    k_si = k * 1.602176634e-19 / 1e-20
    polson = (kb_eV * T / N) * np.log(
        (N / (vol * 1e-30)) * (2 * np.pi * kb_J * T / (N * k_si)) ** 1.5
    )
    assert fcm == pytest.approx(polson, rel=1e-6)
    # the total-volume form (calphy 1.3.11 to 1.8.5) is lower by kT ln(N)/N
    _, fcm_total = get_einstein_crystal_fe(
        calc, vol, [k], return_contributions=True, atoms_per_cell=N
    )
    assert fcm - fcm_total == pytest.approx(kb_eV * T * np.log(N) / N, rel=1e-6)


def test_einstein_cm_correction_atoms_per_cell():
    kb_eV = 8.617333262e-5
    T, N = 900.0, 512
    calc = _einstein_calc(T, [N], [24.305])
    f1 = get_einstein_crystal_fe(calc, N * 23.0, [1.5])
    f2 = get_einstein_crystal_fe(calc, N * 23.0, [1.5], atoms_per_cell=2)
    # fewer Wigner-Seitz cells, larger cell volume: lower by kT ln(2)/N
    assert f1 - f2 == pytest.approx(kb_eV * T * np.log(2) / N, rel=1e-6)
    with pytest.raises(ValueError):
        get_einstein_crystal_fe(calc, N * 23.0, [1.5], atoms_per_cell=3)


def test_atoms_per_primitive_cell_from_lattice():
    from types import SimpleNamespace
    from calphy.input import Calculation
    get = Calculation.get_atoms_per_primitive_cell
    for lattice, expected in [("fcc", 1), ("bcc", 1), ("hcp", 2), ("diamond", 2),
                              ("a15", 8), ("conf.data", 1), ("", 1)]:
        calc = SimpleNamespace(atoms_per_primitive_cell=None, lattice=lattice)
        assert get(calc) == expected, lattice
    calc = SimpleNamespace(atoms_per_primitive_cell=4, lattice="conf.data")
    assert get(calc) == 4
