import numpy as np
import pytest

from lfdft import LFDFT


def _calc(xyz, tmp_path, **kw):
    return LFDFT(atomsfile=str(xyz), txt=str(tmp_path / "out.txt"), **kw)


def test_c2h4_lagrange_converges(c2h4_xyz, tmp_path):
    calc = _calc(
        c2h4_xyz, tmp_path, grid_spacing=0.4, kinetic_op="lf", max_scf_iter=100
    )
    energy = calc.solve_groundstate_scf()
    assert calc.scf.density_error < 1e-4
    assert len(calc.scf.total_energy) < 100
    # regression guard (eV); loose since SCF starts from random wavefunctions
    assert energy == pytest.approx(-1337.70, abs=1.0)
    assert "Total   energy" in (tmp_path / "out.txt").read_text()


def test_c2h4_fd_short_run(c2h4_xyz, tmp_path):
    calc = _calc(c2h4_xyz, tmp_path, grid_spacing=0.5, kinetic_op="fd", max_scf_iter=3)
    energy = calc.solve_groundstate_scf()
    assert np.isfinite(energy)
    n_el = calc.density.rho.sum() * calc.grid.vol
    assert n_el == pytest.approx(12.0, abs=1e-6)


def test_save_psi(c2h4_xyz, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    calc = _calc(c2h4_xyz, tmp_path, grid_spacing=0.5, max_scf_iter=2, save_psi="True")
    calc.solve_groundstate_scf()
    assert (tmp_path / "psi.npy").exists()
