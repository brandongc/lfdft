from pathlib import Path

import pytest

import lfdft
from lfdft.setups import Setup

DATA = Path(lfdft.__file__).parent / "data"
SYMBOLS = sorted(p.name.split("_")[0] for p in DATA.glob("*_pp.dat"))


def test_all_pseudopotentials_found():
    assert len(SYMBOLS) == 29


@pytest.mark.parametrize("symbol", SYMBOLS)
def test_setup_loads(symbol):
    s = Setup(symbol)
    assert s.q > 0
    assert s.radius > 0
    assert s.lmax >= 0
    assert len(s.uVu) == len(s.LM)


def test_s_only_pseudopotential_is_local():
    s = Setup("he")
    assert s.lmax == 0
    assert s.lref == 0
    assert s.LM == []
