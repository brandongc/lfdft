from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture
def c2h4_xyz():
    return ROOT / "example" / "c2h4" / "c2h4.xyz"


@pytest.fixture(autouse=True)
def seed_rng():
    np.random.seed(0)
