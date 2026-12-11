import io

import pytest

from lfdft.io import parse_input_file, parse_options, separator_string


def test_parse_input_file():
    text = "# comment\n\nmax_scf_iter = 10\nGrid_Spacing=0.3\nnot a setting\n"
    assert parse_input_file(io.StringIO(text)) == {
        "max_scf_iter": "10",
        "grid_spacing": "0.3",
    }


def test_duplicate_key_raises():
    with pytest.raises(ValueError, match="Duplicate"):
        parse_input_file(io.StringIO("a = 1\na = 2\n"))


def test_parse_options_types_and_defaults():
    p = parse_options({"max_scf_iter": "10", "grid_spacing": "0.3", "bogus": "x"})
    assert p["max_scf_iter"] == 10
    assert p["grid_spacing"] == pytest.approx(0.3)
    assert p["kinetic_op"] == "fd"
    assert "bogus" not in p


@pytest.mark.parametrize(
    ("value", "expected"),
    [("True", True), ("true", True), ("1", True), ("False", False), ("no", False)],
)
def test_parse_options_bool(value, expected):
    assert parse_options({"save_psi": value})["save_psi"] is expected


def test_parse_options_bad_bool():
    with pytest.raises(ValueError):
        parse_options({"save_psi": "maybe"})


@pytest.mark.parametrize("txt", [None, "Atoms", "Pseudopotentials"])
def test_separator_string_width(txt):
    s = separator_string(txt)
    assert len(s) == 81
    assert s.endswith("\n")
