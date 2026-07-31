"""Shared pytest fixtures/helpers.

These tests exercise the pure analysis + parsing logic offline (no network),
plus one integration test of the pocket detector on a synthetic structure.
"""
from pathlib import Path

import pytest


def _atom_line(serial, resi, x, y, z, bfac, chain="A", atom="CA", res="ALA"):
    """Format one PDB ATOM record with fields in the exact fixed columns the
    parsers rely on (atom name 13-16, resSeq 23-26, x/y/z 31-54, bfactor 61-66).
    """
    return (
        "ATOM  "
        + f"{serial:>5}"
        + " "
        + f"{atom:<4}"
        + f"{res:>3}"
        + " "
        + f"{chain:1}"
        + f"{resi:>4}"
        + "    "
        + f"{x:>8.3f}{y:>8.3f}{z:>8.3f}"
        + f"{1.00:>6.2f}{bfac:>6.2f}"
        + "\n"
    )


@pytest.fixture
def make_pdb(tmp_path):
    """Return a factory that writes a PDB from a list of
    (resi, x, y, z, plddt) tuples and returns the file path."""
    def _make(residues, name="model.pdb"):
        path = Path(tmp_path) / name
        lines = [
            _atom_line(i + 1, resi, x, y, z, plddt)
            for i, (resi, x, y, z, plddt) in enumerate(residues)
        ]
        path.write_text("".join(lines))
        return path
    return _make
