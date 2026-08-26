"""Unit tests for isoform / residue-numbering reconciliation."""
from datasources import _anchor_map, remap_mutations
from models import Mutation


def _mut(mutation, position, from_aa, to_aa):
    return Mutation(
        mutation=mutation,
        position=position,
        from_aa=from_aa,
        to_aa=to_aa,
        selection_intensity=1.0,
        prevalence=1,
        domain="Unknown",
        impact="Unknown",
    )


# A canonical sequence and an "isoform" that has a 5-residue N-terminal insertion,
# so isoform position P maps to canonical position P-5 for residues after the indel.
CANON = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
ISO = "AAAAA" + CANON  # 5-residue insertion at the N-terminus


def test_anchor_map_recovers_shifted_position():
    # 'H' at canonical index 17 (1-based position 18) -> iso position 23
    assert CANON[17] == "H"
    mapped = _anchor_map(ISO, 23, CANON, "H")
    assert mapped == 18


def test_anchor_map_returns_none_when_context_absent():
    assert _anchor_map("WWWWWWWWWWWW", 6, CANON, "W") is None


def test_remap_no_sequence_flags_all():
    muts = [_mut("R1H", 1, "R", "H")]
    summary = remap_mutations(muts, None, "P00000")
    assert summary["no_sequence"] == 1
    assert muts[0].mapping_status == "no_sequence"
    assert muts[0].wt_match is None


def test_remap_canonical_match():
    # position 1 is 'M' in CANON
    muts = [_mut("M1K", 1, "M", "K")]
    summary = remap_mutations(muts, CANON, "P00000")
    assert summary["canonical_match"] == 1
    assert muts[0].wt_match is True
    assert muts[0].mapping_status == "canonical_match"


def test_remap_wildtype_mismatch_is_unmapped_without_isoform(monkeypatch):
    # Force no isoforms available so a mismatch cannot be rescued.
    monkeypatch.setattr("datasources.fetch_uniprot_isoforms", lambda acc: [])
    muts = [_mut("Q2H", 2, "Q", "H")]  # CANON[1] == 'K', not 'Q'
    summary = remap_mutations(muts, CANON, "P00000")
    assert summary["unmapped"] == 1
    assert muts[0].wt_match is False
    assert muts[0].mapping_status == "unmapped"


def test_remap_nonstandard_residue_is_unverifiable():
    muts = [_mut("X5*", 5, "X", "*")]
    summary = remap_mutations(muts, CANON, "P00000")
    assert summary["unverifiable"] == 1
    assert muts[0].mapping_status == "unverifiable"


def test_remap_rescues_via_isoform(monkeypatch):
    monkeypatch.setattr(
        "datasources.fetch_uniprot_isoforms", lambda acc: [("P00000-2", ISO)]
    )
    # 'H' lives at iso position 23 -> canonical position 18.
    muts = [_mut("H23Y", 23, "H", "Y")]
    summary = remap_mutations(muts, CANON, "P00000")
    assert summary["remapped"] == 1
    m = muts[0]
    assert m.position == 18
    assert m.original_position == 23
    assert m.wt_match is True
    assert m.mapping_status == "remapped:P00000-2"
