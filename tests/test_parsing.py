"""Unit tests for UniProt / structure parsing and composition helpers."""
from main import (
    amino_acid_composition,
    extract_plddt_scores,
    map_domain,
    parse_structure_stats,
    parse_uniprot_entry,
)

SAMPLE_ENTRY = {
    "proteinDescription": {"recommendedName": {"fullName": {"value": "Test protein"}}},
    "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
    "genes": [{"geneName": {"value": "TESTG"}}],
    "sequence": {"value": "MKTAYIAK", "length": 8, "molWeight": 12345},
    "comments": [
        {"commentType": "FUNCTION", "texts": [{"value": "Does a thing."}]},
        {"commentType": "SUBUNIT", "texts": [{"value": "ignored"}]},
    ],
    "keywords": [{"name": "Kinase"}, {"name": "ATP-binding"}],
    "references": [
        {
            "citation": {
                "title": "A paper",
                "authors": ["Doe J.", "Roe R."],
                "journal": "Journal",
                "publicationDate": "2020",
                "citationCrossReferences": [{"database": "PubMed", "id": "999"}],
            }
        },
        {"citation": {"title": "No PMID paper", "authors": ["Solo X."]}},
    ],
    "features": [
        {"type": "Domain", "description": "Kinase domain",
         "location": {"start": {"value": 2}, "end": {"value": 6}}},
    ],
}


def test_parse_uniprot_entry_core_fields():
    p = parse_uniprot_entry(SAMPLE_ENTRY)
    assert p["protein_name"] == "Test protein"
    assert p["gene_name"] == "TESTG"
    assert p["taxon_id"] == 9606
    assert p["mass_da"] == 12345
    assert p["function"] == "Does a thing."
    assert p["keywords"] == ["Kinase", "ATP-binding"]
    assert len(p["domains"]) == 1


def test_parse_uniprot_entry_publications_pmid():
    pubs = parse_uniprot_entry(SAMPLE_ENTRY)["publications"]
    assert len(pubs) == 2
    assert pubs[0]["pmid"] == "999"
    assert pubs[1]["pmid"] is None


def test_parse_uniprot_entry_none_is_safe():
    p = parse_uniprot_entry(None)
    assert p["publications"] == []
    assert p["domains"] == []
    assert p["mass_da"] is None


def test_map_domain():
    domains = [{"name": "Kinase domain", "start": 2, "end": 6, "type": "Domain"}]
    assert map_domain(4, domains) == "Kinase domain"
    assert map_domain(7, domains) == "Unannotated region"


def test_amino_acid_composition_percentages_sum_to_100():
    comp = amino_acid_composition("AAAC")
    assert comp[0] == {"aa": "A", "count": 3, "percent": 75.0}
    assert round(sum(c["percent"] for c in comp), 1) == 100.0


def test_amino_acid_composition_empty():
    assert amino_acid_composition(None) == []
    assert amino_acid_composition("") == []


def test_extract_plddt_and_structure_stats(make_pdb):
    residues = [
        (1, 0.0, 0.0, 0.0, 95.0),  # very_high
        (2, 1.0, 0.0, 0.0, 80.0),  # confident
        (3, 2.0, 0.0, 0.0, 60.0),  # low
        (4, 3.0, 0.0, 0.0, 30.0),  # very_low
    ]
    pdb = make_pdb(residues)
    pl = extract_plddt_scores(pdb)
    assert pl["residues"] == 4
    assert pl["confidence_bins"] == {
        "very_high": 1, "confident": 1, "low": 1, "very_low": 1,
    }
    st = parse_structure_stats(pdb)
    assert st["atoms"] == 4
    assert st["residues"] == 4
    assert st["chains"] == 1
