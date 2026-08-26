"""Endpoint-level tests using FastAPI's TestClient.

These exercise the HTTP routes (status codes, response shape, download headers)
with the data-assembly layer monkeypatched, so they run offline and fast.
"""
import pytest
from fastapi import HTTPException
from fastapi.testclient import TestClient

import main
from main import app
from models import GeneData, Mutation

client = TestClient(app)


def _fake_gene_data(tmp_path):
    pdb = tmp_path / "AF-P00000-F1-model_v4.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A   1      0.000   0.000   0.000  1.00 95.00\n"
    )
    mut = Mutation(
        mutation="R1H",
        position=1,
        from_aa="R",
        to_aa="H",
        selection_intensity=5.0,
        prevalence=10,
        domain="Test domain",
        impact="missense",
        wt_match=True,
        mapping_status="canonical_match",
    )
    return GeneData(
        gene="TESTG",
        uniprot_id="P00000",
        protein_name="Test protein",
        organism="Homo sapiens",
        taxon_id=9606,
        gene_name="TESTG",
        sequence="RAAAA",
        sequence_length=5,
        mass_da=12345,
        function="Does a thing.",
        keywords=["Kinase"],
        publications=[],
        pdb_path=pdb,
        pdb_file=pdb.name,
        mutations=[mut],
        domains=[{"name": "Test domain", "start": 1, "end": 5, "type": "Domain"}],
        plddt=None,
        structure_stats={"atoms": 1, "residues": 1, "chains": 1, "hetatms": 0},
        aa_composition=[{"aa": "A", "count": 4, "percent": 80.0}],
        uniprot_entry={"primaryAccession": "P00000"},
        data_source="cBioPortal API",
        mapping_summary={"total": 1, "canonical_match": 1, "remapped": 0,
                         "unmapped": 0, "unverifiable": 0, "no_sequence": 0},
        coverage=None,
        built_at="2026-01-01T00:00:00+00:00",
    )


@pytest.fixture
def patched(tmp_path, monkeypatch):
    data = _fake_gene_data(tmp_path)
    monkeypatch.setattr(main, "build_gene_data", lambda gene, force=False: data)
    return data


def test_health():
    r = client.get("/health")
    assert r.status_code == 200
    body = r.json()
    assert body["status"] == "ok"
    assert body["version"] == main.APP_VERSION


def test_index_served():
    r = client.get("/")
    assert r.status_code == 200
    assert "MutationViz 3D" in r.text


def test_visualize_shape(patched):
    r = client.get("/visualize/TESTG")
    assert r.status_code == 200
    body = r.json()
    assert body["gene"] == "TESTG"
    assert body["sequence"] == "RAAAA"          # regression: sequence must be present
    assert len(body["mutations"]) == 1
    assert set(body["downloads"]) >= {
        "structure_pdb", "sequence_fasta", "mutations_csv", "bundle_json",
    }
    assert body["metadata"]["structure_method"].startswith("AlphaFold2")


def test_visualize_not_found(monkeypatch):
    def boom(gene, force=False):
        raise HTTPException(404, "no such gene")
    monkeypatch.setattr(main, "build_gene_data", boom)
    r = client.get("/visualize/NOPE")
    assert r.status_code == 404
    assert r.json()["detail"] == "no such gene"


def test_download_mutations_csv(patched):
    r = client.get("/download/TESTG/mutations.csv")
    assert r.status_code == 200
    assert r.headers["content-type"].startswith("text/csv")
    assert "attachment" in r.headers["content-disposition"]
    assert "TESTG_mutations.csv" in r.headers["content-disposition"]
    first_line = r.text.splitlines()[0]
    assert first_line.startswith("mutation,canonical_position")


def test_download_structure_pdb(patched):
    r = client.get("/download/TESTG/structure.pdb")
    assert r.status_code == 200
    assert r.content.startswith(b"ATOM")
    assert "attachment" in r.headers["content-disposition"]


def test_pockets_route(patched, monkeypatch):
    canned = {"gene": "TESTG", "status": "ok", "significant": False, "clusters": []}
    monkeypatch.setattr(main, "find_mutation_pockets", lambda data, **kw: canned)
    r = client.get("/api/pockets/TESTG?eps=10&iterations=100")
    assert r.status_code == 200
    assert r.json() == canned


def test_serve_structure_missing_is_404():
    r = client.get("/api/structure/does_not_exist.pdb")
    assert r.status_code == 404


def test_serve_structure_rejects_path_traversal():
    # A traversal attempt must not escape the structures cache directory.
    r = client.get("/api/structure/..%2f..%2fmain.py")
    assert r.status_code == 404
