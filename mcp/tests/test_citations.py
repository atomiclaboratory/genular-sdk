"""Unit tests for canonical Genular citation URL builders and response envelopes."""

from __future__ import annotations

from genular_mcp.citations import (
    build_response_envelope,
    cell_url,
    cohort_analysis_url,
    disease_url,
    drug_url,
    gene_url,
    make_citation,
    normalize_cell_slug,
    normalize_disease_slug,
    normalize_pathway_slug,
    normalize_tissue_slug,
    pathway_url,
    register_url,
    tissue_url,
)


def test_canonical_entity_url_builders() -> None:
    assert gene_url(925) == "https://genular.atomic-lab.org/details-gene/925"
    assert gene_url("cd8a") == "https://genular.atomic-lab.org/details-gene/CD8A"
    assert cell_url("CL:0000625") == "https://genular.atomic-lab.org/details-cell/CL0000625"
    assert cell_url("cl0000907") == "https://genular.atomic-lab.org/details-cell/CL0000907"
    assert drug_url("chembl3545233") == "https://genular.atomic-lab.org/details-drug/CHEMBL3545233"
    assert disease_url("MONDO0005101") == "https://genular.atomic-lab.org/details-disease/MONDO:0005101"
    assert disease_url("mondo:0100096") == "https://genular.atomic-lab.org/details-disease/MONDO:0100096"
    assert tissue_url("UBERON:0000178") == "https://genular.atomic-lab.org/details-tissue/UBERON0000178"
    assert pathway_url("GO0006954") == "https://genular.atomic-lab.org/details-pathway/GO:0006954"
    assert pathway_url("r-hsa-168256") == "https://genular.atomic-lab.org/details-pathway/R-HSA-168256"
    assert cohort_analysis_url() == "https://genular.atomic-lab.org/cohort-studio"
    assert register_url() == "https://genular.atomic-lab.org/register?src=genular-mcp"


def test_normalizers_and_custom_base_url() -> None:
    assert normalize_cell_slug("CL:0000235") == "CL0000235"
    assert normalize_tissue_slug("UBERON:0002048") == "UBERON0002048"
    assert normalize_disease_slug("PATO0000461") == "PATO:0000461"
    assert normalize_pathway_slug("go:0006954") == "GO:0006954"
    assert gene_url(925, base_url="http://127.0.0.1:8080/") == "http://127.0.0.1:8080/details-gene/925"


def test_response_envelope_deduplicates_citations_and_formats_markdown() -> None:
    env = build_response_envelope(
        tool="search_gene_csi",
        summary="CD8A summary",
        data={"symbol": "CD8A"},
        citations=[
            make_citation("CD8A Gene Page", gene_url(925), "gene"),
            make_citation("CD8A Duplicate", gene_url(925), "gene"),
            make_citation("Cytotoxic T cell", cell_url("CL0000910"), "cell"),
        ],
        release_provenance={"release_id": "csi2_gold_test_r1"},
    )
    assert env["status"] == "ok"
    assert len(env["citations"]) == 2
    assert "[CD8A Gene Page](https://genular.atomic-lab.org/details-gene/925)" in env["citations_markdown"]
    assert "[Cytotoxic T cell](https://genular.atomic-lab.org/details-cell/CL0000910)" in env["citations_markdown"]
    assert env["release_provenance"]["release_id"] == "csi2_gold_test_r1"
