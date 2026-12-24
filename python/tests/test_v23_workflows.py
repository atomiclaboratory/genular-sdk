"""Unit and live integration tests for Genular Python SDK v2.3.0 bioinformatics workflows."""

from __future__ import annotations

import os
from typing import Any

import numpy as np
import pandas as pd
import pytest

from genular import GenularClient
from genular import tl as gn_tl


class _FakeTransport:
    """Lightweight deterministic transport double for offline unit testing."""

    def __init__(self, handler: Any) -> None:
        self._handler = handler
        self.calls: list[tuple[str, str, Any]] = []

    def request_json(
        self,
        method: str,
        path: str,
        *,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
        use_cache: bool = True,
    ) -> dict[str, Any]:
        self.calls.append((method, path, json_body or params))
        return self._handler(method, path, params, json_body)


def test_harmonize_chunking_and_provenance() -> None:
    from genular.endpoints.genes import GenesEndpoint

    def handler(method: str, path: str, params: Any, body: Any) -> dict[str, Any]:
        assert method == "POST" and path == "/api/v1/genes/harmonize"
        ids = body["identifiers"]
        return {
            "status": "success",
            "release_id": "csi2_test_r1",
            "summary": {
                "total_input": len(ids),
                "matched": len(ids),
                "ambiguous": 0,
                "unmapped": 0,
                "excel_rescued": 0,
                "with_csi": len(ids),
            },
            "results": [
                {
                    "input": x,
                    "status": "matched",
                    "matched_via": "canonical_symbol",
                    "ncbi_gene_id": 100 + i,
                    "symbol": x.upper(),
                    "ensembl_id": f"ENSG0000000{100 + i}",
                    "hgnc_id": f"HGNC:{100 + i}",
                    "has_csi": True,
                    "mgi_id": f"MGI:{100 + i}",
                }
                for i, x in enumerate(ids)
            ],
        }

    tr = _FakeTransport(handler)
    ep = GenesEndpoint(tr)  # type: ignore[arg-type]
    df = ep.harmonize(["ERBB2", "CD8A", "MS4A1", "TP53", "BTK"], chunk_size=2)
    assert isinstance(df, pd.DataFrame)
    assert len(tr.calls) == 3  # 2 + 2 + 1 chunks
    assert len(df) == 5
    assert list(df["symbol"]) == ["ERBB2", "CD8A", "MS4A1", "TP53", "BTK"]
    assert df.attrs["harmonize_summary"]["matched"] == 5
    assert df.attrs["genular_provenance"]["endpoint"] == "/api/v1/genes/harmonize"


def test_harmonize_adata_var_merges_duplicate_aliases_sparse() -> None:
    anndata = pytest.importorskip("anndata")
    from scipy import sparse

    # Two aliases (HER2, ENSG00000141736.16) collapse onto ERBB2; C10orf54 -> VSIR; INVALID stays unmapped
    X = sparse.csr_matrix(
        np.array(
            [
                [3.0, 2.0, 5.0, 1.0],
                [1.0, 4.0, 0.0, 2.0],
            ],
            dtype=np.float32,
        )
    )
    adata = anndata.AnnData(
        X=X,
        obs=pd.DataFrame({"cell": ["c1", "c2"]}, index=["c1", "c2"]),
        var=pd.DataFrame(index=["HER2", "ENSG00000141736.16", "C10orf54", "INVALID_XYZ"]),
    )

    class _MockGenes:
        def harmonize(self, ids: list[str], **kwargs: Any) -> pd.DataFrame:
            mapping = {
                "HER2": ("matched", "ERBB2", 2064, "ENSG00000141736", "HGNC:3430", "protein_alias", True, "MGI:95410"),
                "ENSG00000141736.16": ("matched", "ERBB2", 2064, "ENSG00000141736", "HGNC:3430", "ensembl_gene_id", True, "MGI:95410"),
                "C10orf54": ("matched", "VSIR", 64115, "ENSG00000107738", "HGNC:30085", "hgnc_previous_symbol", True, "MGI:1921298"),
                "INVALID_XYZ": ("unmapped", None, None, None, None, None, False, None),
            }
            rows = []
            for x in ids:
                st, sym, nid, ens, hg, via, csi, mgi = mapping[x]
                rows.append(
                    {
                        "input": x,
                        "status": st,
                        "symbol": sym,
                        "ncbi_gene_id": nid,
                        "ensembl_id": ens,
                        "hgnc_id": hg,
                        "matched_via": via,
                        "has_csi": csi,
                        "mgi_id": mgi,
                    }
                )
            df = pd.DataFrame(rows)
            df.attrs["harmonize_summary"] = {"matched": 3, "unmapped": 1}
            df.attrs["genular_provenance"] = {"release_id": "csi2_test"}
            return df

    class _MockClient:
        genes = _MockGenes()

    clean = gn_tl.harmonize_adata_var(adata, aggregate_duplicates="sum", drop_unmapped=True, client=_MockClient())  # type: ignore[arg-type]
    assert list(clean.var_names) == ["ERBB2", "VSIR"]
    arr = clean.X.toarray()
    # Cell 1 ERBB2 = 3 + 2 = 5; Cell 2 ERBB2 = 1 + 4 = 5; VSIR = [5, 0]
    assert np.allclose(arr[:, 0], [5.0, 5.0])
    assert np.allclose(arr[:, 1], [5.0, 0.0])
    assert clean.uns["genular_harmonize"]["n_duplicates_collapsed"] == 1


def test_annotate_proteomics_table_offline() -> None:
    from genular.endpoints.proteome import ProteomeEndpoint

    def handler(method: str, path: str, params: Any, body: Any) -> dict[str, Any]:
        if path == "/api/v1/genes/harmonize":
            return {
                "status": "success",
                "results": [
                    {"input": "P02768", "status": "matched", "ncbi_gene_id": 213, "symbol": "ALB"},
                    {"input": "P10144", "status": "matched", "ncbi_gene_id": 3002, "symbol": "GZMB"},
                ],
            }
        assert path == "/api/v1/proteome/cell-origin"
        return {
            "status": "success",
            "release_id": "csi2_test",
            "secretome_summary": {"total_proteins": 2, "secreted_candidate_no_tm": 2},
            "lineage_summary": [{"lineage": "Epithelial", "n_proteins": 1}],
            "cell_origins": [
                {"cell_id": "CL0000182", "cell_name": "hepatocyte", "fdr_q": 1e-4, "n_matched_genes": 1},
            ],
            "proteins": [
                {
                    "ncbi_gene_id": 213,
                    "symbol": "ALB",
                    "uniprot_id": "P02768",
                    "is_surfaceome": False,
                    "is_secreted": True,
                    "has_signal_peptide": True,
                    "tm_count": 0,
                    "topology_label": "Secreted",
                    "max_ectodomain_aa": 0,
                    "soluble_sink_risk": False,
                    "top_cell_id": "CL0000182",
                    "top_cell_name": "hepatocyte",
                    "primary_lineage": "Epithelial",
                    "max_csi": 88.5,
                    "vital_organ_safety_pct": 12.0,
                    "pdb_count": 40,
                    "pfam_domains": ["Serum albumin"],
                },
                {
                    "ncbi_gene_id": 3002,
                    "symbol": "GZMB",
                    "uniprot_id": "P10144",
                    "is_surfaceome": False,
                    "is_secreted": True,
                    "has_signal_peptide": True,
                    "tm_count": 0,
                    "topology_label": "Secreted",
                    "max_ectodomain_aa": 0,
                    "soluble_sink_risk": False,
                    "top_cell_id": "CL0000623",
                    "top_cell_name": "natural killer cell",
                    "primary_lineage": "T & NK Lymphoid",
                    "max_csi": 86.2,
                    "vital_organ_safety_pct": 85.0,
                    "pdb_count": 12,
                    "pfam_domains": ["Trypsin"],
                },
            ],
        }

    tr = _FakeTransport(handler)
    ep = ProteomeEndpoint(tr)  # type: ignore[arg-type]
    df_in = pd.DataFrame(
        {
            "Protein.Group": ["sp|P02768|ALBU_HUMAN;P02768-2", "P10144"],
            "log2FC": [3.4, 2.7],
        }
    )
    res = ep.annotate_table(df_in, id_col="Protein.Group", value_col="log2FC")
    assert list(res["annotated"]["canonical_symbol"]) == ["ALB", "GZMB"]
    assert res["annotated"]["protein_group_size"].tolist() == [2, 1]
    assert res["cell_origins"].iloc[0]["cell_name"] == "hepatocyte"


@pytest.mark.skipif(not os.environ.get("GENULAR_API_KEY"), reason="GENULAR_API_KEY not set for live API tests")
def test_live_v23_all_six_workflows() -> None:
    with GenularClient(enable_cache=False) as client:
        # 1. Harmonize
        h = client.genes.harmonize(["ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "MGI:95410", "CD16"])
        assert isinstance(h, pd.DataFrame)
        by_in = dict(zip(h["input"], h["symbol"], strict=True))
        assert by_in["ENSG00000141736.16"] == "ERBB2"
        assert by_in["C10orf54"] == "VSIR"
        assert by_in["CD20"] == "MS4A1"
        assert by_in["1-Mar"] == "MARCHF1"
        assert by_in["MGI:95410"] == "ERBB2"

        # 2. Triage
        tri = client.genes.triage(["ERBB2", "MS4A1", "CD8A", "TP53", "BTK"], ranking_mode="therapeutic_target", include_convergence=True)
        assert isinstance(tri, dict)
        assert len(tri["genes"]) == 5
        assert not tri["cell_convergence"].empty

        # 3. Proteomics table
        prot_df = pd.DataFrame(
            {
                "Protein.Group": [
                    "P02768;P02768-2", "P04114", "P02671", "P01009", "P02741",
                    "sp|P01732|CD8A_HUMAN", "P10144", "P14222", "Q16617",
                ],
                "log2FC": [3.6, 2.9, 2.5, 2.2, 4.1, 2.8, 3.3, 3.0, 2.6],
            }
        )
        ann = client.proteome.annotate_table(prot_df, id_col="Protein.Group", value_col="log2FC")
        assert len(ann["annotated"]) == 9
        top_names = [str(x).lower() for x in ann["cell_origins"]["cell_name"].head(5).tolist()]
        assert any("hepatocyte" in n for n in top_names)

        # 4. Locus & HPO Phenotypes
        loc = client.genes.locus("chr17:39500000-40000000", protein_coding_only=True)
        assert "ERBB2" in loc["genes"]["symbol"].tolist()
        assert not loc["cell_convergence"].empty

        hpo = client.diseases.phenotype_to_cells(["HP:0002721", "HP:0001875"])
        assert len(hpo["genes"]) >= 50
        assert not hpo["cell_convergence"].empty

        # 5. Tri-modal batch
        eco = client.ecosystem.verify_genes(["CD8A", "MS4A1", "ERBB2"])
        assert isinstance(eco, pd.DataFrame)
        assert len(eco) == 3

        # 6. CITE-seq / Flow panel + mouse ortholog check
        pan = client.genes.translate_panel(["CD3", "CD16", "CD20", "CD66b", "PD-1", "HLA-DR"])
        assert isinstance(pan, pd.DataFrame)
        cd66b = pan.loc[pan["input_marker"] == "CD66b"].iloc[0]
        assert cd66b["canonical_symbol"] == "CEACAM8"
        assert bool(cd66b["has_mouse_ortholog"]) is False
