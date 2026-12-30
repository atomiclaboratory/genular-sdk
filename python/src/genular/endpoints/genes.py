"""Gene search, CSI association profiles, multi-omic clinical profiles, bundles & Parquet archival lookup."""

from __future__ import annotations

import re
import zipfile
from pathlib import Path
from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularNotFoundError, GenularValidationError
from ..models import attach_provenance

_ENSG_RE = re.compile(r"^ENSG\d{11}(?:\.\d+)?$", re.IGNORECASE)


class GenesEndpoint:
    """Programmatic access to 193,785 human genes, CSI cell associations, ClinGen/HPO/ClinVar, and Parquet archives."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport
        self._id_cache: dict[str, dict[str, Any]] = {}

    def resolve_gene(self, identifier: int | str) -> dict[str, Any]:
        """Resolve an HGNC symbol ('TP53'), Entrez ID (7157 / '7157'), or Ensembl ID ('ENSG00000141510') to canonical IDs."""
        raw = str(identifier).strip()
        if not raw:
            raise GenularValidationError("Gene identifier cannot be empty.")
        key = raw.upper()
        if key in self._id_cache:
            return self._id_cache[key]

        if raw.isdigit():
            q_field = "identity.ncbiGeneId"
            q_val: Any = int(raw)
        elif _ENSG_RE.match(raw):
            q_field = "identifiers.ensembl.genes"
            q_val = raw.upper().split(".")[0]
        else:
            q_field = "symbol"
            q_val = raw.upper()

        resp = self.search(
            query_fields=[q_field],
            query_values=[str(q_val)],
            fields_filter=["identity.ncbiGeneId", "identity.symbol", "identity.name", "identifiers.ensembl.genes"],
            exclude_fields=["expression", "variants", "publications", "proteins"],
            limit=5,
            as_dataframe=False,
        )
        results = resp.get("results") or []
        if not results and q_field == "symbol":
            # Fallback to Genular lexicon alias resolver (handles HER2, CD20, PD-1, obsolete HGNC symbols)
            try:
                val_resp = self._t.request_json(
                    "POST",
                    "/api/v1/cell-forge/validate-genes",
                    json_body={"genes": [raw], "taxId": 9606},
                )
                valid_list = val_resp.get("valid") if isinstance(val_resp, dict) else None
                if isinstance(valid_list, list) and valid_list and isinstance(valid_list[0], dict):
                    hit = valid_list[0]
                    hit_nid = int(hit.get("ncbi_gene_id") or 0)
                    hit_sym = str(hit.get("symbol") or "").strip().upper()
                    if hit_nid > 0 or hit_sym:
                        resp = self.search(
                            query_fields=["identity.ncbiGeneId" if hit_nid > 0 else "symbol"],
                            query_values=[str(hit_nid if hit_nid > 0 else hit_sym)],
                            fields_filter=[
                                "identity.ncbiGeneId",
                                "identity.symbol",
                                "identity.name",
                                "identifiers.ensembl.genes",
                            ],
                            exclude_fields=["expression", "variants", "publications", "proteins"],
                            limit=5,
                            as_dataframe=False,
                        )
                        results = resp.get("results") or []
            except Exception:
                results = []

        if not results:
            raise GenularNotFoundError(f"Gene '{identifier}' could not be resolved in Genular.")

        doc = results[0]
        ident = doc.get("identity") or {}
        ens_list = ((doc.get("identifiers") or {}).get("ensembl") or {}).get("genes") or []
        resolved = {
            "ncbi_gene_id": int(ident.get("ncbiGeneId") or doc.get("geneID") or 0),
            "symbol": str(ident.get("symbol") or doc.get("symbol") or ""),
            "name": str(ident.get("name") or ""),
            "ensembl_id": str(ens_list[0]) if ens_list else None,
            "ensembl_ids": [str(x) for x in ens_list],
        }
        self._id_cache[key] = resolved
        if resolved["symbol"]:
            self._id_cache[resolved["symbol"].upper()] = resolved
        if resolved["ncbi_gene_id"] > 0:
            self._id_cache[str(resolved["ncbi_gene_id"])] = resolved
        if resolved["ensembl_id"]:
            self._id_cache[resolved["ensembl_id"].upper()] = resolved
        return resolved

    def search(
        self,
        query_values: list[str | int] | str | int | None = None,
        *,
        query_fields: list[str] | str | None = "symbol",
        fields_filter: list[str] | None = None,
        exclude_fields: list[str] | None = None,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        csi_limit: int | None = 50,
        q_max: float | None = None,
        search_type: str = "or",
        match_type: str = "exact",
        organism_tax_ids: list[int] | None = None,
        ontology_categories: list[str] | None = None,
        order_by: str = "identity.ncbiGeneId",
        sort_direction: str = "asc",
        page: int = 1,
        limit: int = 25,
        no_cache: bool = False,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search genes with flexible field projection and optional CSI hydration (`POST /api/v1/gene/search`)."""
        body: dict[str, Any] = {
            "searchType": search_type,
            "matchType": match_type,
            "organismType": organism_tax_ids if organism_tax_ids is not None else [9606],
            "contextType": [context] if isinstance(context, str) else list(context),
            "baselineSelector": baseline,
            "orderBy": order_by,
            "sortDirection": sort_direction,
            "page": max(1, int(page)),
            "limit": max(1, int(limit)),
        }
        if query_values is not None:
            q_vals = [str(query_values)] if isinstance(query_values, (str, int)) else [str(v) for v in query_values]
            if query_fields is None:
                q_fields = ["identity.ncbiGeneId" if all(v.isdigit() for v in q_vals) else "symbol"]
            elif isinstance(query_fields, str):
                q_fields = [query_fields]
            else:
                q_fields = list(query_fields)
            body["queryFields"] = q_fields
            body["queryValues"] = q_vals
        if fields_filter:
            body["fieldsFilter"] = list(fields_filter)
        if exclude_fields:
            body["excludeFields"] = list(exclude_fields)
        if ontology_categories:
            body["ontologyCategories"] = list(ontology_categories)
        if csi_limit is not None:
            body["csiLimit"] = max(1, min(2000, int(csi_limit)))
        if q_max is not None:
            body["pVal"] = float(q_max)

        params = {"noCache": 1} if no_cache else None
        data = self._t.request_json("POST", "/api/v1/gene/search", params=params, json_body=body)
        if not as_dataframe:
            return data

        rows: list[dict[str, Any]] = []
        for doc in data.get("results") or []:
            ident = doc.get("identity") or {}
            gtype = ident.get("type")
            ens = ((doc.get("identifiers") or {}).get("ensembl") or {}).get("genes") or []
            hgnc = (doc.get("nomenclature") or {}).get("hgnc") or {}
            csi_scores = ((doc.get("expression") or {}).get("csi2") or {}).get("scores") or doc.get("csi2Scores") or []
            top_score = csi_scores[0] if isinstance(csi_scores, list) and csi_scores else {}
            rows.append(
                {
                    "ncbi_gene_id": ident.get("ncbiGeneId") or doc.get("geneID"),
                    "symbol": ident.get("symbol") or doc.get("symbol"),
                    "name": ident.get("name"),
                    "gene_type": gtype.get("label") if isinstance(gtype, dict) else gtype,
                    "hgnc_id": hgnc.get("id"),
                    "ensembl_id": ens[0] if ens else None,
                    "top_cell_id": top_score.get("cell_id"),
                    "top_cell_name": top_score.get("cell_name") or top_score.get("cell_term"),
                    "top_csi_score": top_score.get("score"),
                    "top_calibrated_probability": top_score.get("calibratedProbability"),
                    "top_confidence_class": top_score.get("confidenceClass"),
                    "top_evidence_tier": top_score.get("evidenceTier"),
                    "csi_row_count": len(csi_scores) if isinstance(csi_scores, list) else 0,
                }
            )
        df = pd.DataFrame(rows)
        return attach_provenance(df, data, endpoint="/api/v1/gene/search")

    def fetch_batch(
        self,
        identifiers: list[str | int],
        *,
        chunk_size: int = 100,
        include_csi: bool = False,
        context: str = "overall",
        baseline: str = "primary",
    ) -> pd.DataFrame:
        """Batch-retrieve an arbitrarily large list of gene symbols or NCBI Gene IDs with automatic chunking."""
        if not identifiers:
            return pd.DataFrame()
        clean = [str(x).strip() for x in identifiers if str(x).strip()]
        all_numeric = all(x.isdigit() for x in clean)
        q_field = "identity.ncbiGeneId" if all_numeric else "symbol"
        exclude = ["variants", "publications", "proteins"] if include_csi else ["expression", "variants", "publications", "proteins"]

        frames: list[pd.DataFrame] = []
        last_prov: dict[str, Any] = {}
        step = max(1, min(250, int(chunk_size)))
        for i in range(0, len(clean), step):
            batch = clean[i : i + step]
            df = self.search(
                batch,
                query_fields=[q_field],
                exclude_fields=exclude,
                context=context,
                baseline=baseline,
                search_type="or",
                limit=len(batch),
                as_dataframe=True,
            )
            assert isinstance(df, pd.DataFrame)
            last_prov = df.attrs.get("genular_provenance", last_prov)
            if not df.empty:
                frames.append(df)

        merged = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        merged.attrs["genular_provenance"] = last_prov
        return merged

    def associations(
        self,
        gene_id: int | str,
        *,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        limit: int = 250,
        q_max: float | None = None,
        no_cache: bool = False,
    ) -> pd.DataFrame:
        """Retrieve tidy Cell Significance Index (CSI) cell-type scores for a gene (by symbol, Entrez ID, or Ensembl ID)."""
        raw = str(gene_id).strip()
        if raw.isdigit():
            q_field = "identity.ncbiGeneId"
            q_val = raw
        elif _ENSG_RE.match(raw):
            q_field = "identifiers.ensembl.genes"
            q_val = raw.upper().split(".")[0]
        else:
            q_field = "symbol"
            q_val = raw.upper()

        resp = self.search(
            [q_val],
            query_fields=[q_field],
            fields_filter=["identity.ncbiGeneId", "identity.symbol", "identity.name", "identifiers.ensembl.genes", "expression.csi2"],
            context=context,
            baseline=baseline,
            csi_limit=limit,
            q_max=q_max,
            limit=1,
            no_cache=no_cache,
            as_dataframe=False,
        )
        assert isinstance(resp, dict)
        results = resp.get("results") or []
        if not results:
            raise GenularNotFoundError(f"Gene '{gene_id}' not found.")
        doc = results[0]
        scores = ((doc.get("expression") or {}).get("csi2") or {}).get("scores") or doc.get("csi2Scores") or []
        df = pd.DataFrame(scores if isinstance(scores, list) else [])
        preferred = [
            "symbol",
            "ncbi_gene_id",
            "gene_id",
            "cell_id",
            "cell_name",
            "context",
            "context_label",
            "score",
            "calibratedProbability",
            "confidenceClass",
            "evidenceTier",
            "bestContextTier",
            "q",
            "qCellGivenGene",
            "log2FoldChange",
            "cliffDelta",
            "prevalenceTarget",
            "prevalenceBaseline",
            "artifactClass",
            "nTargetSourceClusters",
            "supportingContextCount",
            "assessableContextCount",
            "representativeContext",
            "representativeContextLabel",
            "baselineMode",
        ]
        if not df.empty:
            ordered = [c for c in preferred if c in df.columns] + [c for c in df.columns if c not in preferred]
            df = df[ordered]
        return attach_provenance(df, resp, endpoint="/api/v1/gene/search")

    def contexts(
        self,
        gene_ids: int | str | list[int | str],
        *,
        baseline: str = "primary",
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve available anatomical tissue and disease CSI contexts for one or more genes."""
        items = [gene_ids] if isinstance(gene_ids, (int, str)) else list(gene_ids)
        numeric_ids: list[int] = []
        for item in items:
            s = str(item).strip()
            if s.isdigit():
                numeric_ids.append(int(s))
            else:
                resolved = self.resolve_gene(s)
                if resolved["ncbi_gene_id"] > 0:
                    numeric_ids.append(resolved["ncbi_gene_id"])
        if not numeric_ids:
            raise GenularValidationError("At least one valid gene symbol or NCBI Entrez Gene ID is required.")

        data = self._t.request_json(
            "POST",
            "/api/v1/gene/contexts",
            json_body={"geneIDs": numeric_ids, "baselineSelector": baseline},
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/gene/contexts")

    def multiomic(self, gene: int | str, *, no_cache: bool = False) -> dict[str, Any]:
        """Retrieve ClinGen validity/dosage, HPO phenotypes, ClinVar variants, HPA expression, and MANE Select profile."""
        s = str(gene).strip()
        entrez = int(s) if s.isdigit() else self.resolve_gene(s)["ncbi_gene_id"]
        if entrez <= 0:
            raise GenularValidationError(f"Could not resolve '{gene}' to a numeric NCBI Entrez Gene ID.")
        params = {"noCache": 1} if no_cache else None
        return self._t.request_json("GET", f"/api/v1/gene/{entrez}/multiomic", params=params)

    def archival_lookup(
        self,
        gene: str | int,
        *,
        cell_id: str | None = None,
        context: str | None = None,
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Query the 2.5 TiB CSI Parquet archive (`1.26B` rows) for both eligible and ineligible/audit rows."""
        raw = str(gene).strip()
        if _ENSG_RE.match(raw):
            ensg = raw.upper().split(".")[0]
        else:
            ensg = self.resolve_gene(raw).get("ensembl_id") or ""
        if not ensg or not _ENSG_RE.match(ensg):
            raise GenularValidationError(
                f"Gene '{gene}' does not map to an Ensembl Gene ID (ENSG###########) required for archival Parquet lookup."
            )

        body: dict[str, Any] = {"gene_id": ensg, "limit": max(1, min(50, int(limit)))}
        if cell_id:
            body["cell_id"] = cell_id.strip().upper().replace(":", "")
        if context:
            body["context"] = context.strip()

        data = self._t.request_json("POST", "/api/v1/csi2/archival-lookup", json_body=body)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("rows") or [])
        return attach_provenance(df, data, endpoint="/api/v1/csi2/archival-lookup")

    def download_bundle(
        self,
        gene: int | str,
        dest: str | Path = ".",
        *,
        extract: bool = False,
    ) -> Path:
        """Download the self-contained publication reproducibility ZIP bundle for a gene."""
        s = str(gene).strip()
        if s.isdigit():
            entrez = int(s)
            sym = f"gene_{entrez}"
        else:
            resolved = self.resolve_gene(s)
            entrez = resolved["ncbi_gene_id"]
            sym = resolved["symbol"] or f"gene_{entrez}"

        resp = self._t.request_raw("GET", f"/api/v1/gene/{entrez}/bundle")
        dest_path = Path(dest).expanduser()
        if dest_path.is_dir() or str(dest).endswith("/"):
            dest_path.mkdir(parents=True, exist_ok=True)
            out_file = dest_path / f"genular_{sym}_{entrez}_reproducibility_bundle.zip"
        else:
            dest_path.parent.mkdir(parents=True, exist_ok=True)
            out_file = dest_path

        out_file.write_bytes(resp.content)
        if extract and zipfile.is_zipfile(out_file):
            extract_dir = out_file.with_suffix("")
            extract_dir.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(out_file, "r") as zf:
                zf.extractall(extract_dir)
            return extract_dir
        return out_file

    def modality(self, gene: int | str, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve therapeutic modality routing, clinical drugs, and split-address surface partners (`GET /api/v1/gene/{id}/modality`)."""
        raw = str(gene or "").strip()
        if not raw:
            raise GenularValidationError("gene (HGNC symbol or NCBI Gene ID) is required.")
        enc = quote(raw, safe="")
        return self._t.request_json("GET", f"/api/v1/gene/{enc}/modality", use_cache=use_cache)

    def harmonize(
        self,
        identifiers: list[str | int],
        *,
        fix_excel_dates: bool = True,
        include_mane: bool = True,
        chunk_size: int = 500,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Batch-harmonize mixed gene/protein IDs into canonical human symbols, Ensembl, UniProt, MANE Select, and MGI/RGD orthologs.

        Supports HGNC symbols, obsolete/previous symbols (`C10orf54` -> `VSIR`), CD/protein aliases (`CD20`, `HER2`, `PD-1`),
        versioned Ensembl (`ENSG...16`, `ENST...`, `ENSP...`), RefSeq (`NM_`, `NP_`), UniProt accessions (including FASTA
        headers and `-2` isoforms), NCBI Entrez IDs, `HGNC:...`, mouse `MGI:...`, rat `RGD:...`, and optional rescue of
        Excel date-corrupted gene names (`1-Mar` -> `MARCHF1`, `2-Sep` -> `SEPTIN2`). Automatically chunks large lists.
        """
        clean = [str(x).strip() for x in identifiers if str(x).strip()]
        if not clean:
            raise GenularValidationError("Provide at least one identifier to harmonize.")

        step = max(1, min(1000, int(chunk_size)))
        all_rows: list[dict[str, Any]] = []
        last_data: dict[str, Any] = {}
        totals: dict[str, int] = {
            "total_input": 0,
            "matched": 0,
            "ambiguous": 0,
            "unmapped": 0,
            "excel_rescued": 0,
            "with_csi": 0,
        }

        for i in range(0, len(clean), step):
            batch = clean[i : i + step]
            data = self._t.request_json(
                "POST",
                "/api/v1/genes/harmonize",
                json_body={
                    "identifiers": batch,
                    "fix_excel_dates": bool(fix_excel_dates),
                    "include_mane": bool(include_mane),
                },
                use_cache=use_cache,
            )
            last_data = data
            rows = data.get("results") or []
            if isinstance(rows, list):
                all_rows.extend(rows)
            summ = data.get("summary") or {}
            for k in totals:
                totals[k] += int(summ.get(k) or 0)

        if not as_dataframe:
            return {"status": "success", "summary": totals, "results": all_rows}
        df = pd.DataFrame(all_rows)
        df.attrs["harmonize_summary"] = totals
        return attach_provenance(df, last_data, endpoint="/api/v1/genes/harmonize")

    def triage(
        self,
        identifiers: list[str | int],
        *,
        ranking_mode: str = "balanced",
        include_convergence: bool = False,
        chunk_size: int = 200,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Multi-omic hit-list triage joining CSI cell states, target safety, clinical drugs, ClinGen, ClinVar, and orthologs.

        Parameters
        ----------
        identifiers:
            Mixed gene symbols, Ensembl IDs, Entrez IDs, or UniProt accessions (auto-chunked by `chunk_size <= 250`).
        ranking_mode:
            One of `'balanced'`, `'therapeutic_target'`, `'clinical_genetics'`, or `'biomarker'`.
        include_convergence:
            When `True`, also returns FDR-ranked converging human cell types (`cell_convergence`).
        """
        clean = [str(x).strip() for x in identifiers if str(x).strip()]
        if not clean:
            raise GenularValidationError("Provide at least one gene identifier to triage.")
        if ranking_mode not in {"balanced", "therapeutic_target", "clinical_genetics", "biomarker"}:
            raise GenularValidationError(
                "ranking_mode must be 'balanced', 'therapeutic_target', 'clinical_genetics', or 'biomarker'."
            )

        step = max(1, min(250, int(chunk_size)))
        all_rows: list[dict[str, Any]] = []
        unmapped: list[str] = []
        convergence_rows: list[dict[str, Any]] = []
        last_data: dict[str, Any] = {}

        # Request server-side cell convergence directly when single batch; for multi-batch, compute over full resolved IDs
        multi_batch = len(clean) > step
        for i in range(0, len(clean), step):
            batch = clean[i : i + step]
            data = self._t.request_json(
                "POST",
                "/api/v1/genes/triage",
                json_body={
                    "identifiers": batch,
                    "ranking_mode": ranking_mode,
                    "include_convergence": bool(include_convergence and not multi_batch),
                },
                use_cache=use_cache,
            )
            last_data = data
            rows = data.get("results") or []
            if isinstance(rows, list):
                all_rows.extend(rows)
            unmapped.extend(data.get("unmapped") or [])
            if not multi_batch and include_convergence:
                convergence_rows = list(data.get("cell_convergence") or [])

        # Deduplicate merged batches by ncbi_gene_id and re-rank globally by priority_score
        seen_nids: set[int] = set()
        dedup_rows: list[dict[str, Any]] = []
        for r in all_rows:
            nid = r.get("ncbi_gene_id")
            if nid is not None and int(nid) in seen_nids:
                continue
            if nid is not None:
                seen_nids.add(int(nid))
            dedup_rows.append(r)

        dedup_rows.sort(
            key=lambda r: (
                -(float(r.get("priority_score") or 0.0)),
                -(float(r.get("peak_csi") or 0.0)),
            )
        )
        for rank_i, r in enumerate(dedup_rows, start=1):
            r["priority_rank"] = rank_i

        if multi_batch and include_convergence and seen_nids:
            co_data = self._t.request_json(
                "POST",
                "/api/v1/proteome/cell-origin",
                json_body={
                    "identifiers": list(seen_nids)[:500],
                    "top_cells": 25,
                    "min_csi": 30.0,
                    "include_gene_details": False,
                },
                use_cache=use_cache,
            )
            convergence_rows = list(co_data.get("cell_origins") or [])

        df_genes = attach_provenance(pd.DataFrame(dedup_rows), last_data, endpoint="/api/v1/genes/triage")
        if include_convergence:
            df_conv = attach_provenance(pd.DataFrame(convergence_rows), last_data, endpoint="/api/v1/genes/triage")
            return {
                "genes": df_genes,
                "cell_convergence": df_conv,
                "unmapped": unmapped,
                "ranking_mode": ranking_mode,
            }
        if not as_dataframe:
            return {
                "status": "success",
                "ranking_mode": ranking_mode,
                "results": dedup_rows,
                "unmapped": unmapped,
            }
        return df_genes

    def locus(
        self,
        region: str | None = None,
        *,
        flanking_kb: float = 0.0,
        cytoband: str | None = None,
        protein_coding_only: bool = False,
        top_cells: int = 30,
        as_dataframe: bool = False,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Map a GRCh38 genomic interval (`'chr17:39500000-40000000'`) or cytoband (`'17q12'`) to overlapping genes & causal CSI cell states."""
        params: dict[str, Any] = {
            "flanking_kb": float(flanking_kb),
            "protein_coding_only": "1" if protein_coding_only else "0",
            "top_cells": max(1, min(100, int(top_cells))),
        }
        if region and str(region).strip():
            params["region"] = str(region).strip()
        elif cytoband and str(cytoband).strip():
            params["cytoband"] = str(cytoband).strip()
        else:
            raise GenularValidationError("Provide either `region` (e.g. 'chr17:39500000-40000000') or `cytoband` (e.g. '17q12').")

        data = self._t.request_json("GET", "/api/v1/genes/locus", params=params, use_cache=use_cache)
        df_genes = attach_provenance(pd.DataFrame(data.get("genes") or []), data, endpoint="/api/v1/genes/locus")
        if as_dataframe:
            return df_genes
        df_cells = attach_provenance(pd.DataFrame(data.get("cell_convergence") or []), data, endpoint="/api/v1/genes/locus")
        return {
            "locus": data.get("locus") or {},
            "genes": df_genes,
            "cell_convergence": df_cells,
            "release_id": data.get("release_id"),
            "compute_ms": data.get("compute_ms"),
        }

    def translate_panel(
        self,
        markers: list[str],
        *,
        chunk_size: int = 250,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Translate CITE-seq / flow antibody panels to canonical genes, Leonore cytometry cohorts, and mouse/rat ortholog readiness."""
        clean = [str(m).strip() for m in markers if str(m).strip()]
        if not clean:
            raise GenularValidationError("Provide at least one antibody/surface marker name.")

        step = max(1, min(250, int(chunk_size)))
        all_rows: list[dict[str, Any]] = []
        last_data: dict[str, Any] = {}
        summary_acc: dict[str, int] = {}

        for i in range(0, len(clean), step):
            batch = clean[i : i + step]
            data = self._t.request_json(
                "POST",
                "/api/v1/genes/translate-panel",
                json_body={"markers": batch},
                use_cache=use_cache,
            )
            last_data = data
            rows = data.get("results") or []
            if isinstance(rows, list):
                all_rows.extend(rows)
            for k, v in (data.get("summary") or {}).items():
                if isinstance(v, (int, float)):
                    summary_acc[k] = summary_acc.get(k, 0) + int(v)

        if not as_dataframe:
            return {"status": "success", "summary": summary_acc, "results": all_rows}
        df = pd.DataFrame(all_rows)
        df.attrs["panel_summary"] = summary_acc
        return attach_provenance(df, last_data, endpoint="/api/v1/genes/translate-panel")
