"""Top-level synchronous and asynchronous Genular API clients."""

from __future__ import annotations

import asyncio
from typing import Any

import pandas as pd

from ._http import AsyncTransport, SyncTransport
from .config import GenularConfig
from .endpoints import (
    AddressEndpoint,
    CellsEndpoint,
    CohortEndpoint,
    DiscoveryEndpoint,
    DiseasesEndpoint,
    EcosystemEndpoint,
    ExpressionEndpoint,
    GenesEndpoint,
    InteractomeEndpoint,
    PathwaysEndpoint,
    ProteomeEndpoint,
    SystemEndpoint,
    TherapeuticsEndpoint,
    TissuesEndpoint,
    VcdEndpoint,
)
from .models import ApiKeyStatus, ReleaseProvenance, attach_provenance


class GenularClient:
    """Synchronous client providing unified access to all Genular scientific domains.

    Example
    -------
    >>> from genular import GenularClient
    >>> client = GenularClient(api_key="...")  # or export GENULAR_API_KEY
    >>> client.whoami()
    >>> markers = client.cells.markers("CL0000907", limit=20)
    >>> audit = client.address.audit_gene_safety("ERBB2")
    >>> plan = client.therapeutics.restore("MONDO0005812", tissue_id="UBERON0000178")
    """

    def __init__(
        self,
        api_key: str | None = None,
        *,
        base_url: str | None = None,
        timeout: float | None = None,
        max_retries: int | None = None,
        enable_cache: bool | None = None,
        cache_ttl_seconds: int | None = None,
        auto_pace_rate_limit: bool | None = None,
        verify_ssl: bool | None = None,
        client_interface: str = "sdk",
        user_agent: str | None = None,
        extra_headers: dict[str, str] | None = None,
    ) -> None:
        self.config = GenularConfig.resolve(
            api_key=api_key,
            base_url=base_url,
            timeout=timeout,
            max_retries=max_retries,
            enable_cache=enable_cache,
            cache_ttl_seconds=cache_ttl_seconds,
            auto_pace_rate_limit=auto_pace_rate_limit,
            verify_ssl=verify_ssl,
        )
        self._transport = SyncTransport(
            self.config,
            client_interface=client_interface,
            user_agent=user_agent,
            extra_headers=extra_headers,
        )

        # Domain namespaces
        self.system = SystemEndpoint(self._transport)
        self.genes = GenesEndpoint(self._transport)
        self.cells = CellsEndpoint(self._transport)
        self.tissues = TissuesEndpoint(self._transport)
        self.address = AddressEndpoint(self._transport)
        self.cohort = CohortEndpoint(self._transport)
        self.vcd = VcdEndpoint(self._transport)
        self.diseases = DiseasesEndpoint(self._transport)
        self.pathways = PathwaysEndpoint(self._transport)
        self.interactome = InteractomeEndpoint(self._transport)
        self.therapeutics = TherapeuticsEndpoint(self._transport)
        self.expression = ExpressionEndpoint(self._transport)
        self.discovery = DiscoveryEndpoint(self._transport)
        self.ecosystem = EcosystemEndpoint(self._transport)
        self.proteome = ProteomeEndpoint(self._transport)

    def __repr__(self) -> str:
        return f"GenularClient({self.config!r})"

    def __enter__(self) -> GenularClient:
        return self

    def __exit__(self, *exc_info: Any) -> None:
        self.close()

    def close(self) -> None:
        """Close the underlying HTTP connection pool."""
        self._transport.close()

    def whoami(self) -> ApiKeyStatus:
        """Verify active API key and inspect tier rate/page limits."""
        return self.system.validate_key()

    def release_info(self) -> ReleaseProvenance:
        """Return active CSI release provenance (`release_id`, `version`, `ontology_snapshot_id`)."""
        return self.system.release()

    def clear_cache(self) -> int:
        """Purge local release-bound SQLite cache entries."""
        return self._transport.cache.clear()

    def cache_stats(self) -> dict[str, Any]:
        """Inspect local SQLite cache size and entry count."""
        return self._transport.cache.stats()


class AsyncGenularClient:
    """High-concurrency asynchronous client (`httpx.AsyncClient`) for parallel cluster/batch pipelines."""

    def __init__(
        self,
        api_key: str | None = None,
        *,
        base_url: str | None = None,
        timeout: float | None = None,
        max_retries: int | None = None,
        max_concurrency: int = 8,
        verify_ssl: bool | None = None,
        client_interface: str = "sdk",
    ) -> None:
        self.config = GenularConfig.resolve(
            api_key=api_key,
            base_url=base_url,
            timeout=timeout,
            max_retries=max_retries,
            verify_ssl=verify_ssl,
        )
        self._transport = AsyncTransport(
            self.config, max_concurrency=max_concurrency, client_interface=client_interface
        )

    async def __aenter__(self) -> AsyncGenularClient:
        return self

    async def __aexit__(self, *exc_info: Any) -> None:
        await self.aclose()

    async def aclose(self) -> None:
        await self._transport.aclose()

    async def predict_clusters_batch(
        self,
        cluster_markers: dict[str, list[str]],
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        top_k: int = 5,
    ) -> pd.DataFrame:
        """Concurrently project multiple single-cell cluster marker lists onto CSI cell types."""

        async def _one(cluster_id: str, genes: list[str]) -> list[dict[str, Any]]:
            clean = [str(g).strip().upper() for g in genes if str(g).strip()][:500]
            if not clean:
                return []
            data = await self._transport.request_json(
                "POST",
                "/api/v1/cell-forge/analyze",
                json_body={
                    "genes": clean,
                    "context": context,
                    "baselineSelector": baseline,
                    "geneSet": gene_set,
                    "limit": max(1, min(50, int(top_k))),
                },
            )
            preds = data.get("predictions") or data.get("results") or []
            out: list[dict[str, Any]] = []
            for rank_idx, p in enumerate(preds[:top_k], start=1):
                if isinstance(p, dict):
                    out.append({"cluster": cluster_id, "rank": rank_idx, **p})
            return out

        tasks = [_one(str(cid), genes) for cid, genes in cluster_markers.items()]
        nested = await asyncio.gather(*tasks)
        flat = [row for sublist in nested for row in sublist]
        df = pd.DataFrame(flat)
        return attach_provenance(df, {}, endpoint="/api/v1/cell-forge/analyze")


_DEFAULT_CLIENT: GenularClient | None = None
_DEFAULT_CLIENT_SIG: tuple[Any, ...] | None = None


def get_client(
    api_key: str | None = None,
    *,
    base_url: str | None = None,
) -> GenularClient:
    """Return a cached module-level `GenularClient` matching the active resolved configuration."""
    global _DEFAULT_CLIENT, _DEFAULT_CLIENT_SIG
    if api_key is not None or base_url is not None:
        return GenularClient(api_key=api_key, base_url=base_url)

    cfg = GenularConfig.resolve()
    sig = (cfg.api_key, cfg.base_url, cfg.timeout, cfg.enable_cache)
    if _DEFAULT_CLIENT is None or _DEFAULT_CLIENT_SIG != sig:
        if _DEFAULT_CLIENT is not None:
            try:
                _DEFAULT_CLIENT.close()
            except Exception:
                pass
        _DEFAULT_CLIENT = GenularClient()
        _DEFAULT_CLIENT_SIG = sig
    return _DEFAULT_CLIENT
