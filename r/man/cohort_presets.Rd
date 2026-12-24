\name{cohort_presets}
\alias{cohort_presets}
\alias{get_cohort_preset}
\alias{export_cohort_preset}
\alias{cohort_quota}
\alias{list_cohort_jobs}
\alias{submit_cohort_job}
\alias{get_cohort_job}
\alias{wait_cohort_job}
\alias{shred_cohort_job}
\alias{export_cohort_job}
\alias{audit_cluster_markers}
\alias{annotate_clusters_csi}
\alias{score_cohort_csi}
\alias{audit_seurat_markers}
\alias{annotate_seurat_clusters_csi}
\alias{score_seurat_cohort_csi}
\title{Cohort Analysis: Encrypted Marker Audit, Ontology Annotation and Donor CSI Scoring}
\usage{
cohort_presets()
get_cohort_preset(preset_id)
export_cohort_preset(preset_id, format = c("csv", "tsv", "json"), file = NULL)
cohort_quota()
list_cohort_jobs(limit = 25L)
submit_cohort_job(workflow, data, title = NULL, context = "overall", baseline = "primary", gene_set = "all", retention_ttl = "24h", donor_col = "donor_id", cluster_col = "cluster", target_cell_id = NULL, cluster_cell_map = NULL, passphrase = NULL)
get_cohort_job(job_id, include_result = TRUE, passphrase = NULL)
wait_cohort_job(job_id, poll_interval = 0.75, max_wait = 300, passphrase = NULL, shred_after_fetch = FALSE)
shred_cohort_job(job_id)
export_cohort_job(job_id, format = "tibble", passphrase = NULL)
audit_cluster_markers(data, context = "overall", baseline = "primary", gene_set = "all", retention_ttl = "24h", passphrase = NULL, shred_after_fetch = FALSE, as_tibble = TRUE)
annotate_clusters_csi(data, context = "overall", baseline = "primary", gene_set = "all", retention_ttl = "24h", passphrase = NULL, shred_after_fetch = FALSE, as_tibble = TRUE)
score_cohort_csi(data, context = "overall", baseline = "primary", gene_set = "all", donor_col = "donor_id", cluster_col = "cluster", cluster_cell_map = NULL, retention_ttl = "24h", passphrase = NULL, shred_after_fetch = FALSE, as_tibble = TRUE)
audit_seurat_markers(object, markers_df = NULL, cluster_col = NULL, assay = NULL, top_n = 60L, context = "overall", baseline = "primary", gene_set = "all", retention_ttl = "24h", passphrase = NULL, shred_after_fetch = FALSE)
annotate_seurat_clusters_csi(object, markers_df = NULL, cluster_col = NULL, assay = NULL, top_n = 60L, context = "overall", baseline = "primary", gene_set = "all", prefix = "genular_csi_", retention_ttl = "24h", passphrase = NULL, shred_after_fetch = FALSE)
score_seurat_cohort_csi(object, donor_col, cluster_col = NULL, assay = NULL, min_cells = 5L, context = "overall", baseline = "primary", gene_set = "all", cluster_cell_map = NULL, retention_ttl = "24h", passphrase = NULL, shred_after_fetch = FALSE)
}
\arguments{
\item{preset_id}{Character curated reference preset ID.}
\item{workflow}{Character workflow name: \code{"marker_audit"}, \code{"cluster_annotator"}, or \code{"cohort_csi_scorer"}.}
\item{data}{A \code{data.frame}, named list of marker vectors, or file path.}
\item{title}{Optional character label for the job.}
\item{context}{Character CSI context identifier (default \code{"overall"}).}
\item{baseline}{Character CSI baseline (\code{"primary"}, \code{"sibling"}, \code{"lineage"}, \code{"broad"}).}
\item{gene_set}{Character \code{"all"} or \code{"protein_coding"}.}
\item{retention_ttl}{Character auto-shred TTL (\code{"1h"}, \code{"24h"}, \code{"7d"}).}
\item{donor_col, cluster_col}{Column names for donor and cluster IDs.}
\item{target_cell_id}{Optional Cell Ontology ID for single-cluster marker audits.}
\item{cluster_cell_map}{Optional named list/vector mapping cluster names to Cell Ontology IDs.}
\item{passphrase}{Optional zero-knowledge passphrase sent via \code{X-CSI-Passphrase}.}
\item{job_id}{Character job identifier.}
\item{include_result}{Logical; include decrypted result payload when completed.}
\item{poll_interval}{Initial polling interval in seconds.}
\item{max_wait}{Maximum timeout in seconds.}
\item{shred_after_fetch}{Logical; immediately crypto-shred the job after downloading results.}
\item{format}{Export format (\code{"tibble"}, \code{"csv"}, \code{"tsv"}, \code{"json"}).}
\item{file}{Optional output file path for \code{export_cohort_preset()}.}
\item{limit}{Maximum number of jobs to list.}
\item{as_tibble}{Logical; return a provenance-stamped \code{genular_tbl}.}
\item{object}{A \code{Seurat} object.}
\item{markers_df}{Optional \code{data.frame} from \code{Seurat::FindAllMarkers()}.}
\item{assay}{Optional Seurat assay name.}
\item{top_n}{Integer top markers per cluster.}
\item{prefix}{Metadata column prefix.}
\item{min_cells}{Minimum cells per donor-by-cluster biological unit.}
}
\value{
A \code{genular_tbl} tibble, updated \code{Seurat} object, or structured list carrying CSI release provenance.
}
\description{
Privacy-preserving user-data analysis workflows powered by Genular's Cohort Analysis (\code{/api/v1/csi2/*}) with per-job AES-256-GCM envelope encryption, tier quota enforcement, and 1-click crypto-shredding.
}
