% Generated for genular R package
\name{genular_audit}
\alias{genular_audit}
\alias{audit}
\alias{create_audit_report}
\alias{list_audit_reports}
\alias{get_audit_report}
\alias{revoke_audit_report}
\alias{open_audit_report}
\title{3-Line Shareable Cohort Marker Audit Reports (Seurat, SCE & Scanpy Tables)}
\usage{
genular_audit(
  data,
  title = NULL,
  password = NULL,
  expires_in = "90d",
  context = "overall",
  baseline = "primary",
  gene_set = "all",
  cluster_col = NULL,
  donor_col = NULL,
  pseudobulk = NULL,
  assay = NULL,
  min_log2fc = 0.25,
  max_padj = 0.05,
  top_n_per_cluster = 100L,
  cluster_cell_map = NULL,
  notes = NULL,
  share = TRUE,
  shred_source_job = TRUE,
  open_browser = FALSE
)

audit(
  data,
  title = NULL,
  password = NULL,
  expires_in = "90d",
  context = "overall",
  baseline = "primary",
  gene_set = "all",
  cluster_col = NULL,
  donor_col = NULL,
  pseudobulk = NULL,
  assay = NULL,
  min_log2fc = 0.25,
  max_padj = 0.05,
  top_n_per_cluster = 100L,
  cluster_cell_map = NULL,
  notes = NULL,
  share = TRUE,
  shred_source_job = TRUE,
  open_browser = FALSE
)

create_audit_report(
  job_id,
  title = NULL,
  password = NULL,
  expires_in = "90d",
  notes = NULL,
  delta_csi_job_id = NULL,
  source_tool = "r_sdk",
  input_stats = NULL,
  shred_source_job = TRUE,
  passphrase = NULL
)

list_audit_reports(limit = 50L)

get_audit_report(slug, password = NULL)

revoke_audit_report(report)

open_audit_report(report)
}
\arguments{
\item{data}{A \code{data.frame} / \code{tibble} from \code{Seurat::FindAllMarkers()} or Scanpy \code{rank_genes_groups}, a \code{Seurat} object, a \code{SingleCellExperiment} object, a named list of cluster marker vectors, or a path to a CSV/TSV file.}

\item{title}{Optional report title displayed on the shareable web report.}

\item{password}{Optional password (4-128 characters) to password-protect the shareable report URL.}

\item{expires_in}{Character link retention window: \code{"7d"}, \code{"30d"}, \code{"90d"} (default), \code{"365d"}, or \code{"never"}.}

\item{context}{Character reference CSI context (default \code{"overall"}).}

\item{baseline}{Character CSI baseline (\code{"primary"}, \code{"sibling"}, \code{"lineage"}, \code{"broad"}).}

\item{gene_set}{Character \code{"all"} or \code{"protein_coding"}.}

\item{cluster_col}{Optional metadata column name holding cluster IDs.}

\item{donor_col}{Optional donor metadata column to also compute donor-replicated Delta-CSI.}

\item{pseudobulk}{Optional donor-by-cluster CP10K pseudobulk \code{data.frame}.}

\item{assay}{Optional assay name for \code{Seurat} or \code{SingleCellExperiment}.}

\item{min_log2fc}{Numeric minimum positive log2 fold change retained locally (default \code{0.25}).}

\item{max_padj}{Numeric maximum adjusted p-value retained locally (default \code{0.05}).}

\item{top_n_per_cluster}{Integer maximum top markers retained per cluster (default \code{100L}).}

\item{cluster_cell_map}{Optional named list/vector mapping cluster names to canonical Cell Ontology IDs.}

\item{notes}{Optional plain-text notes shown in the report header.}

\item{share}{Logical; publish a shareable report link on \code{genular.atomic-lab.org} (\code{TRUE} default).}

\item{shred_source_job}{Logical; immediately crypto-shred the transient compute job after persisting the report snapshot (\code{TRUE} default).}

\item{open_browser}{Logical; open the published report URL in the system browser (\code{FALSE} default).}

\item{job_id}{Character completed Cohort job identifier.}

\item{delta_csi_job_id}{Optional companion completed \code{cohort_csi_scorer} job ID.}

\item{source_tool}{Character source label (\code{"seurat"}, \code{"scanpy"}, \code{"r_sdk"}).}

\item{input_stats}{Optional list of input filtering stats.}

\item{passphrase}{Optional zero-knowledge passphrase for encrypted source job.}

\item{limit}{Integer maximum reports to list (default \code{50L}).}

\item{slug}{Character report slug (\code{aud_...}).}

\item{report}{A \code{genular_audit_report} object or report slug string (\code{aud_...}).}
}
\value{
An S3 \code{genular_audit_report} list containing \code{$url}, \code{$slug}, \code{$title}, \code{$password_protected}, \code{$retention}, \code{$delta_csi_mode}, \code{$markers}, \code{$clusters}, \code{$replicated}, \code{$cohort_specific}, \code{$artifacts}, \code{$clean_markers}, \code{$donor_shifts}, \code{$summary}, and \code{$provenance}.
}
\description{
Audits differentially expressed cluster markers from \code{Seurat::FindAllMarkers()}, Scanpy \code{rank_genes_groups} exports, or directly from a \code{Seurat} / \code{SingleCellExperiment} object against Genular's calibrated Cell Significance Index (CSI) atlas and returns a shareable web report URL on \code{https://genular.atomic-lab.org/audit/<slug>}.
}
\examples{
\dontrun{
library(genular)
markers <- Seurat::FindAllMarkers(seurat_obj, only.pos = TRUE)
report <- genular::audit(markers, title = "COVID-19 PBMC Cohort", password = "optional")
report$url
}
}
\author{
Ivan Tomic (\email{ivan@atomic-lab.org}), Adriana Tomic (\email{adriana@atomic-lab.org}), aTomic Laboratory
}
