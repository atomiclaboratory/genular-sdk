\name{extract_seurat_donor_pseudobulk}
\alias{extract_seurat_donor_pseudobulk}
\alias{extract_sce_donor_pseudobulk}
\title{Extract Local Donor-by-Cluster CP10K Pseudobulk from Seurat or SCE}
\usage{
extract_seurat_donor_pseudobulk(object, donor_col, cluster_col = NULL, assay = NULL, min_cells = 5L, max_genes = 3000L)
extract_sce_donor_pseudobulk(sce, donor_col, cluster_col = "cluster", assay = NULL, min_cells = 5L, max_genes = 3000L)
}
\arguments{
\item{object}{A \code{Seurat} object.}
\item{sce}{A \code{SingleCellExperiment} or \code{SummarizedExperiment} object.}
\item{donor_col}{Metadata column holding donor / biological replicate IDs.}
\item{cluster_col}{Metadata column holding cluster labels.}
\item{assay}{Optional assay name.}
\item{min_cells}{Minimum cells per (donor, cluster) group.}
\item{max_genes}{Maximum expressed genes retained.}
}
\value{
A tidy \code{tibble} with columns \code{donor_id}, \code{cluster}, \code{gene}, \code{mean_cp10k}, \code{n_detected}, and \code{n_cells}.
}
\description{
Computes zero-preserving CP10K donor-by-cluster expression means and detection counts locally so raw patient single-cell matrices never leave the researcher's workstation.
}
