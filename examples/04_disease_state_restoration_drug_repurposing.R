# Recipe 04: Same-Organ Disease-to-Health State Restoration & 12-Organ Dose Simulation.
#
# Contrasts matched adult cell types strictly inside the same anatomical organ (Disease vs.
# Healthy CSI shift) to rank directional clinical compounds, inspect drug mechanisms and
# target modality routing, and simulate Hill target occupancy vs. 12-organ single-cell hazard.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/04_disease_state_restoration_drug_repurposing.R

library(genular)

# 1. Ulcerative Colitis (MONDO0005101) in Colon (UBERON0001155)
cat("=== 1. Same-Organ State Restoration: Ulcerative Colitis in Colon ===\n")
uc_drugs <- get_restoration_drugs(
  "MONDO0005101",
  tissue_id = "UBERON0001155",
  min_phase = 2,
  max_drugs = 8L
)
cols_uc <- intersect(
  c("name", "chembl_id", "max_phase", "molecule_type", "restoration_score", "primary_action_type", "worst_vital_organ"),
  names(uc_drugs)
)
print(head(as.data.frame(uc_drugs[, cols_uc, drop = FALSE]), 6L), row.names = FALSE)

# 2. Pulmonary Fibrosis (MONDO0002771) in Lung (UBERON0002048)
cat("\n=== 2. Same-Organ State Restoration: Pulmonary Fibrosis in Lung ===\n")
pf_drugs <- get_restoration_drugs(
  "MONDO0002771",
  tissue_id = "UBERON0002048",
  min_phase = 2,
  max_drugs = 8L
)
cols_pf <- intersect(
  c("name", "chembl_id", "max_phase", "molecule_type", "restoration_score", "primary_action_type", "worst_vital_organ"),
  names(pf_drugs)
)
print(head(as.data.frame(pf_drugs[, cols_pf, drop = FALSE]), 6L), row.names = FALSE)

# 3. Compare therapeutic window across top Ulcerative Colitis candidates (10 nM vs. 100 nM)
cat("\n=== 3. Clinical Profiles & 12-Organ Hill Dose-Response Comparison ===\n")
n_cmp <- min(3L, nrow(uc_drugs))
for (i in seq_len(n_cmp)) {
  cid <- as.character(uc_drugs$chembl_id[[i]])
  nm <- as.character(uc_drugs$name[[i]])
  ph <- as.integer(uc_drugs$max_phase[[i]])
  prof <- get_drug_profile(cid)
  sim10 <- simulate_drug_dose(cid, conc_nm = 10)
  sim100 <- simulate_drug_dose(cid, conc_nm = 100)
  cat(sprintf(
    "  %-12s (%s) | Phase=%d | Approved=%s | pEC50=%s | pTD25_vital=%s | Vital hazard @10nM=%s%% / @100nM=%s%%\n",
    nm, cid, ph, prof$is_approved %||% NA,
    sim10$pEC50_primary %||% NA, sim10$pTD25_vital %||% "Cleared",
    sim10$max_vital_hazard_pct %||% NA, sim100$max_vital_hazard_pct %||% NA
  ))
}

# 4. Target modality routing for IL1B (canonical mucosal inflammatory cytokine)
cat("\n=== 4. Target Modality Routing: IL1B ===\n")
mod <- get_gene_modality("IL1B")
drugs_list <- mod$drugs %||% list()
top_drug_names <- vapply(head(drugs_list, 5L), function(d) as.character(d$name %||% d$chembl_id %||% ""), character(1))
cat(sprintf(
  "Gene=IL1B | Tractable domain=%s | Cytoprotective=%s | Indexed clinical drugs=%d (%s)\n",
  mod$has_tractable_domain %||% NA, mod$is_cytoprotective %||% NA,
  length(drugs_list), paste(top_drug_names, collapse = ", ")
))
