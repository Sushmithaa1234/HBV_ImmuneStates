###############################################################################
# HBV LIVER scRNA-seq PROJECT
# PHASE 8: CELLCHAT INPUT AUDIT AND PREPARATION
#
# This script audits the Phase 3 global Seurat object, validates its 23
# sample-specific RNA data layers, joins those layers on a separate working
# copy, checks exact expression preservation, audits CellChat gene/database
# compatibility and donor/cell-type representation, and saves the Phase 8
# working object.
#
# This is NOT the CellChat inference script. It does not calculate
# ligand-receptor communication.
#
# Expression remains the supplied processed log-CP10K representation.
# No raw counts are reconstructed, no extra normalization is performed,
# and no cells are removed.
#
# Run from the project root: D:/HBV scRNA
###############################################################################

# 0. Initialisation -----------------------------------------------------------

rm(list = ls())
gc()
set.seed(123)
options(stringsAsFactors = FALSE, scipen = 999)

cat("\nPHASE 8 — CELLCHAT INPUT AUDIT AND PREPARATION\n")

# 1. Paths --------------------------------------------------------------------

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

if (!grepl("/HBV scRNA$", project_root, ignore.case = TRUE)) {
  stop("Set the working directory to the HBV project root: D:/HBV scRNA")
}

rds_dir <- file.path(project_root, "results", "rds_objects")
audit_dir <- file.path(project_root, "results", "tables", "Phase 8", "Input_Audit")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

phase3_input <- file.path(rds_dir, "phase3_final_full_dataset.rds")
phase8_output <- file.path(rds_dir, "phase8_global_joined_expression.rds")

if (!file.exists(phase3_input)) stop("Phase 3 object not found: ", phase3_input)

# 2. Packages -----------------------------------------------------------------

required_packages <- c(
  "Seurat", "SeuratObject", "Matrix", "dplyr",
  "tidyr", "tibble", "CellChat"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages)) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(CellChat)
})

write.csv(
  data.frame(
    Package = required_packages,
    Version = vapply(
      required_packages,
      function(x) as.character(packageVersion(x)),
      character(1)
    )
  ),
  file.path(audit_dir, "phase8_package_versions.csv"),
  row.names = FALSE
)

# 3. Load and validate Phase 3 object -----------------------------------------

seurat_global <- readRDS(phase3_input)

if (!inherits(seurat_global, "Seurat")) {
  stop("The Phase 3 RDS does not contain a Seurat object.")
}

EXPECTED_GENES <- 24452L
EXPECTED_CELLS <- 106592L
ASSAY <- "RNA"

if (nrow(seurat_global) != EXPECTED_GENES ||
    ncol(seurat_global) != EXPECTED_CELLS) {
  stop(
    "Unexpected object dimensions. Expected 24,452 genes x 106,592 cells; got ",
    nrow(seurat_global), " x ", ncol(seurat_global), "."
  )
}

if (!ASSAY %in% Assays(seurat_global)) stop("RNA assay is missing.")

STATE_COL <- "Phase"
DONOR_COL <- "Donor"
CELLTYPE_COL <- "Final_Cell_Type"
SAMPLE_COL <- "GSM"

required_metadata <- c(STATE_COL, DONOR_COL, CELLTYPE_COL, SAMPLE_COL)
missing_metadata <- setdiff(required_metadata, colnames(seurat_global@meta.data))

if (length(missing_metadata)) {
  stop("Missing metadata columns: ", paste(missing_metadata, collapse = ", "))
}

metadata <- seurat_global@meta.data

audit_metadata <- data.frame(
  Cell_ID = rownames(metadata),
  Clinical_State = as.character(metadata[[STATE_COL]]),
  Donor = as.character(metadata[[DONOR_COL]]),
  Cell_Type = as.character(metadata[[CELLTYPE_COL]]),
  GSM = as.character(metadata[[SAMPLE_COL]])
)

if (anyNA(audit_metadata)) stop("Missing values found in required metadata.")

expected_states <- c("AC", "AR", "IA", "IT", "NL")
if (!setequal(unique(audit_metadata$Clinical_State), expected_states)) {
  stop("Clinical-state labels do not match AC, AR, IA, IT, NL.")
}

# 4. Metadata summaries --------------------------------------------------------

state_counts <- audit_metadata %>%
  count(Clinical_State, name = "Cell_Count") %>%
  arrange(match(Clinical_State, expected_states))

donor_counts <- audit_metadata %>%
  distinct(Clinical_State, Donor) %>%
  count(Clinical_State, name = "Donor_Count") %>%
  arrange(match(Clinical_State, expected_states))

celltype_counts <- audit_metadata %>%
  count(Cell_Type, name = "Cell_Count") %>%
  arrange(desc(Cell_Count))

cells_by_type_state <- audit_metadata %>%
  count(Cell_Type, Clinical_State, name = "Cell_Count") %>%
  complete(
    Cell_Type,
    Clinical_State = expected_states,
    fill = list(Cell_Count = 0L)
  ) %>%
  arrange(Cell_Type, match(Clinical_State, expected_states))

cells_by_donor <- audit_metadata %>%
  count(Clinical_State, Donor, name = "Cell_Count") %>%
  arrange(match(Clinical_State, expected_states), Donor)

write.csv(audit_metadata, file.path(audit_dir, "phase8_cell_metadata_audit.csv"), row.names = FALSE)
write.csv(state_counts, file.path(audit_dir, "cell_counts_by_clinical_state.csv"), row.names = FALSE)
write.csv(donor_counts, file.path(audit_dir, "donor_counts_by_clinical_state.csv"), row.names = FALSE)
write.csv(celltype_counts, file.path(audit_dir, "cell_counts_by_cell_type.csv"), row.names = FALSE)
write.csv(cells_by_type_state, file.path(audit_dir, "cell_counts_by_type_and_state.csv"), row.names = FALSE)
write.csv(cells_by_donor, file.path(audit_dir, "cell_counts_by_donor.csv"), row.names = FALSE)

cat("\nCell counts by state:\n")
print(state_counts)
cat("\nDonor counts by state:\n")
print(donor_counts)

# 5. Audit sample-specific RNA layers -----------------------------------------

rna_layers <- Layers(seurat_global[[ASSAY]])
data_layers <- grep("^data\\.", rna_layers, value = TRUE)

if (length(data_layers) != 23L) {
  stop("Expected 23 sample-specific data layers; found ", length(data_layers), ".")
}

layer_details <- lapply(data_layers, function(layer_name) {
  x <- LayerData(seurat_global, assay = ASSAY, layer = layer_name)
  values <- if (inherits(x, "sparseMatrix")) x@x else as.vector(x)
  
  data.frame(
    Layer = layer_name,
    Genes = nrow(x),
    Cells = ncol(x),
    Stored_Nonzero_Values = length(values),
    Minimum_Stored_Value = if (length(values)) min(values) else NA_real_,
    Maximum_Stored_Value = if (length(values)) max(values) else NA_real_
  )
}) %>% bind_rows()

write.csv(layer_details, file.path(audit_dir, "expression_layer_details.csv"), row.names = FALSE)

reference_genes <- rownames(
  LayerData(seurat_global, assay = ASSAY, layer = data_layers[1])
)

gene_order_audit <- lapply(data_layers, function(layer_name) {
  genes <- rownames(LayerData(seurat_global, assay = ASSAY, layer = layer_name))
  data.frame(
    Layer = layer_name,
    Same_Gene_Set = setequal(reference_genes, genes),
    Identical_Gene_Order = identical(reference_genes, genes)
  )
}) %>% bind_rows()

write.csv(gene_order_audit, file.path(audit_dir, "expression_layer_gene_order_audit.csv"), row.names = FALSE)

if (!all(gene_order_audit$Same_Gene_Set) ||
    !all(gene_order_audit$Identical_Gene_Order)) {
  stop("Gene identifiers/order differ across RNA data layers.")
}

layer_cells <- lapply(data_layers, function(layer_name) {
  colnames(LayerData(seurat_global, assay = ASSAY, layer = layer_name))
})
all_layer_cells <- unlist(layer_cells, use.names = FALSE)

if (anyDuplicated(all_layer_cells)) stop("Duplicate cell membership across layers.")
if (!setequal(all_layer_cells, colnames(seurat_global))) {
  stop("The 23 layers do not cover exactly the cells in the global object.")
}
if (anyDuplicated(reference_genes) || anyNA(reference_genes) || any(!nzchar(reference_genes))) {
  stop("Gene identifiers are duplicated, missing, or empty.")
}

write.csv(
  data.frame(
    Object_Cells = ncol(seurat_global),
    Layer_Cell_Entries = length(all_layer_cells),
    Unique_Layer_Cells = length(unique(all_layer_cells)),
    All_Object_Cells_Covered = setequal(all_layer_cells, colnames(seurat_global))
  ),
  file.path(audit_dir, "expression_layer_coverage.csv"),
  row.names = FALSE
)

# 6. Sample-to-layer identity --------------------------------------------------

layer_identity_audit <- lapply(data_layers, function(layer_name) {
  expected_gsm <- sub("^data\\.", "", layer_name)
  cells <- colnames(LayerData(seurat_global, assay = ASSAY, layer = layer_name))
  layer_meta <- metadata[cells, , drop = FALSE]
  
  observed_gsm <- unique(as.character(layer_meta[[SAMPLE_COL]]))
  observed_donor <- unique(as.character(layer_meta[[DONOR_COL]]))
  observed_state <- unique(as.character(layer_meta[[STATE_COL]]))
  
  data.frame(
    Layer = layer_name,
    Expected_GSM = expected_gsm,
    Observed_GSM = paste(observed_gsm, collapse = ";"),
    GSM_Match = length(observed_gsm) == 1L && identical(observed_gsm, expected_gsm),
    Number_of_Donors = length(observed_donor),
    Donor = paste(observed_donor, collapse = ";"),
    Number_of_Clinical_States = length(observed_state),
    Clinical_State = paste(observed_state, collapse = ";")
  )
}) %>% bind_rows()

write.csv(
  layer_identity_audit,
  file.path(audit_dir, "expression_layer_sample_identity_audit.csv"),
  row.names = FALSE
)

if (!all(layer_identity_audit$GSM_Match)) stop("A data layer does not match its GSM metadata.")
if (!all(layer_identity_audit$Number_of_Donors == 1L) ||
    !all(layer_identity_audit$Number_of_Clinical_States == 1L)) {
  stop("A data layer contains more than one donor or clinical state.")
}

# 7. Join layers on a separate working copy -----------------------------------

cat("\nJoining the 23 RNA data layers on a separate working copy...\n")

seurat_cellchat <- seurat_global
seurat_cellchat <- JoinLayers(seurat_cellchat, assay = ASSAY)

if (!"data" %in% Layers(seurat_cellchat[[ASSAY]])) {
  stop("Joined RNA data layer was not created.")
}

joined_expression <- LayerData(seurat_cellchat, assay = ASSAY, layer = "data")

if (nrow(joined_expression) != EXPECTED_GENES ||
    ncol(joined_expression) != EXPECTED_CELLS) {
  stop("Joined expression matrix dimensions are incorrect.")
}
if (!identical(rownames(joined_expression), rownames(seurat_global))) {
  stop("Gene identifiers/order changed during joining.")
}
if (!setequal(colnames(joined_expression), colnames(seurat_global))) {
  stop("Cell identifiers changed during joining.")
}
if (!inherits(joined_expression, "sparseMatrix")) {
  stop("Joined expression matrix is not sparse; inspect before proceeding.")
}
if (any(!is.finite(joined_expression@x))) stop("Non-finite expression values found.")
if (any(joined_expression@x < 0)) stop("Negative stored expression values found.")

# 8. Exact expression preservation --------------------------------------------

cat("Checking exact expression preservation...\n")

expression_preservation <- lapply(data_layers, function(layer_name) {
  original <- LayerData(seurat_global, assay = ASSAY, layer = layer_name)
  sample_cells <- colnames(original)
  joined_sample <- joined_expression[, sample_cells, drop = FALSE]
  
  data.frame(
    Layer = layer_name,
    Cells = ncol(original),
    Genes = nrow(original),
    Exact_Value_Match = isTRUE(all.equal(
      original,
      joined_sample,
      tolerance = 0,
      check.attributes = FALSE
    ))
  )
}) %>% bind_rows()

write.csv(
  expression_preservation,
  file.path(audit_dir, "expression_layer_join_preservation_audit.csv"),
  row.names = FALSE
)

if (!all(expression_preservation$Exact_Value_Match)) {
  stop("Expression preservation failed for at least one layer.")
}
cat("PASS: all 23 layers are numerically identical after joining.\n")

# 9. CellChat database compatibility ------------------------------------------

cellchat_db <- CellChatDB.human

if (is.null(cellchat_db$interaction) || is.null(cellchat_db$geneInfo)) {
  stop("Unexpected structure in CellChatDB.human.")
}

dataset_genes <- rownames(joined_expression)
database_symbols <- unique(as.character(cellchat_db$geneInfo$Symbol))
database_symbols <- database_symbols[!is.na(database_symbols) & nzchar(database_symbols)]
matched_database_genes <- intersect(dataset_genes, database_symbols)

database_gene_summary <- data.frame(
  Metric = c(
    "Dataset genes",
    "Unique CellChat database gene symbols",
    "Matched gene symbols",
    "Unmatched dataset gene symbols",
    "Percentage of dataset genes matched"
  ),
  Value = c(
    length(dataset_genes),
    length(database_symbols),
    length(matched_database_genes),
    length(setdiff(dataset_genes, database_symbols)),
    round(100 * length(matched_database_genes) / length(dataset_genes), 2)
  )
)

write.csv(
  database_gene_summary,
  file.path(audit_dir, "cellchat_database_gene_compatibility.csv"),
  row.names = FALSE
)

signalling_genes <- unique(as.character(CellChat::extractGene(cellchat_db)))
signalling_genes <- signalling_genes[!is.na(signalling_genes) & nzchar(signalling_genes)]
matched_signalling_genes <- intersect(dataset_genes, signalling_genes)

signalling_gene_summary <- data.frame(
  Metric = c(
    "Unique CellChat signalling genes",
    "Signalling genes present in dataset",
    "Signalling genes absent from dataset",
    "Percentage of signalling genes represented"
  ),
  Value = c(
    length(signalling_genes),
    length(matched_signalling_genes),
    length(setdiff(signalling_genes, dataset_genes)),
    round(100 * length(matched_signalling_genes) / length(signalling_genes), 2)
  )
)

write.csv(
  signalling_gene_summary,
  file.path(audit_dir, "cellchat_signalling_gene_compatibility.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(Gene = matched_signalling_genes),
  file.path(audit_dir, "cellchat_detected_signalling_genes.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(Gene = setdiff(signalling_genes, dataset_genes)),
  file.path(audit_dir, "cellchat_missing_signalling_genes.csv"),
  row.names = FALSE
)

# 10. Expression representation summary ---------------------------------------

expression_values <- joined_expression@x

expression_summary <- data.frame(
  Metric = c(
    "Matrix class", "Genes", "Cells", "Stored nonzero values",
    "Minimum stored nonzero value", "Median stored nonzero value",
    "Maximum stored value", "Negative stored values", "Non-finite stored values"
  ),
  Value = c(
    paste(class(joined_expression), collapse = ";"),
    nrow(joined_expression),
    ncol(joined_expression),
    length(expression_values),
    min(expression_values),
    median(expression_values),
    max(expression_values),
    sum(expression_values < 0),
    sum(!is.finite(expression_values))
  )
)

write.csv(
  expression_summary,
  file.path(audit_dir, "cellchat_expression_representation_audit.csv"),
  row.names = FALSE
)

# 11. Population and donor representation -------------------------------------

population_by_state <- audit_metadata %>%
  count(Clinical_State, Cell_Type, name = "Cell_Count") %>%
  complete(
    Clinical_State = expected_states,
    Cell_Type,
    fill = list(Cell_Count = 0L)
  ) %>%
  arrange(Cell_Type, match(Clinical_State, expected_states))

population_by_donor <- audit_metadata %>%
  count(Clinical_State, Donor, Cell_Type, name = "Cell_Count")

donor_lookup <- audit_metadata %>% distinct(Clinical_State, Donor)
celltype_lookup <- sort(unique(audit_metadata$Cell_Type))

complete_donor_population <- tidyr::crossing(
  donor_lookup,
  tibble::tibble(Cell_Type = celltype_lookup)
) %>%
  left_join(
    population_by_donor,
    by = c("Clinical_State", "Donor", "Cell_Type")
  ) %>%
  dplyr::mutate(Cell_Count = replace_na(Cell_Count, 0L)) %>%
  dplyr::arrange(Cell_Type, match(Clinical_State, expected_states), Donor)

complete_donor_coverage <- complete_donor_population %>%
  group_by(Clinical_State, Cell_Type) %>%
  summarise(
    Total_Donors = n(),
    Donors_With_Cells = sum(Cell_Count > 0),
    Donors_With_At_Least_10_Cells = sum(Cell_Count >= 10),
    Total_Cells = sum(Cell_Count),
    Minimum_Cells_Per_Donor = min(Cell_Count),
    Median_Cells_Per_Donor = median(Cell_Count),
    Maximum_Cells_Per_Donor = max(Cell_Count),
    .groups = "drop"
  ) %>%
  arrange(Cell_Type, match(Clinical_State, expected_states))

write.csv(population_by_state, file.path(audit_dir, "cellchat_population_counts_by_state.csv"), row.names = FALSE)
write.csv(population_by_donor, file.path(audit_dir, "cellchat_population_counts_by_donor.csv"), row.names = FALSE)
write.csv(complete_donor_population, file.path(audit_dir, "cellchat_complete_donor_population_counts.csv"), row.names = FALSE)
write.csv(complete_donor_coverage, file.path(audit_dir, "cellchat_complete_donor_coverage_summary.csv"), row.names = FALSE)

# 12. CellChat API audit -------------------------------------------------------

functions_to_check <- c(
  "createCellChat", "subsetData", "identifyOverExpressedGenes",
  "identifyOverExpressedInteractions", "computeCommunProb",
  "filterCommunication", "computeCommunProbPathway", "aggregateNet",
  "subsetCommunication", "mergeCellChat", "compareInteractions"
)

cellchat_api_audit <- lapply(functions_to_check, function(function_name) {
  available <- exists(
    function_name,
    envir = asNamespace("CellChat"),
    inherits = FALSE
  )
  
  if (!available) {
    return(data.frame(
      Function = function_name,
      Available = FALSE,
      Arguments = NA_character_
    ))
  }
  
  fn <- get(function_name, envir = asNamespace("CellChat"))
  data.frame(
    Function = function_name,
    Available = TRUE,
    Arguments = paste(names(formals(fn)), collapse = ", ")
  )
}) %>% bind_rows()

write.csv(
  cellchat_api_audit,
  file.path(audit_dir, "cellchat_api_audit.csv"),
  row.names = FALSE
)

if (!all(cellchat_api_audit$Available)) {
  stop("One or more expected CellChat functions are unavailable.")
}

# 13. Save Phase 8 working object ---------------------------------------------

saveRDS(seurat_cellchat, phase8_output)
if (!file.exists(phase8_output)) stop("Failed to save the Phase 8 joined object.")

writeLines(
  capture.output(sessionInfo()),
  file.path(audit_dir, "phase8_input_audit_sessionInfo.txt")
)

cat("\n============================================================\n")
cat("PHASE 8 INPUT AUDIT AND PREPARATION COMPLETED\n")
cat("Genes: ", nrow(seurat_cellchat), "\n", sep = "")
cat("Cells: ", ncol(seurat_cellchat), "\n", sep = "")
cat("Clinical states: ", length(unique(audit_metadata$Clinical_State)), "\n", sep = "")
cat("Donors: ", length(unique(audit_metadata$Donor)), "\n", sep = "")
cat("Cell types: ", length(unique(audit_metadata$Cell_Type)), "\n", sep = "")
cat("Sample-specific data layers: ", length(data_layers), "\n", sep = "")
cat("Exact expression preservation: ", all(expression_preservation$Exact_Value_Match), "\n", sep = "")
cat("No cells removed; no expression values modified or renormalised.\n")
cat("No CellChat inference performed by this script.\n")
cat("Saved object: ", phase8_output, "\n", sep = "")
cat("============================================================\n")

