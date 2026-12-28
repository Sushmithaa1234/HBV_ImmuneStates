̥###############################################################################
# PHASE 8B — COMPLETE CELLCHAT WORKFLOW
#
# Dataset: GSE182159 (liver)
# CellChat version: 1.6.1
#
# Clinical states: AC, AR, IA, IT, NL
#
# INPUT:
#   results/rds_objects/phase8_global_joined_expression.rds
#   results/rds_objects/phase8_cellchat_AC_nboot100_benchmark.rds
#
# OUTPUT:
#   Five state-specific CellChat objects
#   One merged CellChat object
#   Ligand-receptor tables
#   Pathway tables
#   Network summaries
#   Comparative figures
#   Session information
#
# PARAMETERS:
#   nboot = 100
#   min.cells = 10
#   type = "triMean"
#   population.size = FALSE
#   distance.use = FALSE
#   raw.use = TRUE
#   seed.use = 1
#   Two workers for communication probability inference
#
# IMPORTANT:
#   Expression is processed log-CP10K, not raw UMI counts.
#   No raw counts are reconstructed.
#   No additional normalization is performed.
#   CellChat predictions are not experimental evidence.
#   Cross-state comparisons are descriptive, not donor-level tests.
###############################################################################


###############################################################################
# 0. PROJECT CONFIGURATION
###############################################################################

PROJECT_ROOT <- "D:/HBV scRNA"

INPUT_RDS <- file.path(
  PROJECT_ROOT,
  "results", "rds_objects",
  "phase8_global_joined_expression.rds"
)

AC_BENCHMARK_RDS <- file.path(
  PROJECT_ROOT,
  "results", "rds_objects",
  "phase8_cellchat_AC_nboot100_benchmark.rds"
)

RDS_DIR <- file.path(
  PROJECT_ROOT,
  "results", "rds_objects"
)

TABLE_DIR <- file.path(
  PROJECT_ROOT,
  "results", "tables",
  "Phase 8", "Final_CellChat"
)

FIGURE_DIR <- file.path(
  PROJECT_ROOT,
  "results", "figures",
  "Phase 8", "Final_CellChat"
)

LOG_DIR <- file.path(
  PROJECT_ROOT,
  "results", "logs",
  "Phase 8"
)

dir.create(RDS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(PROJECT_ROOT)) {
  stop("Project directory not found.")
}

if (!file.exists(INPUT_RDS)) {
  stop("Prepared Phase 8 input object not found.")
}

if (!file.exists(AC_BENCHMARK_RDS)) {
  stop("Existing AC benchmark object not found.")
}


###############################################################################
# 1. PARAMETERS
###############################################################################

CLINICAL_STATES <- c("AC", "AR", "IA", "IT", "NL")

SELECTED_CELL_TYPES <- c(
  "CD8_T",
  "MAIT",
  "NK",
  "CD4_T",
  "B_Cell",
  "Dendritic_Cell",
  "Monocyte_Myeloid"
)

NBOOT <- 100L
N_WORKERS <- 2L
MIN_CELLS <- 10L

AVERAGE_METHOD <- "triMean"
POPULATION_SIZE <- FALSE
DISTANCE_USE <- FALSE
RAW_USE <- TRUE
SEED_USE <- 1L

set.seed(20261127)

options(
  future.globals.maxSize = 8 * 1024^3
)

future::plan(future::sequential)


###############################################################################
# 2. PACKAGE CHECKS
###############################################################################

required_packages <- c(
  "Seurat",
  "SeuratObject",
  "CellChat",
  "future",
  "future.apply",
  "Matrix",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(CellChat)
  library(future)
  library(future.apply)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

message(
  "CellChat version: ",
  as.character(packageVersion("CellChat"))
)


###############################################################################
# 3. SAVE PARAMETER RECORD
###############################################################################

parameters <- tibble::tibble(
  Parameter = c(
    "CellChat_version",
    "Clinical_states",
    "Cell_populations",
    "Database",
    "nboot",
    "seed.use",
    "min.cells",
    "type",
    "raw.use",
    "population.size",
    "distance.use",
    "Workers"
  ),
  Value = c(
    as.character(packageVersion("CellChat")),
    paste(CLINICAL_STATES, collapse = "; "),
    paste(SELECTED_CELL_TYPES, collapse = "; "),
    "CellChatDB.human",
    as.character(NBOOT),
    as.character(SEED_USE),
    as.character(MIN_CELLS),
    AVERAGE_METHOD,
    as.character(RAW_USE),
    as.character(POPULATION_SIZE),
    as.character(DISTANCE_USE),
    as.character(N_WORKERS)
  )
)

write.csv(
  parameters,
  file.path(TABLE_DIR, "Phase8_parameters.csv"),
  row.names = FALSE
)


###############################################################################
# 4. LOAD GLOBAL OBJECT
###############################################################################

message("Loading prepared global Seurat object...")

global_obj <- readRDS(INPUT_RDS)

if (!inherits(global_obj, "Seurat")) {
  stop("Input is not a Seurat object.")
}

required_metadata <- c(
  "Phase",
  "Donor",
  "Final_Cell_Type",
  "GSM"
)

if (!all(required_metadata %in% colnames(global_obj[[]]))) {
  stop("Required metadata columns are missing.")
}

if (!"RNA" %in% Assays(global_obj)) {
  stop("RNA assay is missing.")
}

if (!identical(
  rownames(global_obj[[]]),
  colnames(global_obj)
)) {
  stop("Metadata and cell-name alignment failed.")
}

message(
  "Loaded ",
  nrow(global_obj), " genes and ",
  ncol(global_obj), " cells."
)


###############################################################################
# 5. POPULATION REPRESENTATION AUDIT
###############################################################################

population_counts <- global_obj[[]] %>%
  dplyr::filter(
    Phase %in% CLINICAL_STATES,
    Final_Cell_Type %in% SELECTED_CELL_TYPES
  ) %>%
  dplyr::count(
    Phase,
    Final_Cell_Type,
    name = "Cell_Count"
  )

population_counts <- tidyr::crossing(
  Phase = CLINICAL_STATES,
  Final_Cell_Type = SELECTED_CELL_TYPES
) %>%
  dplyr::left_join(
    population_counts,
    by = c("Phase", "Final_Cell_Type")
  ) %>%
  dplyr::mutate(
    Cell_Count = tidyr::replace_na(Cell_Count, 0L)
  ) %>%
  dplyr::arrange(
    match(Phase, CLINICAL_STATES),
    match(Final_Cell_Type, SELECTED_CELL_TYPES)
  )

write.csv(
  population_counts,
  file.path(TABLE_DIR, "Population_counts_by_state.csv"),
  row.names = FALSE
)

print(population_counts, n = Inf)

# Stop before analysis if any selected population is too small.
if (any(population_counts$Cell_Count < MIN_CELLS)) {
  stop(
    "At least one selected population has fewer than ",
    MIN_CELLS,
    " cells in a clinical state. Review the population count table."
  )
}

donor_counts <- global_obj[[]] %>%
  dplyr::filter(Phase %in% CLINICAL_STATES) %>%
  dplyr::distinct(Phase, Donor) %>%
  dplyr::count(Phase, name = "Donor_Count")

write.csv(
  donor_counts,
  file.path(TABLE_DIR, "Donor_counts_by_state.csv"),
  row.names = FALSE
)


###############################################################################
# 6. HELPER FUNCTIONS
###############################################################################

get_final_path <- function(state) {
  file.path(
    RDS_DIR,
    paste0("phase8_cellchat_", state, "_final.rds")
  )
}

get_precompute_path <- function(state) {
  file.path(
    RDS_DIR,
    paste0("phase8_cellchat_", state, "_precompute.rds")
  )
}

get_probability_path <- function(state) {
  file.path(
    RDS_DIR,
    paste0("phase8_cellchat_", state, "_probabilities.rds")
  )
}


###############################################################################
# 7. STATE-LEVEL RESULT EXPORT
###############################################################################

export_state_results <- function(cellchat, state) {
  
  message("Exporting results for ", state)
  
  state_table_dir <- file.path(TABLE_DIR, state)
  state_figure_dir <- file.path(FIGURE_DIR, state)
  
  dir.create(
    state_table_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  dir.create(
    state_figure_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # Ligand-receptor interactions.
  
  lr_results <- CellChat::subsetCommunication(
    cellchat
  )
  
  write.csv(
    lr_results,
    file.path(
      state_table_dir,
      paste0(state, "_ligand_receptor_results.csv")
    ),
    row.names = FALSE
  )
  
  # Pathway-level communication.
  
  pathway_results <- CellChat::subsetCommunication(
    cellchat,
    slot.name = "netP"
  )
  
  write.csv(
    pathway_results,
    file.path(
      state_table_dir,
      paste0(state, "_pathway_results.csv")
    ),
    row.names = FALSE
  )
  
  # Network count matrix.
  
  write.csv(
    as.data.frame.matrix(cellchat@net$count),
    file.path(
      state_table_dir,
      paste0(state, "_network_count_matrix.csv")
    ),
    row.names = TRUE
  )
  
  # Network weight matrix.
  
  write.csv(
    as.data.frame.matrix(cellchat@net$weight),
    file.path(
      state_table_dir,
      paste0(state, "_network_weight_matrix.csv")
    ),
    row.names = TRUE
  )
  
  # Sender and receiver summaries.
  
  weight_matrix <- cellchat@net$weight
  
  sender_receiver <- tibble::tibble(
    Cell_Type = rownames(weight_matrix),
    Outgoing_Weight = as.numeric(rowSums(weight_matrix)),
    Incoming_Weight = as.numeric(colSums(weight_matrix))
  )
  
  write.csv(
    sender_receiver,
    file.path(
      state_table_dir,
      paste0(state, "_sender_receiver_summary.csv")
    ),
    row.names = FALSE
  )
  
  # Cell population sizes for network plots.
  
  group_sizes <- as.numeric(table(cellchat@idents))
  
  names(group_sizes) <- levels(cellchat@idents)
  
  # Interaction count figure.
  
  grDevices::pdf(
    file.path(
      state_figure_dir,
      paste0(state, "_network_count.pdf")
    ),
    width = 9,
    height = 9
  )
  
  CellChat::netVisual_circle(
    cellchat@net$count,
    vertex.weight = group_sizes,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = paste(
      state,
      "Number of inferred interactions"
    )
  )
  
  grDevices::dev.off()
  
  # Communication weight figure.
  
  grDevices::pdf(
    file.path(
      state_figure_dir,
      paste0(state, "_network_weight.pdf")
    ),
    width = 9,
    height = 9
  )
  
  CellChat::netVisual_circle(
    cellchat@net$weight,
    vertex.weight = group_sizes,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = paste(
      state,
      "Aggregate communication probability"
    )
  )
  
  grDevices::dev.off()
  
  # Plot up to three pathways with the highest total information flow.
  
  if (
    !is.null(cellchat@netP$prob) &&
    length(cellchat@netP$pathways) > 0
  ) {
    
    pathway_prob <- cellchat@netP$prob
    
    pathway_flow <- vapply(
      seq_along(cellchat@netP$pathways),
      function(i) {
        sum(
          pathway_prob[, , i],
          na.rm = TRUE
        )
      },
      numeric(1)
    )
    
    top_pathways <- cellchat@netP$pathways[
      order(pathway_flow, decreasing = TRUE)
    ]
    
    top_pathways <- head(top_pathways, 3)
    
    for (pathway in top_pathways) {
      
      safe_name <- gsub(
        "[^A-Za-z0-9_-]",
        "_",
        pathway
      )
      
      grDevices::pdf(
        file.path(
          state_figure_dir,
          paste0(state, "_pathway_", safe_name, ".pdf")
        ),
        width = 9,
        height = 9
      )
      
      CellChat::netVisual_aggregate(
        cellchat,
        signaling = pathway,
        layout = "circle"
      )
      
      grDevices::dev.off()
    }
  }
  
  message("Export completed for ", state)
  
  invisible(TRUE)
}


###############################################################################
# 8. PROCESS ONE CLINICAL STATE
###############################################################################

process_cellchat_state <- function(state, global_obj) {
  
  message("")
  message("============================================================")
  message("PROCESSING STATE: ", state)
  message("============================================================")
  
  final_path <- get_final_path(state)
  precompute_path <- get_precompute_path(state)
  probability_path <- get_probability_path(state)
  
  future::plan(future::sequential)
  
  ###########################################################################
  # 8A. EXISTING FINAL OBJECT
  ###########################################################################
  
  if (file.exists(final_path)) {
    
    message("Final object already exists. Reusing it.")
    
    cellchat <- readRDS(final_path)
    
    # Recalculate centrality sequentially.
    cellchat <- CellChat::netAnalysis_computeCentrality(
      cellchat,
      slot.name = "netP"
    )
    
    saveRDS(cellchat, final_path)
    
    export_state_results(cellchat, state)
    
    rm(cellchat)
    gc()
    
    return(invisible(TRUE))
  }
  
  
  ###########################################################################
  # 8B. REUSE AC BENCHMARK
  ###########################################################################
  
  if (state == "AC") {
    
    message("Loading existing AC benchmark...")
    
    cellchat <- readRDS(AC_BENCHMARK_RDS)
    
    if (is.null(cellchat@net$prob)) {
      stop("AC benchmark does not contain communication probabilities.")
    }
    
    if (is.null(cellchat@net$count)) {
      stop("AC benchmark does not contain an aggregated network.")
    }
    
    if (is.null(cellchat@netP$prob)) {
      stop("AC benchmark does not contain pathway results.")
    }
    
    # Sequential recalculation avoids the previous future RNG warning.
    
    future::plan(future::sequential)
    
    cellchat <- CellChat::netAnalysis_computeCentrality(
      cellchat,
      slot.name = "netP"
    )
    
    saveRDS(cellchat, final_path)
    
    export_state_results(cellchat, state)
    
    rm(cellchat)
    gc()
    
    message("AC benchmark reused successfully.")
    
    return(invisible(TRUE))
  }
  
  
  ###########################################################################
  # 8C. LOAD PROBABILITY CHECKPOINT IF AVAILABLE
  ###########################################################################
  
  if (file.exists(probability_path)) {
    
    message("Loading probability checkpoint...")
    
    cellchat <- readRDS(probability_path)
    
    if (is.null(cellchat@net$prob)) {
      stop("Probability checkpoint is incomplete for ", state)
    }
    
  } else {
    
    #########################################################################
    # 8D. LOAD PRECOMPUTE CHECKPOINT OR CREATE CELLCHAT OBJECT
    #########################################################################
    
    if (file.exists(precompute_path)) {
      
      message("Loading precompute checkpoint...")
      
      cellchat <- readRDS(precompute_path)
      
    } else {
      
      message("Preparing expression and metadata for ", state)
      
      state_cells <- colnames(global_obj)[
        global_obj$Phase == state &
          global_obj$Final_Cell_Type %in% SELECTED_CELL_TYPES
      ]
      
      if (length(state_cells) == 0) {
        stop("No selected cells found for ", state)
      }
      
      state_obj <- subset(
        global_obj,
        cells = state_cells
      )
      
      if (!all(state_obj$Phase == state)) {
        stop("Clinical-state subset validation failed for ", state)
      }
      
      DefaultAssay(state_obj) <- "RNA"
      
      expr <- SeuratObject::GetAssayData(
        state_obj,
        assay = "RNA",
        layer = "data"
      )
      
      if (!identical(
        colnames(expr),
        colnames(state_obj)
      )) {
        stop("Expression matrix cell order mismatch for ", state)
      }
      
      if (any(!is.finite(expr))) {
        stop("Non-finite expression values detected for ", state)
      }
      
      if (any(expr < 0)) {
        stop("Negative expression values detected for ", state)
      }
      
      meta <- state_obj[[]]
      
      meta$CellChat_Group <- factor(
        as.character(meta$Final_Cell_Type),
        levels = SELECTED_CELL_TYPES
      )
      
      rownames(meta) <- colnames(state_obj)
      
      if (!identical(
        rownames(meta),
        colnames(expr)
      )) {
        stop("Metadata-expression alignment failed for ", state)
      }
      
      cellchat <- CellChat::createCellChat(
        object = expr,
        meta = meta,
        group.by = "CellChat_Group"
      )
      
      cellchat@DB <- CellChatDB.human
      
      rm(state_obj, expr, meta)
      gc()
      
      message("Running subsetData()...")
      
      cellchat <- CellChat::subsetData(cellchat)
      
      if (nrow(cellchat@data.signaling) == 0) {
        stop("No signalling genes detected for ", state)
      }
      
      message("Identifying overexpressed genes...")
      
      cellchat <- CellChat::identifyOverExpressedGenes(
        cellchat
      )
      
      message("Identifying overexpressed interactions...")
      
      cellchat <- CellChat::identifyOverExpressedInteractions(
        cellchat
      )
      
      saveRDS(
        cellchat,
        precompute_path
      )
      
      message("Precompute checkpoint saved.")
    }
    
    
    #########################################################################
    # 8E. COMPUTE COMMUNICATION PROBABILITIES
    #########################################################################
    
    message(
      "Computing communication probabilities for ",
      state,
      " using ", NBOOT, " permutations."
    )
    
    gc()
    
    start_time <- Sys.time()
    
    # Parallelise only the computationally expensive inference.
    future::plan(
      future::multisession,
      workers = N_WORKERS
    )
    
    cellchat <- tryCatch(
      {
        CellChat::computeCommunProb(
          cellchat,
          type = AVERAGE_METHOD,
          raw.use = RAW_USE,
          population.size = POPULATION_SIZE,
          distance.use = DISTANCE_USE,
          nboot = NBOOT,
          seed.use = SEED_USE
        )
      },
      finally = {
        future::plan(future::sequential)
      }
    )
    
    elapsed_seconds <- as.numeric(
      difftime(
        Sys.time(),
        start_time,
        units = "secs"
      )
    )
    
    if (is.null(cellchat@net$prob)) {
      stop("Communication probability calculation failed for ", state)
    }
    
    runtime_record <- tibble::tibble(
      Clinical_State = state,
      nboot = NBOOT,
      Workers = N_WORKERS,
      Elapsed_Seconds = elapsed_seconds,
      Elapsed_Minutes = elapsed_seconds / 60
    )
    
    write.csv(
      runtime_record,
      file.path(
        TABLE_DIR,
        paste0(state, "_runtime.csv")
      ),
      row.names = FALSE
    )
    
    message(
      state,
      " inference completed in ",
      round(elapsed_seconds / 60, 2),
      " minutes."
    )
    
    # Save immediately after the expensive calculation.
    
    saveRDS(
      cellchat,
      probability_path
    )
    
    message("Probability checkpoint saved.")
  }
  
  
  ###########################################################################
  # 8F. FILTER COMMUNICATIONS
  ###########################################################################
  
  future::plan(future::sequential)
  
  message("Filtering communications...")
  
  cellchat <- CellChat::filterCommunication(
    cellchat,
    min.cells = MIN_CELLS
  )
  
  
  ###########################################################################
  # 8G. PATHWAY-LEVEL COMMUNICATION
  ###########################################################################
  
  message("Computing pathway communication...")
  
  cellchat <- CellChat::computeCommunProbPathway(
    cellchat
  )
  
  
  ###########################################################################
  # 8H. AGGREGATE NETWORK
  ###########################################################################
  
  message("Aggregating network...")
  
  cellchat <- CellChat::aggregateNet(
    cellchat
  )
  
  
  ###########################################################################
  # 8I. CENTRALITY
  ###########################################################################
  
  # Sequential processing deliberately avoids the future RNG warning.
  
  message("Computing network centrality...")
  
  future::plan(future::sequential)
  
  cellchat <- CellChat::netAnalysis_computeCentrality(
    cellchat,
    slot.name = "netP"
  )
  
  
  ###########################################################################
  # 8J. SAVE FINAL STATE OBJECT
  ###########################################################################
  
  saveRDS(
    cellchat,
    final_path
  )
  
  message("Final object saved for ", state)
  
  export_state_results(
    cellchat,
    state
  )
  
  rm(cellchat)
  gc()
  
  message("Completed ", state)
  
  invisible(TRUE)
}


###############################################################################
# 9. PROCESS ALL FIVE STATES
###############################################################################

for (state in CLINICAL_STATES) {
  
  process_cellchat_state(
    state = state,
    global_obj = global_obj
  )
}

message("All state-specific analyses completed.")

rm(global_obj)
gc()

future::plan(future::sequential)


###############################################################################
# 10. LOAD FIVE FINAL OBJECTS
###############################################################################

message("Loading final CellChat objects...")

cellchat_list <- setNames(
  lapply(
    CLINICAL_STATES,
    function(state) {
      
      path <- get_final_path(state)
      
      if (!file.exists(path)) {
        stop("Final CellChat object missing for ", state)
      }
      
      readRDS(path)
    }
  ),
  CLINICAL_STATES
)


###############################################################################
# 11. COMBINE LIGAND-RECEPTOR TABLES
###############################################################################

message("Combining ligand-receptor results...")

combined_lr <- dplyr::bind_rows(
  lapply(
    CLINICAL_STATES,
    function(state) {
      
      result <- CellChat::subsetCommunication(
        cellchat_list[[state]]
      )
      
      result$Clinical_State <- state
      
      result
    }
  )
)

write.csv(
  combined_lr,
  file.path(
    TABLE_DIR,
    "All_states_ligand_receptor_results.csv"
  ),
  row.names = FALSE
)


###############################################################################
# 12. COMBINE PATHWAY TABLES
###############################################################################

message("Combining pathway results...")

combined_pathways <- dplyr::bind_rows(
  lapply(
    CLINICAL_STATES,
    function(state) {
      
      result <- CellChat::subsetCommunication(
        cellchat_list[[state]],
        slot.name = "netP"
      )
      
      result$Clinical_State <- state
      
      result
    }
  )
)

write.csv(
  combined_pathways,
  file.path(
    TABLE_DIR,
    "All_states_pathway_results.csv"
  ),
  row.names = FALSE
)


###############################################################################
# 13. CROSS-STATE NETWORK SUMMARY
###############################################################################

network_summary <- dplyr::bind_rows(
  lapply(
    CLINICAL_STATES,
    function(state) {
      
      cc <- cellchat_list[[state]]
      
      tibble::tibble(
        Clinical_State = state,
        Total_Cells = ncol(cc@data),
        Cell_Populations = length(levels(cc@idents)),
        Donors = dplyr::n_distinct(cc@meta$Donor),
        LR_Interactions = nrow(
          CellChat::subsetCommunication(cc)
        ),
        Pathway_Interactions = nrow(
          CellChat::subsetCommunication(
            cc,
            slot.name = "netP"
          )
        ),
        Number_of_Pathways = length(cc@netP$pathways),
        Network_Count = sum(cc@net$count),
        Network_Weight = sum(cc@net$weight)
      )
    }
  )
)

write.csv(
  network_summary,
  file.path(
    TABLE_DIR,
    "All_states_network_summary.csv"
  ),
  row.names = FALSE
)

print(network_summary)


###############################################################################
# 14. PATHWAY INFORMATION FLOW
###############################################################################

pathway_flow <- dplyr::bind_rows(
  lapply(
    CLINICAL_STATES,
    function(state) {
      
      cc <- cellchat_list[[state]]
      
      if (
        is.null(cc@netP$prob) ||
        length(cc@netP$pathways) == 0
      ) {
        return(tibble::tibble(
          Clinical_State = character(),
          Pathway = character(),
          Information_Flow = numeric()
        ))
      }
      
      pathway_prob <- cc@netP$prob
      
      flow <- vapply(
        seq_along(cc@netP$pathways),
        function(i) {
          sum(
            pathway_prob[, , i],
            na.rm = TRUE
          )
        },
        numeric(1)
      )
      
      tibble::tibble(
        Clinical_State = state,
        Pathway = cc@netP$pathways,
        Information_Flow = flow
      )
    }
  )
)

write.csv(
  pathway_flow,
  file.path(
    TABLE_DIR,
    "All_states_pathway_information_flow.csv"
  ),
  row.names = FALSE
)


###############################################################################
# 15. MERGE CELLCHAT OBJECTS
###############################################################################

message("Merging five clinical-state objects...")

merged_cellchat <- CellChat::mergeCellChat(
  object.list = cellchat_list,
  add.names = names(cellchat_list),
  merge.data = FALSE,
  cell.prefix = TRUE
)

MERGED_RDS <- file.path(
  RDS_DIR,
  "phase8_cellchat_merged_five_states.rds"
)

saveRDS(
  merged_cellchat,
  MERGED_RDS
)


###############################################################################
# 16. COMPARE INTERACTION COUNTS
###############################################################################

message("Generating interaction count comparison...")

count_plot <- CellChat::compareInteractions(
  merged_cellchat,
  measure = "count",
  group = seq_along(CLINICAL_STATES),
  show.legend = FALSE,
  title.name = "Inferred interaction counts across clinical states"
)

ggplot2::ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Comparison_interaction_counts.pdf"
  ),
  plot = count_plot,
  width = 9,
  height = 6
)


###############################################################################
# 17. COMPARE COMMUNICATION WEIGHTS
###############################################################################

message("Generating communication weight comparison...")

weight_plot <- CellChat::compareInteractions(
  merged_cellchat,
  measure = "weight",
  group = seq_along(CLINICAL_STATES),
  show.legend = FALSE,
  title.name = "Aggregate communication weights across clinical states"
)

ggplot2::ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Comparison_communication_weights.pdf"
  ),
  plot = weight_plot,
  width = 9,
  height = 6
)


###############################################################################
# 18. NETWORK SUMMARY FIGURE
###############################################################################

network_summary_long <- network_summary %>%
  dplyr::select(
    Clinical_State,
    Network_Count,
    Network_Weight
  ) %>%
  tidyr::pivot_longer(
    cols = c(Network_Count, Network_Weight),
    names_to = "Metric",
    values_to = "Value"
  )

network_summary_plot <- ggplot2::ggplot(
  network_summary_long,
  ggplot2::aes(
    x = Clinical_State,
    y = Value
  )
) +
  ggplot2::geom_col() +
  ggplot2::facet_wrap(
    ~ Metric,
    scales = "free_y"
  ) +
  ggplot2::labs(
    title = "CellChat network summaries",
    subtitle = "Descriptive comparison of pooled clinical-state networks",
    x = "Clinical state",
    y = "Network measure"
  ) +
  ggplot2::theme_bw()

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "Comparison_network_summary.pdf"
  ),
  plot = network_summary_plot,
  width = 10,
  height = 6
)


###############################################################################
# 19. PATHWAY INFORMATION FLOW HEATMAP
###############################################################################

if (nrow(pathway_flow) > 0) {
  
  top_pathways <- pathway_flow %>%
    dplyr::group_by(Pathway) %>%
    dplyr::summarise(
      Total_Flow = sum(
        Information_Flow,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(Total_Flow)
    ) %>%
    dplyr::slice_head(n = 25) %>%
    dplyr::pull(Pathway)
  
  heatmap_data <- pathway_flow %>%
    dplyr::filter(Pathway %in% top_pathways) %>%
    dplyr::mutate(
      Clinical_State = factor(
        Clinical_State,
        levels = CLINICAL_STATES
      )
    )
  
  pathway_heatmap <- ggplot2::ggplot(
    heatmap_data,
    ggplot2::aes(
      x = Clinical_State,
      y = Pathway,
      fill = Information_Flow
    )
  ) +
    ggplot2::geom_tile(
      colour = "white"
    ) +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = "steelblue"
    ) +
    ggplot2::labs(
      title = "Signalling pathway information flow",
      subtitle = "Top 25 pathways across clinical states",
      x = "Clinical state",
      y = "Pathway",
      fill = "Information flow"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      )
    )
  
  ggplot2::ggsave(
    file.path(
      FIGURE_DIR,
      "Comparison_pathway_information_flow.pdf"
    ),
    plot = pathway_heatmap,
    width = 10,
    height = 10
  )
}


###############################################################################
# 20. SAVE SESSION INFORMATION
###############################################################################

capture.output(
  sessionInfo(),
  file = file.path(
    LOG_DIR,
    "Phase8_CellChat_sessionInfo.txt"
  )
)


###############################################################################
# 21. COMPLETION SUMMARY
###############################################################################

completion_summary <- tibble::tibble(
  Metric = c(
    "Clinical_States",
    "Selected_Populations",
    "nboot",
    "Workers",
    "Minimum_Cells",
    "Population_Size_Weighting",
    "Distance_Use",
    "Total_LR_Results",
    "Total_Pathway_Results",
    "Merged_Object"
  ),
  Value = c(
    paste(CLINICAL_STATES, collapse = ", "),
    paste(SELECTED_CELL_TYPES, collapse = ", "),
    as.character(NBOOT),
    as.character(N_WORKERS),
    as.character(MIN_CELLS),
    as.character(POPULATION_SIZE),
    as.character(DISTANCE_USE),
    as.character(nrow(combined_lr)),
    as.character(nrow(combined_pathways)),
    MERGED_RDS
  )
)

write.csv(
  completion_summary,
  file.path(
    TABLE_DIR,
    "Phase8_completion_summary.csv"
  ),
  row.names = FALSE
)

print(completion_summary)

future::plan(future::sequential)

message("")
message("============================================================")
message("PHASE 8 CELLCHAT WORKFLOW COMPLETED")
message("============================================================")
message("Five state-specific analyses completed.")
message("Five CellChat objects saved.")
message("Merged CellChat object saved.")
message("Interaction and pathway tables exported.")
message("Comparative figures exported.")
message("Session information recorded.")
message("============================================================")