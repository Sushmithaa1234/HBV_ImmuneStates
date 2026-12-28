# Phase 8: Cell-Cell Communication Analysis

## Overview

Phase 8 investigates predicted intercellular communication across seven selected immune-cell populations in the liver of patients with chronic hepatitis B (HBV).

The analysis uses CellChat to characterize communication networks across five clinical states: Asymptomatic Carrier (AC), Acute Resolved (AR), Immune Active (IA), Immune Tolerant (IT), and Normal Liver (NL).

The primary focus is on interactions involving CD8 T cells and myeloid cells, alongside broader immune-cell communication patterns.

## Dataset and Input

The analysis uses the global annotated Seurat object generated in Phase 3.

| Feature | Description |
|---|---|
| Dataset | GEO: GSE182159 |
| Tissue | Liver |
| Samples | 23 |
| Donors | 23 |
| Clinical states | AC, AR, IA, IT, NL |
| Total cells | 106,592 |
| Genes | 24,452 |
| Expression representation | Processed log-CP10K |

**Important:** The input expression values are processed log-CP10K values, not raw UMI counts. No raw-count reconstruction was performed. In CellChat, `raw.use = TRUE` refers to using unprojected expression values and does not imply that raw UMI counts were supplied.

## Cell Populations

Seven immune-cell populations were selected for the primary CellChat analysis:

- `CD8_T`
- `MAIT`
- `NK`
- `CD4_T`
- `B_Cell`
- `Dendritic_Cell`
- `Monocyte_Myeloid`

The selection considered biological relevance, cell abundance, and donor representation across clinical states.

The following populations were excluded from the primary analysis:

- `Treg`
- `Plasma_Cell`
- `pDC`
- `Unresolved_Lymphoid`

These populations were excluded because of sparse representation, inconsistent distribution, or substantial clinical-state imbalance.

The `Monocyte_Myeloid` population was retained because of its biological relevance, despite uneven donor representation in certain clinical states. Results involving this population should therefore be interpreted cautiously.

**Terminology note:** The myeloid population is referred to as `Monocyte_Myeloid`. The analysis does not establish a robust macrophage-specific population.

## Methodology

### 1. Input preparation and validation

The Phase 3 global Seurat object was audited and prepared for CellChat.

The preparation workflow included:

- Validation of sample and donor metadata.
- Verification of clinical-state and cell-type annotations.
- Inspection of expression matrices and Seurat v5 assay layers.
- Joining expression layers on a separate object copy.
- Verification that expression values were preserved following layer joining.
- Assessment of cell-population abundance and donor representation.
- Inspection of CellChatDB signalling-gene coverage.

The joined expression object was saved for downstream analysis.

### 2. CellChat analysis

CellChat analyses were performed independently for each clinical state using the human CellChatDB.

The following parameters were used:

| Parameter | Setting |
|---|---|
| CellChat version | 1.6.1 |
| Database | `CellChatDB.human` |
| Minimum cells per population | 10 |
| Overexpression method | `triMean` |
| Number of permutations (`nboot`) | 100 |
| Random seed (`seed.use`) | 1 |
| Expression input (`raw.use`) | `TRUE` |
| Population-size weighting | `FALSE` |
| Spatial distance constraint (`distance.use`) | `FALSE` |
| PPI projection | Not used |
| Parallel workers for communication probability | 2 |

The same principal parameter settings were applied across all five clinical states.

### 3. Communication network analysis

For each clinical state, CellChat was used to infer:

- Ligand-receptor interactions.
- Communication probabilities.
- Pathway-level communication networks.
- Overall interaction counts and weights.
- Network centrality and information-flow patterns.

Selected signalling pathways were examined to investigate communication involving CD8 T cells, myeloid cells, and other immune populations.

### 4. Comparative analysis

The five independently generated CellChat objects were integrated for comparative visualization.

Comparisons included:

- Overall interaction counts.
- Overall communication weights.
- Network-level summaries.
- Pathway-level information flow.

These comparisons were used to identify descriptive differences in predicted communication patterns across clinical states.

## Results and Outputs

The Phase 8 workflow was completed for all five clinical states:

- AC
- AR
- IA
- IT
- NL

The workflow generated state-specific CellChat objects, communication tables, and visualizations, alongside comparative visualizations across clinical states.

### Figures

State-specific figures include:

- Interaction-count networks.
- Communication-weight networks.
- Selected pathway-level communication plots.

Comparative figures include:

- `Comparison_communication_weights.pdf`
- `Comparison_interaction_counts.pdf`
- `Comparison_network_summary.pdf`
- `Comparison_pathway_information_flow.pdf`

Selected pathways visualized include MHC-I, MHC-II, and MIF. CLEC signalling was also examined in the NL analysis.

### Output organization

Phase 8 outputs are organized under the project results directory:

```text
results/
├── rds_objects/
│   └── Phase 8 CellChat objects and intermediate objects
├── tables/
│   └── Phase 8/
│       └── CellChat communication and pathway tables
└── figures/
    └── Phase 8/
        ├── AC_Benchmark/
        └── Final_CellChat/
            ├── AC/
            ├── AR/
            ├── IA/
            ├── IT/
            └── NL/
```

The `AC_Benchmark` directory contains the initial AC benchmark outputs. The `Final_CellChat` directory contains the completed five-state analysis and comparative visualizations.

## Interpretation and Limitations

The CellChat analysis provides a computational prediction of potential ligand-receptor-mediated communication between annotated immune-cell populations.

Several limitations are important when interpreting these results:

1. **Pooled-cell analysis:** Cells were pooled within each clinical state for CellChat inference. The resulting communication networks do not constitute donor-level statistical estimates.

2. **Unequal donor representation:** The five clinical states have different numbers of donors, and individual cell populations are not equally represented across donors.

3. **Cell abundance:** Differences in cell abundance can influence the inferred communication landscape. Population-size weighting was disabled (`population.size = FALSE`).

4. **Myeloid representation:** The `Monocyte_Myeloid` population has uneven donor representation in some clinical states. Its inferred communication patterns should be interpreted cautiously.

5. **Predicted interactions:** Ligand-receptor interactions are computational predictions and do not establish experimentally validated cell-cell communication.

6. **No causal inference:** Differences between clinical states should be interpreted descriptively. They do not independently establish disease progression, causality, or statistically significant state-specific communication.

Accordingly, Phase 8 is intended to provide a comparative description of predicted immune-cell communication patterns across clinical states of HBV infection.

## Reproducibility

The analysis was performed in R using CellChat v1.6.1.

The random seed was fixed at `1`, and the number of permutations was set to `100`.

The input preparation and CellChat workflows were maintained as separate analysis steps. Intermediate objects and final outputs were saved to support reproducibility and subsequent integration in Phase 9.

## References

### Dataset publication

Zhang C, Li J, Cheng Y, Meng F, Song JW, Fan X, Fan H, Li J, Fu YL, Zhou MJ, Hu W, Wang SY, Fu YJ, Zhang JY, Xu RN, Shi M, Hu X, Zhang Z, Ren X, Wang FS. Single-cell RNA sequencing reveals intrahepatic and peripheral immune characteristics related to disease phases in HBV-infected patients. *Gut*. 2023 Jan;72(1):153–167. [https://doi.org/10.1136/gutjnl-2021-325915](https://doi.org/10.1136/gutjnl-2021-325915).

### CellChat

Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. *Nature Communications*. 2021;12:1088. [https://doi.org/10.1038/s41467-021-21246-9](https://doi.org/10.1038/s41467-021-21246-9).
