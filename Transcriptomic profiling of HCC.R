# ==============================================================
# PROJECT: Transcriptomic Profiling of Hepatocellular Carcinoma
# DATASET: GSE14520
# LEVEL: Beginner - Intermediate
# AUTHOR: Farah Synthia Oishee
#
# Main objectives:
# 1. Differential Gene Expression
# 2. Volcano Plot
# 3. Heatmap
# 4. GO Biological Process Enrichment
# 5. Kaplan-Meier Survival Analysis
# 6. ROC Curve Analysis
# 7. Candidate Gene Expression Analysis
#
# Survival analysis:
# Unadjusted median expression split.
# No post-hoc cutoff optimization.
# ==============================================================


# ==============================================================
# 0. INSTALL AND LOAD PACKAGES
# ==============================================================

install_if_missing <- function(pkgs, bioc = FALSE) {
  
  missing_pkgs <- pkgs[
    !vapply(
      pkgs,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]
  
  if (length(missing_pkgs) > 0) {
    
    if (bioc) {
      
      if (!requireNamespace(
        "BiocManager",
        quietly = TRUE
      )) {
        install.packages("BiocManager")
      }
      
      BiocManager::install(
        missing_pkgs,
        ask = FALSE,
        update = FALSE
      )
      
    } else {
      
      install.packages(missing_pkgs)
    }
  }
}


install_if_missing(
  c(
    "GEOquery",
    "Biobase",
    "SummarizedExperiment",
    "limma",
    "org.Hs.eg.db",
    "clusterProfiler"
  ),
  bioc = TRUE
)

install_if_missing(
  c(
    "ggplot2",
    "ggrepel",
    "pheatmap",
    "survival",
    "survminer",
    "pROC"
  ),
  bioc = FALSE
)


suppressPackageStartupMessages({
  
  library(GEOquery)
  library(Biobase)
  library(SummarizedExperiment)
  library(limma)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(survival)
  library(survminer)
  library(pROC)
  
})

set.seed(42)


# Create output folders

dir.create("results", showWarnings = FALSE)

dir.create(
  "results/figures",
  showWarnings = FALSE
)

dir.create(
  "results/tables",
  showWarnings = FALSE
)


# ==============================================================
# 1. DOWNLOAD CLINICAL SUPPLEMENTARY DATA
# ==============================================================

supp_file <- "GSE14520_Extra_Supplement.txt.gz"

if (!file.exists(supp_file)) {
  
  url <- paste0(
    "https://www.ncbi.nlm.nih.gov/geo/download/",
    "?acc=GSE14520&format=file&file=",
    "GSE14520%5FExtra%5FSupplement%2Etxt%2Egz"
  )
  
  download.file(
    url,
    destfile = supp_file,
    mode = "wb"
  )
}

if (!file.exists(supp_file)) {
  stop("Clinical supplementary file not found.")
}

clin_df <- read.delim(
  gzfile(supp_file),
  header = TRUE,
  stringsAsFactors = FALSE
)

if (!"Affy_GSM" %in% colnames(clin_df)) {
  stop("Affy_GSM column not found in clinical data.")
}

gsm_ids <- trimws(
  as.character(clin_df$Affy_GSM)
)

cat("Clinical data loaded.\n")
cat("Clinical data dimensions:\n")
print(dim(clin_df))


# ==============================================================
# 2. DOWNLOAD GEO EXPRESSION DATA
# ==============================================================

gset_list <- getGEO(
  "GSE14520",
  GSEMatrix = TRUE,
  getGPL = TRUE
)

cat("Available GEO platforms:\n")
print(names(gset_list))


# Check which platform has the most
# sample IDs matching the clinical file

overlap_counts <- vapply(
  gset_list,
  function(x) {
    sum(
      colnames(x) %in% gsm_ids
    )
  },
  numeric(1)
)

cat("Clinical sample matching by platform:\n")
print(overlap_counts)

if (max(overlap_counts) == 0) {
  stop("No GEO samples match the clinical GSM IDs.")
}

selected_index <- which.max(overlap_counts)

gset <- gset_list[[selected_index]]

cat(
  "Selected GEO platform:",
  names(gset_list)[selected_index],
  "\n"
)

cat("Selected object class:\n")
print(class(gset))


# ==============================================================
# 3. EXTRACT EXPRESSION MATRIX AND ANNOTATION
# ==============================================================

# Support both SummarizedExperiment and ExpressionSet objects

if (inherits(gset, "SummarizedExperiment")) {
  
  ex <- SummarizedExperiment::assay(gset)
  
  fdata <- as.data.frame(
    SummarizedExperiment::rowData(gset)
  )
  
} else if (inherits(gset, "ExpressionSet")) {
  
  ex <- Biobase::exprs(gset)
  
  fdata <- as.data.frame(
    Biobase::fData(gset)
  )
  
} else {
  
  stop("Unsupported GEO data object.")
  
}


# Convert expression matrix to a standard matrix

ex <- as.matrix(ex)

# Match annotation rows with expression probes

if (is.null(rownames(fdata))) {
  stop("Platform annotation has no probe row names.")
}

annotation_index <- match(
  rownames(ex),
  rownames(fdata)
)

if (anyNA(annotation_index)) {
  stop("Some expression probes do not match platform annotation.")
}

fdata <- fdata[
  annotation_index,
  ,
  drop = FALSE
]

cat("Expression matrix dimensions:\n")
print(dim(ex))

cat("Annotation dimensions:\n")
print(dim(fdata))


# ==============================================================
# 4. MAP PROBES TO GENE SYMBOLS
# ==============================================================

gene_cols <- grep(
  "Gene Symbol|Symbol",
  colnames(fdata),
  ignore.case = TRUE,
  value = TRUE
)

if (length(gene_cols) == 0) {
  
  cat("Available annotation columns:\n")
  print(colnames(fdata))
  
  stop(
    "Gene Symbol column not found. ",
    "Check the selected platform annotation."
  )
}

gene_col <- gene_cols[1]

symbols_raw <- as.character(
  fdata[[gene_col]]
)

# Extract the first gene symbol when
# multiple symbols are provided

symbols <- trimws(
  sub(" ///.*$", "", symbols_raw)
)

keep <- !is.na(symbols) &
  symbols != "" &
  symbols != "---"

cat(
  "Probes retained:",
  sum(keep),
  "\n"
)

cat(
  "Probes removed:",
  sum(!keep),
  "\n"
)


# Average multiple probes mapping to the same gene

ex_gene <- avereps(
  ex[keep, , drop = FALSE],
  ID = symbols[keep]
)

cat("Gene-level expression dimensions:\n")
print(dim(ex_gene))


# ==============================================================
# 5. MATCH EXPRESSION SAMPLES WITH CLINICAL DATA
# ==============================================================

required_columns <- c(
  "Affy_GSM",
  "Tissue.Type",
  "LCS.ID"
)

if (!all(required_columns %in% colnames(clin_df))) {
  stop("Required clinical columns are missing.")
}

idx <- match(
  colnames(ex_gene),
  gsm_ids
)

meta <- clin_df[
  idx,
  ,
  drop = FALSE
]

valid <- !is.na(idx) &
  !is.na(meta$Tissue.Type) &
  !is.na(meta$LCS.ID) &
  meta$LCS.ID != ""

ex_gene <- ex_gene[
  ,
  valid,
  drop = FALSE
]

meta <- meta[
  valid,
  ,
  drop = FALSE
]

rownames(meta) <- colnames(ex_gene)

cat(
  "Samples after clinical matching:",
  ncol(ex_gene),
  "\n"
)


# Identify Normal and Tumor samples

tissue <- trimws(
  as.character(meta$Tissue.Type)
)

is_normal <- grepl(
  "Non-Tumor|Non Tumor|Normal",
  tissue,
  ignore.case = TRUE
)

is_tumor <- grepl(
  "Tumor",
  tissue,
  ignore.case = TRUE
) & !is_normal

group_text <- ifelse(
  is_normal,
  "Normal",
  ifelse(is_tumor, "Tumor", NA)
)

valid_tissue <- !is.na(group_text)

ex_gene <- ex_gene[
  ,
  valid_tissue,
  drop = FALSE
]

meta <- meta[
  valid_tissue,
  ,
  drop = FALSE
]

group <- factor(
  group_text[valid_tissue],
  levels = c("Normal", "Tumor")
)

patient <- factor(
  trimws(as.character(meta$LCS.ID))
)

cat("Tissue distribution:\n")
print(table(group))



# ==============================================================
# 6. IDENTIFY PATIENT PAIRS
# ==============================================================

# Remove the final A/B suffix from patient IDs
# to identify samples belonging to the same patient.

patient_id <- sub(
  "[AB]$",
  "",
  trimws(as.character(meta$LCS.ID))
)

patient <- factor(patient_id)

# Check tissue distribution by patient

pair_table <- table(
  patient,
  group
)

cat("Patient pairing summary:\n")
print(pair_table)

# Identify patients with one Normal and one Tumor sample

complete_ids <- rownames(pair_table)[
  pair_table[, "Normal"] == 1 &
    pair_table[, "Tumor"] == 1
]

cat(
  "Complete patient pairs:",
  length(complete_ids),
  "\n"
)

# Keep complete pairs only

if (length(complete_ids) < 2) {
  
  stop(
    "Insufficient complete pairs. ",
    "Please check patient ID and tissue annotation."
  )
  
}

paired_keep <- patient %in% complete_ids

ex_paired <- ex_gene[
  ,
  paired_keep,
  drop = FALSE
]

meta <- meta[
  paired_keep,
  ,
  drop = FALSE
]

group <- droplevels(
  group[paired_keep]
)

patient <- droplevels(
  patient[paired_keep]
)

cat("Final paired sample distribution:\n")
print(table(group))

cat(
  "Final expression matrix dimensions:\n"
)

print(dim(ex_paired))


# ==============================================================
# 7. PAIRED DIFFERENTIAL GENE EXPRESSION
# ==============================================================

# Patient is included as a blocking factor.
# This accounts for differences between patients.

design <- model.matrix(
  ~ patient + group
)

fit <- lmFit(
  ex_paired,
  design
)

fit <- eBayes(fit)

# Tumor vs Normal comparison

deg <- topTable(
  fit,
  coef = "groupTumor",
  adjust.method = "BH",
  number = Inf
)

deg$Gene <- rownames(deg)

# Define expression status

deg$Status <- ifelse(
  deg$adj.P.Val < 0.05 & deg$logFC > 1.5,
  "Upregulated",
  
  ifelse(
    deg$adj.P.Val < 0.05 & deg$logFC < -1.5,
    "Downregulated",
    "Not Significant"
  )
)

cat("DEG summary:\n")
print(table(deg$Status))


# Save complete DEG results

write.csv(
  deg,
  "results/tables/Complete_DEG_Results.csv",
  row.names = FALSE
)


# Save top 50 DEGs

top50 <- head(
  deg[
    order(deg$adj.P.Val),
    c(
      "Gene",
      "logFC",
      "AveExpr",
      "t",
      "P.Value",
      "adj.P.Val",
      "Status"
    )
  ],
  50
)

write.csv(
  top50,
  "results/tables/Top_50_DEGs.csv",
  row.names = FALSE
)


# ==============================================================
# 8. FIGURE 1: VOLCANO PLOT
# ==============================================================

top_labels <- head(
  deg[order(deg$adj.P.Val), ],
  12
)

p1 <- ggplot(
  deg,
  aes(
    x = logFC,
    y = -log10(
      pmax(
        adj.P.Val,
        .Machine$double.xmin
      )
    ),
    color = Status
  )
) +
  
  geom_point(
    alpha = 0.6,
    size = 1.5
  ) +
  
  scale_color_manual(
    values = c(
      "Downregulated" = "#2b5c8f",
      "Not Significant" = "grey75",
      "Upregulated" = "#d9383a"
    )
  ) +
  
  geom_text_repel(
    data = top_labels,
    aes(label = Gene),
    size = 3.5,
    fontface = "bold",
    color = "black"
  ) +
  
  theme_minimal(base_size = 13) +
  
  labs(
    title = "Differential Gene Expression in HCC vs Non-Tumor Liver",
    
    subtitle = paste0(
      "Tumor (n = ", sum(group == "Tumor"),
      ") vs Non-Tumor (n = ", sum(group == "Normal"), ")"
    ),
    
    x = "Log2 Fold Change (Tumor / Normal)",
    y = "-Log10 Adjusted P-value (FDR)"
  )

ggsave(
  "results/figures/Figure1_Volcano_Plot.png",
  plot = p1,
  width = 8,
  height = 6,
  dpi = 300
)


# ==============================================================
# 9. FIGURE 2: TOP 30 GENE HEATMAP
# ==============================================================

top30 <- head(
  deg[order(deg$adj.P.Val), ],
  30
)

# Preserve the original top-30 significance order

genes_hm <- top30$Gene[
  top30$Gene %in% rownames(ex_paired)
]

if (length(genes_hm) > 0) {
  
  ord <- order(
    patient,
    group
  )
  
  mat <- ex_paired[
    genes_hm,
    ord,
    drop = FALSE
  ]
  
  ann_col <- data.frame(
    Tissue = group[ord]
  )
  
  rownames(ann_col) <- colnames(mat)
  
  pheatmap(
    mat,
    
    scale = "row",
    
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    
    show_colnames = FALSE,
    
    annotation_col = ann_col,
    
    annotation_colors = list(
      Tissue = c(
        Normal = "#2b5c8f",
        Tumor = "#d9383a"
      )
    ),
    
    color = colorRampPalette(
      c(
        "#2b5c8f",
        "white",
        "#d9383a"
      )
    )(100),
    
    fontsize_row = 8,
    
    main = "Top Differentially Expressed Genes",
    
    filename = "results/figures/Figure2_Heatmap.png",
    
    width = 9,
    height = 7
  )
  
} else {
  
  message("No genes available for heatmap.")
}


# ==============================================================
# 10. FIGURE 3: GO BIOLOGICAL PROCESS ENRICHMENT
# ==============================================================

sig_genes <- unique(
  deg$Gene[
    deg$Status != "Not Significant"
  ]
)

sig_ids <- bitr(
  sig_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

bg_ids <- bitr(
  unique(deg$Gene),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Remove missing and duplicate IDs

sig_entrez <- unique(
  na.omit(sig_ids$ENTREZID)
)

bg_entrez <- unique(
  na.omit(bg_ids$ENTREZID)
)

# Keep significant genes within the background universe

sig_entrez <- intersect(
  sig_entrez,
  bg_entrez
)

cat(
  "Mapped significant genes:",
  length(sig_entrez),
  "\n"
)

cat(
  "Mapped background genes:",
  length(bg_entrez),
  "\n"
)


if (length(sig_entrez) > 0 &&
    length(bg_entrez) > 0) {
  
  ego <- enrichGO(
    
    gene = sig_entrez,
    
    universe = bg_entrez,
    
    OrgDb = org.Hs.eg.db,
    
    ont = "BP",
    
    pAdjustMethod = "BH",
    
    pvalueCutoff = 0.05,
    
    qvalueCutoff = 0.05,
    
    readable = TRUE
  )
  
  ego_df <- as.data.frame(ego)
  
  if (nrow(ego_df) > 0) {
    
    p3 <- dotplot(
      ego,
      showCategory = 12
    ) +
      
      ggtitle(
        "Enriched GO Biological Processes (GSE14520)"
      ) +
      
      theme_minimal(base_size = 12)
    
    ggsave(
      "results/figures/Figure3_GO_Enrichment.png",
      plot = p3,
      width = 9,
      height = 6,
      dpi = 300
    )
    
    write.csv(
      ego_df,
      "results/tables/GO_Enrichment_Results.csv",
      row.names = FALSE
    )
    
  } else {
    
    message("No significant GO terms found.")
  }
  
} else {
  
  message("Insufficient mapped genes for GO enrichment.")
}


# ==============================================================
# 11. FIGURE 4: KAPLAN-MEIER SURVIVAL ANALYSIS
# ==============================================================

required_survival <- c(
  "Survival.months",
  "Survival.status"
)

if (!all(required_survival %in% colnames(meta))) {
  stop("Survival columns are missing.")
}

if (!"PTTG1" %in% rownames(ex_paired)) {
  stop("PTTG1 expression not found.")
}

tumor_mask <- group == "Tumor"

surv_df <- meta[
  tumor_mask,
  ,
  drop = FALSE
]

surv_df$PTTG1 <- as.numeric(
  ex_paired["PTTG1", tumor_mask]
)

surv_df$Time <- suppressWarnings(
  as.numeric(
    as.character(surv_df$Survival.months)
  )
)

surv_df$Status <- suppressWarnings(
  as.numeric(
    as.character(surv_df$Survival.status)
  )
)

# Inspect event coding

cat("Survival status distribution:\n")

print(
  table(
    surv_df$Status,
    useNA = "ifany"
  )
)

# Confirm from GEO documentation:
# 0 = censored
# 1 = death/event

if (!all(
  na.omit(unique(surv_df$Status)) %in% c(0, 1)
)) {
  
  stop(
    "Unexpected survival status coding. ",
    "Check original clinical documentation."
  )
}

# Remove missing observations

surv_df <- surv_df[
  complete.cases(
    surv_df[
      ,
      c("Time", "Status", "PTTG1")
    ]
  ) &
    surv_df$Time > 0,
  ,
  drop = FALSE
]

# Ensure one tumor observation per patient

if (anyDuplicated(surv_df$LCS.ID)) {
  stop("Duplicate patients found in survival data.")
}

if (length(unique(surv_df$Status)) < 2) {
  stop("Insufficient event variation.")
}

# Median expression grouping

surv_df$Group <- ifelse(
  surv_df$PTTG1 >= median(surv_df$PTTG1),
  "High PTTG1",
  "Low PTTG1"
)

surv_df$Group <- factor(
  surv_df$Group,
  levels = c(
    "High PTTG1",
    "Low PTTG1"
  )
)

fit_km <- survfit(
  Surv(Time, Status) ~ Group,
  data = surv_df
)

p4 <- ggsurvplot(
  fit_km,
  
  data = surv_df,
  
  pval = TRUE,
  
  risk.table = TRUE,
  
  palette = c(
    "#d9383a",
    "#2b5c8f"
  ),
  
  title = "Overall Survival by PTTG1 Expression",
  
  xlab = "Time (Months)",
  
  ylab = "Overall Survival Probability",
  
  legend.title = "Group",
  
  legend.labs = c(
    "High PTTG1",
    "Low PTTG1"
  )
)

png(
  "results/figures/Figure4_Survival_Curve.png",
  width = 8,
  height = 7,
  units = "in",
  res = 300
)

print(p4)

dev.off()


# ==============================================================
# 12. FIGURE 5: ROC CURVE ANALYSIS
# ==============================================================

# Exploratory within-cohort diagnostic performance

if (!all(
  c("PTTG1", "CYP1A2") %in% rownames(ex_paired)
)) {
  stop("Required ROC genes are missing.")
}

roc_pttg1 <- roc(
  group,
  
  as.numeric(
    ex_paired["PTTG1", ]
  ),
  
  levels = c("Normal", "Tumor"),
  
  direction = "<",
  
  quiet = TRUE
)

roc_cyp <- roc(
  group,
  
  as.numeric(
    ex_paired["CYP1A2", ]
  ),
  
  levels = c("Normal", "Tumor"),
  
  direction = ">",
  
  quiet = TRUE
)

png(
  "results/figures/Figure5_ROC_Curve.png",
  width = 7,
  height = 6,
  units = "in",
  res = 300
)

plot(
  roc_pttg1,
  col = "#d9383a",
  lwd = 3,
  main = "Within-Cohort ROC: HCC vs Non-Tumor"
)

plot(
  roc_cyp,
  col = "#2b5c8f",
  lwd = 3,
  add = TRUE
)

legend(
  "bottomright",
  
  legend = c(
    
    paste0(
      "PTTG1 (AUC = ",
      round(auc(roc_pttg1), 3),
      ")"
    ),
    
    paste0(
      "CYP1A2 (AUC = ",
      round(auc(roc_cyp), 3),
      ")"
    )
    
  ),
  
  col = c(
    "#d9383a",
    "#2b5c8f"
  ),
  
  lwd = 3,
  
  bty = "n"
)

dev.off()


# ==============================================================
# 13. FIGURE 6: CANDIDATE GENE EXPRESSION
# ==============================================================

genes_of_interest <- c(
  "PTTG1",
  "RRM2",
  "CCNB1",
  "KPNA2",
  "ASPM",
  "PRC1",
  "CYP1A2",
  "LCAT",
  "ESR1",
  "CYP3A4",
  "CYP2B6",
  "NAT2"
)

# Gene-specific biological annotations

role_map <- c(
  
  PTTG1 = "Cell-cycle regulation",
  
  RRM2 = "DNA synthesis",
  
  CCNB1 = "Cell-cycle regulation",
  
  KPNA2 = "Nuclear transport",
  
  ASPM = "Cell division",
  
  PRC1 = "Cell division",
  
  CYP1A2 = "Drug metabolism",
  
  CYP3A4 = "Drug metabolism",
  
  CYP2B6 = "Drug metabolism",
  
  NAT2 = "Drug metabolism",
  
  LCAT = "Lipid metabolism",
  
  ESR1 = "Hormone signalling"
  
)

sub_deg <- deg[
  deg$Gene %in% genes_of_interest,
  ,
  drop = FALSE
]

sub_deg$Role <- unname(
  role_map[sub_deg$Gene]
)

sub_deg$Expression <- ifelse(
  sub_deg$logFC > 0,
  "Upregulated",
  "Downregulated"
)

if (nrow(sub_deg) > 0) {
  
  p6 <- ggplot(
    sub_deg,
    
    aes(
      x = reorder(Gene, logFC),
      y = logFC,
      color = Expression
    )
  ) +
    
    geom_segment(
      aes(
        xend = reorder(Gene, logFC),
        y = 0,
        yend = logFC
      ),
      linewidth = 1.2
    ) +
    
    geom_point(
      size = 4.5
    ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey40"
    ) +
    
    coord_flip() +
    
    scale_color_manual(
      values = c(
        "Downregulated" = "#2b5c8f",
        "Upregulated" = "#d9383a"
      )
    ) +
    
    theme_minimal(base_size = 12) +
    
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.title = element_text(face = "bold")
    ) +
    
    labs(
      title = "Cancer-Associated and Drug-Metabolizing Genes in HCC",
      
      subtitle = "Log2 Fold Change (Tumor vs Non-Tumor)",
      
      x = "Gene",
      
      y = "Log2 Fold Change"
    )
  
  ggsave(
    "results/figures/Figure6_Candidate_Gene_Expression.png",
    plot = p6,
    width = 8.5,
    height = 6,
    dpi = 300
  )
  
  write.csv(
    sub_deg,
    "results/tables/Candidate_Gene_Results.csv",
    row.names = FALSE
  )
  
} else {
  
  message("No candidate genes found.")
}


# ==============================================================
# 14. SAVE REPRODUCIBILITY INFORMATION
# ==============================================================

writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)

cat("\n========================================\n")

cat("HCC Transcriptomic Analysis Completed!\n")

cat("Check the results folder for outputs.\n")

cat("========================================\n")
