# =============================================================================
# RA_final
# Predicting Rheumatoid Arthritis Using ASV-Level Gut Microbiome Features
# and Machine Learning
#

# =============================================================================

# =============================================================================
# 0) Setup
# =============================================================================
save_dir <- "results_final"
if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

# =============================================================================
# 1) Libraries
# =============================================================================
library(dplyr)
library(tibble)
library(stringr)
library(tidyr)
library(ggplot2)
library(vegan)
library(tidymodels)
library(yardstick)
library(DESeq2)
library(pROC)
library(pheatmap)
library(xgboost)

# =============================================================================
# 2) Load data
# =============================================================================
# Place these files in your working directory before running the script:
# - 1.ASV.profile.rds
# - 1.taxonomy.info.rds

asv_profile <- readRDS("1.ASV.profile.rds")
tax_info    <- readRDS("1.taxonomy.info.rds")

asv_profile_df <- asv_profile %>%
  as.data.frame() %>%
  rownames_to_column("ASV")

tax_info_df <- tax_info %>%
  as.data.frame() %>%
  rownames_to_column("ASV")

sample_cols <- base::setdiff(colnames(asv_profile_df), "ASV")
hc_cols <- grep("^HC", sample_cols, value = TRUE)
ra_cols <- grep("^RA", sample_cols, value = TRUE)

cat("HC samples:", length(hc_cols), "\n")
cat("RA samples:", length(ra_cols), "\n")
cat("Total ASVs:", nrow(asv_profile_df), "\n\n")

# =============================================================================
# 3) Dataset suitability and quality checks
# =============================================================================
cat("Taxonomy rows:", nrow(tax_info_df), "\n")
cat("ASV overlap between profile and taxonomy:",
    sum(asv_profile_df$ASV %in% tax_info_df$ASV), "\n\n")

cat("Missing values in ASV profile:", sum(is.na(asv_profile_df)), "\n")
cat("Missing values in taxonomy:", sum(is.na(tax_info_df)), "\n\n")

# =============================================================================
# 4) Sequencing depth
# =============================================================================
asv_mat_counts <- asv_profile_df %>% select(-ASV) %>% as.matrix()

seq_depth <- colSums(asv_mat_counts, na.rm = TRUE)

depth_df <- data.frame(
  Sample = names(seq_depth),
  Depth = as.numeric(seq_depth),
  Group = ifelse(grepl("^HC", names(seq_depth)), "HC", "RA")
)

p_depth <- ggplot(depth_df, aes(x = Group, y = Depth, fill = Group)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.35, size = 1) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Sequencing Depth per Sample",
    x = NULL,
    y = "Total Reads (Sum of ASVs)"
  ) +
  theme(legend.position = "none")

ggsave(
  filename = file.path(save_dir, "Figure_Sequencing_Depth.png"),
  plot = p_depth, width = 7, height = 5, dpi = 300
)

low_depth_cutoff <- quantile(depth_df$Depth, 0.05)

cat("Low-depth cutoff (5th percentile):", low_depth_cutoff, "\n")
cat("Number of low-depth samples:", sum(depth_df$Depth < low_depth_cutoff), "\n\n")

depth_stats <- depth_df %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    mean_depth = mean(Depth, na.rm = TRUE),
    median_depth = median(Depth, na.rm = TRUE),
    sd_depth = sd(Depth, na.rm = TRUE),
    min_depth = min(Depth, na.rm = TRUE),
    max_depth = max(Depth, na.rm = TRUE),
    .groups = "drop"
  )

print(depth_stats)
write.csv(
  depth_stats,
  file.path(save_dir, "Table_Sequencing_Depth_Summary.csv"),
  row.names = FALSE
)

# =============================================================================
# 5) Alpha diversity (Richness + Shannon)
# =============================================================================
richness <- colSums(asv_mat_counts > 0, na.rm = TRUE)
shannon  <- vegan::diversity(t(asv_mat_counts), index = "shannon")

alpha_df <- data.frame(
  Sample = names(richness),
  Richness = as.numeric(richness),
  Shannon = as.numeric(shannon),
  Group = ifelse(grepl("^HC", names(richness)), "HC", "RA")
)

p_richness <- ggplot(alpha_df, aes(x = Group, y = Richness, fill = Group)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.35, size = 1) +
  theme_minimal(base_size = 14) +
  labs(
    title = "ASV Richness by Group",
    x = NULL,
    y = "Number of ASVs"
  ) +
  theme(legend.position = "none")

ggsave(
  filename = file.path(save_dir, "Figure_Richness_Boxplot.png"),
  plot = p_richness, width = 7, height = 5, dpi = 300
)

p_shannon <- ggplot(alpha_df, aes(x = Group, y = Shannon, fill = Group)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.35, size = 1) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Shannon Diversity by Group",
    x = NULL,
    y = "Shannon Index"
  ) +
  theme(legend.position = "none")

ggsave(
  filename = file.path(save_dir, "Figure_Shannon_Boxplot.png"),
  plot = p_shannon, width = 7, height = 5, dpi = 300
)

median_iqr <- function(x) {
  med <- median(x, na.rm = TRUE)
  q1  <- quantile(x, 0.25, na.rm = TRUE)
  q3  <- quantile(x, 0.75, na.rm = TRUE)
  sprintf("%.3f (%.3f–%.3f)", med, q1, q3)
}

cohort_summary <- alpha_df %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    Shannon_median_IQR  = median_iqr(Shannon),
    Richness_median_IQR = median_iqr(Richness),
    .groups = "drop"
  )

print(cohort_summary)
write.csv(
  cohort_summary,
  file.path(save_dir, "Table_Cohort_Summary.csv"),
  row.names = FALSE
)

print(wilcox.test(Shannon ~ Group, data = alpha_df))
print(wilcox.test(Richness ~ Group, data = alpha_df))

# =============================================================================
# 6) Genus-level summary and Top 20 genera plot
# =============================================================================
tax_abund <- tax_info_df %>%
  left_join(asv_profile_df, by = "ASV") %>%
  mutate(Genus = str_extract(Taxon, "g__[^;]+")) %>%
  mutate(Genus = ifelse(is.na(Genus), "g__Unknown", Genus))

genus_abund <- tax_abund %>%
  select(Genus, all_of(sample_cols)) %>%
  group_by(Genus) %>%
  summarise(across(all_of(sample_cols), \(x) sum(x, na.rm = TRUE)), .groups = "drop")

genus_rel <- genus_abund
genus_rel[, sample_cols] <- sweep(
  genus_rel[, sample_cols],
  2,
  colSums(genus_rel[, sample_cols]),
  "/"
)

genus_summary <- genus_rel %>%
  mutate(
    mean_HC = rowMeans(across(all_of(hc_cols)), na.rm = TRUE),
    mean_RA = rowMeans(across(all_of(ra_cols)), na.rm = TRUE),
    diff_RA_minus_HC = mean_RA - mean_HC
  ) %>%
  arrange(desc(abs(diff_RA_minus_HC)))

write.csv(
  genus_summary,
  file.path(save_dir, "Table_Genus_Summary.csv"),
  row.names = FALSE
)

genus_bar <- genus_rel %>%
  mutate(
    mean_HC = rowMeans(across(all_of(hc_cols)), na.rm = TRUE),
    mean_RA = rowMeans(across(all_of(ra_cols)), na.rm = TRUE)
  ) %>%
  select(Genus, mean_HC, mean_RA) %>%
  pivot_longer(
    cols = c(mean_HC, mean_RA),
    names_to = "Group",
    values_to = "MeanRelAbund"
  ) %>%
  mutate(Group = recode(Group, mean_HC = "HC", mean_RA = "RA"))

top_genera <- genus_bar %>%
  group_by(Genus) %>%
  summarise(overall_mean = mean(MeanRelAbund), .groups = "drop") %>%
  arrange(desc(overall_mean)) %>%
  slice(1:20) %>%
  pull(Genus)

genus_bar_top <- genus_bar %>%
  filter(Genus %in% top_genera) %>%
  mutate(Genus = factor(Genus, levels = rev(top_genera)))

p_top20 <- ggplot(genus_bar_top, aes(x = Genus, y = MeanRelAbund, fill = Group)) +
  geom_col(position = "dodge") +
  coord_flip() +
  theme_minimal(base_size = 14) +
  labs(
    title = "Top 20 Genera (Mean Relative Abundance): HC vs RA",
    x = "Genus",
    y = "Mean Relative Abundance"
  )

ggsave(
  filename = file.path(save_dir, "Figure_Top20_Genera.png"),
  plot = p_top20, width = 10, height = 7, dpi = 300
)

# =============================================================================
# 7) Shared vs HC-only vs RA-only genera
# =============================================================================
hc_asv_ids <- asv_profile_df %>%
  select(ASV, all_of(hc_cols)) %>%
  mutate(any_HC = rowSums(across(all_of(hc_cols)) > 0, na.rm = TRUE) > 0) %>%
  filter(any_HC) %>%
  pull(ASV)

ra_asv_ids <- asv_profile_df %>%
  select(ASV, all_of(ra_cols)) %>%
  mutate(any_RA = rowSums(across(all_of(ra_cols)) > 0, na.rm = TRUE) > 0) %>%
  filter(any_RA) %>%
  pull(ASV)

HC_genera <- tax_info_df %>%
  filter(ASV %in% hc_asv_ids) %>%
  mutate(Genus = str_extract(Taxon, "g__[^;]+")) %>%
  distinct(Genus)

RA_genera <- tax_info_df %>%
  filter(ASV %in% ra_asv_ids) %>%
  mutate(Genus = str_extract(Taxon, "g__[^;]+")) %>%
  distinct(Genus)

shared_genera  <- base::intersect(HC_genera$Genus, RA_genera$Genus)
hc_only_genera <- base::setdiff(HC_genera$Genus, RA_genera$Genus)
ra_only_genera <- base::setdiff(RA_genera$Genus, HC_genera$Genus)

summary_tbl <- data.frame(
  Category = c("Shared (HC & RA)", "HC only", "RA only"),
  Count    = c(length(shared_genera), length(hc_only_genera), length(ra_only_genera))
)

write.csv(
  summary_tbl,
  file.path(save_dir, "Table_Shared_HConly_RAonly_Genera.csv"),
  row.names = FALSE
)

p_shared <- ggplot(summary_tbl, aes(x = Category, y = Count, fill = Category)) +
  geom_col() +
  theme_minimal(base_size = 14) +
  labs(
    title = "Genus Counts: Shared vs HC-only vs RA-only",
    x = NULL,
    y = "Number of Genera"
  ) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "none"
  )

ggsave(
  filename = file.path(save_dir, "Figure_Genus_Shared_HC_RA.png"),
  plot = p_shared, width = 8, height = 5, dpi = 300
)

# =============================================================================
# 8) Community-level ecology: ASV filtering + Bray-Curtis + PCoA + PERMANOVA
# =============================================================================
asv_mat <- t(as.matrix(asv_profile))   # rows = samples, cols = ASVs

meta <- data.frame(
  Sample = rownames(asv_mat),
  Group  = ifelse(
    rownames(asv_mat) %in% hc_cols, "HC",
    ifelse(rownames(asv_mat) %in% ra_cols, "RA", NA)
  )
) %>%
  filter(!is.na(Group)) %>%
  mutate(Group = factor(Group, levels = c("HC", "RA")))

asv_mat <- asv_mat[meta$Sample, , drop = FALSE]

n_samples <- nrow(asv_mat)
prev <- colSums(asv_mat > 0)
keep_asvs <- names(prev[prev >= 0.05 * n_samples])
asv_mat_filt <- asv_mat[, keep_asvs, drop = FALSE]

asv_rel <- sweep(asv_mat_filt, 1, rowSums(asv_mat_filt), "/")
asv_rel[is.na(asv_rel)] <- 0

dist_bc <- vegdist(asv_rel, method = "bray")

set.seed(123)
perm <- adonis2(dist_bc ~ Group, data = meta, permutations = 999)
print(perm)

perm_table <- as.data.frame(perm)
perm_table$Term <- rownames(perm_table)
perm_table <- perm_table %>% select(Term, everything())

write.csv(
  perm_table,
  file.path(save_dir, "Table_PERMANOVA_Results.csv"),
  row.names = FALSE
)

bd <- betadisper(dist_bc, meta$Group)
bd_anova <- anova(bd)
bd_perm  <- permutest(bd, permutations = 999)

capture.output(bd_anova, file = file.path(save_dir, "Betadisper_ANOVA.txt"))
capture.output(bd_perm,  file = file.path(save_dir, "Betadisper_Permutest.txt"))

pcoa_res <- cmdscale(dist_bc, k = 2, eig = TRUE)

pcoa_df <- data.frame(
  Sample = rownames(asv_rel),
  PC1    = pcoa_res$points[, 1],
  PC2    = pcoa_res$points[, 2]
) %>%
  left_join(meta, by = "Sample")

eig_vals <- pcoa_res$eig
var_explained <- eig_vals / sum(eig_vals[eig_vals > 0]) * 100

p_pcoa <- ggplot(pcoa_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(alpha = 0.7, size = 2) +
  theme_minimal(base_size = 14) +
  labs(
    x = paste0("PCoA1 (", round(var_explained[1], 2), "%)"),
    y = paste0("PCoA2 (", round(var_explained[2], 2), "%)"),
    color = "Group",
    title = "PCoA of ASV-level Gut Microbiome (Bray-Curtis)"
  )

ggsave(
  filename = file.path(save_dir, "Figure_PCoA_BrayCurtis.png"),
  plot = p_pcoa, width = 7, height = 6, dpi = 300
)

# =============================================================================
# 9) Differential abundance: DESeq2 (ASV level)
# =============================================================================
count_mat <- as.matrix(asv_profile)
count_mat <- count_mat[, meta$Sample, drop = FALSE]

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData   = meta,
  design    = ~ Group
)

dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds)

res <- results(dds, contrast = c("Group", "RA", "HC"))

res_df <- as.data.frame(res) %>%
  mutate(ASV = rownames(.)) %>%
  arrange(padj)

tax_df <- as.data.frame(tax_info) %>%
  rownames_to_column(var = "ASV")

res_annot <- res_df %>%
  left_join(tax_df, by = "ASV")

final_deseq2 <- res_annot %>%
  filter(!is.na(padj)) %>%
  mutate(
    Direction = case_when(
      log2FoldChange > 0 ~ "Higher in RA",
      log2FoldChange < 0 ~ "Higher in HC",
      TRUE ~ "No change"
    ),
    Genus = str_extract(Taxon, "g__[^;]+"),
    Species = str_extract(Taxon, "s__[^;]+")
  ) %>%
  arrange(padj)

sig_final <- final_deseq2 %>% filter(padj < 0.05)

write.csv(
  final_deseq2,
  file.path(save_dir, "DESeq2_All_Annotated.csv"),
  row.names = FALSE
)
write.csv(
  sig_final,
  file.path(save_dir, "DESeq2_Significant_padj0.05.csv"),
  row.names = FALSE
)

top_deseq2 <- sig_final %>%
  select(ASV, Genus, Species, log2FoldChange, padj, Direction) %>%
  slice(1:20)

write.csv(
  top_deseq2,
  file.path(save_dir, "Table_Top20_DESeq2_Significant_ASVs.csv"),
  row.names = FALSE
)

volcano_df <- final_deseq2 %>%
  mutate(
    neglog10_padj = -log10(padj),
    category = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange > 0 ~ "Higher in RA",
      !is.na(padj) & padj < 0.05 & log2FoldChange < 0 ~ "Higher in HC",
      TRUE ~ "Not significant"
    )
  )

p_volcano <- ggplot(
  volcano_df,
  aes(x = log2FoldChange, y = neglog10_padj, color = category)
) +
  geom_point(alpha = 0.7, size = 2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_color_manual(values = c(
    "Higher in RA" = "#D55E00",
    "Higher in HC" = "#0072B2",
    "Not significant" = "gray70"
  )) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Differentially Abundant ASVs (RA vs HC)",
    x = "Log2 Fold Change",
    y = expression(-log[10]("adjusted p-value")),
    color = NULL
  )

ggsave(
  filename = file.path(save_dir, "Figure_DESeq2_Volcano.png"),
  plot = p_volcano, width = 8, height = 6, dpi = 300
)

# =============================================================================
# 9A) Heatmap of top differentially abundant ASVs
# =============================================================================
top_n_heat <- 20

top_heat_asvs <- sig_final %>%
  filter(!is.na(padj)) %>%
  arrange(padj) %>%
  slice(1:top_n_heat) %>%
  pull(ASV)

heat_mat <- asv_mat[, top_heat_asvs, drop = FALSE]
heat_mat_log <- log10(heat_mat + 1)
heat_mat_plot <- t(heat_mat_log)

heat_tax <- tax_info_df %>%
  filter(ASV %in% rownames(heat_mat_plot)) %>%
  mutate(
    Genus = str_extract(Taxon, "g__[^;]+"),
    Genus = ifelse(is.na(Genus), "Unknown", str_remove(Genus, "g__")),
    short_id = str_sub(ASV, 1, 8),
    heat_label = paste0(Genus, " (", short_id, ")")
  ) %>%
  select(ASV, heat_label)

row_labels <- heat_tax$heat_label
names(row_labels) <- heat_tax$ASV
rownames(heat_mat_plot) <- row_labels[rownames(heat_mat_plot)]

annotation_col <- data.frame(Group = meta$Group)
rownames(annotation_col) <- meta$Sample

common_samples <- base::intersect(colnames(heat_mat_plot), rownames(annotation_col))
heat_mat_plot <- heat_mat_plot[, common_samples, drop = FALSE]
annotation_col <- annotation_col[common_samples, , drop = FALSE]

png(
  filename = file.path(save_dir, "Figure_Heatmap_Top20_DA_ASVs_full.png"),
  width = 1800, height = 1200, res = 200
)

pheatmap(
  heat_mat_plot,
  scale = "row",
  annotation_col = annotation_col,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_colnames = FALSE,
  fontsize_row = 10,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "Heatmap of the Top 20 Differentially Abundant ASVs Between RA and HC"
)

dev.off()

set.seed(123)
meta_sub <- meta %>%
  group_by(Group) %>%
  sample_n(size = min(100, n())) %>%
  ungroup()

samples_sub <- meta_sub$Sample

heat_mat_plot_sub <- heat_mat_plot[, samples_sub, drop = FALSE]

annotation_col_sub <- data.frame(Group = meta_sub$Group)
rownames(annotation_col_sub) <- samples_sub

png(
  filename = file.path(save_dir, "Figure_Heatmap_Top20_DA_ASVs_sampled.png"),
  width = 1800, height = 1200, res = 200
)

pheatmap(
  heat_mat_plot_sub,
  scale = "row",
  annotation_col = annotation_col_sub,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_colnames = FALSE,
  fontsize_row = 10,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "Heatmap of the Top 20 Differentially Abundant ASVs Between RA and HC"
)

dev.off()

# =============================================================================
# 10) ASV-level Machine Learning: Baseline model comparison
# =============================================================================
asv_df <- as.data.frame(asv_mat_filt) %>%
  mutate(Sample = rownames(.)) %>%
  relocate(Sample)

ml_df <- asv_df %>%
  left_join(meta, by = "Sample") %>%
  filter(!is.na(Group))

ml_df$Group <- factor(ml_df$Group, levels = c("HC", "RA"))

set.seed(123)
split <- initial_split(ml_df, prop = 0.8, strata = Group)
train_data <- training(split)
test_data  <- testing(split)

rec_asv <- recipe(Group ~ ., data = train_data) %>%
  update_role(Sample, new_role = "id") %>%
  step_zv(all_predictors()) %>%
  step_log(all_predictors(), offset = 1) %>%
  step_normalize(all_predictors())

set.seed(123)
folds_asv <- vfold_cv(train_data, v = 5, strata = Group)

metric_fn <- yardstick::metric_set(
  yardstick::roc_auc,
  yardstick::accuracy,
  yardstick::sens,
  yardstick::spec
)

# Model specs
lasso_spec <- logistic_reg(
  penalty = tune(),
  mixture = 1
) %>%
  set_engine("glmnet")

rf_spec <- rand_forest(
  mtry = tune(),
  min_n = tune(),
  trees = 500
) %>%
  set_engine("ranger") %>%
  set_mode("classification")

svm_spec <- svm_rbf(
  cost = tune(),
  rbf_sigma = tune()
) %>%
  set_engine("kernlab") %>%
  set_mode("classification")

xgb_spec <- boost_tree(
  trees = 1000,
  learn_rate = tune(),
  mtry = tune(),
  tree_depth = tune(),
  min_n = tune(),
  loss_reduction = tune(),
  sample_size = tune()
) %>%
  set_engine("xgboost") %>%
  set_mode("classification")

# Workflows
wf_lasso <- workflow() %>% add_recipe(rec_asv) %>% add_model(lasso_spec)
wf_rf    <- workflow() %>% add_recipe(rec_asv) %>% add_model(rf_spec)
wf_svm   <- workflow() %>% add_recipe(rec_asv) %>% add_model(svm_spec)
wf_xgb   <- workflow() %>% add_recipe(rec_asv) %>% add_model(xgb_spec)

# Tuning grids
lasso_grid <- grid_regular(
  penalty(range = c(-5, 0)),
  levels = 25
)

rf_grid <- grid_regular(
  mtry(range = c(5L, min(150L, ncol(train_data) - 2L))),
  min_n(range = c(2L, 30L)),
  levels = 5
)

svm_grid <- grid_space_filling(
  cost(),
  rbf_sigma(),
  size = 20
)

xgb_grid <- grid_space_filling(
  learn_rate(range = c(-5, -1)),
  mtry(range = c(5L, min(300L, ncol(train_data) - 2L))),
  tree_depth(range = c(2L, 10L)),
  min_n(range = c(2L, 30L)),
  loss_reduction(range = c(-5, 1)),
  sample_size = sample_prop(range = c(0.5, 1.0)),
  size = 30
)

# Tune models
set.seed(123)
tuned_lasso <- tune_grid(
  wf_lasso,
  resamples = folds_asv,
  grid = lasso_grid,
  metrics = metric_fn
)

set.seed(123)
tuned_rf <- tune_grid(
  wf_rf,
  resamples = folds_asv,
  grid = rf_grid,
  metrics = metric_fn
)

set.seed(123)
tuned_svm <- tune_grid(
  wf_svm,
  resamples = folds_asv,
  grid = svm_grid,
  metrics = metric_fn
)

set.seed(123)
tuned_xgb <- tune_grid(
  wf_xgb,
  resamples = folds_asv,
  grid = xgb_grid,
  metrics = metric_fn
)

# Manually extract best parameters
best_lasso <- collect_metrics(tuned_lasso) %>%
  dplyr::filter(.metric == "roc_auc") %>%
  dplyr::arrange(dplyr::desc(mean)) %>%
  dplyr::slice(1) %>%
  dplyr::select(penalty)

best_rf <- collect_metrics(tuned_rf) %>%
  dplyr::filter(.metric == "roc_auc") %>%
  dplyr::arrange(dplyr::desc(mean)) %>%
  dplyr::slice(1) %>%
  dplyr::select(mtry, min_n)

best_svm <- collect_metrics(tuned_svm) %>%
  dplyr::filter(.metric == "roc_auc") %>%
  dplyr::arrange(dplyr::desc(mean)) %>%
  dplyr::slice(1) %>%
  dplyr::select(cost, rbf_sigma)

best_xgb <- collect_metrics(tuned_xgb) %>%
  dplyr::filter(.metric == "roc_auc") %>%
  dplyr::arrange(dplyr::desc(mean)) %>%
  dplyr::slice(1) %>%
  dplyr::select(learn_rate, mtry, tree_depth, min_n, loss_reduction, sample_size)

print(best_lasso)
print(best_rf)
print(best_svm)
print(best_xgb)

# Finalize and fit
final_wf_lasso <- finalize_workflow(wf_lasso, best_lasso)
final_wf_rf    <- finalize_workflow(wf_rf, best_rf)
final_wf_svm   <- finalize_workflow(wf_svm, best_svm)
final_wf_xgb   <- finalize_workflow(wf_xgb, best_xgb)

final_fit_lasso <- fit(final_wf_lasso, data = train_data)
final_fit_rf    <- fit(final_wf_rf, data = train_data)
final_fit_svm   <- fit(final_wf_svm, data = train_data)
final_fit_xgb   <- fit(final_wf_xgb, data = train_data)

eval_model <- function(final_fit, test_data, model_name) {
  preds <- test_data %>%
    select(Sample, Group) %>%
    bind_cols(
      predict(final_fit, test_data, type = "prob"),
      predict(final_fit, test_data, type = "class")
    ) %>%
    mutate(Group = factor(Group, levels = c("HC", "RA")))

  tibble(
    Model = model_name,
    Accuracy = yardstick::accuracy(preds, truth = Group, estimate = .pred_class)$.estimate,
    Sensitivity = yardstick::sens(preds, truth = Group, estimate = .pred_class, event_level = "second")$.estimate,
    Specificity = yardstick::spec(preds, truth = Group, estimate = .pred_class, event_level = "second")$.estimate,
    ROC_AUC = yardstick::roc_auc(preds, truth = Group, .pred_RA, event_level = "second")$.estimate
  )
}

results_lasso <- eval_model(final_fit_lasso, test_data, "LASSO Logistic")
results_rf    <- eval_model(final_fit_rf, test_data, "Random Forest")
results_svm   <- eval_model(final_fit_svm, test_data, "SVM-RBF")
results_xgb   <- eval_model(final_fit_xgb, test_data, "XGBoost")

baseline_table <- bind_rows(
  results_lasso,
  results_rf,
  results_svm,
  results_xgb
) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  arrange(desc(ROC_AUC))

print(baseline_table)

write.csv(
  baseline_table,
  file.path(save_dir, "Table_Baseline_Model_Comparison_TestSet.csv"),
  row.names = FALSE
)

# ROC curves for all models
get_roc_df <- function(final_fit, test_data, model_name) {
  preds <- test_data %>%
    select(Sample, Group) %>%
    bind_cols(
      predict(final_fit, test_data, type = "prob"),
      predict(final_fit, test_data, type = "class")
    ) %>%
    mutate(Group = factor(Group, levels = c("HC", "RA")))

  yardstick::roc_curve(preds, truth = Group, .pred_RA, event_level = "second") %>%
    mutate(Model = model_name)
}

roc_lasso <- get_roc_df(final_fit_lasso, test_data, "LASSO Logistic")
roc_rf    <- get_roc_df(final_fit_rf, test_data, "Random Forest")
roc_svm   <- get_roc_df(final_fit_svm, test_data, "SVM-RBF")
roc_xgb   <- get_roc_df(final_fit_xgb, test_data, "XGBoost")

roc_all <- bind_rows(roc_lasso, roc_rf, roc_svm, roc_xgb)

p_roc_all <- ggplot(roc_all, aes(x = 1 - specificity, y = sensitivity, color = Model)) +
  geom_path(linewidth = 1.1) +
  geom_abline(linetype = "dashed") +
  theme_minimal(base_size = 14) +
  labs(
    title = "ROC Curves for ASV-level RA Classification Models",
    x = "False Positive Rate",
    y = "True Positive Rate"
  )

ggsave(
  filename = file.path(save_dir, "Figure_ROC_Model_Comparison.png"),
  plot = p_roc_all, width = 8, height = 6, dpi = 300
)

# Keep XGBoost as primary model for downstream interpretation
final_fit_xgb_asv <- final_fit_xgb
pred_xgb <- test_data %>%
  select(Sample, Group) %>%
  bind_cols(
    predict(final_fit_xgb_asv, test_data, type = "prob"),
    predict(final_fit_xgb_asv, test_data, type = "class")
  ) %>%
  mutate(Group = factor(Group, levels = c("HC", "RA")))

# =============================================================================
# 11) XGBoost primary model evaluation
# =============================================================================
eval_tbl <- tibble(
  Accuracy = yardstick::accuracy(pred_xgb, truth = Group, estimate = .pred_class)$.estimate,
  Sensitivity = yardstick::sens(pred_xgb, truth = Group, estimate = .pred_class, event_level = "second")$.estimate,
  Specificity = yardstick::spec(pred_xgb, truth = Group, estimate = .pred_class, event_level = "second")$.estimate,
  ROC_AUC = yardstick::roc_auc(pred_xgb, truth = Group, .pred_RA, event_level = "second")$.estimate
)

write.csv(
  eval_tbl,
  file.path(save_dir, "Table_XGBoost_Final_Metrics.csv"),
  row.names = FALSE
)

cm <- conf_mat(pred_xgb, truth = Group, estimate = .pred_class)
capture.output(
  cm,
  file = file.path(save_dir, "Confusion_Matrix_XGBoost.txt")
)

cm_plot <- autoplot(cm, type = "heatmap")

ggsave(
  filename = file.path(save_dir, "Figure_Confusion_Matrix_XGBoost.png"),
  plot = cm_plot, width = 6, height = 5, dpi = 300
)

roc_data_xgb <- yardstick::roc_curve(
  pred_xgb,
  truth = Group,
  .pred_RA,
  event_level = "second"
)

p_roc_xgb <- ggplot(roc_data_xgb, aes(x = 1 - specificity, y = sensitivity)) +
  geom_path(linewidth = 1.2) +
  geom_abline(linetype = "dashed") +
  theme_minimal(base_size = 14) +
  labs(
    title = "ROC Curve for RA Prediction (ASV-level XGBoost)",
    x = "False Positive Rate",
    y = "True Positive Rate"
  )

ggsave(
  filename = file.path(save_dir, "Figure_ROC_XGBoost_ASV.png"),
  plot = p_roc_xgb, width = 7, height = 6, dpi = 300
)

roc_obj <- pROC::roc(
  response = pred_xgb$Group,
  predictor = pred_xgb$.pred_RA,
  levels = c("HC", "RA"),
  direction = "<"
)

auc_out <- data.frame(
  AUC = as.numeric(pROC::auc(roc_obj)),
  CI_low = as.numeric(pROC::ci.auc(roc_obj)[1]),
  CI_high = as.numeric(pROC::ci.auc(roc_obj)[3])
)

write.csv(
  auc_out,
  file.path(save_dir, "Table_XGBoost_AUC_95CI.csv"),
  row.names = FALSE
)

# =============================================================================
# 12) XGBoost feature importance
# =============================================================================
xgb_fit_obj <- extract_fit_parsnip(final_fit_xgb_asv)$fit
imp <- xgboost::xgb.importance(model = xgb_fit_obj)

write.csv(
  imp,
  file.path(save_dir, "XGB_ASV_Feature_Importance.csv"),
  row.names = FALSE
)

top_n_imp <- 20
imp_top <- imp %>%
  slice_max(order_by = Gain, n = top_n_imp) %>%
  left_join(tax_info_df, by = c("Feature" = "ASV")) %>%
  mutate(
    Genus = str_extract(Taxon, "g__[^;]+"),
    Genus = ifelse(is.na(Genus), "Unknown", str_remove(Genus, "g__")),
    short_id = str_sub(Feature, 1, 8),
    plot_label = paste0(Genus, " (", short_id, ")")
  )

p_imp <- ggplot(imp_top, aes(x = reorder(plot_label, Gain), y = Gain)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_minimal(base_size = 13) +
  labs(
    title = paste0("Top ", top_n_imp, " ASVs by XGBoost Importance"),
    x = NULL,
    y = "Gain"
  )

ggsave(
  filename = file.path(save_dir, "Figure_XGBoost_Top20_ASV_Importance.png"),
  plot = p_imp, width = 10, height = 7, dpi = 300
)

top_asv_tax <- tibble(ASV = imp_top$Feature) %>%
  left_join(tax_info_df, by = "ASV") %>%
  mutate(
    Genus = str_extract(Taxon, "g__[^;]+"),
    Species = str_extract(Taxon, "s__[^;]+")
  )

write.csv(
  top_asv_tax,
  file.path(save_dir, "Table_XGB_Top_ASVs_With_Taxonomy.csv"),
  row.names = FALSE
)

# =============================================================================
# 12A) Merge XGBoost importance with DESeq2 results
# =============================================================================
xgb_deseq2_merged <- imp %>%
  left_join(
    final_deseq2 %>%
      select(ASV, log2FoldChange, padj, Direction, Genus, Species, Taxon),
    by = c("Feature" = "ASV")
  ) %>%
  arrange(desc(Gain))

write.csv(
  xgb_deseq2_merged,
  file.path(save_dir, "Table_XGB_Importance_Merged_with_DESeq2.csv"),
  row.names = FALSE
)

xgb_deseq2_top20 <- xgb_deseq2_merged %>%
  slice_max(order_by = Gain, n = 20)

write.csv(
  xgb_deseq2_top20,
  file.path(save_dir, "Table_XGB_Top20_Importance_Merged_with_DESeq2.csv"),
  row.names = FALSE
)

# =============================================================================
# 13) Repeated train/test validation for XGBoost stability
# =============================================================================
set.seed(123)
seeds <- c(101, 202, 303, 404, 505, 606, 707, 808, 909, 1001)

repeat_results <- lapply(seeds, function(s) {
  set.seed(s)

  split_rep <- initial_split(ml_df, prop = 0.8, strata = Group)
  train_rep <- training(split_rep)
  test_rep  <- testing(split_rep)

  rec_rep <- recipe(Group ~ ., data = train_rep) %>%
    update_role(Sample, new_role = "id") %>%
    step_zv(all_predictors()) %>%
    step_log(all_predictors(), offset = 1) %>%
    step_normalize(all_predictors())

  folds_rep <- vfold_cv(train_rep, v = 5, strata = Group)

  wf_rep <- workflow() %>%
    add_recipe(rec_rep) %>%
    add_model(xgb_spec)

  set.seed(s)
  tuned_rep <- tune_grid(
    wf_rep,
    resamples = folds_rep,
    grid = xgb_grid,
    metrics = metric_fn
  )

  best_rep <- collect_metrics(tuned_rep) %>%
    dplyr::filter(.metric == "roc_auc") %>%
    dplyr::arrange(dplyr::desc(mean)) %>%
    dplyr::slice(1) %>%
    dplyr::select(learn_rate, mtry, tree_depth, min_n, loss_reduction, sample_size)

  final_wf_rep <- finalize_workflow(wf_rep, best_rep)
  final_fit_rep <- fit(final_wf_rep, data = train_rep)

  pred_rep <- test_rep %>%
    select(Sample, Group) %>%
    bind_cols(
      predict(final_fit_rep, test_rep, type = "prob"),
      predict(final_fit_rep, test_rep, type = "class")
    ) %>%
    mutate(Group = factor(Group, levels = c("HC", "RA")))

  data.frame(
    seed = s,
    accuracy = yardstick::accuracy(pred_rep, truth = Group, estimate = .pred_class)$.estimate,
    sensitivity = yardstick::sens(pred_rep, truth = Group, estimate = .pred_class, event_level = "second")$.estimate,
    specificity = yardstick::spec(pred_rep, truth = Group, estimate = .pred_class, event_level = "second")$.estimate,
    roc_auc = yardstick::roc_auc(pred_rep, truth = Group, .pred_RA, event_level = "second")$.estimate
  )
})

repeat_results_df <- bind_rows(repeat_results)
print(repeat_results_df)

repeat_summary <- repeat_results_df %>%
  summarise(
    mean_accuracy = mean(accuracy, na.rm = TRUE),
    sd_accuracy = sd(accuracy, na.rm = TRUE),
    mean_sensitivity = mean(sensitivity, na.rm = TRUE),
    sd_sensitivity = sd(sensitivity, na.rm = TRUE),
    mean_specificity = mean(specificity, na.rm = TRUE),
    sd_specificity = sd(specificity, na.rm = TRUE),
    mean_roc_auc = mean(roc_auc, na.rm = TRUE),
    sd_roc_auc = sd(roc_auc, na.rm = TRUE)
  )

print(repeat_summary)

write.csv(
  repeat_results_df,
  file.path(save_dir, "Repeated_Validation_All_Runs.csv"),
  row.names = FALSE
)

write.csv(
  repeat_summary,
  file.path(save_dir, "Repeated_Validation_Summary.csv"),
  row.names = FALSE
)

repeat_long <- repeat_results_df %>%
  pivot_longer(
    cols = c(accuracy, sensitivity, specificity, roc_auc),
    names_to = "Metric",
    values_to = "Value"
  )

p_repeat <- ggplot(repeat_long, aes(x = Metric, y = Value, fill = Metric)) +
  geom_boxplot() +
  theme_minimal(base_size = 14) +
  labs(
    title = "Model Performance Across Repeated Train-Test Splits",
    x = NULL,
    y = "Performance"
  ) +
  theme(legend.position = "none")

ggsave(
  filename = file.path(save_dir, "Figure_Repeated_Validation_Performance.png"),
  plot = p_repeat, width = 8, height = 5, dpi = 300
)

# =============================================================================
# 14) Final console summary
# =============================================================================
cat("\n================ FINAL SUMMARY ================\n")
cat("HC samples:", length(hc_cols), "\n")
cat("RA samples:", length(ra_cols), "\n")
cat("Total ASVs:", nrow(asv_profile_df), "\n")
cat("Filtered ASVs used for ecology/ML:", ncol(asv_mat_filt), "\n\n")
cat("Results saved in folder:\n")
cat(save_dir, "\n")
cat("==============================================\n")
