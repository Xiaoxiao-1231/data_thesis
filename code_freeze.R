#==============================================================================
#complete analysis script: bayesian community detection in ptsd symptom network
#strictly aligned with method specifications | bgms 0.2.0.0 & easybgm 0.5.1
#==============================================================================

#------------------------------------------------------------------------------
#1. environment setup and helper functions
#------------------------------------------------------------------------------
#install missing packages if needed:
#install.packages(c("bgms", "easybgm", "ggplot2", "reshape2", "qgraph", "mclust"))

library(bgms)
library(easybgm)
library(ggplot2)
library(reshape2)
library(qgraph)
library(mclust) #used for adjusted rand index (ari) against theoretical benchmarks

#load helper functions from repository root (ensure zero-count bf returns na)
stopifnot(file.exists("T_functions.R"))
source("T_functions.R")

cat("R version:      ", R.version.string, "\n")
cat("bgms version:   ", as.character(packageVersion("bgms")), "\n")
cat("easybgm version:", as.character(packageVersion("easybgm")), "\n")

output_dir <- "thesis_results"
if (!dir.exists(output_dir)) dir.create(output_dir)

#------------------------------------------------------------------------------
#2. data loading and quality checks
#------------------------------------------------------------------------------
#use repository-relative path for blinded decoy data; replace path when unblinding
data_path <- "decoy_data_5.RDS"
stopifnot(file.exists(data_path))
raw_data <- readRDS(data_path)

#verify item count, missing values, and complete sample size
cat("Raw dimensions:", nrow(raw_data), "participants x", ncol(raw_data), "items\n")
stopifnot(ncol(raw_data) == 17)

missing_per_item <- colSums(is.na(raw_data))
cat("Missing responses per item:\n")
print(missing_per_item)

complete_idx <- complete.cases(raw_data)
data <- as.data.frame(raw_data[complete_idx, ])
cat("Excluded participants:", sum(!complete_idx), "| Final analytic N:", nrow(data), "\n")

#check that observed response values fall within 1 to 5
val_range <- range(as.matrix(data))
cat("Observed response range:", val_range[1], "to", val_range[2], "\n")
stopifnot(val_range[1] >= 1 && val_range[2] <= 5)

#print original column names before renaming to verify d1-d3 alignment at columns 13:15
cat("Original column order prior to standardization:\n")
print(colnames(data))

#assign standard pcl-c 17-item labels:
#1-5: r1-r5 (re-experiencing) | 6-7: a1-a2 (avoidance) | 8: n1 (amnesia)
#9-12: n2-n5 (emotional numbing) | 13-15: d1-d3 (dysphoric arousal) | 16-17: aa1-aa2 (anxious arousal)
item_names <- c(
  "R1", "R2", "R3", "R4", "R5",
  "A1", "A2",
  "N1",
  "N2", "N3", "N4", "N5",
  "D1", "D2", "D3",
  "AA1", "AA2"
)
colnames(data) <- item_names

#------------------------------------------------------------------------------
#3. fit primary bayesian omrf + sbm prior model
#------------------------------------------------------------------------------
#specify priors and sampler per method section:
#-within-cluster edge inclusion ~ beta(8, 1), between-cluster ~ beta(1, 8)
#-lambda = 4 (prior k - 1 ~ poisson(4), e[t] approx 3.93), dirichlet_alpha = 1
#-pairwise interactions ~ normal(0, scale = 1), thresholds ~ beta-prime(0.5, 0.5)
#-adaptive metropolis sampler, 4 chains, 5,000 warmup + 25,000 retained draws
sbm_primary <- sbm_prior(
  alpha = 8,
  beta = 1,
  alpha_between = 1,
  beta_between = 8,
  lambda = 4,
  dirichlet_alpha = 1
)

fit_main <- bgm(
  x = data,
  variable_type = "ordinal",
  edge_selection = TRUE,
  edge_prior = sbm_primary,
  interaction_prior = bgms::normal_prior(scale = 1),
  update_method = "adaptive-metropolis",
  chains = 4,
  iter = 25000,
  warmup = 5000,
  seed = 2026
)
saveRDS(fit_main, file.path(output_dir, "fit_main.rds"))

#------------------------------------------------------------------------------
#4. mcmc convergence diagnostics
#------------------------------------------------------------------------------
#extract rhat, n_eff (ess), and mcse directly from summary(fit_main)
sum_fit <- summary(fit_main)

pw_sum  <- as.data.frame(sum_fit$pairwise)
ind_sum <- as.data.frame(sum_fit$indicator)
th_sum  <- as.data.frame(sum_fit$main)

diag_table <- data.frame(
  Parameter_Class = c(
    "Pairwise Interactions (136 edges)",
    "Edge Inclusion Indicators (136 edges)",
    "Category Thresholds"
  ),
  Max_Rhat   = c(round(max(pw_sum$Rhat, na.rm = TRUE), 4),
                 round(max(ind_sum$Rhat, na.rm = TRUE), 4),
                 round(max(th_sum$Rhat, na.rm = TRUE), 4)),
  Min_ESS    = c(round(min(pw_sum$n_eff, na.rm = TRUE), 1),
                 round(min(ind_sum$n_eff, na.rm = TRUE), 1),
                 round(min(th_sum$n_eff, na.rm = TRUE), 1)),
  Median_ESS = c(round(median(pw_sum$n_eff, na.rm = TRUE), 1),
                 round(median(ind_sum$n_eff, na.rm = TRUE), 1),
                 round(median(th_sum$n_eff, na.rm = TRUE), 1)),
  Max_MCSE   = c(round(max(pw_sum$mcse, na.rm = TRUE), 5),
                 round(max(ind_sum$mcse, na.rm = TRUE), 5),
                 round(max(th_sum$mcse, na.rm = TRUE), 5)),
  row.names  = NULL
)
cat("\n=== Table 1: MCMC Convergence Diagnostics ===\n")
print(diag_table)
write.csv(diag_table, file.path(output_dir, "table1_convergence_diagnostics.csv"), row.names = FALSE)
write.csv(
  fit_main$posterior_summary_pairwise_allocations,
  file.path(output_dir, "table1b_coclustering_diagnostics.csv"),
  row.names = TRUE
)

#------------------------------------------------------------------------------
#5. occupied community counts (t) and bayes factors
#------------------------------------------------------------------------------
res_T <- occupied_cluster_summary(fit_main)
write.csv(res_T$table, file.path(output_dir, "table3_occupied_clusters_main.csv"), row.names = FALSE)

cat("\n=== Planned Pairwise Count Bayes Factors (Occupied Communities T) ===\n")
bf_54   <- bf_num_clusters(res_T, 5, 4) #primary test: 5 vs 4 clusters
bf_43   <- bf_num_clusters(res_T, 4, 3) #4 clusters vs ega 3 clusters
bf_53   <- bf_num_clusters(res_T, 5, 3) #5 clusters vs ega 3 clusters
bf_comp <- clusterBayesfactor(fit_main)

cat(sprintf("Occupied-Cluster Clustering BF (T > 1 vs. T = 1): %.4f\n", res_T$bf_clustering))
cat(sprintf("Component-Based Clustering BF (K > 1 vs. K = 1):  %.4f\n", bf_comp))

#save planned count bayes factors explicitly to csv for results reporting
count_bf_table <- data.frame(
  Comparison = c(
    "Primary Test: 5 vs. 4 Occupied Communities (BF_54)",
    "4 vs. 3 Occupied Communities (BF_43)",
    "5 vs. 3 Occupied Communities (BF_53)",
    "Overall Clustering: T > 1 vs. T = 1 (Occupied)",
    "Overall Clustering: K > 1 vs. K = 1 (Components)"
  ),
  Bayes_Factor = c(bf_54, bf_43, bf_53, res_T$bf_clustering, bf_comp),
  Inverse_BF   = 1 / c(bf_54, bf_43, bf_53, res_T$bf_clustering, bf_comp),
  row.names    = NULL
)
write.csv(count_bf_table, file.path(output_dir, "table3b_planned_count_bayes_factors.csv"), row.names = FALSE)

#------------------------------------------------------------------------------
#6. symptom allocations, co-clustering matrix, and planned d1-d3 / n1 events
#------------------------------------------------------------------------------
sbm_res     <- extract_sbm(fit_main)
coclust_mat <- sbm_res$posterior_mean_coclustering_matrix
rownames(coclust_mat) <- colnames(coclust_mat) <- item_names
write.csv(round(coclust_mat, 4), file.path(output_dir, "table6_full_17x17_coclustering.csv"))

#extract all 100,000 posterior allocation draws (100000 x 17)
alloc_list  <- fit_main$raw_samples$allocations
alloc_draws <- do.call(rbind, alloc_list)

#helper function to compute both unconditional and conditional (t > 1) d1-d3 event probabilities
compute_d1_d3_events <- function(draws) {
  #column indices: 6:7 = a1-a2, 8 = n1, 9:12 = n2-n5, 8:12 = all 5 numbing, 13:15 = d1-d3
  t_vec <- apply(draws, 1, function(z) length(unique(z)))
  multi_idx <- t_vec > 1
  
  ev1 <- apply(draws, 1, function(z) length(unique(z[13:15])) == 1)
  ev2 <- apply(draws, 1, function(z) {
    length(unique(z[13:15])) == 1 && !(z[13] %in% z[8:12])
  })
  ev3 <- apply(draws, 1, function(z) {
    length(unique(z[13:15])) == 1 && sum(z == z[13]) == 3
  })
  ev4 <- apply(draws, 1, function(z) {
    length(unique(z[c(8:12, 13:15)])) == 1
  })
  
  cond_mean <- function(v) {
    if (sum(multi_idx) == 0) return(NA_real_)
    mean(v[multi_idx])
  }
  
  c(
    Event1_D1_D3_Together_Uncond            = mean(ev1),
    Event2_D1_D3_No_Numbing_Uncond          = mean(ev2),
    Event3_D1_D3_Exact_Standalone_Uncond    = mean(ev3),
    Event4_D1_D3_With_All5_Numbing_Uncond   = mean(ev4),
    Event1_D1_D3_Together_Cond_Tgt1         = cond_mean(ev1),
    Event2_D1_D3_No_Numbing_Cond_Tgt1       = cond_mean(ev2),
    Event3_D1_D3_Exact_Standalone_Cond_Tgt1 = cond_mean(ev3),
    Event4_D1_D3_With_All5_Numbing_Cond_Tgt1 = cond_mean(ev4),
    Prop_Draws_T_gt_1                       = mean(multi_idx)
  )
}

events_main <- compute_d1_d3_events(alloc_draws)
cat("\n=== Posterior Probabilities of Planned D1-D3 Events (Unconditional & Conditional on T > 1) ===\n")
print(round(events_main, 4))

#chain-specific consistency check across all four mcmc chains
chain_check <- do.call(rbind, lapply(seq_along(alloc_list), function(c_idx) {
  cd <- alloc_list[[c_idx]]
  t_counts <- apply(cd, 1, function(z) length(unique(z)))
  evs <- compute_d1_d3_events(cd)
  data.frame(
    Chain     = c_idx,
    P_T3      = round(mean(t_counts == 3), 4),
    P_T4      = round(mean(t_counts == 4), 4),
    P_T5      = round(mean(t_counts == 5), 4),
    P_T6      = round(mean(t_counts == 6), 4),
    t(round(evs[1:4], 4)),
    row.names = NULL
  )
}))
cat("\n=== Table 2: Chain-Specific Consistency Check ===\n")
print(chain_check)
write.csv(chain_check, file.path(output_dir, "table2_chain_consistency.csv"), row.names = FALSE)

#summarize d1-d3 and n1 pairwise co-clustering probabilities alongside planned events
events_and_pairs <- rbind(
  data.frame(Metric = names(events_main), Probability = round(as.numeric(events_main), 4), row.names = NULL),
  data.frame(Metric = "Mean_Coclust_D1D3_with_N1",   Probability = round(mean(coclust_mat[13:15, 8]), 4), row.names = NULL),
  data.frame(Metric = "Mean_Coclust_D1D3_with_N2N5", Probability = round(mean(coclust_mat[13:15, 9:12]), 4), row.names = NULL),
  data.frame(Metric = "Mean_Coclust_N1_with_N2N5",   Probability = round(mean(coclust_mat[8, 9:12]), 4), row.names = NULL),
  data.frame(Metric = "Mean_Coclust_N1_with_A1A2",   Probability = round(mean(coclust_mat[8, 6:7]), 4), row.names = NULL)
)
write.csv(events_and_pairs, file.path(output_dir, "table7_D1_D3_and_N1_events.csv"), row.names = FALSE)

#compute dahl representative partition minimizing squared error to posterior co-clustering matrix
unique_draws <- unique(alloc_draws)
sq_errors <- apply(unique_draws, 1, function(z) {
  ind_mat <- outer(z, z, "==") * 1
  sum((ind_mat - coclust_mat)^2)
})
rep_partition <- unname(unique_draws[which.min(sq_errors), ])

#compare representative partition against ega (3-cluster), simms (4-cluster), and elhai (5-cluster)
ega_vec   <- c(1,1,1,1,1, 3,3, 3, 2,2,2,2, 2,2,2, 1,1)
simms_vec <- c(1,1,1,1,1, 2,2, 3, 3,3,3,3, 3,3,3, 4,4)
elhai_vec <- c(1,1,1,1,1, 2,2, 3, 3,3,3,3, 4,4,4, 5,5)

partition_comparison <- data.frame(
  Item                    = item_names,
  Posterior_Mode          = unname(sbm_res$posterior_mode_allocations),
  Representative_Dahl     = rep_partition,
  EGA_Hoorelbeke_3Cluster = ega_vec,
  Simms_4Cluster_Theory   = simms_vec,
  Elhai_5Cluster_Theory   = elhai_vec,
  row.names               = NULL
)
cat("\n=== Table 5: Partition Comparison Across Benchmark Solutions ===\n")
print(partition_comparison)
write.csv(partition_comparison, file.path(output_dir, "table5_node_partitions_comparison.csv"), row.names = FALSE)

#compute adjusted rand index (ari) between dahl representative partition and theoretical benchmarks
ari_summary <- data.frame(
  Benchmark_Model = c("EGA (Hoorelbeke et al., 2021 - 3 clusters)",
                      "Simms et al. (2002 - 4 clusters)",
                      "Elhai et al. (2011 - 5 clusters)"),
  ARI_vs_Dahl     = round(c(adjustedRandIndex(rep_partition, ega_vec),
                            adjustedRandIndex(rep_partition, simms_vec),
                            adjustedRandIndex(rep_partition, elhai_vec)), 4),
  row.names       = NULL
)
cat("\n=== Partition Agreement (Adjusted Rand Index vs. Dahl Representative) ===\n")
print(ari_summary)
write.csv(ari_summary, file.path(output_dir, "table5b_partition_ari_benchmarks.csv"), row.names = FALSE)

#------------------------------------------------------------------------------
#7. evidence classification, model-averaged weights, and 95% hdi for all 136 edges
#------------------------------------------------------------------------------
edge_weights <- coef(fit_main)$pairwise
bf_mat       <- extract_inclusion_bf(fit_main)
log_bf_mat   <- extract_inclusion_bf(fit_main, log = TRUE)
rownames(edge_weights) <- colnames(edge_weights) <- item_names
rownames(bf_mat)       <- colnames(bf_mat)       <- item_names
rownames(log_bf_mat)   <- colnames(log_bf_mat)   <- item_names

#extract labeled posterior draws and enforce zero weight for excluded draws (model-averaged hdi)
pw_draws  <- bgms::extract_pairwise_interactions(fit_main)
ind_draws <- bgms::extract_indicators(fit_main)
pw_labels <- colnames(pw_draws)

stopifnot(
  !is.null(pw_labels),
  length(pw_labels) == ncol(pw_draws),
  identical(dim(pw_draws), dim(ind_draws)),
  identical(colnames(pw_draws), colnames(ind_draws))
)
pw_draws_ma <- pw_draws * ind_draws

#tokenize each label by non-alphanumeric delimiters to match node pairs regardless of formatting
parsed_pairs <- lapply(pw_labels, function(lbl) {
  tokens <- unlist(strsplit(lbl, "[^A-Za-z0-9]+"))
  tokens[tokens != ""]
})

#helper function to compute 95% highest density interval (hdi) without element name pollution
calc_hdi <- function(vec, credMass = 0.95) {
  sorted <- sort(unname(vec))
  n <- length(sorted)
  ci_idx_inc <- floor(credMass * n)
  n_cis <- n - ci_idx_inc
  ci_width <- sorted[(ci_idx_inc + 1):n] - sorted[1:n_cis]
  min_idx <- which.min(ci_width)
  c(lower = sorted[min_idx], upper = sorted[min_idx + ci_idx_inc])
}

upper_pairs <- which(upper.tri(edge_weights), arr.ind = TRUE)
edge_table <- do.call(rbind, lapply(seq_len(nrow(upper_pairs)), function(idx) {
  r  <- upper_pairs[idx, 1]
  c  <- upper_pairs[idx, 2]
  n1 <- item_names[r]
  n2 <- item_names[c]
  
  #match column index by unordered node pair set to prevent ordering mismatches
  col_match <- which(vapply(parsed_pairs, function(tok) {
    length(tok) == 2 && setequal(tok, c(n1, n2))
  }, logical(1)))
  stopifnot(length(col_match) == 1)
  
  bf_val     <- unname(bf_mat[r, c])
  log10_bf   <- unname(log_bf_mat[r, c]) / log(10)
  est        <- unname(edge_weights[r, c])
  hdi        <- calc_hdi(pw_draws_ma[, col_match], 0.95)
  
  cat_label <- ifelse(bf_val >= 10, "Strong Inclusion (BF10 >= 10)",
                      ifelse(bf_val <= 0.1, "Strong Exclusion (BF10 <= 0.1)",
                             "Inconclusive (0.1 < BF10 < 10)"))
  data.frame(
    Node1             = n1,
    Node2             = n2,
    Inclusion_BF10    = bf_val,
    Log10_BF10        = log10_bf,
    Evidence_Category = cat_label,
    Posterior_Mean    = round(est, 4),
    HDI_95_Lower      = round(unname(hdi["lower"]), 4),
    HDI_95_Upper      = round(unname(hdi["upper"]), 4),
    row.names         = NULL
  )
}))

cat("\n=== Summary of All 136 Possible Edges ===\n")
print(table(edge_table$Evidence_Category))
cat(sprintf("Proportion with Strong Inclusion Evidence (BF10 >= 10): %.2f%%\n",
            mean(edge_table$Inclusion_BF10 >= 10) * 100))
write.csv(edge_table, file.path(output_dir, "table4_all_136_edges_summary.csv"), row.names = FALSE)

#------------------------------------------------------------------------------
#8. publication-ready figures (300 dpi)
#------------------------------------------------------------------------------
#figure 1: full 17-symptom posterior co-clustering matrix heatmap
melted_full <- melt(coclust_mat)
p_fig1 <- ggplot(melted_full, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2.6) +
  scale_x_discrete(limits = item_names) +
  scale_y_discrete(limits = rev(item_names)) +
  scale_fill_gradient2(low = "#f7fbff", mid = "#6baed6", high = "#08306b",
                       midpoint = 0.5, limits = c(0, 1), name = "Co-clustering\nProbability") +
  labs(title = "Figure 1. Full 17-Symptom Posterior Co-clustering Matrix",
       subtitle = "SBM Prior: Beta(8,1) within, Beta(1,8) between, lambda = 4", x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "bold"), panel.grid = element_blank())
ggsave(file.path(output_dir, "fig1_full_17x17_coclustering.png"), p_fig1, width = 9.5, height = 8, dpi = 300)

#figure 2: focused co-clustering heatmap for n1-n5, d1-d3, and aa1-aa2
sub_names  <- item_names[8:17]
melted_sub <- melt(coclust_mat[8:17, 8:17])
p_fig2 <- ggplot(melted_sub, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", value)), size = 3.3) +
  scale_x_discrete(limits = sub_names) +
  scale_y_discrete(limits = rev(sub_names)) +
  scale_fill_gradient2(low = "#f7fbff", mid = "#6baed6", high = "#08306b",
                       midpoint = 0.5, limits = c(0, 1), name = "Co-clustering\nProbability") +
  labs(
    title = "Figure 2. Posterior Co-clustering of Numbing and Arousal Symptoms",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "bold"), panel.grid = element_blank())
ggsave(file.path(output_dir, "fig2_focused_arousal_numbing.png"), p_fig2, width = 8.5, height = 7, dpi = 300)

#figure 3: 17-symptom network graph (strong inclusion bf10 >= 10, colored by dahl partition)
adj_strong <- edge_weights * (bf_mat >= 10)
png(file.path(output_dir, "fig3_full_17item_network.png"), width = 2600, height = 2100, res = 300)
qgraph(adj_strong, layout = "spring", groups = as.factor(paste("Community", rep_partition)),
       labels = item_names, palette = "ggplot2", vsize = 7, label.cex = 1.1,
       posCol = "#1f78b4", negCol = "#e31a1c", legend = TRUE, legend.cex = 0.45,
       title = "Figure 3. 17-Symptom PTSD Network (Strong Inclusion Evidence BF10 >= 10)")
dev.off()

#figure 4: prior vs posterior distribution of occupied communities (t)
plot_sub  <- subset(res_T$table, prior > 1e-4 | posterior > 0)
t_plot_df <- melt(plot_sub[, c("clusters", "prior", "posterior")], id.vars = "clusters")
p_fig4 <- ggplot(t_plot_df, aes(x = factor(clusters), y = value, fill = variable)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_fill_manual(values = c("#bdbdbd", "#2b8cbe"), labels = c("Prior P(T = t)", "Posterior P(T = t | data)"), name = NULL) +
  labs(title = "Figure 4. Prior vs. Posterior Distribution of Occupied Symptom Communities (T)",
       x = "Number of Occupied Communities (T)", y = "Probability") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
ggsave(file.path(output_dir, "fig4_occupied_clusters_prior_vs_posterior.png"), p_fig4, width = 8, height = 5, dpi = 300)

#figure 5: exact log10 edge inclusion evidence plot across all 136 symptom pairs
edge_plot_df <- edge_table
edge_plot_df$Edge_Label <- paste0(edge_plot_df$Node1, " - ", edge_plot_df$Node2)
edge_plot_df <- edge_plot_df[order(edge_plot_df$Log10_BF10), ]
edge_plot_df$Edge_Label <- factor(edge_plot_df$Edge_Label, levels = edge_plot_df$Edge_Label)

p_fig5 <- ggplot(edge_plot_df, aes(x = Log10_BF10, y = Edge_Label, color = Evidence_Category)) +
  geom_point(size = 1.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  scale_color_manual(
    values = c(
      "Strong Inclusion (BF10 >= 10)"  = "#1f78b4",
      "Inconclusive (0.1 < BF10 < 10)" = "#999999",
      "Strong Exclusion (BF10 <= 0.1)" = "#e31a1c"
    ),
    name = "Evidence Category"
  ) +
  labs(
    title    = "Figure 5. Edge Inclusion Evidence Across All 136 Symptom Pairs",
    subtitle = "Dashed lines mark BF10 = 0.1 (log10 = -1) and BF10 = 10 (log10 = 1)",
    x        = expression(log[10](BF[10])),
    y        = "Symptom Pairs (Ordered by Evidence)"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "top")
ggsave(file.path(output_dir, "fig5_edge_evidence_plot.png"), p_fig5, width = 8.5, height = 6, dpi = 300)

#------------------------------------------------------------------------------
#9. prior sensitivity analysis across four alternative specifications
#------------------------------------------------------------------------------
sens_specs <- list(
  Sens1_Lambda3  = list(prior = sbm_prior(8, 1, 1, 8, lambda = 3, dirichlet_alpha = 1), scale = 1.0),
  Sens2_Lambda5  = list(prior = sbm_prior(8, 1, 1, 8, lambda = 5, dirichlet_alpha = 1), scale = 1.0),
  Sens3_WeakBeta = list(prior = sbm_prior(2, 1, 1, 2, lambda = 4, dirichlet_alpha = 1), scale = 1.0),
  Sens4_Scale1.5 = list(prior = sbm_prior(8, 1, 1, 8, lambda = 4, dirichlet_alpha = 1), scale = 1.5)
)

sens_summary_list <- list()

for (s_name in names(sens_specs)) {
  cat("\nRunning Sensitivity Model:", s_name, "...\n")
  spec <- sens_specs[[s_name]]
  fit_s <- bgm(
    x = data,
    variable_type = "ordinal",
    edge_selection = TRUE,
    edge_prior = spec$prior,
    interaction_prior = bgms::normal_prior(scale = spec$scale),
    update_method = "adaptive-metropolis",
    chains = 4,
    iter = 25000,
    warmup = 5000,
    seed = 2026
  )
  saveRDS(fit_s, file.path(output_dir, paste0("fit_", s_name, ".rds")))
  
  res_s   <- occupied_cluster_summary(fit_s)
  bf54_s  <- bf_num_clusters(res_s, 5, 4)
  bf43_s  <- bf_num_clusters(res_s, 4, 3)
  bf53_s  <- bf_num_clusters(res_s, 5, 3)
  
  alloc_s <- do.call(rbind, fit_s$raw_samples$allocations)
  evs_s   <- compute_d1_d3_events(alloc_s)
  bf_s    <- extract_inclusion_bf(fit_s)
  bf_vec  <- bf_s[upper.tri(bf_s)]
  
  sens_summary_list[[s_name]] <- data.frame(
    Model             = s_name,
    P_T3              = round(res_s$table$posterior[res_s$table$clusters == 3], 4),
    P_T4              = round(res_s$table$posterior[res_s$table$clusters == 4], 4),
    P_T5              = round(res_s$table$posterior[res_s$table$clusters == 5], 4),
    BF_54             = round(bf54_s, 4),
    BF_43             = round(bf43_s, 4),
    BF_53             = round(bf53_s, 4),
    t(round(evs_s, 4)),
    Edges_Strong_Incl = sum(bf_vec >= 10),
    Edges_Strong_Excl = sum(bf_vec <= 0.1),
    Edges_Inconcl     = sum(bf_vec > 0.1 & bf_vec < 10),
    row.names         = NULL
  )
}

sens_final_df <- do.call(rbind, sens_summary_list)
cat("\n=== Table 8 & 9: Complete Prior Sensitivity Comparison ===\n")
print(sens_final_df)
write.csv(sens_final_df, file.path(output_dir, "table8_sensitivity_analysis_summary.csv"), row.names = FALSE)

cat("\nAll primary and sensitivity models completed. Outputs saved to:", normalizePath(output_dir), "\n")