args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[[1]], winslash = "/") else normalizePath(".", winslash = "/")
out_dir <- file.path(root, "figures", "generated")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
local_lib <- file.path(root, "work", "Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Required R package ggplot2 is unavailable")
if (!requireNamespace("svglite", quietly = TRUE)) stop("Required R package svglite is unavailable")
if (!requireNamespace("ragg", quietly = TRUE)) stop("Required R package ragg is unavailable")
library(ggplot2)

base_family <- "Arial"
col_ap <- "#167D9A"
col_auc <- "#626A73"
col_interaction <- "#167D9A"
col_reference <- "#333333"

fig1 <- read.csv(file.path(root, "data", "figure_source", "NPASS_TCM_Figure1_split_source.csv"), check.names = FALSE)
fig2 <- read.csv(file.path(root, "data", "figure_source", "NPASS_TCM_Figure2_dualcold_source.csv"), check.names = FALSE)
fig3 <- read.csv(file.path(root, "data", "figure_source", "NPASS_TCM_Figure3_BindingDB_delta_source.csv"), check.names = FALSE)

common_theme <- theme_classic(base_size = 6.5, base_family = base_family) +
  theme(
    axis.line = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.title = element_text(size = 6.5),
    axis.text = element_text(size = 5.7, colour = "#222222"),
    plot.title = element_text(size = 7, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 5.7, colour = "#444444"),
    legend.title = element_text(size = 5.8),
    legend.text = element_text(size = 5.5),
    plot.margin = margin(5, 8, 5, 5, unit = "pt")
  )

# Figure 1: independent point estimates by split design. Test sets are not all identical.
fig1$split_label <- factor(
  fig1$split,
  levels = c("Compound-grouped", "PMID-grouped", "Dual-cold"),
  labels = c("Compound grouped\nn = 6,517; prevalence = 33.3%",
             "PMID grouped\nn = 5,579; prevalence = 26.5%",
             "Dual-cold\nn = 5,579; prevalence = 26.5%")
)
fig1_long <- rbind(
  data.frame(split_label = fig1$split_label, metric = "Average precision", value = fig1$average_precision),
  data.frame(split_label = fig1$split_label, metric = "ROC-AUC", value = fig1$roc_auc)
)
fig1_long$metric <- factor(fig1_long$metric, levels = c("Average precision", "ROC-AUC"))
p1 <- ggplot(fig1_long, aes(x = split_label, y = value, colour = metric, shape = metric)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.34), stroke = 0.35) +
  scale_colour_manual(values = c("Average precision" = col_ap, "ROC-AUC" = col_auc)) +
  scale_shape_manual(values = c("Average precision" = 16, "ROC-AUC" = 17)) +
  scale_y_continuous(limits = c(0, 0.9), breaks = seq(0, 0.9, 0.15), expand = expansion(mult = c(0, 0.03))) +
  labs(title = "Evaluation design changes measured performance",
       subtitle = "PMID-grouped and dual-cold share validation pairs; compound-grouped uses a different test population",
       x = NULL, y = "Score", colour = NULL, shape = NULL) +
  common_theme + theme(legend.position = "top", axis.text.x = element_text(size = 5.6, lineheight = 0.95))

# Figure 2: fixed baselines on the same dual-cold OOF test pairs.
model_levels <- c("Target-activity-rate baseline", "Morgan top-5 nearest neighbor",
                  "Additive logistic regression", "Random forest",
                  "Histogram gradient boosting", "Target-fingerprint interaction logistic")
fig2$model <- factor(fig2$model, levels = model_levels)
fig2_long <- rbind(
  data.frame(model = fig2$model, metric = "Average precision", value = fig2$average_precision),
  data.frame(model = fig2$model, metric = "ROC-AUC", value = fig2$roc_auc)
)
fig2_long$metric <- factor(fig2_long$metric, levels = c("Average precision", "ROC-AUC"))
p2 <- ggplot(fig2_long, aes(x = value, y = model, colour = metric, shape = metric)) +
  geom_point(size = 2.0, position = position_dodge(width = 0.55), stroke = 0.35) +
  scale_colour_manual(values = c("Average precision" = col_ap, "ROC-AUC" = col_auc)) +
  scale_shape_manual(values = c("Average precision" = 16, "ROC-AUC" = 17)) +
  scale_y_discrete(labels = c("Target-activity-rate baseline" = "Target prior",
                              "Morgan top-5 nearest neighbor" = "Morgan top-5",
                              "Additive logistic regression" = "Additive logistic",
                              "Random forest" = "Random forest",
                              "Histogram gradient boosting" = "Hist. gradient boosting",
                              "Target-fingerprint interaction logistic" = "Interaction logistic")) +
  scale_x_continuous(limits = c(0, 0.75), breaks = seq(0, 0.75, 0.15), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Fixed-model comparison under dual-cold evaluation",
       subtitle = "5,579 OOF pairs; positive prevalence = 26.5%; point estimates",
       x = "Score", y = NULL, colour = NULL, shape = NULL) +
  common_theme + theme(legend.position = "top", axis.text.y = element_text(size = 5.6))

# Figure 3: paired external AP differences and paper–pair-expanded sensitivity intervals.
fig3 <- fig3[fig3$metric == "Average precision", ]
fig3$comparison <- factor(
  fig3$comparison,
  levels = c("Interaction minus target-activity-rate", "Interaction minus Morgan top-5",
             "Interaction minus additive logistic"),
  labels = c("Interaction minus target prior", "Interaction minus Morgan top-5",
             "Interaction minus additive logistic")
)
p3 <- ggplot(fig3, aes(x = median_difference, y = comparison)) +
  geom_vline(xintercept = 0, linewidth = 0.45, colour = col_reference, linetype = "dashed") +
  geom_segment(aes(x = ci_lower, xend = ci_upper, yend = comparison),
               linewidth = 0.7, colour = col_auc) +
  geom_point(size = 2.2, colour = col_interaction) +
  scale_x_continuous(limits = c(-0.02, 0.09), breaks = seq(-0.02, 0.08, 0.02),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(title = "External AP advantage is uncertain against two baselines",
       subtitle = "Median paired difference and percentile 95% interval; 2,000 compound/PMID resamples",
       x = "Interaction-model AP difference", y = NULL) +
  common_theme + theme(axis.text.y = element_text(size = 5.8)) +
  annotate("text", x = 0.089, y = 3.35, hjust = 1, vjust = 1,
           label = "19,774 paper-pair records | 19,256 unique pairs | 947 PMIDs",
           size = 5.2 / ggplot2::.pt, family = base_family, colour = "#444444")

save_plot <- function(plot, stem, width_mm, height_mm, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(file.path(out_dir, paste0(stem, ".svg")), width = w, height = h,
                   system_fonts = list(sans = base_family), bg = "white")
  print(plot); grDevices::dev.off()
  grDevices::cairo_pdf(file.path(out_dir, paste0(stem, ".pdf")), width = w, height = h,
                       family = base_family, bg = "white")
  print(plot); grDevices::dev.off()
  ragg::agg_tiff(file.path(out_dir, paste0(stem, ".tiff")), width = w, height = h,
                 units = "in", res = dpi, compression = "lzw")
  print(plot); grDevices::dev.off()
  ragg::agg_png(file.path(out_dir, paste0(stem, "_preview.png")), width = w, height = h,
                units = "in", res = 300)
  print(plot); grDevices::dev.off()
}

save_plot(p1, "Figure1_split_design", 183, 78)
save_plot(p2, "Figure2_dualcold_models", 183, 92)
save_plot(p3, "Figure3_BindingDB_AP_differences", 183, 78)
