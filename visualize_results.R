#!/usr/bin/env Rscript

# Load required libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(viridis)

# Set theme
theme_set(theme_minimal(base_size = 12))

# Read the data
data <- read.csv("results/all_metrics.csv", stringsAsFactors = FALSE)

# Convert k_value to factor for better plotting
data$k_value <- factor(data$k_value, levels = c(0, 25, 51, 101, 179, 311))

# Create output directory for plots
dir.create("plots", showWarnings = FALSE)

# 1. QV Score Distribution by k-value (Boxplot)
p1 <- ggplot(data, aes(x = k_value, y = qv_score, fill = k_value)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 21, outlier.size = 3) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_viridis_d(name = "k-value") +
  labs(
    title = "Genotyping Quality (QV Score) by k-mer Size",
    subtitle = "Higher QV scores indicate better genotyping accuracy",
    x = "k-mer size",
    y = "QV Score",
    caption = "Based on 10 diploid hold-two-out samples per k-value"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "none"
  ) +
  ylim(0, 45)

ggsave("plots/qv_score_boxplot.png", p1, width = 10, height = 6, dpi = 300)

# 2. Divergence Percentage by k-value (Violin plot)
p2 <- ggplot(data, aes(x = k_value, y = divergence_pct, fill = k_value)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_boxplot(width = 0.1, fill = "white", alpha = 0.8) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
  scale_fill_viridis_d(name = "k-value") +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  labs(
    title = "Genotype Divergence by k-mer Size",
    subtitle = "Lower divergence indicates better genotype prediction",
    x = "k-mer size",
    y = "Divergence (%)",
    caption = "Divergence = (1 - cosine_similarity) × 100"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "none"
  )

ggsave("plots/divergence_violin.png", p2, width = 10, height = 6, dpi = 300)

# 3. Similarity Score Trends (Line plot with confidence intervals)
summary_data <- data %>%
  group_by(k_value) %>%
  summarise(
    mean_similarity = mean(similarity),
    sd_similarity = sd(similarity),
    se_similarity = sd(similarity) / sqrt(n()),
    mean_qv = mean(qv_score),
    sd_qv = sd(qv_score),
    n = n()
  ) %>%
  mutate(
    ci_lower = mean_similarity - 1.96 * se_similarity,
    ci_upper = mean_similarity + 1.96 * se_similarity
  )

p3 <- ggplot(summary_data, aes(x = as.numeric(as.character(k_value)), y = mean_similarity)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.2, fill = "blue") +
  geom_line(size = 1.5, color = "darkblue") +
  geom_point(size = 4, color = "darkblue") +
  geom_text(aes(label = sprintf("%.3f", mean_similarity)), 
            vjust = -1.5, size = 3.5) +
  scale_y_continuous(limits = c(0.7, 1.0), labels = percent_format()) +
  scale_x_continuous(breaks = c(0, 25, 51, 101, 179, 311)) +
  labs(
    title = "Cosine Similarity Performance Across k-mer Sizes",
    subtitle = "Mean similarity with 95% confidence intervals",
    x = "k-mer size",
    y = "Cosine Similarity",
    caption = "Optimal k-mer size appears to be around 51-101"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

ggsave("plots/similarity_trend.png", p3, width = 10, height = 6, dpi = 300)

# 4. Heatmap of Performance Metrics
heatmap_data <- data %>%
  group_by(k_value) %>%
  summarise(
    `Mean QV` = mean(qv_score),
    `Mean Similarity` = mean(similarity) * 100,
    `Mean Divergence` = mean(divergence_pct),
    `SD QV` = sd(qv_score),
    `SD Similarity` = sd(similarity) * 100
  ) %>%
  pivot_longer(cols = -k_value, names_to = "Metric", values_to = "Value")

p4 <- ggplot(heatmap_data, aes(x = k_value, y = Metric, fill = Value)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = sprintf("%.1f", Value)), color = "white", size = 4) +
  scale_fill_viridis_c(name = "Value") +
  labs(
    title = "Performance Metrics Heatmap",
    subtitle = "Summary statistics across different k-mer sizes",
    x = "k-mer size",
    y = ""
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank()
  )

ggsave("plots/metrics_heatmap.png", p4, width = 10, height = 5, dpi = 300)

# 5. Combined Performance Plot (QV and Similarity)
p5 <- ggplot(data, aes(x = similarity, y = qv_score, color = k_value)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, size = 1, alpha = 0.5) +
  scale_color_viridis_d(name = "k-value") +
  scale_x_continuous(labels = percent_format()) +
  labs(
    title = "QV Score vs Cosine Similarity",
    subtitle = "Relationship between similarity metric and quality score",
    x = "Cosine Similarity",
    y = "QV Score",
    caption = "Each point represents one diploid sample"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "right"
  )

ggsave("plots/qv_vs_similarity.png", p5, width = 10, height = 6, dpi = 300)

# 6. Summary barplot with error bars
p6 <- ggplot(summary_data, aes(x = k_value, y = mean_qv)) +
  geom_col(aes(fill = k_value), alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_qv - sd_qv, ymax = mean_qv + sd_qv), 
                width = 0.3, size = 1) +
  geom_text(aes(label = sprintf("%.1f", mean_qv)), 
            vjust = -0.5, size = 4) +
  scale_fill_viridis_d(name = "k-value") +
  labs(
    title = "Mean QV Score by k-mer Size",
    subtitle = "Error bars show ± 1 standard deviation",
    x = "k-mer size",
    y = "Mean QV Score",
    caption = "CosiGT genotyping evaluation on HLA-F graphs"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "none"
  ) +
  ylim(0, max(summary_data$mean_qv + summary_data$sd_qv) * 1.1)

ggsave("plots/mean_qv_barplot.png", p6, width = 10, height = 6, dpi = 300)

# Print summary statistics
cat("\n=== Summary Statistics ===\n")
print(summary_data %>% select(k_value, mean_similarity, mean_qv, sd_qv, n))

# Find optimal k
optimal_k <- summary_data %>%
  arrange(desc(mean_qv)) %>%
  slice(1)

cat("\n=== Optimal k-mer size ===\n")
cat(sprintf("k = %s with mean QV score of %.2f (similarity: %.3f)\n", 
            optimal_k$k_value, optimal_k$mean_qv, optimal_k$mean_similarity))

# Save summary table
write.csv(summary_data, "plots/summary_statistics.csv", row.names = FALSE)

cat("\nAll plots saved to plots/ directory\n")