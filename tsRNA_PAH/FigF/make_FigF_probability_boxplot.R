
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})

score_file <- "results/clinical/ipah/index_scores.csv"
out_pdf <- "results/clinical/ipah/tsrna_index_probability_boxplot.pdf"
out_png <- "results/clinical/ipah/tsrna_index_probability_boxplot.png"

d <- read.csv(score_file, check.names = FALSE)
d$set <- factor(ifelse(d$set == "Test", "Validation", d$set),
                levels = c("Train", "Validation"))
d$group <- factor(d$group, levels = c("NOR", "IPAH"))

p_rows <- do.call(rbind, lapply(levels(d$set), function(set_name) {
  part <- d[d$set == set_name, , drop = FALSE]
  x_ipah <- part$prob[part$group == "IPAH"]
  x_nor <- part$prob[part$group == "NOR"]
  p <- wilcox.test(x_ipah, x_nor, exact = FALSE)$p.value
  data.frame(
    set = set_name,
    group1 = "NOR",
    group2 = "IPAH",
    y.position = 1.025,
    p_label = if (p < 0.001) "p < 0.001" else paste0("p = ", sprintf("%.3f", p))
  )
}))
p_rows$set <- factor(p_rows$set, levels = levels(d$set))

plot <- ggplot(d, aes(x = group, y = prob, fill = group)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.72,
               color = "black", linewidth = 0.45) +
  geom_jitter(width = 0.12, size = 1.25, alpha = 0.62, color = "black") +
  stat_pvalue_manual(
    p_rows,
    label = "p_label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.018,
    inherit.aes = FALSE,
    size = 3.8
  ) +
  facet_wrap(~set, nrow = 1) +
  scale_fill_manual(values = c(NOR = "#91CADD", IPAH = "#DF8170")) +
  scale_y_continuous(
    limits = c(0, 1.08),
    breaks = seq(0, 1, 0.25),
    labels = function(x) sprintf("%.2f", x),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(x = NULL, y = "Predicted IPAH Probability") +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.text = element_text(color = "black", size = 10),
    axis.title.y = element_text(color = "black", size = 11),
    axis.line = element_line(linewidth = 0.5, color = "black"),
    axis.ticks = element_line(linewidth = 0.5, color = "black"),
    panel.spacing = grid::unit(0.8, "lines")
  )

ggsave(out_pdf, plot, width = 5.5, height = 3.6, bg = "white")
ggsave(out_png, plot, width = 5.5, height = 3.6, dpi = 600, bg = "white")
cat("Wrote:\n", out_pdf, "\n", out_png, "\n", sep = "")
