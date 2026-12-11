source("analysis/runtime.R")

suppressMessages({library(ggplot2); library(dplyr)})
set.seed(1)


figdir <- "figures"
BLUE <- "#3B6FB6"; RED <- "#E2342B"

## italic P == m x 10^e  (plotmath string)
fmt_p <- function(p){
  e <- floor(log10(p)); m <- signif(p/10^e, 2)
  paste0("italic(P) == ", m, " %*% 10^", e)
}

make_violin <- function(df, group_col, levels, labels, p, outfile, title){
  df$grp <- factor(df[[group_col]], levels = levels, labels = labels)
  s <- df %>% group_by(grp) %>%
        summarise(med = median(ALDOA),
                  q1  = quantile(ALDOA, 0.25),
                  q3  = quantile(ALDOA, 0.75),
                  n   = dplyr::n(), .groups="drop")
  cat(title, "\n"); print(as.data.frame(s))

  ymax  <- max(df$ALDOA)
  ybr   <- ymax * 1.04          # bracket height
  ytext <- ymax * 1.12
  xlab  <- setNames(paste0(labels, "\n(n = ", s$n, ")"), labels)

  g <- ggplot(df, aes(grp, ALDOA)) +
    geom_violin(aes(fill = grp, color = grp), trim = TRUE,
                scale = "width", width = 0.85, alpha = 0.25, linewidth = 0.7) +
    geom_jitter(aes(color = grp), width = 0.32, height = 0,
                size = 0.18, alpha = 0.30, stroke = 0) +
    ## median + IQR (Q1-Q3) -- vertical black line in every violin
    geom_errorbar(data = s, aes(grp, y = med, ymin = q1, ymax = q3),
                  width = 0.16, linewidth = 0.7, color = "black", inherit.aes = FALSE) +
    geom_point(data = s, aes(grp, med), size = 1.9, color = "black", inherit.aes = FALSE) +
    ## Wilcoxon P bracket
    annotate("segment", x = 1, xend = 2, y = ybr, yend = ybr, linewidth = 0.5) +
    annotate("segment", x = 1, xend = 1, y = ybr, yend = ybr*0.985, linewidth = 0.5) +
    annotate("segment", x = 2, xend = 2, y = ybr, yend = ybr*0.985, linewidth = 0.5) +
    annotate("text", x = 1.5, y = ytext, label = paste0(fmt_p(p), "*','~Wilcoxon"),
             parse = TRUE, size = 4) +
    scale_fill_manual(values = setNames(c(BLUE, RED), labels), guide = "none") +
    scale_color_manual(values = setNames(c(BLUE, RED), labels), guide = "none") +
    scale_x_discrete(labels = xlab) +
    scale_y_continuous(limits = c(0, ymax*1.18), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = expression(italic("ALDOA")~"expression in Macrophage")) +
    theme_classic(base_size = 13) +
    theme(axis.text.x = element_text(face = "bold", size = 12, color = "black"),
          axis.text.y = element_text(size = 11, color = "black"),
          axis.title.y = element_text(size = 12),
          axis.line = element_line(linewidth = 0.6),
          axis.ticks = element_line(linewidth = 0.6),
          plot.margin = margin(8, 10, 4, 8))

  ggsave(file.path(figdir, outfile), g, device = "pdf",
         width = 3.6, height = 4.4, useDingbats = FALSE)
  cat("  -> wrote", outfile, "\n\n")
}

## ---- ICB: CR_PR vs SD_PD ----
icb   <- read.csv(input_file("ALDOA_CELLS_CSV"))
icb_w <- read.csv(input_file("ALDOA_TEST_CSV"))
make_violin(icb, "ICB_response", c("CR_PR","SD_PD"), c("CR/PR","SD/PD"),
            icb_w$p[1], "ALDOA_Mac_CRPR_vs_SDPD_violin.pdf", "ICB CR/PR vs SD/PD")
