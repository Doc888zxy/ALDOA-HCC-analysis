source("analysis/runtime.R")

## Plot-only (reads results/07_*.csv from 04_aldoa_lockin_heatmaps.R; no sce reload).
suppressMessages({library(ggplot2); library(dplyr)})

GLY<-"#1F4E79"; NODE<-"#D1352B"

hm1 <- read.csv("results/07_8genes_expr_by_celltype.csv")
hm2 <- read.csv("results/07_8genes_NRvsR_by_celltype.csv")

gene_ord <- intersect(c("ALDOA","ALDOB","ALDOC","FBP1","FBP2","PFKL","PFKM","PFKP"), hm1$gene)
ct_ord   <- hm1 %>% filter(gene=="ALDOA") %>% arrange(mean_e) %>% pull(celltype)
ylab_col <- ifelse(rev(gene_ord)=="ALDOA", NODE, "grey25")
ylab_face<- ifelse(rev(gene_ord)=="ALDOA", "bold", "plain")
gx <- which(ct_ord=="Macrophage"); gy <- which(rev(gene_ord)=="ALDOA")

base_hm <- function(d, fillaes) ggplot(d, aes(factor(celltype, levels=ct_ord),
                                              factor(gene, levels=rev(gene_ord)))) +
  geom_tile(fillaes, color="white", linewidth=0.5) +
  annotate("rect", xmin=gx-0.5, xmax=gx+0.5, ymin=gy-0.5, ymax=gy+0.5,
           fill=NA, color="black", linewidth=1.1) +
  labs(x=NULL, y=NULL) + theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold", size=11.5),
        plot.subtitle=element_text(size=7.8, color="grey30"),
        axis.text.x=element_text(angle=40, hjust=1, face="bold", size=9.5,
                     color=ifelse(ct_ord=="Macrophage", NODE, "grey20")),
        axis.text.y=element_text(size=10, color=ylab_col, face=ylab_face),
        panel.grid=element_blank(), plot.margin=margin(6,12,4,6))

# HM1 — expression
p1 <- base_hm(hm1, aes(fill=mean_e)) +
  scale_fill_gradient(low="#F7F7F7", high=NODE, name="mean\nexpr") +
  labs(title="ALDOA is the dominant aldolase isoform in macrophages",
       subtitle="Mean log-norm expression of the 8 shared genes x cell type. ALDOA boxed (Macrophage).")
ggsave("figures/Fig1B5_8genes_expression_heatmap.pdf", p1, width=7.2, height=4.3)

# HM2 — NR-R difference + stars
hm2$star <- ifelse(!is.na(hm2$p) & hm2$p<0.05, "*", "")
lim <- max(abs(hm2$delta), na.rm=TRUE)
p2 <- base_hm(hm2, aes(fill=delta)) +
  geom_text(aes(label=star), size=4.6, vjust=0.78, fontface="bold") +
  scale_fill_gradient2(low="#1E50A2", mid="white", high=NODE, midpoint=0,
                       limits=c(-lim,lim), name="NR - R\nexpr diff") +
  labs(title="ALDOA has the largest R/NR shift of the 8 genes in macrophages",
       subtitle="Patient-level NR-R difference in mean expression. * Wilcoxon P<0.05. ALDOA boxed (Macrophage).")
ggsave("figures/Fig1B6_8genes_NRvsR_heatmap.pdf", p2, width=7.2, height=4.3)
cat("wrote Fig1B5 / Fig1B6 (width 7.2)\n")
