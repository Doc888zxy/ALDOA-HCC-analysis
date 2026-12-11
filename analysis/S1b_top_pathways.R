source("analysis/runtime.R")

# ============================================================
# TOP30 版热图: 81 条里"方差最大的 30 条" + 葡萄糖分解轴, 通路用完整全名。
#  与 FigM5 同口径(未校正 p 星号, 剔除细菌图 Neomycin), 仅展示通路数不同。
#  读 rds/global_screen.rds。 运行: /usr/bin/Rscript 03_top30_heatmap.R
# ============================================================
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr) })

S <- readRDS("rds/global_screen.rds")

ctd <- S$ctd %>% filter(!pathway %in% S$excl)        # 80 条(剔除细菌图 Neomycin)
wide <- ctd %>% select(pathway, celltype, delta) %>%
  distinct(pathway, celltype, .keep_all=TRUE) %>%
  pivot_wider(names_from=celltype, values_from=delta)
mat <- as.matrix(wide[, setdiff(colnames(wide),"pathway")]); rownames(mat) <- wide$pathway
mat[is.na(mat)] <- 0
# 方差最大 30 条 + 葡萄糖分解轴
sel <- order(apply(mat,1,sd), decreasing=TRUE)[1:min(30,nrow(mat))]
sel <- union(sel, which(rownames(mat) %in% S$glucose_axis))
mm  <- mat[sel,,drop=FALSE]
ro <- hclust(dist(mm))$order; co <- hclust(dist(t(mm)))$order
pw_lv <- rownames(mm)[ro]; ct_lv <- colnames(mm)[co]

hd <- as.data.frame(as.table(mm)); colnames(hd) <- c("pathway","celltype","delta")
hd <- hd %>% mutate(pathway=as.character(pathway), celltype=as.character(celltype)) %>%
  left_join(ctd %>% select(pathway, celltype, p), by=c("pathway","celltype")) %>%
  mutate(star=ifelse(is.na(p),"", ifelse(p<0.01,"**", ifelse(p<0.05,"*",""))))
hd$pathway  <- factor(hd$pathway, levels=pw_lv)       # 完整全名做 level
hd$celltype <- factor(hd$celltype, levels=ct_lv)
lim <- max(abs(hd$delta), na.rm=TRUE)
ycol <- ifelse(pw_lv %in% S$glucose_axis, "#B22222","grey25")
n_sig <- sum(hd$p<0.05, na.rm=TRUE)
write.csv(hd, "results/TOP30_pathway_celltype_delta.csv", row.names=FALSE)

p <- ggplot(hd, aes(celltype, pathway, fill=delta)) + geom_tile(color="white", linewidth=0.3) +
  geom_text(aes(label=star), size=3.4, fontface="bold", vjust=0.78,
            color=ifelse(!is.na(hd$delta) & abs(hd$delta) > 0.55*lim, "white", "black")) +
  scale_fill_gradient2(low="#1E50A2", mid="white", high="#D1352B", midpoint=0, limits=c(-lim,lim), name="NR - R") +
  labs(title="Pathway x cell-type R/NR signature - top 30 most-variable pathways",
       subtitle=paste0("Top 30 by variance across cell types (+ glucose-axis), of the 80 detectable KEGG pathways. Glucose-catabolism rows (red) load on the macrophage column.\n",
       "* P<0.05, ** P<0.01 (patient-level Wilcoxon, uncorrected; blank = n.s.; ", n_sig, " significant tiles)"),
       x=NULL, y=NULL) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold",size=12.5), plot.subtitle=element_text(size=7.8,color="grey30"),
        axis.text.x=element_text(angle=40,hjust=1,face="bold",size=10),
        axis.text.y=element_text(size=8, color=ycol), panel.grid=element_blank())
ggsave("figures/TOP30_pathway_celltype_cluster.pdf", p, width=12.5, height=9.0)
cat("[done] figures/TOP30_pathway_celltype_cluster.pdf  (", nrow(mm), " 通路, ", n_sig, " 显著格)\n")
