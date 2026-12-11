source("analysis/runtime.R")
library(ggplot2)
library(dplyr)
ms <- readRDS("rds/metab_scan.rds")
# 代谢通路短标签
SHORT <- c("Glycolysis / Gluconeogenesis"="Glycolysis",
  "Pentose phosphate pathway"="Pentose phosphate","Fructose and mannose metabolism"="Fructose/mannose",
  "Galactose metabolism"="Galactose","Pyruvate metabolism"="Pyruvate",
  "Starch and sucrose metabolism"="Starch/sucrose",
  "Amino sugar and nucleotide sugar metabolism"="Amino/nucleotide sugar",
  "Glyoxylate and dicarboxylate metabolism"="Glyoxylate","Oxidative phosphorylation"="OXPHOS",
  "Nitrogen metabolism"="Nitrogen","Riboflavin metabolism"="Riboflavin",
  "Arginine biosynthesis"="Arginine biosynth","Fatty acid biosynthesis"="Fatty acid biosynth",
  "Glutathione metabolism"="Glutathione","Other glycan degradation"="Other glycan degrad",
  "Citrate cycle (TCA cycle)"="TCA cycle","Phenylalanine metabolism"="Phenylalanine",
  "Alanine, aspartate and glutamate metabolism"="Ala/Asp/Glu",
  "Cysteine and methionine metabolism"="Cys/Met",
  "Pentose and glucuronate interconversions"="Pentose/glucuronate",
  "Biosynthesis of unsaturated fatty acids"="Unsat. fatty acid")
shortn <- function(x){ o<-SHORT[x]; o[is.na(o)]<-substr(x[is.na(o)],1,18); unname(o) }
GLUCOSE_AXIS <- c("Glycolysis / Gluconeogenesis","Pentose phosphate pathway",
  "Fructose and mannose metabolism","Galactose metabolism","Pyruvate metabolism",
  "Starch and sucrose metabolism","Amino sugar and nucleotide sugar metabolism",
  "Glyoxylate and dicarboxylate metabolism")
# 剔除: KEGG 细菌抗生素合成图(人里映射己糖激酶, 伪命中), 图中不展示, 数据保留于CSV
EXCL_PW <- c("Neomycin, kanamycin and gentamicin biosynthesis")

## Panel B1 (路线B 假说驱动) —— ALDOA 注释于 糖酵解/果糖甘露糖/磷酸戊糖 三通路(先验);
##   问"这条葡萄糖分解轴的 R-vs-NR 分歧落在哪类细胞" -> 列由数据排序, 巨噬浮现(非循环);
##   对照(TCA/OXPHOS/脂肪酸)置底证明特异性. source: results/metab_scan_pathway_by_celltype.csv
ct <- ms$by_celltype %>% filter(!pathway %in% EXCL_PW)
ALDOA_PW   <- intersect(c("Glycolysis / Gluconeogenesis","Fructose and mannose metabolism",
                          "Pentose phosphate pathway"), ct$pathway)        # ALDOA 注释的 3 条(先验)
CARB_OTHER <- intersect(setdiff(GLUCOSE_AXIS, ALDOA_PW), ct$pathway)       # 其余碳水/葡糖分解轴(背景)
CTRL_PW    <- intersect(c("Citrate cycle (TCA cycle)","Oxidative phosphorylation",
                          "Fatty acid biosynthesis"), ct$pathway)         # 非碳水阴性对照(应平)
hot <- ct %>% filter(pathway %in% c(ALDOA_PW, CARB_OTHER, CTRL_PW))
# 列(细胞类型): 按"ALDOA 三通路"平均 delta 升序(最高=巨噬->最右); 通路由ALDOA选, 细胞由数据选 => 非循环
ct_ord <- hot %>% filter(pathway %in% ALDOA_PW) %>% group_by(celltype) %>%
  summarise(m=mean(delta,na.rm=TRUE),.groups="drop") %>% arrange(m) %>% pull(celltype) %>% as.character()
# 行: ALDOA-3 置顶(固定) -> 其余碳水(按均值降序) -> 对照置底; 全程不按巨噬排
carb_ord  <- hot %>% filter(pathway %in% CARB_OTHER) %>% group_by(pathway) %>%
  summarise(m=mean(delta,na.rm=TRUE),.groups="drop") %>% arrange(desc(m)) %>% pull(pathway)
pw_levels <- rev(c(ALDOA_PW, carb_ord, CTRL_PW))                          # ggplot 首水平在底, 故反转
hot <- hot %>% mutate(plab=factor(shortn(as.character(pathway)), levels=shortn(pw_levels)),
                      celltype=factor(as.character(celltype), levels=ct_ord),
                      star=ifelse(!is.na(p)&p<0.05,"*",""))
lim1 <- max(abs(hot$delta), na.rm=TRUE)
lev  <- levels(hot$plab)
ylab_col  <- ifelse(lev %in% shortn(ALDOA_PW), "#D1352B",
              ifelse(lev %in% shortn(CARB_OTHER), "#B25400", "grey45"))
ylab_face <- ifelse(lev %in% shortn(ALDOA_PW), "bold", "plain")
gx <- which(levels(hot$celltype)=="Macrophage"); gy <- which(lev %in% shortn(ALDOA_PW))
sep_ctrl  <- length(CTRL_PW) + 0.5                                        # 对照(底) / 碳水 分隔
sep_aldoa <- length(pw_levels) - length(ALDOA_PW) + 0.5                   # ALDOA-3(顶) / 其余 分隔
pB1 <- ggplot(hot, aes(celltype, plab, fill=delta)) +
  geom_tile(color="white", linewidth=0.5) +
  geom_text(aes(label=star), size=4.6, vjust=0.78, fontface="bold") +
  annotate("rect", xmin=gx-0.5, xmax=gx+0.5, ymin=min(gy)-0.5, ymax=max(gy)+0.5,
           fill=NA, color="black", linewidth=1.1) +
  annotate("segment", x=0.5, xend=length(ct_ord)+0.5, y=sep_ctrl,  yend=sep_ctrl,
           color="grey55", linewidth=0.4, linetype="22") +
  annotate("segment", x=0.5, xend=length(ct_ord)+0.5, y=sep_aldoa, yend=sep_aldoa,
           color="grey55", linewidth=0.4, linetype="22") +
  scale_fill_gradient2(low="#1E50A2", mid="white", high="#D1352B", midpoint=0,
                       limits=c(-lim1,lim1), name="score diff\n(NR - R)") +
  labs(title="Glucose-catabolism divergence is macrophage-predominant",
       subtitle="ALDOA maps to glycolysis, fructose/mannose & pentose-phosphate (red, boxed); cell types ranked by\nmean R-vs-NR divergence across these 3 pathways. TCA/OXPHOS/lipid controls (below line) flat. * patient P<0.05",
       x=NULL, y=NULL) +
  theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold", size=12),
        plot.subtitle=element_text(size=7.2, color="grey30"),
        axis.text.x=element_text(angle=40, hjust=1, face="bold", size=9.5,
                       color=ifelse(levels(hot$celltype)=="Macrophage","#D1352B","grey20")),
        axis.text.y=element_text(size=9.5, color=ylab_col, face=ylab_face),
        panel.grid=element_blank())
ggsave("figures/Fig1B1_metab_scan_hotspot.pdf", pB1, width=6.6, height=5.6)
