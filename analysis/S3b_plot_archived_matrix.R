source("analysis/runtime.R")
mat_scaled <- as.matrix(read.csv(input_file("DEG_Z_CSV"),row.names=1,check.names=FALSE))
meta <- read.csv(input_file("MAC_LABELS_CSV"))
stopifnot(!anyDuplicated(meta$cell_id), all(colnames(mat_scaled) %in% meta$cell_id))
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(grid)

# ============================================================
# 1. 定义功能模块（基因 → 模块映射）
# ============================================================
gene_modules <- tibble::tribble(
  ~gene,            ~module,                       ~direction,
  # ---- ALDOAhi Mac 上调 ----
  "ALDOA",          "Glycolysis & Hypoxia",         "Up",
  "HK2",            "Glycolysis & Hypoxia",         "Up",
  "SLC25A37",       "Glycolysis & Hypoxia",         "Up",
  "ANGPTL4",        "Glycolysis & Hypoxia",         "Up",

  "S100A8",         "MDSC-like / Alarmin",          "Up",
  "S100A12",        "MDSC-like / Alarmin",          "Up",
  "MCEMP1",         "MDSC-like / Alarmin",          "Up",

  "ENTPD1",         "Immunosuppression",            "Up",
  "ADORA2B",        "Immunosuppression",            "Up",
  "ITGB8",          "Immunosuppression",            "Up",
  "THBS1",          "Immunosuppression",            "Up",
  "SERPINB2",       "Immunosuppression",            "Up",

  "CXCL5",          "Chemokines & Inflammation",    "Up",
  "CCL7",           "Chemokines & Inflammation",    "Up",
  "EREG",           "Chemokines & Inflammation",    "Up",

  "FCN1",           "Mo-Mac identity",              "Up",
  "CD300E",         "Mo-Mac identity",              "Up",
  "VCAN",           "Mo-Mac identity",              "Up",
  "ANPEP",          "Mo-Mac identity",              "Up",
  "FCAR",           "Mo-Mac identity",              "Up",
  "CLEC5A",         "Mo-Mac identity",              "Up",
  "SLC11A1",        "Mo-Mac identity",              "Up",

  "PADI2",          "Other",                        "Up",
  "LIPN",           "Other",                        "Up",
  "ENSG00000287535","Other",                        "Up",

  # ---- Other Mac 上调（即下调侧） ----
  "TIMD4",          "Kupffer / TRM identity",       "Down",
  "CD5L",           "Kupffer / TRM identity",       "Down",
  "SPIC",           "Kupffer / TRM identity",       "Down",
  "CETP",           "Kupffer / TRM identity",       "Down",
  "SLC40A1",        "Kupffer / TRM identity",       "Down",

  "SELENOP",        "Anti-inflammatory",            "Down",
  "HPGDS",          "Anti-inflammatory",            "Down",
  "ITLN1",          "Anti-inflammatory",            "Down",
  "FCGBP",          "Anti-inflammatory",            "Down",
  "CRHBP",          "Anti-inflammatory",            "Down",
  "FABP3",          "Anti-inflammatory",            "Down",

  "CXCL12",         "Vascular niche",               "Down",
  "VCAM1",          "Vascular niche",               "Down",
  "CDH5",           "Vascular niche",               "Down",
  "BCAM",           "Vascular niche",               "Down",
  "EGFL7",          "Vascular niche",               "Down",

  "IFI27",          "Other",                        "Down",
  "SUCNR1",         "Other",                        "Down",
  "FEZ1",           "Other",                        "Down",
  "CCDC152",        "Other",                        "Down",
  "KCNJ5",          "Other",                        "Down",
  "HS3ST2",         "Other",                        "Down",
  "ENSG00000291236","Other",                        "Down",
  "ENSG00000272234","Other",                        "Down",
  "OTOAP1.1",       "Other",                        "Down"
)

# 保存模块映射
write.csv(gene_modules, "results/06_gene_module_annotation.csv",
          row.names = FALSE)

# ============================================================
# 2. 把模块信息对齐到 mat_scaled 的行（保留 mat_scaled 现有顺序）
# ============================================================
# 只保留 mat_scaled 里实际存在的基因
gene_mod <- gene_modules %>%
  filter(gene %in% rownames(mat_scaled)) %>%
  # 按 mat_scaled 的当前行顺序排列
  mutate(gene = factor(gene, levels = rownames(mat_scaled))) %>%
  arrange(gene)

# 检查没遗漏的基因（如果有，归到 "Other"）
missing_genes <- setdiff(rownames(mat_scaled), gene_mod$gene)
if (length(missing_genes) > 0) {
  cat("以下基因未在模块表中，归为 Other:\n")
  print(missing_genes)
  add_df <- tibble(
    gene      = missing_genes,
    module    = "Other",
    direction = ifelse(missing_genes %in% deg_up$gene, "Up", "Down")
  )
  gene_mod <- bind_rows(gene_mod, add_df) %>%
    mutate(gene = factor(gene, levels = rownames(mat_scaled))) %>%
    arrange(gene)
}

# 让 module 成为 factor，控制顺序（上调模块在前，下调模块在后）
module_order <- c(
  "Glycolysis & Hypoxia",
  "MDSC-like / Alarmin",
  "Immunosuppression",
  "Chemokines & Inflammation",
  "Mo-Mac identity",
  "Kupffer / TRM identity",
  "Anti-inflammatory",
  "Vascular niche",
  "Other"
)
gene_mod$module <- factor(gene_mod$module, levels = module_order)

# ============================================================
# 3. 模块配色（每个模块独立颜色）
# ============================================================
module_colors <- c(
  "Glycolysis & Hypoxia"      = "#D7263D",  # 红 - 代谢核心
  "MDSC-like / Alarmin"        = "#F46036",  # 橘 - 警报素
  "Immunosuppression"          = "#A53F2B",  # 深红 - 免疫抑制
  "Chemokines & Inflammation"  = "#E8A33D",  # 金黄 - 趋化炎症
  "Mo-Mac identity"            = "#9B59B6",  # 紫 - 单核身份
  "Kupffer / TRM identity"     = "#1A5490",  # 深蓝 - 驻留身份
  "Anti-inflammatory"          = "#2E86AB",  # 中蓝 - 抗炎
  "Vascular niche"             = "#5DADE2",  # 浅蓝 - 血管
  "Other"                      = "#A6ACAF"   # 灰 - 其他
)

# ============================================================
# 4. 构建行注释（左侧基因名按模块染色，右侧模块色块条）
# ============================================================
# 给每个基因分配颜色（按它所在模块）
gene_color_vec <- module_colors[as.character(gene_mod$module)]
names(gene_color_vec) <- as.character(gene_mod$gene)

# 列方向注释
col_cells <- colnames(mat_scaled)
col_subtype <- meta$macro_subtype[match(col_cells,meta$cell_id)]
col_subtype <- factor(col_subtype, levels = c("ALDOAhi Mac","Other Mac"))

top_anno <- HeatmapAnnotation(
  Subtype = col_subtype,
  col = list(Subtype = c("ALDOAhi Mac" = "#C91C1D",
                         "Other Mac"   = "#86BCD6")),
  annotation_name_gp = gpar(fontface = "bold", fontsize = 10),
  simple_anno_size = unit(0.45, "cm"),
  annotation_legend_param = list(
    Subtype = list(title = "Subtype",
                   title_gp = gpar(fontface = "bold"),
                   labels_gp = gpar(fontsize = 10))
  )
)

# 右侧：模块色块条 + 模块名（修复版）
right_anno <- rowAnnotation(
  Module = as.character(gene_mod$module),
  col = list(Module = module_colors),
  show_annotation_name = FALSE,
  simple_anno_size = unit(0.4, "cm"),
  annotation_legend_param = list(
    Module = list(title = "Functional module",
                  title_gp = gpar(fontface = "bold", fontsize = 10),
                  labels_gp = gpar(fontsize = 9),
                  grid_height = unit(4, "mm"),
                  grid_width  = unit(4, "mm"))
  )
)

# ============================================================
# 5. 行名按模块上色
# ============================================================
# 行名 graphics parameters：每个基因独立颜色
row_names_colors <- gene_color_vec[rownames(mat_scaled)]

# ============================================================
# 6. 颜色映射 + 画热图
# ============================================================
col_fun_heat <- colorRamp2(c(-2, 0, 2),
                           c("#86BCD6", "white", "#C91C1D"))

# 关键：用 gene_mod$module 做行分块，自动按模块分组
p_heat_deg <- Heatmap(
  mat_scaled,
  name = "Z-score",
  col  = col_fun_heat,

  # 行：按模块分块，模块内不再聚类（保持上面的顺序）
  cluster_rows = FALSE,
  row_split = gene_mod$module,
  row_title_rot = 0,
  row_title_gp = gpar(fontface = "bold", fontsize = 10),
  row_gap = unit(1.5, "mm"),

  # 列：按亚群分块
  cluster_columns = FALSE,
  column_split = col_subtype,
  column_gap = unit(2, "mm"),
  column_title_gp = gpar(fontface = "bold", fontsize = 12),

  show_row_names    = TRUE,
  show_column_names = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9, fontface = "bold.italic",
                      col = row_names_colors),

  top_annotation   = top_anno,
  right_annotation = right_anno,

  use_raster = TRUE, raster_quality = 5,

  heatmap_legend_param = list(
    title    = "Z-score",
    title_gp = gpar(fontface = "bold", fontsize = 10),
    labels_gp = gpar(fontsize = 9),
    legend_height = unit(3, "cm")
  )
)

# ============================================================
# 7. 保存
# ============================================================
pdf("figures/06_DEG_heatmap_modules.pdf", width = 9, height = 11)
draw(p_heat_deg, heatmap_legend_side = "right",
     annotation_legend_side = "right",
     merge_legend = TRUE)
dev.off()
