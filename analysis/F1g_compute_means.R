source("analysis/runtime.R")

suppressMessages({ library(Seurat); library(ggplot2); library(dplyr); library(tidyr) })

mac <- readRDS(input_file("MAC_UC_RDS")); DefaultAssay(mac)<-"RNA"
HI <- as.character(unique(mac$seurat_clusters[mac$macro_subtype=="ALDOAhi Mac"]))[1]

FBP8 <- c("PFKL","PFKM","PFKP","ALDOA","ALDOB","ALDOC","FBP1","FBP2")
fam  <- c("PFK: F6P->FBP","PFK: F6P->FBP","PFK: F6P->FBP",
          "ALDO: FBP->trioses","ALDO: FBP->trioses","ALDO: FBP->trioses",
          "FBPase: FBP->F6P","FBPase: FBP->F6P")
names(fam) <- FBP8
present <- intersect(FBP8, rownames(mac))
ex <- FetchData(mac, vars=present, layer="data")
cl <- factor(as.character(mac$seurat_clusters),
             levels=as.character(sort(as.integer(unique(as.character(mac$seurat_clusters))))))

df <- do.call(rbind, lapply(present, function(g){
  v <- ex[[g]]
  data.frame(gene=g, family=fam[g], cluster=levels(cl),
             mean=tapply(v, cl, mean)[levels(cl)],
             pct =tapply(v, cl, function(x) mean(x>0)*100)[levels(cl)]) }))
# 按基因跨群 z-score; 全零基因(如 FBP2) sd=0 -> z=0
df <- df %>% group_by(gene) %>%
  mutate(z = if (sd(mean)>0) as.numeric(scale(mean)) else 0) %>% ungroup()
df$gene    <- factor(df$gene, levels=rev(FBP8))                 # PFKL 在上、FBP2 在下
df$family  <- factor(df$family, levels=c("PFK: F6P->FBP","ALDO: FBP->trioses","FBPase: FBP->F6P"))
df$cluster <- factor(df$cluster, levels=levels(cl))
write.csv(df, "results/05_FBP8_cluster_zscore.csv", row.names=FALSE)
cat("各基因最高的 cluster:\n")
print(df %>% group_by(gene) %>% slice_max(mean, n=1) %>% select(gene, top_cluster=cluster, mean) %>% as.data.frame(), digits=2)
