setwd("D:\\project\\hangzhou_test1\\muscle\\stereo-cell")

library(Seurat)
library(ggplot2)
library(cowplot)

cluster_Palette <- unique(c('#33a02c','#ff69b4','#1f78b4','#ff4500','#b2df8a','#a6cee3','#a020f0','#ff7f00','#66cdaa',
                            '#db7093','#1e90ff','#fdbf6f','#6a3d9a','#ffd700','#b15928','#8dd3c7','#ffffb3','#bebada',
                            '#ffc1c1','#80b1d3','#fdb462','#b3de69','#fccde5','#d9d9d9','#bc80bd','#ccebc5','#ffed6f',
                            '#4daf4a','#984ea3','#ff7f00','#ffff33','#a65628','#f781bf','#999999','#fbb4ae','#b3cde3',
                            '#ccebc5','#decbe4','#fed9a6','#ffffcc','#e5d8bd','#fddaec','#f2f2f2','#8c510a','#bf812d',
                            '#dfc27d','#f6e8c3','#f5f5f5','#c7eae5','#80cdc1','#35978f','#01665e','#ffff33','#a65628',
                            '#f781bf','#999999','#fbb4ae','#b3cde3','#ccebc5','#decbe4','#fed9a6','#ffffcc','#fddaec',
                            '#f2f2f2','#8c510a','#bf812d','#dfc27d','#f6e8c3','#f5f5f5','#c7eae5','#80cdc1','#35978f',
                            '#c51b7d'))

obj1 = readRDS("A04087G3_fiber.rds")

head(obj1)
table(obj1$fiber_id)
obj1$fiber_id = factor(obj1$fiber_id,levels = sort(unique(obj1$fiber_id)))

library(dplyr)

# 计算每个fiber_id的坐标中心（x/y的平均值）
label_data <- obj1@meta.data %>%
  group_by(fiber_id) %>%
  summarize(
    x_label = mean(x, na.rm = TRUE),  # 取x的平均值作为标注x坐标
    y_label = mean(y, na.rm = TRUE)   # 取y的平均值作为标注y坐标
    )

label_data

ggplot(obj1@meta.data, aes(x, y, color = fiber_id)) +
  geom_point(size = 1) +  # 原散点图
  # 添加fiber_id标注（用坐标中心）
  geom_text(
    data = label_data,  # 用刚才计算的标注位置数据
    aes(x = x_label, y = y_label, label = fiber_id),
    size = 4,  # 文字大小
    color = "black",  # 文字颜色（避免和点的颜色混淆）
    fontface = "bold"  # 加粗
  ) +
  scale_color_manual(values = cluster_Palette) +
  theme_bw() +
  coord_fixed(1)




#####################################################
library(clusterProfiler)
library(org.Mm.eg.db) # 人类注释包，小鼠用org.Mm.eg.db


go_genes <- AnnotationDbi::select(org.Mm.eg.db, 
                                  keys = "GO:0006119", 
                                  columns = "SYMBOL", 
                                  keytype = "GOALL")
gene_list_OXPHOS <- unique(go_genes$SYMBOL) # 去重基因名



library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)

Glycolysis <-  c("Aldoa", "Aldob", "Aldoc", "Eno1", 
                 "Eno3",  "Fbp2", "Gapdh", "Pfkfb1",
                 "Pfkfb2", "Pfkm", "Pgam2", "Pgk1", "Pkm", "Tpi1",
                 "Hk2","Ldha",
                 "Gck","Gpd1","Pgam1","Tigar")


obj1 <- AddModuleScore(obj1, features = list(Glycolysis), name = "Glycolysis_score")
obj1 <- AddModuleScore(obj1, features = list(gene_list_OXPHOS), name = "OXPHOS_score")

obj1$Glycolysis_score_z <- scale(obj1$Glycolysis_score1)[,1] 
obj1$OXPHOS_score_z <- scale(obj1$OXPHOS_score1)[,1] 




head(obj1)

da3 = obj1@meta.data[,c("Glycolysis_score_z","OXPHOS_score_z")]
# 3. 执行K-means聚类（默认聚为2类，可修改centers参数）
set.seed(123) # 设置随机种子确保结果可重复
kmeans_result <- kmeans(da3, centers = 4)


obj1$K_cluster = kmeans_result$cluster

VlnPlot(obj1,features = c("Glycolysis_score_z","OXPHOS_score_z"),group.by = "K_cluster")
VlnPlot(obj1,features = c("Glycolysis_score_z","OXPHOS_score_z"),group.by = "fiber_id",sort = T)


VlnPlot(obj1,features = c("Gapdh","Cox4i1"),group.by = "K_cluster")
VlnPlot(obj1,features = c("Ldha","Cox4i1"),group.by = "K_cluster")

DotPlot(obj1,features = list(Glycolysis=Glycolysis , Oxidative=gene_list_OXPHOS),group.by = "K_cluster")+coord_flip()
DotPlot(obj1,features = c(Glycolysis, gene_list_OXPHOS),group.by = "K_cluster")+coord_flip()

# 氧化磷酸化核心基因完整向量
oxphos_core_genes <- c(
  # 复合体V (ATP合酶)
  "Atp5a1", "Atp5b", "Atp5c1", "Atp5pb", "Atp5j", "Atp5k", "Atp5o", 
  "Atp5d", "Atp5e", "Atp5h", "Atp5j2", "ATP6", "ATP8", "Atpsckmt", "Antkmt",
  # 复合体IV (细胞色素c氧化酶)
  "Cox4i1", "Cox4i2", "Cox5a", "Cox5b", "Cox6a1", "Cox6a2", "Cox7a1", 
  "Cox7a2", "Cox7c", "COX1", "COX2", "COX3", "Coa6", "ATP7a",
  # 复合体I (NADH脱氢酶)
  "Ndufv1", "Ndufb9", "Ndufa12", "Ndufa7", "Ndufc2", "Ndufs3", "Ndufa8", 
  "Ndufa10", "Ndufv2", "Ndufs7", "Ndufv3", "Ndufs8", "Ndufs2", "Ndufs1", 
  "Ndufb6", "Ndufs6", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", 
  "Ndufaf1",
  # 复合体III (泛醌-细胞色素c还原酶)
  "Uqcrq", "Uqcrc1", "Uqcr10", "Uqcrh", "Uqcrb", "Uqcc2", "Uqcc3", "CYTB",
  # 复合体II (琥珀酸脱氢酶)
  "Sdhc", "Sdhd", "Sdha", "Sdhaf2",
  # 关键辅助因子
  "Cycs", "Cyct", "Cyc1", "Coq7", "Coq9", "Fxn", "Iscu", "Tefm", "Dguok", 
  "Pink1", "Slc25a23", "Slc25a33", "Chchd2", "Chchd10", "Mtch2"
)


DotPlot(obj1,features = list(Glycolysis=Glycolysis ),group.by = "K_cluster")+coord_flip()
DotPlot(obj1,features = list( Oxidative=oxphos_core_genes),group.by = "K_cluster")+coord_flip()

Glycolysis1 = c("Aldoa", 
                "Eno3",   "Gapdh",  "Pfkm", "Pgam2", "Pkm", "Tpi1",
                "Hk2","Ldha",
                "Gpd1")
oxphos_core_genes1= c(
  # 复合体V (ATP合酶)
  "Atp5a1", "Atp5b",  
  # 复合体IV (细胞色素c氧化酶)
  "Cox4i1", "Cox5a",  "Cox6a2", 
  # 复合体I (NADH脱氢酶)
  "Ndufb9", 
  # 复合体III (泛醌-细胞色素c还原酶)
  "Uqcrq", "Uqcrc1", 
  # 复合体II (琥珀酸脱氢酶)
  "Sdhc",  "Sdha",
  # 关键辅助因子
  "Chchd10"
)


DotPlot(obj1,features = list(Glycolysis=Glycolysis1 , Oxidative=oxphos_core_genes1),scale.min = 0,group.by = "K_cluster")+coord_flip()+scale_color_viridis_c(option = "F")

pdf("gene_DotPlot1.pdf",width = 6,height = 5)
DotPlot(obj1,features = list(Glycolysis=Glycolysis1 , Oxidative=oxphos_core_genes1),scale.min = 0,group.by = "K_cluster")+coord_flip()+scale_color_viridis_c(option = "F")
dev.off()


pdf("gene_DotPlot2.pdf",width = 6,height = 5)
DotPlot(obj1,features = c(Glycolysis1,oxphos_core_genes1),scale.min = 0,group.by = "K_cluster")+coord_flip()+scale_color_viridis_c(option = "F")
dev.off()




obj1[["percent.mt"]] <- PercentageFeatureSet(obj1, pattern = "^mt-")
VlnPlot(obj1,features = c("percent.mt","Cox4i1"),group.by = "K_cluster")

mt_genes



da3$K_cluster = kmeans_result$cluster

obj1$K_cluster = factor(obj1$K_cluster,levels = c(1:4))
ggplot(obj1@meta.data,aes(x,y,color=K_cluster))+
  geom_point(size=1)+
  scale_color_manual(values = c("3"="#fcc5c0","4"="#c7e9c0","2"="#e41a1c","1"="#377eb8"))+
  theme_bw()+
  coord_fixed(1)


table(obj1$K_cluster,obj1$fiber_id)


pdf("cluster_dimplot1.pdf",width = 6,height = 5)
ggplot(obj1@meta.data,aes(x,y,color=K_cluster))+
  geom_point(size=0.5)+
  scale_color_manual(values = c("3"="#fcc5c0","4"="#c7e9c0","2"="#e41a1c","1"="#377eb8"))+
  theme_bw()+
  coord_fixed(1)
dev.off()


gene1= "Ldha"
obj1$gene1 = obj1@assays$RNA@data[gene1,]
p1 = ggplot(obj1@meta.data,aes(x,y,color=gene1))+ggtitle(paste0("EDL_",gene1))+
  geom_point(size=0.5)+
  scale_color_viridis_c(option = "A")+
  theme_bw()+
  coord_fixed(1)


gene1= "Cox4i1"
obj1$gene1 = obj1@assays$RNA@data[gene1,]
p2 = ggplot(obj1@meta.data,aes(x,y,color=gene1))+ggtitle(paste0("EDL_",gene1))+
  geom_point(size=0.5)+
  scale_color_viridis_c(option = "A")+
  theme_bw()+
  coord_fixed(1)


p3 = ggplot(obj1@meta.data,aes(x,y,color=Glycolysis_score1))+ggtitle(paste0("EDL_","Glycolysis_score"))+
  geom_point(size=0.5)+
  scale_color_viridis_c(option = "A")+
  theme_bw()+
  coord_fixed(1)


p4 = ggplot(obj1@meta.data,aes(x,y,color=OXPHOS_score1))+ggtitle(paste0("EDL_","OXPHOS_score1"))+
  geom_point(size=0.5)+
  scale_color_viridis_c(option = "A")+
  theme_bw()+
  coord_fixed(1)

pall = list()
pall[[1]] = p1
pall[[2]] = p2
pall[[3]] = p3
pall[[4]] = p4
library(cowplot)
pdf("gene_featureplot1.pdf",width = 12,height = 10)
plot_grid(plotlist = pall,nrow = 2)
dev.off()

# 
# # 加载所需包
# library(ggplot2)
# library(plyr)
# library(Seurat)
# library(ggnewscale)
# # 画图函数1：自定义分半小提琴图的核心几何对象
# GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, 
#                            draw_group = function(self, data, ..., draw_quantiles = NULL){
#                              # 计算小提琴图的左右边界（xminv/xmaxv）
#                              data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
#                              # 获取当前分组
#                              grp <- data[1,'group']
#                              # 根据分组奇偶性，将数据分配到小提琴的左半部分（奇数）或右半部分（偶数）
#                              newdata <- plyr::arrange(transform(data, x = if(grp%%2==1) xminv else xmaxv), if(grp%%2==1) y else -y)
#                              # 补充首尾数据点，确保小提琴图闭合
#                              newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
#                              newdata[c(1,nrow(newdata)-1,nrow(newdata)), 'x'] <- round(newdata[1, 'x']) 
#                              
#                              # 如果需要绘制分位数线（如中位数）
#                              if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
#                                stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <= 1))
#                                quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
#                                aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
#                                aesthetics$alpha <- rep(1, nrow(quantiles))
#                                both <- cbind(quantiles, aesthetics)
#                                quantile_grob <- GeomPath$draw_panel(both, ...)
#                                # 组合小提琴图和分位数线
#                                ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
#                              } else {
#                                # 仅绘制分半小提琴图
#                                ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
#                              }
#                            })
# 
# # 画图函数2：封装自定义几何对象为ggplot可用的图层函数
# geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity", 
#                               position = "identity", ..., draw_quantiles = NULL, 
#                               trim = TRUE, scale = "area", na.rm = FALSE, show.legend = NA, 
#                               inherit.aes = TRUE){
#   layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, position = position,
#         show.legend = show.legend, inherit.aes = inherit.aes, 
#         params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
# }
# ========== 4. 绘制组合图表 ==========


plot_PrAl_score_tmp = data.frame(cluster = c(obj1$K_cluster,obj1$K_cluster),
                                 score=c(obj1$Glycolysis_score_z,obj1$OXPHOS_score_z),
                                 type=c(rep("Glycolysis",dim(obj1)[2]),rep("OXPHOS",dim(obj1)[2])))

class(plot_PrAl_score_tmp$score)
class(plot_PrAl_score_tmp$cluster)

plot_PrAl_score_tmp$cluster = as.character(plot_PrAl_score_tmp$cluster)


p <- ggplot(plot_PrAl_score_tmp, aes(x = cluster, y = score, fill = type)) + 
  # 分半小提琴图
  geom_split_violin(trim = TRUE, lwd = 0) + 
  # Pr/Al配色
  scale_fill_manual(values = c("#386CB0", "#FC8D62")) +
  scale_color_manual(values = c("#386CB0", "#FC8D62")) +
  # 新建填充比例尺，避免箱线图和小提琴图配色冲突
  ggnewscale::new_scale_fill() +
  # 箱线图
  geom_boxplot(color = 'black', width = 0.2, notch = FALSE, 
               notchwidth = .4, outlier.shape = NA, coef = 0, lwd = 0.5) +
  scale_fill_manual(values = c('white','white')) +
  # 主题调整
  theme_classic() +
  # Y轴范围
  ylim(c(-2, 3)) +
  theme(
    text = element_text(size = 14),  # 整体字体大小
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),  # X轴标签倾斜
    legend.position = "right"  # 图例位置
  ) +
  # 添加轴标签
  labs(x = "Cell Subclass", y = "Normalized Score", fill = "Gene Set")
p


pdf("score_split_violin1.pdf",width = 6,height = 4)
p
dev.off()
