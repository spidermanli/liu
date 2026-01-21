# setwd("/public/home/wuyf/public/script/singlecell/infercnv/GSE184198_GC")

rm(list = ls())

#######
#官方教程 https://github.com/broadinstitute/inferCNV/wiki

#参数获取
suppressPackageStartupMessages(library("optparse"))
option_list <- list(
  make_option(c("-n","--ncpus"),action = "store",type = "integer",default = 10,
              help = "parallel run number of cores"),
  make_option(c("--MaxMemMega"),action = "store",type = "integer",default = 800000,
              help = "parallel run number of cores"),
  make_option(c("-r", "--rdsfile"),action = "store",type = "character",default = "",
              help = "The Input rds file"),
  make_option(c("--genome"),action = "store",type = "character",,default = "",
              help = "The genome file"),
  make_option(c("--ref_cell"),action = "store",type = "character",,default = "",
              help = "The ref cell name"),
  make_option(c("--test_cell"),action = "store",type = "character",,default = "",
              help = "The test cell name"),
  # make_option(c("-c", "--celltype"),action = "store",type = "character",,default = "",
  #             help = "The cell name"),
  make_option(c("--name"),action = "store",type = "character",,default = "",
              help = "The output name"),
  make_option(c("-k", "--kmeans"),action = "store",type = "numeric",default = 5,
              help = "The kmeans nums"),
  make_option(c("-o", "--outdir"),action = "store",type = "character",default = "./",
              help = "The outdir,the default is './'")
)

opt <- parse_args(OptionParser(option_list = option_list)) ####解释器

#测试
# opt$rdsfile <- "/public/home/wuyf/public/script/singlecell/infercnv/GSE184198_GC/cells_analysis.rds"
# opt$genome <- "/public/home/wuyf/public/script/singlecell/infercnv/hg38_gencode_v27.txt"
# opt$ref_cell <- "NT:Epithelial,NT:Plasma"
# opt$test_cell <- "GC:Epithelial"
# opt$name <- "GC"
# opt$kmeans <- 5

#创建文件夹
if(!file.exists(opt$outdir)){
  dir.create(opt$outdir)
}
setwd(opt$outdir) 
work_dir <- getwd() #设定工作目录

#加载包
library(infercnv)
library(tidyverse)
library(Seurat)
library(optparse)
library(circlize)
library(ggpubr)
library(RColorBrewer)
library(ComplexHeatmap)
library(future.apply)

# registerDoParallel(cores=opt$ncpus)
plan("multicore", workers = opt$ncpus)
options(future.globals.maxSize = opt$MaxMemMega * 1024^2)

#设定颜色
mycolor <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#8DD3C7",
  "#F29403", "#F781BF", "#BC9DCC", "#A65628", "#54B0E4", 
  "#1B9E77", "#B2DF8A", "#E3BE00", "#FB9A99", "#999999",
  "#E7298A", "#910241", "#00CDD1", "#A6CEE3", "#CE1261", 
  "#5E4FA2", "#8CA77B", "#00441B", "#DEDC00", "#DCF0B9",
  "#6394ce", "#2a4c87", "#eed500", "#ed5858", "#f6cbc2",
  "#f5a2a2", "#3ca676", "#6cc9d8", "#ef4db0", "#992269",
  "#bcb34a", "#74acf3", "#3e275b", "#fbec7e", "#ec4d3d",
  "#ee807e", "#f7bdb5", "#dbdde6", "#f591e1", "#51678c",
  "#2fbcd3", "#80cfc3", "#fbefd1", "#edb8b5", "#5678a8",
  "#2fb290", "#a6b5cd", "#90d1c1", "#a4e0ea", "#837fd3",
  "#5dce8b", "#c5cdd9", "#f9e2d6", "#c64ea4", "#b2dfd6"
)

#
ref_c <- strsplit(opt$ref_cell,",")[[1]]
test_c <- strsplit(opt$test_cell,",")[[1]]

#读取数据
scRNA <- readRDS(opt$rdsfile)
DefaultAssay(scRNA) <- "RNA"

#导出cell label信息
scRNA$newgroup <- paste0(scRNA$group,":",scRNA$customclassif)
sub <- subset(scRNA,subset = newgroup %in% c(ref_c,test_c))
write.table(sub$newgroup, "cell_label.txt", sep = "\t", quote = F, col.names = F)

#inferCNV分析很简单，只有两步，一步构建infercnv_obj，第二步run，第二步花费的时间可能长一点
options(scipen = 100)
infercnv_obj <- CreateInfercnvObject(raw_counts_matrix=as.matrix(sub[["RNA"]]@counts),#count矩阵
                                    annotations_file="./cell_label.txt",#celltype信息
                                    delim="\t",
                                    gene_order_file=opt$genome,
                                    ref_group_names=ref_c,#HC组正常的细胞作为reference
                                    chr_exclude=c("chrY","chrM"))#选择不需要的染色体，查看帮助函数去除

#这里需要解释的一个问题，也是很多人关注的问题，就是ref_group的选择
#1、最好的情况是您有正常的样本做对照，那么正常组的细胞做参考最好
#2、很遗憾您只有肿瘤样本，那么免疫细胞也是一个选择，但不是绝对的，因为你要确定在你的情况下，免疫细胞没有恶性
#3、最次的办法，就是不设置ref_group_names，inferCNV会计算使用所有细胞的平均作为参考，结果需自己斟酌


#具体参数可参照帮助函数，一般使用默认或者看看参考文献
infercnv_obj <- infercnv::run(infercnv_obj,
                             cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
                             out_dir=opt$name,  #分析结果out文件夹名
                             no_prelim_plot=T,
                             cluster_by_groups=T,
                             hclust_method="ward.D2",# ward.D2 方法进行层次聚类
                             analysis_mode="subclusters",# 默认是samples，推荐是subclusters
                             denoise=TRUE,
                             HMM=F,
                             min_cells_per_gene=10,
                             num_threads=10,#线程数
                             write_expr_matrix=T,
                             inspect_subclusters=F, # 不生成infercnv_subclusters.png
                             no_plot=T # 不生成infercnv.png
                             #这里要选择T，分析后将结果exp矩阵导出，出现infercnv.observations.txt结果文件
                             # 很多网上好几年前的教程，没有这个。那是因为inferCNV更新了，这里的默认参数是F
)

#分析完成后在EEC文件夹中会有很多的文件，包括文献中一直见到的热图
#大都数文件是没有用的，不用保存，需要看或者之后用的文件有：
#infercnv.png
#infercnv.observations.txt
#infercnv.references.txt
#run.final.infercnv_obj

# infercnv_obj <- readRDS("run.final.infercnv_obj")

#infercnv.png是默认的出图，infercnv也提供了作图函数，我们可以对热图颜色进行修改
#然后将文件保存为pdf

# infercnv::plot_cnv(infercnv_obj, 
#                    output_filename = "infercnv_heatmap",
#                    output_format = "pdf",
#                    # custom_color_pal =  color.palette(c("#2067AE","white","#B11F2B"))#改颜色
#                    ) 

#首先我们肯定想先看看图，那么点开infercnv.png这个结果文件
#文件分为上下两个热图，行是细胞，上面的热图是参考细胞，下面的是我们需要观察的肿瘤细胞
#热图的列是基因，按照染色体位置从前到后排序。热图的值可以理解为copy数的变化
#可以看出，参考组的infercnv copy要低，图呈现白色，当然最理想的效果是reference没有任何copy变化

#那么接下来，就是区分肿瘤细胞和非肿瘤细胞了
#为什么肿瘤来源的细胞还要区分恶性与非恶性细胞，这是因为肿瘤细胞具有异质性，并不是所有细胞都是恶性的，
#还有一种情况就是你收集的组织中并非完全是肿瘤组织

#很多文献中还结合全外显子测序或者其他组学验证恶性和非恶性细胞区分

#method1------------------------------------------------------------------------
#最简单粗暴的方法，也比较省事的就是：
#有明显CNV的细胞归为肿瘤细胞，而其他与reference比较接近的细胞归为非恶性细胞

#这里我们通过热图展示，这里其实也是对结果的可视化修饰
#inferCNV热图表达矩阵储存在infercnv_obj@expr.data

expr <- infercnv_obj@expr.data

#top注释-染色体
gene_pos <- read.delim(opt$genome, header = F)
gene_pos <- gene_pos[gene_pos$V1 %in% rownames(expr),]

new_cluster <- unique(gene_pos$V2)

top_color <- HeatmapAnnotation(cluster = anno_block(labels = gsub("chr", "", new_cluster),
                                                    gp = gpar(col = "white"),
                                                    labels_gp = gpar(cex = 1, col = "black"),
                                                    height = unit(5,"mm"))) 

#提取reference cell位置
# ref_cell <- c(infercnv_obj@reference_grouped_cell_indices$Normal_Epithelial)
# 
# obs_cell <- c(infercnv_obj@observation_grouped_cell_indices$Tumor_Epithelial)
# 
# cell_anno <- data.frame(cell_id =c(colnames(expr)[ref_cell],colnames(expr)[obs_cell]),
#                       group =c(rep("Normal",length(ref_cell)),rep("Tumor",length(obs_cell))))

# ref_cell <- as.vector(unlist(infercnv_obj@reference_grouped_cell_indices))
# obs_cell <- as.vector(unlist(infercnv_obj@observation_grouped_cell_indices))
# 
# cell_anno <- data.frame(cell_id =c(colnames(expr)[ref_cell],colnames(expr)[obs_cell]),
#                       group =c(rep(opt$groupC,length(ref_cell)),rep(opt$groupT,length(obs_cell))))

cell_anno <- data.frame(cell_id = rownames(sub@meta.data),
                        group = sub@meta.data$newgroup)

#CNV聚类，这里使用kmeans聚类，聚类多少个cluster是自己选择的，按照自己的情况调整
#是一个灵活的参数,这里的目的主要是将具有明显CNV的细胞聚在一起，这样方便我们识别哪些是恶性细胞
set.seed(123)
kmeans.result <- kmeans(t(expr), opt$kmeans)
kmeans_df <- data.frame(kmeans.result$cluster)
colnames(kmeans_df) <- "k_cluster"
kmeans_df <- as_tibble(cbind(cell_id = rownames(kmeans_df), kmeans_df))
kmeans_df <- kmeans_df%>%inner_join(cell_anno,by="cell_id")%>%arrange(k_cluster)
kmeans_df$k_cluster <- as.factor(kmeans_df$k_cluster) 

#注释
annotation_row = data.frame(
  k_cluster =kmeans_df$k_cluster,
  group = kmeans_df$group
  
)
row.names(annotation_row) <- kmeans_df$cell_id

color_cluster <- colorRampPalette(brewer.pal(9, "Set1"))(opt$kmeans)
names(color_cluster) <- as.character(1:opt$kmeans)

color_group <- mycolor[1:length(c(ref_c,test_c))]
names(color_group) <- c(ref_c,test_c)

left_anno <- rowAnnotation(df = annotation_row,
                           col = list(group=color_group,k_cluster=color_cluster),
                           show_annotation_name = F)

#绘制热图
ht = Heatmap(t(log2(expr))[rownames(annotation_row),],
             col = colorRamp2(c(-0.5,0,0.5), c("#2166ac","white","#b2182b")),
             cluster_rows = F,
             cluster_columns = F,
             show_column_names = F,
             show_row_names = F,
             column_split = factor(gene_pos$V2, new_cluster),
             heatmap_legend_param = list(title = "inferCNV",
                                         direction = "vertical",
                                         title_position = "leftcenter-rot",
                                         legend_height = unit(3, "cm")),
             left_annotation = left_anno, 
             row_title = NULL,
             column_title = NULL,
             top_annotation = top_color,
             border = T)
pdf("cnv_heatmap.pdf",width = 15,height = 10)
draw(ht, heatmap_legend_side = "right")
dev.off()
png("cnv_heatmap.png",width = 15*20,height = 10*20,units = "mm",res = 300,pointsize = 10)
draw(ht, heatmap_legend_side = "right")
dev.off()

#通过上面的热图聚类，我们就可以基本判断哪些cluster是恶行细胞了。
#在这个数据中，cluster2，3，5有很大的CNV，而且基本都是EEC癌症组细胞
#所以可以确定这些细胞是恶性细胞。当然了，这个数据是有点问题的，HC组的细胞居然也表现出CNV变化

cat('Cell\t',file = paste('kmeans_cluster','.txt',sep=''))
write.table(annotation_row, file = "kmeans_cluster.txt", 
            quote = F, sep = '\t', col.names = T,row.names = T,append = T)

# Tumor_cells <- annotation_row[annotation_row$k_cluster %in% c("3","4"),]
# #再筛选一遍，只筛选EEC癌症组的cell id，这样就确定了恶性细胞的id
# Tumor_cells <- Tumor_cells[Tumor_cells$group %in% c("Tumor"),]
# Tumor_cellid <- rownames(Tumor_cells)

#有了恶性细胞id，那么就可以在seurat中提取，进行别的一些分析
#例如亚群分析其异质性，或者基因表达特征等等

#method2-------------------------------------------------------------
#计算CNV score
#这里网上有很多方法，文献中也不尽相同，反正仁者见仁，智者见智！
#或者您也可以发挥自己的聪明才智，创造新的方法

#这里CNV score的计算基本都是参考这篇文章方法的描述：Single-cell RNA-seq highlights intra-tumoral heterogeneity and malignant progression in pancreatic ductal adenocarcinoma
#其实就是对之前的inferCNV结果的矩阵进行处理，然后得到每个细胞的CNV score

cnv_score <- as.data.frame(colMeans((expr-1)^2))
colnames(cnv_score) <- "cnv_score"
cnv_score$cell_id <- rownames(cnv_score)
cnv_score <- cnv_score%>%inner_join(kmeans_df,by="cell_id")#结合分组和kemans聚类结果

#因为我只取了上皮细胞进行分析，所有celltype只有一种
#如果是多类型细胞一起分析，就可以像文献中一样做小提琴图
#这里我们用kmeans cluster做小提琴图

mycolor <- colorRampPalette(brewer.pal(9, "Set1"))(opt$kmeans)

#忽略异常值
p1 <- ggboxplot(cnv_score,x = "k_cluster",y = "cnv_score", fill = "k_cluster",
         outlier.shape = NA) + coord_cartesian(ylim =  c(0, 0.015))
ggsave("cnv_score_bykcluster1.png",p1,width = 6,height = 4)
ggsave("cnv_score_bykcluster1.pdf",p1,width = 6,height = 4)

p2 <- ggboxplot(cnv_score,x = "k_cluster",y = "cnv_score", fill = "group",
         outlier.shape = NA) + coord_cartesian(ylim =  c(0, 0.015))
ggsave("cnv_score_bykcluster2.png",p2,width = 8,height = 4)
ggsave("cnv_score_bykcluster2.pdf",p2,width = 8,height = 4)

#输出cnv_score
cnv_score <- select(cnv_score,cell_id,everything())
# cat('Cell\t',file = paste('cnv_score','.txt',sep=''))
write.table(cnv_score, file = "cnv_score.txt", 
            quote = F, sep = '\t', col.names = T,row.names = F)

#把k_cluster和cnv_score添加到seurat对象中
rownames(cnv_score) <- cnv_score$cell_id
sub <- AddMetaData(sub,metadata = select(cnv_score,2,3))
saveRDS(sub,"cnv_pre.rds")

p1 <- DimPlot(sub,group.by = "k_cluster",cols = mycolor,label = T,repel = T)
ggsave("DimPlot_bykcluster.png",p1,width = 6,height = 5)
