# 上皮细胞拟时序分析
library(Seurat)
#没有安装包的需要先安装这些包
library(tidyverse)
library(magrittr)
library(RColorBrewer)
library(reshape2)
library(Biobase)
library(ggsci)
library(ggpubr)
library(data.table)
#BiocManager::install("monocle")
# install.packages("./monocle_2.24.0.tar(1).gz", repos = NULL, type = "source")
# 加载Biobase包
library(monocle)#没有安装包的需要先安装这些包




set.seed(12345)
setwd("")
load("../../sce_Rdata")
Idents(sce)=sce$celltype#将celltype赋值给Idents属性；已经注释好的细胞类型
DimPlot(sce)

####创建monocle对象####
unique(sce$celltype)
# 01选择需要构建细胞分化轨迹的细胞类型（subset提取感兴趣的名字，上面已经准备好名字了）
seurat=subset(sce,idents = c( "Macrophage","monocyte"))
unique(seurat$celltype)
table(seurat$celltype)
# 02构建monocle独有的celldata对象
expr_matrix=seurat@assays$RNA@counts#使用counts表达值(第一个准备文件：基因count矩阵)
sample_sheet<-seurat@meta.data#将实验信息赋值新变量（第二个准备文件：细胞表型信息-metadata）
gene_annotation=data.frame(gene_short_name=rownames(seurat))#构建一个含有基因名字的数据框
rownames(gene_annotation)=rownames(seurat)#（第三个文件：基因名为行名的基因名数据框）
pd <- new("AnnotatedDataFrame", data = sample_sheet)#将实验信息变量转化为monocel可以接收的对象
fd <- new("AnnotatedDataFrame", data = gene_annotation)#将基因注释变量转化为monocle可以接收的对象
cds <- newCellDataSet(expr_matrix, phenoData = pd, featureData = fd,expressionFamily=negbinomial.size())#创建一个monocle的对象
cds #cellData对象；monocle独有




# 03相当于归一化Size factors帮助标准化基因在细胞间的差异, "dispersion"值帮助后面的差异表达分析执行。
cds <- estimateSizeFactors(cds) 
cds <- estimateDispersions(cds)



# 04数据降维，特征基因的选择
# 过滤低表达基因；差异分析获得top1000排序基因（可视化用来排序的基因）
###注意--differentialGeneTest这一步有些久
cds <- detectGenes(cds, min_expr = 0.1)#统计，过滤低表达基因（表达量过滤低表达基因）
expressed_genes <- row.names(subset(fData(cds),num_cells_expressed >= 10))#（数量过滤低表达基因）






######monocle差异分析选择拟时序相关基因####
# 选择一
diff_celltype <- differentialGeneTest(cds[expressed_genes,],fullModelFormulaStr = "~celltype",cores=8)#差异分析
head(diff_celltype)#查看前几行数据
write.csv(diff_celltype,'degForCellOrdering.csv')


# #选择二、使用monocle选择的高变基因
# disp_table <- dispersionTable(cds)
# disp.genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
# cds <- setOrderingFilter(cds, disp.genes)
# plot_ordering_genes(cds)#以上是选择monocle选择的高变基因进行轨迹构建，上述为高变基因计算方法，monocle在选择做轨迹的基因上共提供四种方法
# #图中黑点就代表选出的高变基因(即离散度高的基因)










# 对细胞排序，使用q值排序前1000个基因
diff_celltype<- diff_celltype[order(diff_celltype$qval),]#将差异基因按照q值进行升序排列
ordering_genes <- row.names(diff_celltype[1:1000,]) #选择top1000个显著基因用做后续排序，这里可修改
#ordering_genes <- row.names(diff_celltype[diff_celltype$qval < 0.01,]) 
cds <- setOrderingFilter(cds,ordering_genes = ordering_genes) #设置排序基因
plot_ordering_genes(cds)#可视化用来排序的基因（有着更高的表达与离散）
ggsave(filename = 'monocle2_ordering_gene.pdf') 

# 降维；绘制细胞轨迹（绘制state与细胞类型的轨迹图）
cds <- reduceDimension(cds, method = 'DDRTree')#降维
cds <- orderCells(cds)#排序
##如果这里报错，先保存数据

####运行完orderCells，保存数据####
# save.image(file = "orderCells_cds_done.RData")  # 保存所有对象到my_workspace.RData
# load("orderCells_cds_done.RData")



p1=plot_cell_trajectory(cds, color_by = "State") +#可视化鉴定的State
  theme(text = element_text(size = 18))  # 设置字体大小为 18
p1
ggsave(p1,filename = 'monocle2_state_trajectory.pdf', width = 12, height = 9)
p1=plot_cell_trajectory(cds, color_by = "celltype") +#可视化细胞类型
  theme(text = element_text(size = 18))  # 设置字体大小为 18

p1
ggsave(p1,filename = 'monocle2_celltype_trajectory.pdf', width = 12, height = 9)
# 保存排序所需要的拟时间值与细胞state值

#4.按发育时间分类画轨迹图，可以与state的图对应上
p2=plot_cell_trajectory(cds, color_by = "Pseudotime")+
  theme(text = element_text(size = 18))  # 设置字体大小为 18
p2
ggsave(p2,filename = 'monocle2_Pseudotime.pdf', width = 12, height = 9) 


#指定细胞分化轨迹的起始点，即设置root cell。
#自定义了一个名为GM_state的函数，函数主要计算包含特定类型细胞最多的state，并返回state编号
#即特定细胞类型最多的state为指定起点
GM_state <- function(cds){
  if (length(unique(pData(cds)$State)) > 1){
    T0_counts <- table(pData(cds)$State, pData(cds)$celltype)[,"monocyte"]
    return(as.numeric(names(T0_counts)[which(T0_counts == max(T0_counts))]))
  } else {return (1)}
}
#有时间点采样，就将imm_cell_type改成hours；0时刻为起始状态
cds <- orderCells(cds, root_state = GM_state(cds)) #指定分化起始点，排序细胞

# 指定起点后，绘制细胞伪时间轨迹图与分支图
p2=plot_cell_trajectory(cds, color_by = "Pseudotime")#按pseudotime（伪时间）来可视化细胞分化轨迹
p2
ggsave(p2,filename = 'monocle2_Pseudotime.pdf', width = 12, height = 9) 

p1+p2
ggsave('monocle2_celltype_Pseudotime.pdf', width = 20, height = 9)


plot_cell_trajectory(cds, color_by = "State")+
  facet_wrap(~State, nrow = 2)#facet_wrap函数可以把每个state单独highlight
ggsave(filename = 'monocle2_facet_celltype.pdf') 

####按celltype分类画轨迹图，并按分支点分类，每个celltype的细胞分别标出####
p3=plot_cell_trajectory(cds, color_by = "celltype")+
  facet_wrap(~celltype, nrow = 5) +
  theme(text = element_text(size = 25))  # 设置字体大小为 18
p3
ggsave(p3,file='monocle2_celltype分开.pdf', width = 12, height = 18)






## 可视化特定基因在各个state的表达(可辅助判断细胞起点)
#注意：可以可视化一些增殖基因在哪些state高表达（一般干性细胞高表达或细胞周期marker）
#然后可以假设其为分化起点。（当然也可以看自身感兴趣的）
blast_genes <- row.names(subset(fData(cds),gene_short_name %in% c("CCNB2", "CCNE1", "CCND1")))#获取特定基因向量
plot_genes_jitter(cds[blast_genes,],grouping = "State",min_expr = 0.1)
ggsave(filename = 'monocle2_cycling_gene_state.pdf')
blast_genes <- row.names(subset(fData(cds),gene_short_name %in% c("CCL5", "TCEA1", "RB1CC1")))#获取特定基因向量
plot_genes_jitter(cds[blast_genes,],grouping = "State",min_expr = 0.1)#可视化基因表达，散点图
ggsave(filename = 'monocle2_specific_gene_state.pdf') 
plot_genes_jitter(cds[blast_genes,],grouping = "celltype",min_expr = 0.1)#可视化基因表达，散点图
ggsave(filename = 'monocle2_specific_gene_celltype.pdf') 




# 3.鉴定伪时间相关的基因，即分化过程相关 ----------------------------------------------------
#鉴定伪时间相关的基因，即分化过程（state）相关的差异基因（可以指定计算个数，20可为100）
diff_test_res=differentialGeneTest(cds[expressed_genes[1:1000],],fullModelFormulaStr = "~sm.ns(Pseudotime)",cores=4)#鉴定伪时间相关的基因，即分化过程相关
write.csv(diff_test_res,file='diff_test_res.csv') 
## 注意可以将top3g改成任何自身感兴趣的基因，进行可视化
top5g=rownames(diff_test_res[order(diff_test_res$qval),])[1:5] # top 5个显著基因
plot_genes_in_pseudotime(cds[top5g,], color_by="celltype", ncol = 1) +# top 5个显著基因，可视化，pseudotime作为横坐标
  theme(text = element_text(size = 15))  # 设置字体大小为 18
ggsave(filename = 'monocle2_significant_gene.pdf') 
write.csv(top5g,file='monocle_deg_top5.csv') #可以top10、top100按需改动数字即可


####伪时间相关基因热图####
library(viridis)
#伪时间基因排序
diff_test_res = diff_test_res[order(diff_test_res$qval),]
diff_test_res = diff_test_res[1:20,]

plot_pseudotime_heatmap(cds[rownames(diff_test_res),], #挑选的20个计算了分化差异的基因
                        num_clusters = 7,
                        cores = 1, #指定线程数
                        show_rownames = T)#对伪时间相关的基因绘制热图，查看具备相似表达模式的基因簇
ggsave(filename = 'monocle2_gene_pheatmap.pdf') 

#颜色
plot_pseudotime_heatmap(cds[rownames(diff_test_res),],
                        num_clusters = 3,
                        cores = 1,
                        show_rownames = T,
                        hmcols = colorRampPalette(viridis(4))(1000))#对伪时间相关的基因绘制热图，查看具备相似表达模式的基因簇


# 4.鉴定分支依赖基因--------------------------------------------------------------
### 分支比较后，分支依赖基因的鉴定（热图重现）
# 基因簇按照自身需求，设置；图形上侧显示两个分支（朝不同方向分化）
BEAM_res <- BEAM(cds[expressed_genes[1:1000],], branch_point = 1, cores = 4)#分支依赖基因鉴定，这里只选择了20个基因进行演示
BEAM_res = BEAM_res[order(diff_test_res$qval),]
BEAM_res = BEAM_res[1:20,]

#?BEAM #鉴定分支依赖的基因
plot_genes_branched_heatmap(cds[rownames(BEAM_res),],
                            branch_point = 1,
                            num_clusters = 3,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T
)#绘制分支热图
ggsave(filename = 'monocle2_beam_heatmap.pdf') 

### 选取BEAM的三个基因做例证(感兴趣基因可以替换rownames(BEAM_res)[]可视化)
plot_genes_branched_pseudotime(cds[rownames(BEAM_res),][7:10],
                               branch_point = 1,
                               color_by = "celltype",ncol = 1)#绘制分支pseudotime散点图
ggsave(filename = 'monocle2_beam_gene.pdf') 
plot_genes_branched_pseudotime(cds[rownames(BEAM_res)[1:5],],
                               branch_point = 1,
                               color_by = "State",ncol = 1)#绘制分支pseudotime散点图


