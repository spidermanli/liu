rm(list = ls())
# setwd("D:/workspace/R/scFAST_mut/")

library(Seurat)
library(tidyverse)
library(argparse)
library(patchwork)
library(future)
library(future.apply)

args <- commandArgs(trailingOnly = FALSE)
scdir <- normalizePath(dirname(sub('--file=', '', args[grep('--file', args)])))
parser <- ArgumentParser()
parser$add_argument("--snv_mat", required = TRUE,
                    help = "Required. SINGLE sample with SNV assay rds path. ")
parser$add_argument("--comparelist", required = TRUE,
                    help = "Required. compare list.")
parser$add_argument("--name", default = "rna",
                    help = "name.")                    
parser$add_argument("--outdir", default = "./",
                    help = "The output directory [default %(default)s]")
parser$add_argument("--hotspot",
                    help = "Hotspot list file. One snv position per line, the snv position must be the rowname of snv mat. Like: EGFR:7-55191822:T>G. List file WITHOUT header.")
parser$add_argument("--cellanno", default = "seurat_clusters",
                    help = "If do not have meta file, please specify one column names in @meta.data to group cells.")
parser$add_argument("--query",help = "Please specify tumor celltype label. Multiple celltypes use comma to speparate,eg: tumor_celltype1,tumor_celltype2, default is find SNV among all celltypes, this will take a long time.")

Args <- parser$parse_args(args = commandArgs(trailingOnly = TRUE))
# MYCOLOR=c(
#     "#6394ce", "#2a4c87", "#eed500", "#ed5858",
#     "#f6cbc2", "#f5a2a2", "#3ca676", "#6cc9d8",
#     "#ef4db0", "#992269", "#bcb34a", "#74acf3",
#     "#3e275b", "#fbec7e", "#ec4d3d", "#ee807e",
#     "#f7bdb5", "#dbdde6", "#f591e1", "#51678c",
#     "#2fbcd3", "#80cfc3", "#fbefd1", "#edb8b5",
#     "#5678a8", "#2fb290", "#a6b5cd", "#90d1c1",
#     "#a4e0ea", "#837fd3", "#5dce8b", "#c5cdd9",
#     "#f9e2d6", "#c64ea4", "#b2dfd6", "#dbdfe7",
#     "#dff2ec", "#cce8f3", "#e74d51", "#f7c9c4",
#     "#f29c81", "#c9e6e0", "#c1c5de", "#750000"
# )

MYCOLOR = c(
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

# #测试
# Args$snv_mat = "/data3/basic/single-cell/RX2024-02009-N_mouse_liver_scFAST-seq/basic/scRNA_mut_240809/result/mut_test/by_seurat_clusters/rna_add_snv.rds"
# Args$name = "rna"
# Args$cellanno = "seurat_clusters"
# Args$outdir = "./"
# Args$query = "0"
# Args$comparelist = "CLP:sham"

snv_mat = Args$snv_mat
samplename = Args$name
outdir = Args$outdir
hotspot = Args$hotspot
cellanno = Args$cellanno
query = Args$query
comparelist = Args$comparelist

#创建输出目录
if(!file.exists(outdir)){
  dir.create(outdir)
}
setwd(outdir) 
work_dir <- getwd()

#创建输出目录
work_dir <- paste0(work_dir,paste0("/by_",cellanno))
if(!file.exists(work_dir)){
  dir.create(work_dir)
}
setwd(work_dir)

#设置线程
plan("multicore", workers = 6)
options(future.globals.maxSize = 80000 * 1024^2)
# register(MulticoreParam(8)) # Use 8 cores

#读取
obj = readRDS(snv_mat)
Idents(obj) = cellanno
obj$CellType = Idents(obj)

#颜色设置
if (length(unique(obj@meta.data[,cellanno]))>length(MYCOLOR)) {
    print(paste0('cluster number is ', length(unique(obj@meta.data[,cellanno]))))
    MYCOLOR = scales::hue_pal()(length(unique(obj@meta.data[,cellanno])))
}

############################################################################################################
#hot spot
############################################################################################################
if(! is.null(hotspot)){
    hotspot = read.table(hotspot, header = F,sep='\t', check.names = F, stringsAsFactors = F)
    dir.create('hotspots')
    for(i in hotspot$V1){
        if(! i %in% rownames(obj@assays$SNV_all@counts)){
            print(paste0("skip plot ", i))
            next;
        }
        obj$tmp_mut = 'Others'
        p1 = DimPlot(obj, 
                    group.by = cellanno, 
                    label = F, 
                    repel = T, 
                    label.box = T, 
                    label.color = "white", 
                    cols = MYCOLOR) 
        
        gene = unlist(strsplit(i,':'))[[1]]
        DefaultAssay(obj)='RNA'
        p2 = FeaturePlot(obj,features = gene)
        DefaultAssay(obj)='SNV_all'
        dat_tmp = FetchData(obj,i)
        cover.cell = rownames(dat_tmp[dat_tmp[,i] != 0,drop=F,])
        DefaultAssay(obj)='SNV'
        dat_tmp = FetchData(obj,i)
        mut.cell = rownames(dat_tmp[dat_tmp[,i] != 0,drop=F,])
        cover.cell = setdiff(cover.cell,mut.cell)
        obj@meta.data[cover.cell,'tmp_mut'] = 'Cover'
        obj@meta.data[mut.cell,'tmp_mut'] = 'Mut'
        obj$tmp_mut = factor(obj$tmp_mut ,levels = c('Cover','Mut','Others'))
        p3 = DimPlot(obj, group.by='tmp_mut',
                    pt.size = 0.5,order = c('Mut','Cover','Others'),
                    cols = c('grey90',MYCOLOR[c(3,1)])) + 
        ggtitle(i) + 
        theme(plot.title=element_text(hjust=.5)) 
        
        p4 = DimPlot(obj, 
                    cells.highlight = list('Mut' = mut.cell), 
                    cols.highlight = MYCOLOR[1]) + 
            ggtitle(i) + 
            theme(plot.title=element_text(hjust=.5))
        p = (p1 | p2) / (p3 | p4)
        ggsave(paste0('hotspots/',samplename, '_',gsub(':|>',"_",i),'_featureplot.png'), p ,dpi=300, width=12,height=10)
    }
}

############################################################################################################
#差异 snv 鉴定和作图
############################################################################################################

#创建de snv目录
de_snv_outdir <- paste0(work_dir,"/de_snv")
if(!file.exists(de_snv_outdir)){
  dir.create(de_snv_outdir)
}
setwd(de_snv_outdir) 

#
obj$group_clusters <- paste0(obj$group,"_",Idents(obj))
compare <- strsplit(comparelist,":")[[1]]


#创建目录
temp_outdir <- paste0(de_snv_outdir,"/",compare[1],"_vs_",compare[2])
if(!file.exists(temp_outdir)){
dir.create(temp_outdir)
}
setwd(temp_outdir)

# 用fisher检验去统计SNV是否在cancer cell中显著性富集
markers = c()
celltype = names(table(Idents(obj)))
if(! is.null(query)){
    query = unlist(strsplit(query,","))
    celltype = query
}
print(celltype)


#多线程跑，要不然会非常慢
markers_list = list()
snv_de = function(ct){
    #使用tryCatch函数，避免因为没有细胞导致的报错中断
    tryCatch(
        {
            
            print(ct)
            for(j in rownames(obj@assays$SNV_all@counts)){
                cancer_cells = WhichCells(obj,expression=group_clusters == paste0(compare[1],"_",ct)) 
                other_cells = WhichCells(obj,expression=group_clusters == paste0(compare[2],"_",ct)) 
                
                cancer_cover = sum(obj@assays$SNV_all@counts[j,cancer_cells]!=0)
                other_cover = sum(obj@assays$SNV_all@counts[j,other_cells]!=0)
                
                cancer_mut = sum(obj@assays$SNV@counts[j,cancer_cells]!=0)
                other_mut = sum(obj@assays$SNV@counts[j,other_cells]!=0)
                
                tmp_matrix = matrix(c(cancer_mut,
                                    cancer_cover-cancer_mut,
                                    other_mut,
                                    other_cover - other_mut),ncol=2)
                
                fisher_out = fisher.test(tmp_matrix, alternative = 'greater')
                ident1_frac = cancer_mut / cancer_cover
                ident2_frac = other_mut / other_cover
                
                if(is.na(ident1_frac)){ident1_frac = 0}
                if(is.na(ident2_frac)){ident2_frac = 0}
                markers = rbind(markers, data.frame(SNV=j,
                                                    p_val=fisher_out$p.value, 
                                                    ident1_cover = cancer_cover - cancer_mut,
                                                    ident1_mut = cancer_mut,
                                                    ident2_cover = other_cover - other_mut,
                                                    ident2_mut = other_mut,
                                                    cluster = ct))
            }    
            return(markers)

        },
        error = function(e){message("Cannot find cells provided")}
    )

}

markers_list <-  future_lapply(celltype,snv_de,future.seed = TRUE) #多线程运行
markers_all <- do.call(rbind,markers_list) %>% arrange(p_val,-ident1_mut)
write_delim(markers_all,'de_snv.xls',delim='\t')
sub_markers = markers_all %>% filter(p_val < 0.05) %>% arrange(p_val)
if(nrow(sub_markers)==0){stop}

# 展示p值小于0.05的SNV
# 多线程运行
sub_markers_list = split(sub_markers,sub_markers$cluster)

for(ct in names(sub_markers_list)){
    ct = gsub("[/\\s]","_",perl=T,ct)
    print(ct)

    #创建作图目录
    plot_outdir <- paste0(temp_outdir,"/cluster_",ct)
    if(!file.exists(plot_outdir)){
        dir.create(plot_outdir)
    }
    setwd(plot_outdir) 

    for(i in sub_markers_list[[ct]]$SNV){
        obj$tmp_mut = 'Others'
        DefaultAssay(obj) = 'SNV_all'
        cells_all = FetchData(obj, c(i))
        colnames(cells_all) = 'count'
        cover.cell = rownames(cells_all %>% filter(count != 0 ))
        gene = gsub(":.*","",i)
        
        DefaultAssay(obj) = 'SNV'
        dat_tmp = FetchData(obj,i)
        mut.cell = rownames(dat_tmp[dat_tmp[,i] != 0,drop=F,])
        cover.cell = setdiff(cover.cell,mut.cell)
        
        obj@meta.data[cover.cell,'tmp_mut'] = 'Cover'
        obj@meta.data[mut.cell,'tmp_mut'] = 'Mut'
        obj$tmp_mut = factor(obj$tmp_mut ,levels = c('Cover','Mut','Others'))
        
        if(! gene %in% rownames(obj@assays$RNA@counts)){
        print(paste0("skip plot ", gene, " expression.."))
        
        p1 = DimPlot(obj, group.by='tmp_mut',
                        pt.size = 0.5,order = c('Mut','Cover','Others'),
                        cols = c('grey90',MYCOLOR[c(3,1)]),raster = F) + 
            ggtitle(i) + 
            theme(plot.title=element_text(hjust=.5))
        p3 = DimPlot(obj, 
                        cells.highlight = list('Mut' = mut.cell), 
                        cols.highlight = MYCOLOR[1],raster = F) + 
            ggtitle(i) + 
            theme(plot.title=element_text(hjust=.5))
        
        p4 =  DimPlot(obj,group.by='CellType',label=F,repel=T,label.box=T,label.color="white",cols=MYCOLOR,raster = F) 
        p = (p1 | plot_spacer()) / (p3 | p4)   
        
        }else{
        p1 = DimPlot(obj, group.by='tmp_mut',
                        pt.size = 0.5,order = c('Mut','Cover','Others'),
                        cols = c('grey90',MYCOLOR[c(3,1)]),raster = F) + 
            ggtitle(i) + 
            theme(plot.title=element_text(hjust=.5))
        p2 =  FeaturePlot(obj,features = gene, order=T,raster = F)
        p3 = DimPlot(obj, 
                        cells.highlight = list('Mut' = mut.cell), 
                        cols.highlight = MYCOLOR[1],raster = F) + 
            ggtitle(i) + 
            theme(plot.title=element_text(hjust=.5))
        
        p4 =  DimPlot(obj,group.by='CellType',label=F,repel=T,label.box=T,label.color="white",cols=MYCOLOR,raster = F) 
        
        p = (p1 | p2) / (p3 | p4)   
        }
        
        ggsave(paste0(gsub(':|>',"_",i),".png"), p, dpi = 300, width = 12, height = 10)
        # ggsave(paste0(gsub(':|>',"_",i),".pdf"), p, width = 12, height = 10)
    }
      
}

# snv_de_plot = function(ct){
#     ct = gsub("[/\\s]","_",perl=T,ct)
#     print(ct)

#     #创建作图目录
#     plot_outdir <- paste0(temp_outdir,"/cluster_",ct)
#     if(!file.exists(plot_outdir)){
#         dir.create(plot_outdir)
#     }
#     setwd(plot_outdir) 

#     for(i in sub_markers_list[[ct]]$SNV){
#         obj$tmp_mut = 'Others'
#         DefaultAssay(obj) = 'SNV_all'
#         cells_all = FetchData(obj, c(i))
#         colnames(cells_all) = 'count'
#         cover.cell = rownames(cells_all %>% filter(count != 0 ))
#         gene = gsub(":.*","",i)
        
#         DefaultAssay(obj) = 'SNV'
#         dat_tmp = FetchData(obj,i)
#         mut.cell = rownames(dat_tmp[dat_tmp[,i] != 0,drop=F,])
#         cover.cell = setdiff(cover.cell,mut.cell)
        
#         obj@meta.data[cover.cell,'tmp_mut'] = 'Cover'
#         obj@meta.data[mut.cell,'tmp_mut'] = 'Mut'
#         obj$tmp_mut = factor(obj$tmp_mut ,levels = c('Cover','Mut','Others'))
        
#         if(! gene %in% rownames(obj@assays$RNA@counts)){
#         print(paste0("skip plot ", gene, " expression.."))
        
#         p1 = DimPlot(obj, group.by='tmp_mut',
#                         pt.size = 0.5,order = c('Mut','Cover','Others'),
#                         cols = c('grey90',MYCOLOR[c(3,1)]),raster = F) + 
#             ggtitle(i) + 
#             theme(plot.title=element_text(hjust=.5))
#         p3 = DimPlot(obj, 
#                         cells.highlight = list('Mut' = mut.cell), 
#                         cols.highlight = MYCOLOR[1],raster = F) + 
#             ggtitle(i) + 
#             theme(plot.title=element_text(hjust=.5))
        
#         p4 =  DimPlot(obj,group.by='CellType',label=F,repel=T,label.box=T,label.color="white",cols=MYCOLOR,raster = F) 
#         p = (p1 | plot_spacer()) / (p3 | p4)   
        
#         }else{
#         p1 = DimPlot(obj, group.by='tmp_mut',
#                         pt.size = 0.5,order = c('Mut','Cover','Others'),
#                         cols = c('grey90',MYCOLOR[c(3,1)]),raster = F) + 
#             ggtitle(i) + 
#             theme(plot.title=element_text(hjust=.5))
#         p2 =  FeaturePlot(obj,features = gene, order=T,raster = F)
#         p3 = DimPlot(obj, 
#                         cells.highlight = list('Mut' = mut.cell), 
#                         cols.highlight = MYCOLOR[1],raster = F) + 
#             ggtitle(i) + 
#             theme(plot.title=element_text(hjust=.5))
        
#         p4 =  DimPlot(obj,group.by='CellType',label=F,repel=T,label.box=T,label.color="white",cols=MYCOLOR,raster = F) 
        
#         p = (p1 | p2) / (p3 | p4)   
#         }
        
#         ggsave(paste0(gsub(':|>',"_",i),".png"), p, dpi = 300, width = 12, height = 10)
#         ggsave(paste0(gsub(':|>',"_",i),".pdf"), p, width = 12, height = 10)
#     }
#     return(obj)    
# }
# obj_list = list()
# obj_list = future_lapply(names(sub_markers_list),snv_de_plot,future.seed = TRUE) #多线程运行没有返回

