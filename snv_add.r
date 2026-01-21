rm(list = ls())
# setwd("D:/workspace/R/scFAST_mut/")

library(Seurat)
library(tidyverse)
library(argparse)

args <- commandArgs(trailingOnly = FALSE)
scdir <- normalizePath(dirname(sub('--file=', '', args[grep('--file', args)])))
parser <- ArgumentParser()
parser$add_argument("--snv_cover_mat", required = TRUE,
                    help = "Required. SNV coverage mat path, directory or file(in txt format).")
parser$add_argument("--snv_mut_mat", required = TRUE,
                    help = "Required. SNV mut mat path, directory or file(in txt format).")
parser$add_argument("--rna_mat", required = TRUE,
                    help = "Required. SINGLE sample rds path. ")
parser$add_argument("--name", default = "rna",
                    help = "name.")
parser$add_argument("--outdir", default = "./",
                    help = "The output directory [default %(default)s]")
parser$add_argument("--meta",help = "Meta data file. CSV format, and with HEADER(Barcode,CellType).")

Args <- parser$parse_args(args = commandArgs(trailingOnly = TRUE))

# #测试
# Args$snv_cover_mat = "/data3/basic/single-cell/RX2024-02009-N_mouse_liver_scFAST-seq/basic/scRNA_mut_240809/upstream/mut"
# Args$snv_mut_mat = "/data3/basic/single-cell/RX2024-02009-N_mouse_liver_scFAST-seq/basic/scRNA_mut_240809/upstream/mut"
# Args$rna_mat = "/data3/basic/single-cell/RX2024-02009-N_mouse_liver_scFAST-seq/basic/scRNA_mut_240809/result/singlecell/2_cells_analysis/cells_analysis.rds"
# Args$name = "rna"

snv_cover_mat = Args$snv_cover_mat
snv_mut_mat = Args$snv_mut_mat
rna_mat = Args$rna_mat
samplename = Args$name
outdir = Args$outdir
meta = Args$meta

#创建输出目录
if(!file.exists(outdir)){
  dir.create(outdir)
}
setwd(outdir) 
work_dir <- getwd()

############################################################################################################
#数据预处理，在seurat对象中添加snv槽
############################################################################################################
obj = readRDS(rna_mat)
# obj$Sample = samplename
if(!is.null(meta)){
    meta = read.table(meta, sep = ',', header = T, check.names = F)
    meta = meta %>% column_to_rownames('Barcode')
    cellanno = 'CellType'
    if(length(meta$CellType) < ncol(obj)){
        obj = subset(obj, cells = rownames(meta))
    }
    obj = AddMetaData(obj, meta)
}

# 读取 SNV coverage 矩阵 
if(dir.exists(snv_cover_mat)){
    varscan_file = list.files(snv_cover_mat,pattern = 'all_UMI.matrix',full.names = T, recursive=T)
    #定义一个读取文件并修改列名的函数（每个列名添加一个样本的前缀，和单细胞数据对应）
    read_and_modify_colname <- function(x){
      df = read.table(x,row.names=1,sep='\t',header=T,check.names = F)
      sname = gsub("\\S+/","",perl = T,x)
      sname = gsub(".snp_indel.*","",perl = T,sname)
      colnames(df) = paste(sname, colnames(df), sep = "_")
      return(df)
    }
    #定义一个合并两个数据框的函数，数据框列名完全不同，行名可能相同，要求相同的行名合并，不存在的值填充0
    my_merge = function(x,y){
      my_table = merge(x, y, by = "row.names", all = TRUE)
      rownames(my_table) = my_table$Row.names
      my_table = my_table[,-1]
      my_table[is.na(my_table)] = 0
      return(my_table)
    }
    #合并成一个数据框
    snv_matrix_all = lapply(varscan_file,read_and_modify_colname) %>% Reduce(my_merge,.)
    
}else if(file.exists(snv_cover_mat)){
    snv_matrix_all = read.table(snv_cover_mat, header=T,sep='\t',quote='',check.names=F,row.names=1)
}else{
    stop('SNV cover file not exists!')
}

# 读取 SNV mut 矩阵
if(dir.exists(snv_mut_mat)){
    varscan_file = list.files(snv_mut_mat,pattern = 'alt_UMI.matrix',full.names = T, recursive=T)
    #定义一个读取文件并修改列名的函数（每个列名添加一个样本的前缀，和单细胞数据对应）
    read_and_modify_colname <- function(x){
      df = read.table(x,row.names=1,sep='\t',header=T,check.names = F)
      sname = gsub("\\S+/","",perl = T,x)
      sname = gsub(".snp_indel.*","",perl = T,sname)
      colnames(df) = paste(sname, colnames(df), sep = "_")
      return(df)
    }
    #定义一个合并两个数据框的函数，数据框列名完全不同，行名可能相同，要求相同的行名合并，不存在的值填充0
    my_merge = function(x,y){
      my_table = merge(x, y, by = "row.names", all = TRUE)
      rownames(my_table) = my_table$Row.names
      my_table = my_table[,-1]
      my_table[is.na(my_table)] = 0
      return(my_table)
    }
    #合并成一个数据框
    snv_matrix_tmp = lapply(varscan_file,read_and_modify_colname) %>% Reduce(my_merge,.)
    
}else if(file.exists(snv_mut_mat)){
    snv_matrix_tmp = read.table(snv_mut_mat, header=T,sep='\t',quote='',check.names=F,row.names=1)
}else{
    stop('SNV mut file not exists!')
}

# 细胞名称取差集以及取交集
snv_cells = colnames(snv_matrix_all)
rna_cells = colnames(obj)
diff_cells = setdiff(rna_cells, snv_cells)
# 检查是否细胞名称被添加了后缀
if(length(diff_cells) == length(rna_cells)){
    suffix = gsub('.*_', '', rna_cells) %>% unique()
    if(length(suffix) == 1){
        warning(paste0('add ', suffix, ' suffix to SNV matrix...'))
        colnames(snv_matrix_all) = paste0(colnames(snv_matrix_all),"_", suffix)
        snv_cells = colnames(snv_matrix_all)
        diff_cells = setdiff(rna_cells, snv_cells)
        colnames(snv_matrix_tmp) = paste0(colnames(snv_matrix_tmp),"_", suffix)
        if(length(diff_cells) == length(rna_cells)){
            stop('The intersection of cell barcode of rna data and snv data is None...')
        }
    }else{
        stop('The intersection of cell barcode of rna data and snv data is None... And we could not infer suffix')
    }
}
snv_matrix_all[,diff_cells] = 0
common_cells = intersect(rna_cells,colnames(snv_matrix_all))
snv_matrix_all=snv_matrix_all[,common_cells]

snv_cells = colnames(snv_matrix_tmp)
rna_cells = colnames(obj)
diff_cells = setdiff(rna_cells, snv_cells)
snv_matrix_tmp[,diff_cells] = 0
common_cells = intersect(rna_cells,colnames(snv_matrix_tmp))
snv_matrix_tmp=snv_matrix_tmp[,common_cells]

obj[['SNV_all']] = CreateAssayObject(counts = snv_matrix_all)
obj[['SNV']] = CreateAssayObject(counts = snv_matrix_tmp)

saveRDS(obj, paste0(samplename,"_add_snv.rds"))
