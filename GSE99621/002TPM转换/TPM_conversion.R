# 加载必要的包
library(data.table)
library(ggplot2)

# 读取你提供的表达矩阵文件
# 设置工作目录
setwd("I:\\IPF\\GSE99621")
expr_data <- fread("GSE99621_datamatrix.txt", data.table = FALSE)

# 查看数据结构
print("原始数据维度:")
print(dim(expr_data))
print("前几行数据:")
print(head(expr_data[, 1:5]))

# 提取基因符号和表达值
gene_symbols <- expr_data$Symbol
counts_matrix <- as.matrix(expr_data[, -1])  # 去除第一列（Symbol）
rownames(counts_matrix) <- gene_symbols

print("表达矩阵维度:")
print(dim(counts_matrix))
print("样本名称:")
print(colnames(counts_matrix))

# 加载注释数据（确保文件路径正确）
load("GRCh38.p13.annot.Rdata")

# 查看注释数据结构
print("注释数据维度:")
print(dim(anno))
print("注释数据列名:")
print(colnames(anno))

# 将基因符号映射到GeneID
# 首先检查表达矩阵中的基因符号在注释文件中是否存在
symbol_match <- match(gene_symbols, anno$Symbol)
print(paste("匹配到的基因数量:", sum(!is.na(symbol_match))))
print(paste("未匹配的基因数量:", sum(is.na(symbol_match))))

# 提取匹配基因的信息
matched_genes <- !is.na(symbol_match)
matched_symbols <- gene_symbols[matched_genes]
matched_counts <- counts_matrix[matched_genes, ]
matched_anno <- anno[symbol_match[matched_genes], ]

print("匹配后的表达矩阵维度:")
print(dim(matched_counts))

# 提取基因长度
gene_lengths <- matched_anno$Length
names(gene_lengths) <- matched_anno$Symbol

# TPM转换函数
counts_to_tpm <- function(counts, lengths) {
  # 计算RPK (Reads Per Kilobase)
  rpk <- counts / (lengths / 1000)
  
  # 计算每百万缩放因子
  scale_factor <- colSums(rpk) / 1e6
  
  # 计算TPM
  tpm <- sweep(rpk, 2, scale_factor, "/")
  
  return(tpm)
}

# 应用TPM转换
tpm_matrix <- counts_to_tpm(matched_counts, gene_lengths)

# 验证TPM转换结果
print("TPM矩阵维度:")
print(dim(tpm_matrix))

print("每个样本的TPM总和（应接近1e6）:")
tpm_sums <- colSums(tpm_matrix)
print(round(tpm_sums))

# 创建结果数据框
tpm_result <- data.frame(
  Symbol = matched_symbols,
  tpm_matrix,
  stringsAsFactors = FALSE
)

# 查看转换后的数据
print("转换后的TPM数据前几行:")
print(head(tpm_result[, 1:5]))

# 保存结果
write.table(tpm_result, "GSE99621_TPM_converted.txt", sep = "\t", 
            row.names = FALSE, quote = FALSE)

# 可视化每个样本的TPM分布
# 准备数据用于绘图
tpm_long <- reshape2::melt(tpm_matrix)
colnames(tpm_long) <- c("Gene", "Sample", "TPM")

# 绘制箱线图显示TPM分布
ggplot(tpm_long, aes(x = Sample, y = log10(TPM + 1))) +
  geom_boxplot(fill = "lightblue", alpha = 0.7) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "各样本TPM值分布",
       x = "样本", y = "log10(TPM + 1)")

# 保存图表
ggsave("TPM_distribution_by_sample.png", width = 12, height = 6, dpi = 300)

# 绘制样本间相关性热图
sample_cor <- cor(tpm_matrix, use = "complete.obs")

# 使用pheatmap包绘制热图（如果已安装）
if (require(pheatmap)) {
  pheatmap(sample_cor,
           main = "样本间TPM相关性热图",
           display_numbers = TRUE,
           number_format = "%.2f",
           fontsize = 8)
} else {
  # 使用base R绘制热图
  heatmap(sample_cor,
          main = "样本间TPM相关性热图",
          symm = TRUE,
          margins = c(10, 10))
}

# 生成转换报告
conversion_report <- data.frame(
  样本名称 = colnames(counts_matrix),
  原始基因数 = nrow(counts_matrix),
  匹配基因数 = nrow(matched_counts),
  匹配比例 = round(nrow(matched_counts)/nrow(counts_matrix)*100, 2),
  TPM总和 = round(tpm_sums),
  字符串AsFactors = FALSE
)

print("转换报告:")
print(conversion_report)

# 保存详细报告
write.table(conversion_report, "TPM_conversion_report.txt", sep = "\t", 
            row.names = FALSE, quote = FALSE)

# 保存工作空间
save(counts_matrix, tpm_matrix, matched_counts, matched_anno, conversion_report,
     file = "TPM_conversion_complete_results.Rdata")

print("TPM转换完成！")
print(paste("输出文件: GSE99621_TPM_converted.txt"))
print(paste("匹配基因比例:", round(mean(conversion_report$匹配比例), 2), "%"))

# 显示未匹配的基因（如果有）
if (sum(is.na(symbol_match)) > 0) {
  unmatched_genes <- gene_symbols[is.na(symbol_match)]
  print("前10个未匹配的基因:")
  print(head(unmatched_genes, 10))
  
  # 保存未匹配基因列表
  write.table(unmatched_genes, "unmatched_genes.txt", 
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}