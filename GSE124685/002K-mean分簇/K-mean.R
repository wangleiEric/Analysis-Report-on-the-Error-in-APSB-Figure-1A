# 安装和加载必要的包
# install.packages(c("tidyverse", "factoextra", "cluster", "openxlsx", "dplyr"))
library(tidyverse)
library(factoextra)
library(cluster)
library(openxlsx)
library(dplyr)

# 设置工作路径和输出路径
output_path <- "I:/IPF/GSE124685/001raw_data"

# 确保输出目录存在，如果不存在则创建
if (!dir.exists(output_path)) {
  dir.create(output_path, recursive = TRUE)
}

# 读取数据
data_file <- "I:/IPF/GSE124685/001raw_data/123.csv"  # 请修改为您的实际文件路径

# 读取原始数据
raw_data <- readLines(data_file)

# 解析数据
# 第一行是样本名
samples <- strsplit(raw_data[1], ",")[[1]]

# 提取第二行数据（您要用于分簇的数据）
cluster_data <- as.numeric(strsplit(raw_data[2], ",")[[1]])

# 创建数据框
my_data <- data.frame(
  Sample_ID = samples,
  Value = cluster_data,
  stringsAsFactors = FALSE
)

# 检查数据
cat("样本数量:", nrow(my_data), "\n")
cat("数据摘要:\n")
print(summary(my_data$Value))

# 由于我们只有一维数据，不能直接使用常规的K-means聚类
# 我们将使用一维K-means聚类的方法
set.seed(123)

# 直接指定分为3个簇
optimal_k <- 3

# 执行K-Means聚类
km_res <- kmeans(matrix(my_data$Value), centers = optimal_k, nstart = 25)

# 将聚类结果添加到数据中
my_data$Cluster <- km_res$cluster
my_data$Cluster_Label <- paste0("Cluster_", km_res$cluster)

# 按簇和值排序，便于查看
my_data <- my_data[order(my_data$Cluster, my_data$Value), ]

# 查看聚类结果
head(my_data)

# 可视化聚类结果
# 创建一维散点图
cluster_plot <- ggplot(my_data, aes(x = Value, y = 1, color = Cluster_Label)) +
  geom_point(size = 3) +
  geom_text(aes(label = Sample_ID), vjust = -0.5, size = 2.5) +
  scale_color_manual(values = c("#2E9FDF", "#00AFBB", "#E7B800")) +
  labs(title = paste("一维K-Means聚类 (K =", optimal_k, ")"),
       x = "数值", y = "") +
  theme_bw() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# 显示聚类图
print(cluster_plot)

# 创建箱线图显示每个簇的分布
box_plot <- ggplot(my_data, aes(x = Cluster_Label, y = Value, fill = Cluster_Label)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  scale_fill_manual(values = c("#2E9FDF", "#00AFBB", "#E7B800")) +
  labs(title = "各簇数值分布",
       x = "簇", y = "数值") +
  theme_bw()

# 显示箱线图
print(box_plot)

# 创建簇统计信息
cluster_stats <- my_data %>%
  group_by(Cluster_Label) %>%
  summarise(
    Count = n(),
    Percentage = round(n() / nrow(my_data) * 100, 2),
    Min_Value = min(Value),
    Max_Value = max(Value),
    Mean_Value = round(mean(Value), 2),
    Median_Value = round(median(Value), 2)
  ) %>%
  ungroup()

# 显示簇统计信息
print(cluster_stats)

# 保存结果到Excel文件
wb <- createWorkbook()

# 添加聚类结果工作表
addWorksheet(wb, "Cluster_Results")
writeData(wb, "Cluster_Results", my_data)

# 添加聚类统计信息工作表
addWorksheet(wb, "Cluster_Statistics")
writeData(wb, "Cluster_Statistics", cluster_stats)

# 添加聚类中心信息
cluster_centers <- data.frame(
  Cluster = 1:optimal_k,
  Cluster_Label = paste0("Cluster_", 1:optimal_k),
  Center_Value = km_res$centers[,1]
)
addWorksheet(wb, "Cluster_Centers")
writeData(wb, "Cluster_Centers", cluster_centers)

# 保存Excel文件
output_file <- file.path(output_path, "clustering_results_1D.xlsx")
saveWorkbook(wb, output_file, overwrite = TRUE)

# 保存图形
ggsave(file.path(output_path, "1D_clustering_plot.png"), cluster_plot, 
       width = 12, height = 6, dpi = 300)
ggsave(file.path(output_path, "cluster_boxplot.png"), box_plot, 
       width = 8, height = 6, dpi = 300)

# 输出完成信息
cat("一维聚类分析已完成！\n")
cat("结果已保存到:", output_path, "\n")
cat("主要输出文件:\n")
cat("- clustering_results_1D.xlsx: 包含聚类结果和统计信息\n")
cat("- 1D_clustering_plot.png: 一维聚类可视化图\n")
cat("- cluster_boxplot.png: 各簇数值分布箱线图\n")

# 显示聚类结果的简要统计
cat("\n聚类结果统计:\n")
print(table(my_data$Cluster_Label))

# 显示每个簇的样本列表
for(i in 1:optimal_k) {
  cluster_samples <- my_data$Sample_ID[my_data$Cluster == i]
  cat(paste0("\n簇 ", i, " 的样本 (", length(cluster_samples), "个):\n"))
  print(cluster_samples)
}

