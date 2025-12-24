# 1. 设置工作目录
setwd("D:/Desktop/博士/微生物分析/客单45/微生物分析")

# 2. 加载必要的包
library(vegan)    # 用于生态分析
library(ggplot2)  # 用于绘图
library(dplyr)    # 数据处理
library(tibble)   # 用于tibble的函数
library(tidyr)    # 用于数据整理

# 3. 读取数据
otu <- read.csv("otu.csv", row.names = 1)  # OTU数据，第一列为行名
group <- read.csv("group.csv")  # 分组数据，包含'Sample'和'Group'
tax <- read.csv("tax1.csv")  # 分类数据，包含OTU和其分类信息（假设有Phylum这一列）

# 4. 检查数据
head(otu)
head(tax)

# 5. 确保OTU和分类数据的一致性
print(unique(tax$OTU))  # 查看tax的OTU列唯一值
print(rownames(otu))     # 查看otu的行名

# 6. 整合OTU数据到Phylum水平
otu_grouped <- otu %>%
  rownames_to_column(var = "OTU") %>%  # 将行名转为列
  inner_join(tax %>% select(OTU, Phylum), by = "OTU") %>%  # 合并Phylum信息
  filter(Phylum != "", !is.na(Phylum)) %>%  # 过滤掉不存在的Phylum（处理空字符串或NA）
  group_by(Phylum) %>%  # 按Phylum分组
  summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = 'drop') %>%  # 汇总样本丰度
  column_to_rownames(var = "Phylum")  # 将Phylum设为行名

# 7. 检查整合后的OTU数据
print(dim(otu_grouped))  # 打印整合后OTU数据的维度
print(head(otu_grouped))

# 8. 计算Bray-Curtis距离
otu.distance <- vegdist(t(otu_grouped), method = "bray")  # 注意转置OTU数据
print(dim(otu.distance)) # 查看距离矩阵的维度

# 9. PCoA分析
num_samples <- nrow(t(otu_grouped))  # 获取样本数量
print(paste("Number of samples:", num_samples))

# 确保k在适当的范围内
if (num_samples < 2) {
  stop("错误: 样本数量不足，无法执行PCA分析。")
} else {
  k_value <- min(num_samples - 1, 2)  # 不超过2
  pcoa <- cmdscale(otu.distance, eig=TRUE, k=k_value)  # 进行PCoA分析
}

# 提取PCoA的前两列
pc12 <- pcoa$points[, 1:2]
pc <- round(pcoa$eig / sum(pcoa$eig) * 100, digits = 2)  # 计算每个轴的解释百分比 

# 10. 数据格式转换及整合
pc12 <- as.data.frame(pc12)
pc12$samples <- row.names(pc12)  # 将样本名称赋值
pc12 <- merge(pc12, group, by.x = "samples", by.y = "sampleID")  # 合并分组信息

# 11. PERMANOVA分析
permanova_result <- adonis(otu.distance ~ group$Group)
print(permanova_result)  # 打印PERMANOVA结果

# 12. 绘制PCoA图，添加解释百分比到轴标签
p1 <- ggplot(pc12, aes(x = V1, y = V2, fill = Group, color = Group)) +
  geom_point(size = 5, alpha = 0.8) +
  # Remove the stat_ellipse line to omit confidence ellipses
  # stat_ellipse(level = 0.95, linetype = 2, size = 0.5, alpha = 0.6) +
  scale_fill_manual(values = c("#B15929", "#A5CEE2")) +
  scale_color_manual(values = c("#B15929", "#A5CEE2")) +
  labs(  
       x = paste("PCoA 1 (", pc[1], "%)", sep=""),  
       y = paste("PCoA 2 (", pc[2], "%)", sep="")) +
  theme_classic(base_size = 14) +  
  theme(
    axis.title = element_text(face = "bold", size = 14),  
    axis.text.x = element_text(angle = 0, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks.length = unit(0.15, "cm"),
    panel.grid.major = element_line(color = "grey90"),  # 添加主要网格线
    panel.grid.minor = element_line(color = "grey95"),  # 添加次要网格线
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    plot.caption = element_text(size = 8, color = "gray40", hjust = 0.5),
    legend.position = "right",  # 在右侧显示图例
    legend.title = element_blank()  # 不显示图例标题
  )

# 13. 在图上添加PERMANOVA的结果
permanova_text <- paste("PERMANOVA R^2 =", round(permanova_result$aov.tab$R2[1], 3), 
                        "\nP =", round(permanova_result$aov.tab$`Pr(>F)`[1], 3))
p1 <- p1 + annotate("text", x = 0.5 * max(pc12$V1, na.rm = TRUE), y = Inf, label = permanova_text, 
                    hjust = 0.5, vjust = 1.5, size = 5, color = "black")

# 14. 显示图形
print(p1)

# 先确保加载必要的包
library(ggplot2)
library(dplyr)
library(ggpubr)

# 15. 计算PC1和PC2的丰度数据并将它们整合到单一数据框中
pc_data <- as.data.frame(pc12)  # 将PC1和PC2的数据框化

# 将PC数据和分组信息合并
pc_data <- merge(pc_data, group, by.x = "samples", by.y = "sampleID")  # 此处使用正确的列进行合并

# 检查合并后的数据框
print(head(pc_data))

# 16. 计算显著性检验
# 首先进行ANOVA检验（如果数据满足正态分布）或Kruskal-Wallis检验（非参数方法）
anova_pc1 <- aov(V1 ~ Group.x, data = pc_data)  # 使用PC1进行ANOVA检验
anova_pc2 <- aov(V2 ~ Group.y, data = pc_data)  # 使用PC2进行ANOVA检验

# 输出ANOVA检验结果
summary(anova_pc1)
summary(anova_pc2)

# 添加显著性字母
pc_data$Group <- factor(pc_data$Group.x, levels = unique(pc_data$Group.x))  # 确保组别因子顺序

# 假设pc_data是你的数据框，确保 Group.x 是因子，并按所需顺序设置
pc_data$Group.x <- factor(pc_data$Group.x, levels = c("Treat2", "Treat1"))  # 设置x轴顺序

# 绘制箱线图展示不同组别的PC1和PC2
p2_pc1 <- ggplot(pc_data, aes(x = Group.x, y = V1, fill = Group.x)) +  # 绘制PC1的箱线图
  geom_boxplot(outlier.shape = NA) +  # 去掉异常值
  geom_jitter(aes(color = Group.x), size = 3, alpha = 0.8, width = 0.2) +  # 为散点添加颜色
  scale_fill_manual(values = c("#B15929", "#A5CEE2")) +  # 设置箱线图的填充色
  scale_color_manual(values = c("#B15929", "#A5CEE2")) +  # 为散点添加对应的颜色
  labs(  
    x = "",  # 将x轴标签设为空
    y = ""   # 将y轴标签设为空
  ) +  
  theme_classic(base_size = 14) +  
  theme(
    axis.title = element_text(face = "bold", size = 14),  
    axis.text.x = element_text(angle = 0, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.grid.major = element_line(color = "grey90"),  # 添加主要网格线
    panel.grid.minor = element_line(color = "grey95"),  # 添加次要网格线
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "none"  # 不显示图例
  )

# 添加显著性标注到图中
p2_pc1 <- p2_pc1 +
  stat_compare_means(label.y = max(pc_data$V1, na.rm = TRUE) + 0.1)  # 设置标签位置

# 17. 显示PC1的箱线图
print(p2_pc1)
# 按所需顺序设置
pc_data$Group.y <- factor(pc_data$Group.y, levels = c("Treat2", "Treat1"))  # 设置x轴顺序
# ** 同样我们绘制PC2的箱线图 p2_pc2 **
p2_pc2 <- ggplot(pc_data, aes(x = Group.y, y = V2, fill = Group.y)) +  # 绘制PC2的箱线图
  geom_boxplot(outlier.shape = NA) +  # 去掉异常值
  geom_jitter(aes(color = Group.x), size = 3, alpha = 0.8, width = 0.2) +  # 为散点添加颜色
  scale_fill_manual(values = c("#B15929", "#A5CEE2")) +  # 设置箱线图的填充色
  scale_color_manual(values = c("#B15929", "#A5CEE2")) +  # 为散点添加对应的颜色
  labs(  
    x = "",  # 将x轴标签设为空
    y = "") +  # 将y轴标签设为空
  theme_classic(base_size = 14) +  
  theme(
    axis.title = element_text(face = "bold", size = 14), 
    panel.grid.major = element_line(color = "grey90"),  # 添加主要网格线
    panel.grid.minor = element_line(color = "grey95"),  # 添加次要网格线 
    axis.text.x = element_text(angle = 0, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "none"  # 不显示图例
  )

# 添加显著性标注到PC2的图中
p2_pc2 <- p2_pc2  +
  stat_compare_means(label.y = max(pc_data$V2, na.rm = TRUE) + 0.1)  # 设置标签位置

# 18. 显示PC2的箱线图
print(p2_pc2)

library(microeco)  # 加载microeco包
library(magrittr)  # 加载magrittr包
library(ggplot2)  # 加载ggplot2包
library(aplot)  # 加载aplot包


# 在之前的代码中，p1, p2_pc1 和 p2_pc2 都已定义
# p1 是 PCoA 图
# p2_pc1 是 PC1 的箱线图
# p2_pc2 是 PC2 的箱线图
# 将 p2_pc1 旋转90度
p2_pc1_rotated <- p2_pc1 + coord_flip()  # 旋转90度
# 创建组合图
g <- p1 %>% insert_top(p2_pc1_rotated, height = 0.2) %>% insert_right(p2_pc2, width = 0.2)
# 显示组合图
print(g)

# 导出组合图为PDF
ggsave("combined_analysis_plot.pdf", plot = g, width = 10, height = 8)
