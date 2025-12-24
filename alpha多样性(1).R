# 加载必要的库
library(ggplot2)
library(gridExtra)
library(dplyr)

# 创建数据框
data <- data.frame(
  Sample = c("XK", "X5", "X10", "SK", "S10", "S50"),
  Chao1 = c(160.375, 150.037, 139.167, 168.786, 145.5, 178.333),
  Shannon = c(4.33589, 3.46591, 3.50871, 3.07954, 3.04815, 2.40914),
  Group = c("Treat1", "Treat1", "Treat1", "Treat2", "Treat2", "Treat2")
)

# 计算统计值和误差
summary_data <- data %>%
  group_by(Group) %>%
  summarise(
    mean_Chao1 = mean(Chao1),
    se_Chao1 = sd(Chao1) / sqrt(n()),
    mean_Shannon = mean(Shannon),
    se_Shannon = sd(Shannon) / sqrt(n())
  )

# 设置颜色
colors <- c("Treat1" = "#ADCEE1", "Treat2" = "#F19FA1")  # 蓝色和红色

# 绘制Chao1箱线图
plot_chao1 <- ggplot(data, aes(x = Group, y = Chao1, fill = Group)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 3, position = position_dodge(0.8)) +
  geom_point(position = position_jitter(width = 0.2), size = 2, color = "black") +  # 添加散点
  geom_errorbar(data = summary_data, aes(x = Group, y = mean_Chao1, 
                                         ymin = mean_Chao1 - se_Chao1, 
                                         ymax = mean_Chao1 + se_Chao1), 
                width = 0.5, color = "black", size = 1, position = position_dodge(0.8), 
                inherit.aes = FALSE) +  # 添加误差线
  labs(title = "A) Chao1", x = "", y = "") +  # 去掉 X 和 Y 轴标题
  scale_fill_manual(values = colors) +
  theme_minimal(base_size = 15) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    axis.line = element_line(colour = "black"),  # 添加坐标轴线
    axis.ticks.length = unit(0.15, "cm"),  # 设置刻度长度
    axis.ticks.y = element_line(colour = "black"),  # Y轴刻度线颜色
    axis.ticks.x = element_line(colour = "black"),  # X轴刻度线颜色
    axis.text.x = element_text(angle = 35, hjust = 1),  # X轴文本旋转35度
    plot.title = element_text(face = "bold", size = 16)  # 加粗标题
  ) +
  geom_text(aes(x = 1.5, y = 175, label = "a"), size = 6)  # 手动添加字母 "a"

# 绘制Shannon箱线图
plot_shannon <- ggplot(data, aes(x = Group, y = Shannon, fill = Group)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 3, position = position_dodge(0.8)) +
  geom_point(position = position_jitter(width = 0.2), size = 2, color = "black") +  # 添加散点
  geom_errorbar(data = summary_data, aes(x = Group, y = mean_Shannon, 
                                         ymin = mean_Shannon - se_Shannon, 
                                         ymax = mean_Shannon + se_Shannon), 
                width = 0.5, color = "black", size = 1, position = position_dodge(0.8), 
                inherit.aes = FALSE) +  # 添加误差线
  labs(title = "B) Shannon", x = "", y = "") +  # 去掉 X 和 Y 轴标题
  scale_fill_manual(values = colors) +
  theme_minimal(base_size = 15) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    axis.line = element_line(colour = "black"),  # 添加坐标轴线
    axis.ticks.length = unit(0.15, "cm"),  # 设置刻度长度
    axis.ticks.y = element_line(colour = "black"),  # Y轴刻度线颜色
    axis.ticks.x = element_line(colour = "black"),  # X轴刻度线颜色
    axis.text.x = element_text(angle = 35, hjust = 1),  # X轴文本旋转35度
    plot.title = element_text(face = "bold", size = 16)  # 加粗标题
  ) +
  geom_text(aes(x = 1.5, y = 4.2, label = "a"), size = 6)  # 手动添加字母 "a"

# 将两个图拼接
combined_plot <- grid.arrange(plot_chao1, plot_shannon, ncol = 2)

# 保存为PDF文件
ggsave("α多样性箱线图.pdf", plot = combined_plot, width = 12, height = 6)