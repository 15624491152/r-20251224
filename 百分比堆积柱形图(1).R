# 加载必要的R包
library(ggplot2)
library(tidyr)
library(dplyr)
library(grid) 
# 输入数据
data <- data.frame(
  Taxon = c("p_Proteobacteria", "p_Bacteroidota", "p_Deinococcota", 
            "p_Gemmatimonadota", "p_Firmicutes", "p_Actinobacteriota", 
            "p_Armatimonadota", "p_Desulfobacterota", "p_Fusobacteriota", 
            "p_Spirochaetota", "Others"),
  XK = c(0.507151, 0.210421, 0.278028, 0, 0.0019, 0.0022, 0, 0.0001, 0, 0, 0.0002),
  X5 = c(0.442656, 0.544846, 0.009599, 0.0014, 0.0009, 0.0005, 0.0001, 0, 0, 0, 0),
  X10 = c(0.470547, 0.50165, 0.024602, 0.0004, 0.0017, 0.0011, 0, 0, 0, 0, 1e-06),
  SK = c(0.9725, 0.0183, 0.0001, 0.005, 0.0012, 0.001, 0.0018, 0, 0, 1e-04, 0),
  S10 = c(0.986101, 0.005799, 0.0001, 0.0048, 0.0009, 0.0007, 0.0015, 0, 1e-04, 0, 0),
  S50 = c(0.975895, 0.020004, 0, 0.0009, 0.0009, 0.0015, 0.0007, 0, 0, 0, 0.000101)
)

# 转换数据为长格式
data_long <- data %>%
  pivot_longer(cols = -Taxon, names_to = "Sample", values_to = "Abundance")

# 计算每组的相对丰度（百分比）
data_long <- data_long %>%
  group_by(Sample) %>%
  mutate(Relative_Abundance = Abundance / sum(Abundance) * 100)

# 把样本分成两个组
data_long$Group <- ifelse(data_long$Sample %in% c("SK", "S10", "S50"), "Treat 1", "Treat 2")

# 自定义颜色
custom_colors <- c(
  "p_Proteobacteria" = "#385184",
  "p_Bacteroidota" = "#E69585",
  "p_Deinococcota" = "#94CEE2",
  "p_Gemmatimonadota" = "#7BBFB2",
  "p_Firmicutes" = "#8898B2",
  "p_Actinobacteriota" = "#F1C3AD",
  "p_Armatimonadota" = "#B4BBCD",
  "p_Desulfobacterota" = "#B7DDD6",
  "p_Fusobacteriota" = "#DF7577",
  "p_Spirochaetota" = "#B3A193",
  "Others" = "#BD7698"
)

# 设置 Taxon 和 Sample 的因子水平顺序
data_long$Taxon <- factor(data_long$Taxon, levels = names(custom_colors))
data_long$Sample <- factor(data_long$Sample, levels = c("XK", "X5", "X10", "SK", "S10", "S50"))

# 绘图
p <- ggplot(data_long, aes(x = Sample, y = Relative_Abundance, fill = Taxon)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE), width = 0.8) +  # 反转堆积顺序
  facet_wrap(~ Group, scales = "free_x", nrow = 1) + 
  scale_fill_manual(values = custom_colors) +  # 使用手动配色
  labs(y = "Relative Abundance (%)", x = "") +
  scale_y_continuous(breaks = seq(0, 100, by = 20)) +  # 设置Y轴刻度每20单位
  theme_minimal(base_size = 15) +
  theme(
    panel.grid.major = element_blank(),  # 去掉主要网格线
    panel.grid.minor = element_blank(),  # 去掉次要网格线
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    strip.background = element_rect(fill = "lightgrey", colour = "black"), 
    strip.text = element_text(size = 12),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.ticks.length = unit(0.1, "cm"),  # 设置刻度线的长度
    axis.ticks = element_line(color = "black")  # 设置刻度线颜色
  )

# 打印图形
print(p)
# 保存结果
ggsave("门水平百分比堆积柱形图.pdf", plot = p, width = 10, height = 6)







###################################################################
# 加载必要的R包
library(ggplot2)
library(tidyr)
library(dplyr)

# 输入数据
data <- data.frame(
  Taxon = c("g_Porphyrobacter", "g_Chryseobacterium", "g_Pseudomonas", 
            "g_Deinococcus", "g_Aquimonas", "g_Sphingomonas", 
            "g_Sphingopyxis", "g_Pseudoxanthomonas", "g_Azospirillum", 
            "g_Pedobacter", "Others"),
  XK = c(0.0038, 0.076708, 0.024302, 0.278028, 0.0024, 0.041204, 
         0.089709, 0.009301, 0.006801, 0.082608, 0.385139),
  X5 = c(0.0012, 0.472789, 0.054722, 0.009604, 0.0002, 0.063926, 
         0.023709, 0.135754, 0.022209, 0.003701, 0.212186),
  X10 = c(1e-04, 0.429214, 0.0019, 0.024595, 1e-04, 0.081884, 
          0.039892, 0.012897, 0.093481, 0.028094, 0.287843),
  SK = c(0.342534, 0, 0.238824, 0.0001, 0.20282, 0.0013, 
         0.010401, 0, 0.0027, 1e-04, 0.201221),
  S10 = c(0.348805, 0, 0.216265, 1e-04, 0.052116, 0.003001, 
          0.007002, 2e-04, 0.002101, 0, 0.37041),
  S50 = c(0.639812, 0.008307, 0.106585, 0, 0.035428, 0.003903, 
          0.003903, 0, 0.000801, 0, 0.201261)
)

# 转换数据为长格式
data_long <- data %>%
  pivot_longer(cols = -Taxon, names_to = "Sample", values_to = "Abundance")

# 计算每组的相对丰度（百分比）
data_long <- data_long %>%
  group_by(Sample) %>%
  mutate(Relative_Abundance = Abundance / sum(Abundance) * 100)

# 把样本分成两个组
data_long$Group <- ifelse(data_long$Sample %in% c("SK", "S10", "S50"), "Treat 1", "Treat 2")

# 自定义颜色
custom_colors <- c(
  "g_Porphyrobacter" = "#385184",
  "g_Chryseobacterium" = "#E69585",
  "g_Pseudomonas" = "#94CEE2",
  "g_Deinococcus" = "#7BBFB2",
  "g_Aquimonas" = "#8898B2",
  "g_Sphingomonas" = "#F1C3AD",
  "g_Sphingopyxis" = "#B4BBCD",
  "g_Pseudoxanthomonas" = "#B7DDD6",
  "g_Azospirillum" = "#DF7577",
  "g_Pedobacter" = "#B3A193",
  "Others" = "#BD7698"
)

# 设置 Taxon 和 Sample 的因子水平顺序
data_long$Taxon <- factor(data_long$Taxon, levels = names(custom_colors))
data_long$Sample <- factor(data_long$Sample, levels = c("XK", "X5", "X10", "SK", "S10", "S50"))

# 绘图
p <- ggplot(data_long, aes(x = Sample, y = Relative_Abundance, fill = Taxon)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE), width = 0.8) +  # 反转堆积顺序
  facet_wrap(~ Group, scales = "free_x", nrow = 1) + 
  scale_fill_manual(values = custom_colors) +  # 使用手动配色
  labs(y = "Relative Abundance (%)", x = "") +
  scale_y_continuous(breaks = seq(0, 100, by = 20)) +  # 设置Y轴刻度每20单位
  theme_minimal(base_size = 15) +
  theme(
    panel.grid.major = element_blank(),  # 去掉主要网格线
    panel.grid.minor = element_blank(),  # 去掉次要网格线
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    strip.background = element_rect(fill = "lightgrey", colour = "black"), 
    strip.text = element_text(size = 12),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.ticks.length = unit(0.1, "cm"),  # 设置刻度线的长度
    axis.ticks = element_line(color = "black")  # 设置刻度线颜色
  )

# 打印图形
print(p)
# 保存结果
ggsave("属水平百分比堆积柱形图.pdf", plot = p, width = 10, height = 6)