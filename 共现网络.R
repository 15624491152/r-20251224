# 微生物网络分析脚本
# 作者：小野花
# 脚本生成时间：2025年7月10日
###########################################################################
# 微生物分组子网络网络构建分析流程
setwd("D:/Desktop/微生物分析")
# 0. 环境准备与配置 ------------------------------------------------------------
# 0.1 加载必要的分析库
library(igraph)      # 网络分析核心包
library(WGCNA)       # 加权基因共表达网络分析
library(microeco)    # 微生物组数据生态学分析
library(dplyr)       # 数据处理和转换

# 0.2 设置全局参数
OPTIONS <- list(
  rel_abundance_threshold = 0.0001,  # 相对丰度阈值0.01%
  frequency_threshold = 1/3,        # 频率阈值
  correlation_threshold = 0.80,      # 相关性阈值
  p_value_threshold = 0.05,          # p值阈值
  min_network_nodes = 5               # 最小网络节点数
)

# 0.3 创建带时间戳的输出文件夹
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUTPUT_DIR <- paste0("network_results_", timestamp)
dir.create(OUTPUT_DIR, showWarnings = FALSE)

# 1. 数据导入 ------------------------------------------------------------------
# 1.1 读取微生物丰度表：每一行是otu，每一列是样本
otu_table <- read.csv("otu_table.csv", header = T, row.names = 1)  

# 1.2 读取样本分组信息：记录每个样本的分组
sample_info <- read.csv("group.csv", header = T, row.names = 1)  

# 1.3 读取分类学注释：记录每个ASV的分类学信息
otu_tax <- read.csv("tax.csv", header = T, row.names = 1)  

# 2. 网络构建核心函数 -----------------------------------------------------------
process_network_by_group <- function(
    otu_table,      # 微生物丰度表
    sample_info,    # 样本分组信息
    otu_tax,        # 分类学注释
    group_name,     # 当前处理的分组名称
    output_dir,     # 输出文件夹路径
    options = OPTIONS
) {  
  # 2.1 打印处理信息
  cat("🔍 正在处理分组:", group_name, "\n")  
  
  # 2.2 错误捕获机制
  tryCatch({  
    # 2.3 数据筛选：选择特定分组的样本
    group_samples <- rownames(sample_info)[sample_info$Group == group_name]  
    otu_group <- otu_table[, group_samples, drop = FALSE]  
    
    # 2.4 数据有效性检查
    if(ncol(otu_group) == 0 || nrow(otu_group) == 0) {  
      warning(paste("❌ 分组", group_name, "无数据"))  
      return(NULL)  
    }  
    
    # 2.5 相对丰度过滤 (改进版)
    rel_abundance <- apply(otu_group, 2, function(x) x/sum(x))  
    
    # 计算每个OTU的平均相对丰度
    mean_rel_abundance <- rowMeans(rel_abundance)  
    
    # 找到平均相对丰度低于阈值的OTU
    low_rel_abundance_otu <- rownames(otu_group)[mean_rel_abundance < options$rel_abundance_threshold]  
    
    # 删除平均相对丰度低的OTU
    otu_table_filtered <- otu_group[!(rownames(otu_group) %in% low_rel_abundance_otu), ]  
    
    # 2.6 数据量检查
    if(nrow(otu_table_filtered) < 5) {  
      warning(paste("❌ 分组", group_name, "过滤后特征数过少"))  
      return(NULL)  
    }
    # 2.7 频率过滤
    freq <- apply(otu_table_filtered, 1, function(x) sum(x > 0)/length(x))  
    keep <- freq >= options$frequency_threshold
    otu_table_filt <- otu_table_filtered[keep, ]  
    
    # 2.8 再次检查数据量
    if(nrow(otu_table_filt) < 10) {  
      warning(paste("❌ 分组", group_name, "频率过滤后特征数过少"))  
      return(NULL)  
    }  
    
    # 2.9 相关性分析
    cor <- corAndPvalue(
      t(otu_table_filt),   
      y = NULL, 
      use = "pairwise.complete.obs",   
      alternative = 'two.sided', 
      method = 'spearman'
    )
    
    r <- cor$cor    # 相关性系数矩阵
    p <- cor$p      # p值矩阵
    p <- p.adjust(p, method = 'BH')  # BH法矫正p值
    
    # 2.10 网络构建阈值
    r[p > options$p_value_threshold | abs(r) < options$correlation_threshold] <- 0  
    
    # 2.11 创建网络
    g <- graph_from_adjacency_matrix(r, mode="undirected", weighted=TRUE, diag = FALSE)  
    g <- delete_vertices(g, names(degree(g)[degree(g) == 0]))  
    
    # 2.12 网络大小检查
    if(vcount(g) < options$min_network_nodes) {  
      warning(paste("❌ 分组", group_name, "网络节点数过少"))  
      return(NULL)  
    }  
    
    # 2.13 网络属性设置
    E(g)$corr <- E(g)$weight  
    E(g)$linestyle <- sign(E(g)$weight)  
    E(g)$weight <- abs(E(g)$weight)  
    
    # 2.14 添加分类学注释
    tax <- otu_tax[as.character(V(g)$name), ]  
    V(g)$domain <- tax$Kingdom  
    V(g)$phylum <- tax$Phylum  
    V(g)$class <- tax$Class  
    V(g)$order <- tax$Order  
    V(g)$family <- tax$Family  
    V(g)$genus <- tax$Genus  
    V(g)$species <- tax$Species  
    
    # 2.15 创建节点列表
    node_list <- data.frame(  
      label = names(V(g)),  
      domain = V(g)$domain,  
      phylum = V(g)$phylum,  
      class = V(g)$class,  
      order = V(g)$order,  
      family = V(g)$family,  
      genus = V(g)$genus,  
      species = V(g)$species  
    )  
    
    # 2.16 创建边列表
    edge <- data.frame(as_edgelist(g))  
    edge_list <- data.frame(  
      source = edge[[1]],  
      target = edge[[2]],  
      weight = E(g)$weight,  
      correlation = E(g)$corr,  
      linestyle = E(g)$linestyle  
    )  
    
    # 2.17 计算网络拓扑参数
    network_parameter <- data.frame(  
      group = group_name,  
      nodes_num = length(V(g)),  
      edges_num = length(E(g)),  
      positive.cor_num = sum(E(g)$corr > 0),  
      negative.cor_num = sum(E(g)$corr < 0),  
      average_degree = mean(degree(g)),  
      average_path_length = mean_distance(g, directed = FALSE),  
      network_diameter = diameter(g, directed = FALSE),  
      network_density = edge_density(g),  
      clustering_coefficient = transitivity(g)  
    )  
    
    # 2.18 结果文件保存
    # 为每个分组创建子文件夹
    group_output_dir <- file.path(output_dir, group_name)
    dir.create(group_output_dir, showWarnings = FALSE)
    
    # 保存文件到专门的分组文件夹
    write.csv(
      node_list, 
      file.path(group_output_dir, 'network.node_list.csv'), 
      row.names = FALSE
    )
    
    write.csv(
      edge_list, 
      file.path(group_output_dir, 'network.edge_list.csv'), 
      row.names = FALSE
    )
    
    write.csv(
      network_parameter, 
      file.path(group_output_dir, 'network_parameter.csv'), 
      row.names = FALSE
    )
    
    write_graph(
      g, 
      file.path(group_output_dir, 'network.graphml'), 
      format = 'graphml'
    )
    
    return(network_parameter)  
  }, error = function(e) {  
    warning(paste("❌ 处理分组", group_name, "时发生错误:", e$message))  
    return(NULL)  
  })  
}  

# 3. 批量网络构建 --------------------------------------------------------------
# 3.1 获取所有分组  
groups <- unique(sample_info$Group)  

# 3.2 并行处理每个分组的网络  
network_results <- lapply(groups, function(group) {  
  process_network_by_group(
    otu_table, 
    sample_info, 
    otu_tax, 
    group,
    OUTPUT_DIR,
    OPTIONS
  )  
})  

# 3.3 移除空结果  
network_results <- network_results[!sapply(network_results, is.null)]  

# 4. 结果整合与输出 ------------------------------------------------------------
if(length(network_results) > 0) {  
  # 4.1 合并所有分组的网络参数
  all_groups_network_parameters <- do.call(rbind, network_results)  
  
  # 4.2 保存总的网络参数表  
  write.csv(
    all_groups_network_parameters, 
    file.path(OUTPUT_DIR, 'all_groups_network_parameters.csv'), 
    row.names = FALSE
  )  
  
  # 4.3 打印结果  
  print(all_groups_network_parameters)  
} 

# 5. 运行总结 ------------------------------------------------------------------
cat("🎉 子网络分析完成！\n")
cat("结果已保存在文件夹：", OUTPUT_DIR, "\n")

