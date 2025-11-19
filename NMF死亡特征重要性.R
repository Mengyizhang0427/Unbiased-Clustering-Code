#install.packages("glmnet")
library(glmnet)
#data<- read.csv("C:\\Users\\XJTU\\Desktop\\NMF聚类6.6\\datalee2.csv")
#data<- read.csv("C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\nmfdata2分类后原始数据.csv")
data<- read.csv("C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\nmfdata2分类后原始数据3类1.csv")
#data<- subset(data, select = -c(num))
data_1=data[data$group==1,]
data_1=data_1[,c(9:59)]
data_2=data[data$group==2,]
data_2=data_2[,c(9:59)]

data=data[,c(9:59)]

#data_1=data[data$group1==1,]
#data_1=data_1[,c(9:59)]
#data_2=data[data$group1==2,]
#data_2=data_2[,c(9:59)]
#data_3=data[data$group1==3,]
#data_3=data_3[,c(9:59)]

x=as.matrix(data[,1:50])
y=data[,51]
normalize <- function(x) {
  return ((x - min(x)) / (max(x) - min(x)))
}
x=apply(x, 2, normalize)
set.seed(1234)

#随机森林变量选择
library(randomForest)
#试验性训练模型
set.seed(123)#设置随机种子数，确保以后再执行代码时可以得到一样的结果
rf_ntree<- randomForest(x, as.factor(y),  #我这里把代码分成两行来写了
                        ntree=1000,important=TRUE,proximity=TRUE)
plot(rf_ntree)

library(caret)

# 定义控制参数
control <- trainControl(method = "cv", number = 5)

# 使用网格搜索调优
tune_grid <- expand.grid(.mtry = c(2, 3, 4, 5, 6))

# 训练模型
rf_caret_model <- train(x, as.factor(y), method = "rf", tuneGrid = tune_grid, trControl = control, ntree = 500)

# 查看最佳参数
print(rf_caret_model$bestTune)
print(rf_caret_model)
best_mtry <- rf_caret_model$bestTune['mtry']
# 使用最佳参数训练最终的随机森林模型
set.seed(123)
Random_Forest_model <- randomForest(x, as.factor(y), 
                                    ntree = 500, 
                                    mtry = 2, 
                                    importance = TRUE)

# 计算特征重要性
importance_values <- importance(Random_Forest_model)
print(importance_values)


# 可视化特征重要性
varImpPlot(Random_Forest_model)


# 提取特征重要性
importance_values <- importance(Random_Forest_model)
importance_df <- data.frame(Feature = rownames(importance_values), 
                            Importance = importance_values[, 1])
importance_df <- importance_df[order(importance_df$Importance, decreasing = TRUE), ]

# 可视化特征重要性
ggplot(importance_df, aes(x = reorder(Feature, Importance), y = Importance)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = "Feature Importance from Random Forest", x = "Feature", y = "Importance")


#随机森林特征分析
# 提取%IncMSE和IncNodePurity
inc_mse <- importance_values[, "MeanDecreaseAccuracy"]
inc_node_purity <- importance_values[, "MeanDecreaseGini"]

# 标准化重要性度量
inc_mse_normalized <- (inc_mse - min(inc_mse)) / (max(inc_mse) - min(inc_mse))
inc_node_purity_normalized <- (inc_node_purity - min(inc_node_purity)) / (max(inc_node_purity) - min(inc_node_purity))

# 计算综合重要性得分（简单平均）
combined_importance <- (inc_mse_normalized + inc_node_purity_normalized) / 2

# 创建一个数据框包含特征和综合重要性得分
importance_df <- data.frame(
  Feature = rownames(importance_values),
  CombinedImportance = combined_importance
)

# 按综合重要性得分排序
importance_df <- importance_df[order(-importance_df$CombinedImportance), ]

# 打印综合重要性得分
print(importance_df)

# 可视化综合重要性得分
library(ggplot2)

ggplot(importance_df, aes(x = reorder(Feature, CombinedImportance), y = CombinedImportance)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  xlab("") +
  ylab("Combined Importance Score") +
  ggtitle("Combined Feature Importance from Random Forest") +
  theme_minimal()

# 创建柱状图，增加填充颜色和优化主题
ggplot(importance_df, aes(x = reorder(Feature, CombinedImportance), y = CombinedImportance)) +
  geom_bar(stat = "identity", fill = "steelblue", color = "darkblue", width = 0.7) +  # 设置颜色和柱宽
  coord_flip() +
  xlab("") +
  ylab("Combined Importance Score") +
  ggtitle("Feature Importance from Random Forest") +
  theme_minimal(base_size = 12) +  # 设置基础字体大小
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),  # 标题居中且加粗
    axis.text.y = element_text(size = 8,  color = "black"),  # 调整特征标签
    axis.title.x = element_text(size = 10, color = "black")  # y轴标签更大
  )

# 假设数据框名为 df
write.csv(importance_df, "C:\\Users\\XJTU\\Desktop\\1228聚类\\all重要性.csv")

