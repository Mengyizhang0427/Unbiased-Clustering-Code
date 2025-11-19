#install.packages("NMF")   # 安装包的命令
#BiocManager::install("Biobase")
library(NMF) # 加NMF包
df<- read.csv('C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\nmf分类后数据.csv')
#df$num <- factor(df$num)
x=df[,c(7:56)]
#one_hot_num <- model.matrix(~ num - 1, data = x)
#encoded_x <- cbind(x, one_hot_num)
# 删除指定列
#encoded_x<- subset(x, select = -c(num))

# 使用 preProcess 进行 Min-Max 标准化（缩放到 [0, 1] 范围）
#install.packages("caret")
#library(caret)
#preproc <- preProcess(encoded_x, method = c("range"))
#scaled_data <- predict(preproc, newdata = encoded_x)
# 输出标准化后的数据
#print("Min-Max 标准化后的数据:")
#print(scaled_data)x
x1 <- t(x)
x.brunet<- nmf(x1,2:10,nrun=50,method = 'brunet',seed=123)
x.lee <- nmf(x1,2:10,nrun=50,method = 'lee',seed=123)
x.snmf.l <- nmf(x1,2:10,nrun=50,method = 'snmf/l',seed=123)
x.snmf.r <- nmf(x1,2:10,nrun=50,method = 'snmf/r',seed=123)
x.nsNMF<- nmf(x1,2:10,nrun=50,method = 'nsNMF',seed=123)
# 参数解释：file，rank=2:10（rank在2-10之间），nrun=50（迭代次数为50次），method选择分析方法
#x.brunet=x.rank
#x.lee=x.rank
#x.snmf.l=x.rank
#x.snmf.r=x.rank
#x.nsNMF=x.rank
#summary(x.rank)
#plot(x.rank) #选择最佳rank值，最大值或波动最大处的最高点

#判断最佳rank值的准则就是，cophenetic值随K变化的最大变动的前点
#help(package = "NMF")
#pdf('C:\\Users\\XJTU\\Desktop\\ACLF聚类\\NMF-nsNMF.pdf',width = 8,height = 6)
#plot(x.nsNMF)
#dev.off()

#k的选择
x.rank=x.snmf.r
Kvec = 2:10
x11 = 0.1; x22 = 0.9 
PAC = rep(NA,length(Kvec))
names(PAC) = paste("K=",Kvec,sep="")
M = x.rank$consensus$"2"
Fn = ecdf(M[lower.tri(M)])
PAC[2-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"3"
Fn = ecdf(M[lower.tri(M)])
PAC[3-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"4"
Fn = ecdf(M[lower.tri(M)])
PAC[4-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"5"
Fn = ecdf(M[lower.tri(M)])
PAC[5-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"6"
Fn = ecdf(M[lower.tri(M)])
PAC[6-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"7"
Fn = ecdf(M[lower.tri(M)])
PAC[7-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"8"
Fn = ecdf(M[lower.tri(M)])
PAC[8-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"9"
Fn = ecdf(M[lower.tri(M)])
PAC[9-1] = Fn(x22) - Fn(x11)
M = x.rank$consensus$"10"
Fn = ecdf(M[lower.tri(M)])
PAC[10-1] = Fn(x22) - Fn(x11)
PAC
optK = Kvec[which.min(PAC)]
optK
write.csv(PAC, file ='C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\PAC_snmfr.csv')
#评价指标
h=x.rank$measures
h
write.csv(h, file ='C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\measures_snmfr.csv')



#pdf('C:\\Users\\XJTU\\Desktop\\NMF聚类6.6\\consensusmap-brunet.pdf',width = 20,height = 20,onefile = F)
#consensusmap(x.brunet)
#dev.off()

#只提取里面的任何一个数据然后绘制图像
#coph <- x.rank$measures$cophenetic
#plot(2:10,coph, type="b",col="purple",lwd = 2,
#     xlab = "Rank", ylab = "Cophenetic Value",
#     main = "Cophenetic Values for Different Ranks")

#使用最佳rank，或者最符合需求的rank
#x.rank2 <- nmf(x1,4,nrun=50,method = 'brunet',seed=123) # run parameters,rank=5
#summary(x.rank2)
#plot(x.rank2) #选择最佳rank值，最大值或波动最大处的最高点
#consensusmap(x.rank2)

# coefmap from multiple run fit: includes a consensus track
pdf('C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\coefmap_rank2.pdf',width = 15,height = 15,onefile = F)
coefmap(x.lee$fit$"2",
        annRow = NA,
        annCol = NA,
        main = "Metagene contributions in each sample",
        info = FALSE)
dev.off() 
# 指定输出路径、文件格式、尺寸
png("C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\coefmap_rank2.png", width = 1500, height = 1500, res = 300)

# 绘图代码
coefmap(x.lee$fit$"2",
        annRow = NA,
        annCol = NA,
        main = "Metagene contributions in each sample",
        info = FALSE)

# 关闭设备
dev.off()

png('C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\basismap_rank2.png',width = 1500, height = 1500, res = 300)
basismap(x.lee$fit$"2",
         annRow = NA,
         annCol = NA,
         main = "Metagenes",
         info = FALSE)
dev.off() 

png('C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\consensusmap_rank2.png',width = 1500,height = 1500,res = 300)
consensusmap(x.lee$fit$"2",
             annRow = NA,
             annCol = NA,
             main = "Consensus matrix",
             info = FALSE)
dev.off() 



pdf('C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\basismap_rank2.pdf',width =20,height = 20,onefile = F)
basismap(x.lee$fit$"2",
         annRow = NA,
         annCol = NA,
         main = "Metagenes",
         info = FALSE)
dev.off() 
pdf('C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\consensusmap_rank2.pdf',width = 15,height = 15,onefile = F)
consensusmap(x.lee$fit$"2",
             annRow = NA,
             annCol = NA,
             main = "Consensus matrix",
             info = FALSE)
dev.off() 

#group_snmf_r<-data.frame(rank2=predict(x.rank.snmf.r$fit$'2'))
#group_snmf_r$rank10<-predict(x.rank.snmf.r$fit$'10')
#write.csv(group_snmf_r, file ='C:\\Users\\XJTU\\Desktop\\group_snmf_r.csv')


#t-SNE
#install.packages("Rtsne")

library(Rtsne)
set.seed(123)
tsne_out = Rtsne(t(x1),perplexity = 40, learning_rate = 10, 
                 max_iter = 1000)

pdat = data.frame(tsne_out$Y,factor(predict(x.lee$fit$'2')))
colnames(pdat) = c("Y1","Y2","group")
head(pdat)
tsne_data=data.frame(pdat)

write.csv(tsne_data, file ='C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\tsne_data.csv')
##                          Y1        Y2 group
## TCGA-B2-4101-01A  -5.444515  3.113312     1
## TCGA-BP-4342-01A  11.238216  1.933829     3
## TCGA-B0-4691-01A  15.687236  6.811072     3
## TCGA-BP-4167-01A  12.930816  3.143940     2
## TCGA-B8-4620-01A  10.009050  5.663727     3
## TCGA-BP-4769-01A -10.508895 13.678469     1
library(ggplot2)
library(paletteer)
#install.packages("paletteer")
ggplot(pdat,aes(Y1,Y2))+
  geom_point(aes(Y1,Y2,fill = group),shape = 21,color = "black")+
  stat_ellipse(aes(color = group,fill = group),
               geom = "polygon",
               alpha = 0.3,
               linetype = 2)+
  scale_color_paletteer_d("RColorBrewer::Set3")+
  scale_fill_paletteer_d("RColorBrewer::Set3")+
  theme_classic()+
  theme(legend.position = "top")


#生存分析
#install.packages("tidyverse")
library(tidyverse)
group <- data.frame(predict(x.lee$fit$'2'))
table(group)
## group
##   1   2   3 
## 124  54 340
identical(names(group),rownames(df))
## [1] TRUE
df$day <- ifelse(is.na(df$day),300,df$day)
df$day=as.numeric(df$day)
df$day <- ifelse(df$day>=90,90,df$day)
df$event<-df$X90day
df$group = group$predict.x.lee.fit..2..
library(survival)
library(survminer)
sfit <- survfit(Surv(day, event) ~ group,
                data = df)
ggsurvplot(sfit,pval = T,palette = "jco")
ggsurvplot(sfit, # 改变曲线的尺寸
           linetype = "strata", # 改变曲线的类型
           # 更改x轴的时间间隔
           palette = c("#E7B800", "#2E9FDF"), # 自定义调色板
           conf.int = TRUE, # 添加置信区间
           ggtheme = theme_bw(),
           pval = TRUE
)
write.csv(df, file ='C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\datalee2分类后.csv')

#重要性分析
object=basis(x.lee$fit$"2")
object=object+1e-10
s <- apply(object, 1, function(g){
  g <- abs(g)
  p_i <- g/sum(g)
  crossprod(p_i, log2(p_i))
})
# scale, translate and return the result
score=1 + s / log2(ncol(object))

index <- extractFeatures(x.lee$fit$"2",0.7) 
index
b=data.frame(featureScore(x.lee$fit$"2",method="kim"))
#b=data.frame(basis(x.lee$fit$"2"))
#c=b$X1*265/754+b$X2*489/754
#b=data.frame(score)
b
# 准备数据
factor_names <-rownames(b)
importance <- b$featureScore.x.lee.fit..2...method....kim..
# 对因素重要性进行排序
sorted_indices <- order(importance, decreasing = TRUE)
sorted_factor_names <- factor_names[sorted_indices]
sorted_importance <- importance[sorted_indices]
sorted_factor_names=head(sorted_factor_names,20)
sorted_factor_names[2]='norepinephrine'
sorted_importance=head(sorted_importance,20)
# 绘制柱状图
par(mar = c(5, 8, 4, 2) + 2) 
barplot(sorted_importance, names = sorted_factor_names, horiz = TRUE,
        col = "skyblue", main = "Importance of Factors",
        xlab = "Importance",xlim=c(0,1), las = 1)

sorted_factor_names[1]='Bicarbonate'
sorted_factor_names[2]='Norepinephrine'
sorted_factor_names[3]='Creatinine'
sorted_factor_names[4]='Total CO2'
sorted_factor_names[5]='pH'
sorted_factor_names[6]='Baseexcess'
sorted_factor_names[7]='Anion gap'
sorted_factor_names[8]='Total respiratory rate'
sorted_factor_names[9]='Lactate'
sorted_factor_names[10]='Minute volume'
# 设置图形参数，增加边距和字体大小
par(mar = c(5, 10, 4, 2), cex.axis = 0.8, cex.main = 1.2, cex.lab = 0.9)

# 绘制带有渐变颜色和边框的柱状图
barplot(
  sorted_importance,
  names = sorted_factor_names,
  horiz = TRUE,
  col = colorRampPalette(c("darkblue", "steelblue","skyblue" ))(length(sorted_importance)), # 渐变配色
  main = "Importance of Factors",
  xlab = "Importance",
  xlim = c(0, 1),
  las = 1,       # 标签水平显示
  border = "white" # 白色边框，增强对比度
)

# 添加网格线
#grid(nx = NA, ny = NULL, col = "gray", lty = "dotted")

# 添加注释信息
mtext("Factor Importance", side = 3, line = 2, font = 2) # 标题字体加粗




index <- extractFeatures(x.snmf.r$fit$'4',10)
index
sig.order <- unlist(index,)
sig.order <- unique(sig.order)
NMF.rank3 <- x1[sig.order,]
NMF.rank3 <- na.omit(NMF.rank3)
group <- data.frame(predict(x.snmf.r$fit$'2'))
table(group)

#STEN结果划分区域
# Calculate distance matrix
dist_matrix <- as.matrix(dist(pdat[, 1:2]))

# Set a threshold for overlap (you can adjust this value)
threshold <- 0.5

# Identify overlapping samples
overlap_indices <- which(dist_matrix < threshold, arr.ind = TRUE)

# Extract unique overlapping samples
overlapping_samples <- unique(pdat[unique(overlap_indices[, 1]), ])

# Print overlapping samples
print(overlapping_samples)

# Plotting
ggplot(pdat, aes(Y1, Y2)) +
  geom_point(aes(fill = group), shape = 21, color = "black") +
  stat_ellipse(aes(color = group, fill = group), geom = "polygon", alpha = 0.3, linetype = 2) +
  scale_color_paletteer_d("RColorBrewer::Set3") +
  scale_fill_paletteer_d("RColorBrewer::Set3") +
  theme_classic() +
  theme(legend.position = "top")

# 查看合并后的数据
head(combined_data)

ggplot(combined_data,aes(Y1,Y2))+
  geom_point(aes(Y1,Y2,fill = group1),shape = 21,color = "black")+
  stat_ellipse(aes(color = group1,fill = group1),
               geom = "polygon",
               alpha = 0.3,
               linetype = 2)+
  scale_color_paletteer_d("RColorBrewer::Set3")+
  scale_fill_paletteer_d("RColorBrewer::Set3")+
  theme_classic()+
  theme(legend.position = "top")

#group <- data.frame(predict(x.snmf.r$fit$'3'))
#table(group)
#df2$group = group$predict.x.snmf.r.fit..2..
data<- read.csv("C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\nmfdata2分类后原始数据3类.csv")
#data$group=group$predict.x.lee.fit..2..
#summary(data[sorted_factor_names])
#table(data$respiratory)

df1=data[data$group1==1,]
#summary(df1[sorted_factor_names])
#table(df1$respiratory)

df2=data[data$group1==2,]
#summary(df2[sorted_factor_names])
#table(df2$respiratory)


#秩和检验
# 执行秩和检验
result1 <- wilcox.test(df1$bicarbonate, df2$bicarbonate)
result2 <- wilcox.test(df1$norepinephrine_equivalent_dose, df2$norepinephrine_equivalent_dose)
result3 <- wilcox.test(df1$creatinine, df2$creatinine)
result4 <- wilcox.test(df1$totalco2, df2$totalco2)
result5 <- wilcox.test(df1$ph, df2$ph)
result6 <- wilcox.test(df1$baseexcess, df2$baseexcess)
result7 <- wilcox.test(df1$aniongap, df2$aniongap)
result8 <- wilcox.test(df1$respiratory_rate_total, df2$respiratory_rate_total)
result9 <- wilcox.test(df1$lactate, df2$lactate)
result10 <- wilcox.test(df1$minute_volume, df2$minute_volume)


# 打印检验结果
print(result1)
print(result2)
print(result3)
print(result4)
print(result5)
print(result6)
print(result7)
print(result8)
print(result9)
print(result10)


#卡方检验
#脑衰竭
group1 <- c(234, 511-234) 
group2 <- c(196, 368-196)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)
#肾脏衰竭
group1 <- c(171, 511-171) 
group2 <- c(30, 368-30)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)
#循环衰竭
group1 <- c(442, 511-442) 
group2 <- c(220, 368-220)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)
#呼吸衰竭
group1 <- c(405, 511-405) 
group2 <- c(348,368-348)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)

#感染
group1 <- c(208, 511-208) 
group2 <- c(96,368-96)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)


#酒精
group1 <- c(149, 511-149) 
group2 <- c(113,368-113)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)

#出血
group1 <- c(230,511-230) 
group2 <- c(134,368-134)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)



values <- rbind(values_group1, values_group2, values_group3)
colnames(values) <- categories
rownames(values) <- c("all", "Group1", "Group2")

bp <-barplot(values, beside = TRUE, col = c("blue", "red","yellow"), 
        main = "Proportion of organ failure in different groups", xlab = "organ", ylab = "Organ failure proportion(%)", 
        ylim = c(0, 100))
legend("topleft", legend = rownames(values), fill = c("blue", "red", "yellow"))


# 加载 ggplot2 包
library(ggplot2)

# 创建示例数据
categories <- c("Brain", "Kidney", "Circulation", "Respiratory")
values_group1 <- c(51.11, 22.93, 74.28, 83.44)
values_group2 <- c(48.86, 32.24, 83.81, 77.56)
values_group3 <- c(53.98, 11.05, 62.14, 90.94)

# 合并数据并转化为数据框
values <- data.frame(
  Organ = rep(categories, times = 3),
  Group = rep(c("all", "Group1", "Group2"), each = 4),
  Value = c(values_group1, values_group2, values_group3)
)

colors <- c("all" = "#66c2a5", "Group1" = "#fc8d62", "Group2" = "#8da0cb")

# 绘制多组柱状图
ggplot(values, aes(x = Organ, y = Value, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  labs(title = "Proportion of organ failure in different groups", 
       x = "Organ", y = "Organ failure proportion(%)") +
  scale_y_continuous(limits = c(0, 100)) +
  theme_minimal() +
  geom_text(aes(label = Value), position = position_dodge(width = 0.9), vjust = -0.5) +
  scale_fill_manual(values = colors) +
  theme(legend.position = "top")


# 创建示例数据
organ_failure_data <- matrix(c(
  48.86, 32.24, 83.81, 77.56,  # Group1
  53.98, 11.05, 62.14, 90.94   # Group2
), nrow = 2, byrow = TRUE)

colnames(organ_failure_data) <- c("Brain", "Kidney", "Circulation", "Respiratory")
rownames(organ_failure_data) <- c( "Group1", "Group2")

# 打印数据
print(organ_failure_data)

# 进行卡方检验
chi_square_result <- chisq.test(organ_failure_data)

# 打印检验结果
print(chi_square_result)

# 加载必要的包
library(dplyr)

# 创建示例数据
organ_failure_data <- data.frame(
  Group = rep(c("Group1", "Group2"), each = 4),
  Organ = rep(c("Brain", "Kidney", "Circulation", "Respiratory"), times = 2),
  Value = c(48.86, 32.24, 83.81, 77.56,  # Group1
            53.98, 11.05, 62.14, 90.94)  # Group2
)

# 打印数据
print(organ_failure_data)

# 进行卡方检验并计算每种器官的 p 值
organs <- unique(organ_failure_data$Organ)
p_values <- numeric(length(organs))

for (i in 1:length(organs)) {
  organ_data <- subset(organ_failure_data, Organ == organs[i])
  contingency_table <- matrix(organ_data$Value, ncol = 2, byrow = TRUE)
  chi_square_result <- chisq.test(contingency_table)
  p_values[i] <- chi_square_result$p.value
}

# 创建结果数据框
organ_p_values <- data.frame(Organ = organs, p_value = p_values)

# 打印每种器官的 p 值
print(organ_p_values)

#十种重要变量


# 创建结果数据框
organ_p_values <- data.frame(Organ = organs, p_value = p_values)

# 打印每种器官的 p 值
print(organ_p_values)

table(data1$respiratory)
# 创建示例数据


#方差分析
data$norepinephrine_equivalent_dose
# 执行方差分析
result1 <- aov(bicarbonate ~ group, data = data)
result2 <- aov(norepinephrine_equivalent_dose ~ group, data = data)
result3 <- aov(creatinine ~ group, data = data)
result4 <- aov(totalco2 ~ group, data = data)
result5 <- aov(ph ~ group, data = data)
result6 <- aov(baseexcess ~ group, data = data)
result7 <- aov(aniongap ~ group, data = data)
result8 <- aov(respiratory_rate_total ~ group, data = data)
result9 <- aov(lactate ~ group, data = data)
result10 <- aov(minute_volume ~ group, data = data)


# 打印方差分析结果
print(summary(result1))
print(summary(result2))
print(summary(result3))
print(summary(result4))
print(summary(result5))
print(summary(result6))
print(summary(result7))
print(summary(result8))
print(summary(result9))
print(summary(result10))

#外部验证
# 提取W和H矩阵
W <- basis(x.lee$fit$"2")  # W矩阵
H <- coef(x.lee$fit$"2")   # H矩阵
write.csv(W, file ='C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\w_matrix.csv')
write.csv(H, file ='C:\\Users\\XJTU\\Desktop\\NMF聚类0924\\h_matrix.csv')

data<- read.csv("C:\\Users\\XJTU\\Desktop\\eicu验证分类.csv")


df1=data[data$Category==1,]
#summary(df1[sorted_factor_names])
table(df1$circulation)

df2=data[data$Category==2,]
#summary(df2[sorted_factor_names])
table(df2$circulation)


#秩和检验
# 执行秩和检验
result1 <- wilcox.test(df1$bicarbonate, df2$bicarbonate)
result2 <- wilcox.test(df1$norepinephrine_equivalent_dose, df2$norepinephrine_equivalent_dose)
result3 <- wilcox.test(df1$creatinine, df2$creatinine)
result4 <- wilcox.test(df1$totalco2, df2$totalco2)
result5 <- wilcox.test(df1$ph, df2$ph)
result6 <- wilcox.test(df1$baseexcess, df2$baseexcess)
result7 <- wilcox.test(df1$aniongap, df2$aniongap)
result8 <- wilcox.test(df1$respiratory_rate_total, df2$respiratory_rate_total)
result9 <- wilcox.test(df1$lactate, df2$lactate)
result10 <- wilcox.test(df1$minute_volume, df2$minute_volume)


# 打印检验结果
print(result1)
print(result2)
print(result3)
print(result4)
print(result5)
print(result6)
print(result7)
print(result8)
print(result9)
print(result10)


#卡方检验
#脑衰竭
group1 <- c(77, 94-77) 
group2 <- c(54, 64-54)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)
#肾脏衰竭
group1 <- c(35, 94-35) 
group2 <- c(10, 64-10)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)
#循环衰竭
group1 <- c(79, 94-79) 
group2 <- c(29, 64-29)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)
#呼吸衰竭
group1 <- c(87, 94-87) 
group2 <- c(63,64-63)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)

#器官衰竭数量
group1 <- c(429, 688-429) 
group2 <- c(470,568-470)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)



group1 <- c(224, 688-224) 
group2 <- c(91,568-91)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)

group1 <- c(35, 688-35) 
group2 <- c(7,568-7)
# 执行卡方检验
chi_square_test <- chisq.test(rbind(group1, group2),p = 0.05)
# 打印检验结果
print(chi_square_test)




