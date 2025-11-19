data<- read.csv("C:\\Users\\XJTU\\Desktop\\nmfdata2_last.csv")


data$day <- ifelse(data$day>=300,300,data$day)
data$event<-ifelse(data$day==300,0,1)
data$day=as.numeric(data$day)
data$num=factor(data$num)
data$group=factor(data$group)
data$Organ_failure=data$num
data$Lee_cluster=data$group
#write.csv(data, "C:\\Users\\XJTU\\Desktop\\data_output.csv")
# 加载必要的包
library(survival)

# 创建生存对象
surv_object <- Surv(time = data$day, event = data$event)

# 单因素Cox回归
cox_model1 <- coxph(surv_object ~ Organ_failure, data = data)
# 查看模型摘要
summary(cox_model1)

# 单因素Cox回归
data$Lee_cluster <- relevel(data$Lee_cluster, ref = "2")
cox_model2 <- coxph(surv_object ~ Lee_cluster, data = data)

# 查看模型摘要
summary(cox_model2)


# 计算AIC值
AIC_1 <- AIC(cox_model1)
AIC_2 <- AIC(cox_model2)

# 打印AIC值
cat("AIC for Organ_failure model: ", AIC_1, "\n")
cat("AIC for Lee_cluster model: ", AIC_2, "\n")
library(gtsummary)
tbl_regression(cox_model1, exponentiate = TRUE)
tbl_regression(cox_model2, exponentiate = TRUE)
png('C:\\Users\\XJTU\\Desktop\\图AUC1.png',width = 3250, height = 1500, res = 300)
#pdf("C:\\Users\\XJTU\\Desktop\\图AUC1.pdf", width = 13, height =6)  # 设置保存路径和大小
# 设置图形排版为 1 行 2 列
par(mar = c(3, 2, 2, 3), mfrow = c(1,2))
data$lp<-predict(cox_model1,newdata=data,type="lp")
library(timeROC)
time_roc<-timeROC(
  T=data$day,#指定观察的生存时间 
  delta=data$event,#生存结局
  #由Cox模型预测得到的线性预测子分数，作为预测变量。
  marker=data$lp,
  cause=1,#阳性结局指标值
  #采用“marginal”，这意味着在计算ROC曲线时使用KM方法来处理右删失数据。
  weighting="marginal",
  #定义在哪些具体时间点（如12个月和18个月）计算ROC曲线。
  times=c(30,90),
  ROC=TRUE,#保存sensitivities和specificties值
  iid=TRUE#保存置信区间，但是样本量大了后，耗时耗资源
)

days_30<-paste0("30days AUC (95%CI)=",
                       sprintf("%.3f",time_roc$AUC[1]),"(",
                       sprintf("%.3f",confint(time_roc,level=0.95)
                               $CI_AUC[1,1]/100),"-",
                       sprintf("%.3f",confint(time_roc,level=0.95)
                               $CI_AUC[1,2]/100),")")
days_90<-paste0("90days AUC (95%CI)=",
                        sprintf("%.3f",time_roc$AUC[2]),"(",
                        sprintf("%.3f",confint(time_roc,level=0.95)
                                $CI_AUC[2,1]/100),"-",
                        sprintf("%.3f",confint(time_roc,level=0.95)
                                $CI_AUC[2,2]/100),")")


plot(title="ROC Curve for Organ Failure Cox Regression",time_roc,col="red",time=30,lty=1,lwd=2,
     family="serif")#绘制ROC曲线
plot(time_roc,time=90,lty=1,lwd=2,add=TRUE,col="DodgerBlue",
     family="serif")#add=TRUE指在前一条基础上新增
legend("bottomright",c(days_30, days_90),
       col=c("red","DodgerBlue"),lty=1,lwd=2)
mtext("A", side = 3, line = 0.1, adj = 0, cex = 1.5, font = 2)  
# side = 3 表示顶部，line = 1 控制与顶部的距离，adj = 0 表示左对齐



data$lp<-predict(cox_model2,newdata=data,type="lp")
time_roc<-timeROC(
  T=data$day,#指定观察的生存时间 
  delta=data$event,#生存结局
  #由Cox模型预测得到的线性预测子分数，作为预测变量。
  marker=data$lp,
  cause=1,#阳性结局指标值
  #采用“marginal”，这意味着在计算ROC曲线时使用KM方法来处理右删失数据。
  weighting="marginal",
  #定义在哪些具体时间点（如12个月和18个月）计算ROC曲线。
  times=c(30,90),
  ROC=TRUE,#保存sensitivities和specificties值
  iid=TRUE#保存置信区间，但是样本量大了后，耗时耗资源
)

days_30<-paste0("30days AUC (95%CI)=",
                sprintf("%.3f",time_roc$AUC[1]),"(",
                sprintf("%.3f",confint(time_roc,level=0.95)
                        $CI_AUC[1,1]/100),"-",
                sprintf("%.3f",confint(time_roc,level=0.95)
                        $CI_AUC[1,2]/100),")")
days_90<-paste0("90days AUC (95%CI)=",
                sprintf("%.3f",time_roc$AUC[2]),"(",
                sprintf("%.3f",confint(time_roc,level=0.95)
                        $CI_AUC[2,1]/100),"-",
                sprintf("%.3f",confint(time_roc,level=0.95)
                        $CI_AUC[2,2]/100),")")


plot(title="ROC Curve for Organ Failure Cox Regression",time_roc,col="red",time=30,lty=1,lwd=2,
     family="serif")#绘制ROC曲线
plot(time_roc,time=90,lty=1,lwd=2,add=TRUE,col="DodgerBlue",
     family="serif")#add=TRUE指在前一条基础上新增
legend("bottomright",c(days_30, days_90),
       col=c("red","DodgerBlue"),lty=1,lwd=2)

mtext("B", side = 3, line = 0.1, adj = 0, cex = 1.5, font = 2) 

dev.off()




# 多因素Cox回归模型1：Organ_failure + 年龄 + 性别
cox_model1_multi <- coxph(surv_object ~ Organ_failure + Age + Gender+infection+alcohol+bleeding, data = data)
# 查看模型摘要
summary(cox_model1_multi)

# 多因素Cox回归模型2：Lee_cluster + 年龄 + 性别
data$Lee_cluster <- relevel(data$Lee_cluster, ref = "2")
cox_model2_multi <- coxph(surv_object ~ Lee_cluster+ Age + Gender+infection+alcohol+bleeding, data = data)

# 查看模型摘要
summary(cox_model2_multi)

# 计算AIC值
AIC_1_multi <- AIC(cox_model1_multi)
AIC_2_multi <- AIC(cox_model2_multi)

# 打印AIC值
cat("AIC for Organ_failure multi-factor model: ", AIC_1_multi, "\n")
cat("AIC for Lee_cluster multi-factor model: ", AIC_2_multi, "\n")

# 使用gtsummary展示结果
library(gtsummary)
tbl_regression(cox_model1_multi, exponentiate = TRUE)
tbl_regression(cox_model2_multi, exponentiate = TRUE)




library(pROC)

time_roc1<-timeROC(
  T=data$day,#指定观察的生存时间 
  delta=data$event,#生存结局
  #由Cox模型预测得到的线性预测子分数，作为预测变量。
  marker=data$lp1,
  cause=1,#阳性结局指标值
  #采用“marginal”，这意味着在计算ROC曲线时使用KM方法来处理右删失数据。
  weighting="marginal",
  #定义在哪些具体时间点（如12个月和18个月）计算ROC曲线。
  times=c(30,90),
  ROC=TRUE,#保存sensitivities和specificties值
  iid=TRUE#保存置信区间，但是样本量大了后，耗时耗资源
)
time_roc2<-timeROC(
  T=data$day,#指定观察的生存时间 
  delta=data$event,#生存结局
  #由Cox模型预测得到的线性预测子分数，作为预测变量。
  marker=data$lp2,
  cause=1,#阳性结局指标值
  #采用“marginal”，这意味着在计算ROC曲线时使用KM方法来处理右删失数据。
  weighting="marginal",
  #定义在哪些具体时间点（如12个月和18个月）计算ROC曲线。
  times=c(30,90),
  ROC=TRUE,#保存sensitivities和specificties值
  iid=TRUE#保存置信区间，但是样本量大了后，耗时耗资源
)

# 提取模型1的AUC和标准误差
auc1_30 <- time_roc1$AUC[1]
auc1_30_se <- time_roc1$inference$vect_sd_1[1]  # 提取30天AUC的标准误差

# 提取模型2的AUC和标准误差
auc2_30 <- time_roc2$AUC[1]
auc2_30_se <- time_roc2$inference$vect_sd_1[1]  # 提取30天AUC的标准误差

# 计算90天 Z 值和 p 值
z_30 <- (auc1_30 - auc2_30) / sqrt(auc1_30_se^2 + auc2_30_se^2)
p_value_30 <- 2 * pnorm(-abs(z_30))
p_value_30
