#### Script run on R 4.3.2.
#### Purpose: evaluate isolation of PAs with their SAs based on NPP.

rm(list=ls())
library(ggplot2)
library(ggpubr)
library(Hmisc)
library(trend)
library(tidyverse)
library(sf)
library(gamm4)
library(dplyr)


setwd("I:/Chapter1&2/2.Data_processing/8.Zonal_NPP_yearly/Zonal_NPP")

file_number<-seq(2010,2020,1)

ID_all<-read.table(paste0("NPP_all_local_2010.txt"),header=TRUE,sep=",")

ID_all<-ID_all$ID_row
ID_all<-as.data.frame(ID_all)
colnames(ID_all)<-"ID_row"

NPP_local<-ID_all
NPP_spillover<-ID_all

### local
NPP_local[,"NPP2010"]<-NA;  NPP_local[,"NPP2011"]<-NA;   NPP_local[,"NPP2012"]<-NA;
NPP_local[,"NPP2013"]<-NA;  NPP_local[,"NPP2014"]<-NA;   NPP_local[,"NPP2015"]<-NA;
NPP_local[,"NPP2016"]<-NA;  NPP_local[,"NPP2017"]<-NA;   NPP_local[,"NPP2018"]<-NA;
NPP_local[,"NPP2019"]<-NA;  NPP_local[,"NPP2020"]<-NA;

for(i in 1:11){
  NPP_add<-read.table(paste0("NPP_all_local_",file_number[i],".txt"),header=TRUE,sep=",")
  for(j in 1:nrow(NPP_local)){
    if(NPP_local$ID_row[j] %in% NPP_add$ID_row){
      line_n<-which(NPP_add$ID_row == NPP_local$ID_row[j])
      NPP_local[j,i+1]<-NPP_add$MEAN[line_n]
    }
  }
  print(paste0("YEAR ",file_number[i],"  local  F I N I S H E D"))
}




### spillover
NPP_spillover[,"NPP2010"]<-NA;  NPP_spillover[,"NPP2011"]<-NA;   NPP_spillover[,"NPP2012"]<-NA;
NPP_spillover[,"NPP2013"]<-NA;  NPP_spillover[,"NPP2014"]<-NA;   NPP_spillover[,"NPP2015"]<-NA;
NPP_spillover[,"NPP2016"]<-NA;  NPP_spillover[,"NPP2017"]<-NA;   NPP_spillover[,"NPP2018"]<-NA;
NPP_spillover[,"NPP2019"]<-NA;  NPP_spillover[,"NPP2020"]<-NA;

for(i in 1:11){
  NPP_add<-read.table(paste0("NPP_all_spillover_",file_number[i],".txt"),header=TRUE,sep=",")
  for(j in 1:nrow(NPP_spillover)){
    if(NPP_spillover$ID_row[j] %in% NPP_add$ID_row){
      line_n<-which(NPP_add$ID_row == NPP_spillover$ID_row[j])
      NPP_spillover[j,i+1]<-NPP_add$MEAN[line_n]
    }
  }
  print(paste0("YEAR ",file_number[i],"  spillover  F I N I S H E D"))
}

saveRDS(NPP_local,"I:/Chapter1&2/2.Data_processing/2.Isolation/NPP_all_local.rds")
saveRDS(NPP_spillover,"I:/Chapter1&2/2.Data_processing/2.Isolation/NPP_all_spillover.rds")

print("F I N I S H E D")




########################
###### isolation #######
########################

setwd("I:/Chapter1&2/2.Data_processing/2.Isolation")


#####  read local and spillover matrix


NPP_local<-readRDS("NPP_all_local.rds")
NPP_spill<-readRDS("NPP_all_spillover.rds")

  
NPP_local[,"group"]<-"local"
NPP_spill[,"group"]<-"spill"
ID_row<-NPP_local$ID_row
  
result<-as.data.frame(ID_row)
result[,"R"]<-NA
result[,"distance"]<-NA      #  mean(u1-u2)  PA-SA each year
result[,"distance_abs"]<-NA      # mean(abs(u1-u2))
result[,"variation_PA"]<-NA      # 2020-2010
result[,"variation_SA"]<-NA
result[,"category"]<-NA
result[,"difference_2010"]<-NA   # PA-SA  2010
result[,"difference_2020"]<-NA   # PA-SA  2020
result[,"DID"]<-NA    #  (PA2020-PA2010)-(SA2020-SA2010)
result[,"slope"]<-NA   ##  slope(PA-SA)
result[,"slope_p"]<-NA
result[,"abs_slope"]<-NA
  
for(i in 1:nrow(NPP_local)){
  NPP_group<-rbind(NPP_local[i,],NPP_spill[i,])
  NPP_group<-NPP_group[,-13]
  NPP_group<-NPP_group[,-1]
  u1<-NPP_group[1,]     ### PA
  u2<-NPP_group[2,]     ### SA
  u1<-as.numeric(u1)
  u2<-as.numeric(u2)
  
  if(!is.na(mean(u1))){
    if(!is.na(mean(u2))){
        
      #### correlation r
      result$R[i]<-cor(u1,u2)
      time<-seq(2010,2020,1)
      variation_list<-u1-u2
      # model<-lm(variation_list~time)
      # result$slope[i]<-summary(model)$coefficients[2]
      # result$abs_slope[i]<-abs(summary(model)$coefficients[2])
      # result$slope_p[i]<-summary(model)$coefficients[2,4]
        
      MK_estimate<-sens.slope(variation_list,conf.level=0.95)
      result$slope[i]<-MK_estimate$estimates
      result$abs_slope[i]<-abs(result$slope[i])
      result$slope_p[i]<-MK_estimate$p.value
        
      # result$slope_PA[i]<-summary(model1)$coefficients[2]
      # result$p_PA[i]<-summary(model1)$coefficients[8]
      
      # model2<-lm(u2~time)
      # result$slope_SA[i]<-summary(model2)$coefficients[2]
      # result$p_SA[i]<-summary(model2)$coefficients[8]
        
        
      #### catergory:
      #### 1: PA+,SA+
      #### 2: PA+,SA-
      #### 3: PA-,SA-
      #### 4. PA-,SA+
      
      result$variation_PA[i]<-(NPP_group$NPP2020[1]-NPP_group$NPP2010[1])/10
      result$variation_SA[i]<-(NPP_group$NPP2020[2]-NPP_group$NPP2010[2])/10
      
      if(result$variation_PA[i]>0){
        if(result$variation_SA[i]>0){
          result$category[i]<-1
        }else{
          result$category[i]<-3
        }
        
      }else{
        if(result$variation_SA[i]>0){
          result$category[i]<-2
        }else{
          result$category[i]<-4
        }
      }
        
      result$distance[i]<-mean(u1-u2)
      result$distance_abs[i]<-mean(abs(u1-u2))
      result$difference_2010[i]<-NPP_group$NPP2010[1]-NPP_group$NPP2010[2]  ## PA-SA
      result$difference_2020[i]<-NPP_group$NPP2020[1]-NPP_group$NPP2020[2]  ## PA-SA
        
      result$DID[i]<-(NPP_group$NPP2020[1]-NPP_group$NPP2010[1])-(NPP_group$NPP2020[2]-NPP_group$NPP2010[2])
      
    }
  }
    
}
  
  

############### add region
ID_list<-st_read("I:/Chapter1&2/3.Map/Shapfiles/PA_all.shp")
ID_list<-ID_list %>% select(any_of(c("ID_row","region","area")))
isolation_all<-result
isolation_all<-merge(isolation_all,ID_list, by=c("ID_row"))
isolation_all<-isolation_all[,-16]
isolation_all<-na.omit(isolation_all)
isolation_all$region[isolation_all$region=="SA"]<-"AR"
isolation_all$region[isolation_all$region=="AF"]<-"ET"
isolation_all$region[isolation_all$region=="EU"]<-"FR"

isolation_all$slope=1000*isolation_all$slope
isolation_all$abs_slope<-1000*isolation_all$abs_slope
saveRDS(isolation_all,"I:/Chapter1&2/2.Data_processing/2.Isolation/Isolation_all.rds")

isolation_all_sig<-subset(isolation_all,isolation_all$slope_p<0.05)

saveRDS(isolation_all_sig,"I:/Chapter1&2/2.Data_processing/2.Isolation/Isolation_all_sig.rds")


write.csv(isolation_all_sig,"I:/Chapter1&2/2.Data_processing/2.Isolation/Isolation_all_sig.csv",row.names=FALSE)



result_all<-isolation_all_sig


###### pointrange
mean<-aggregate(result_all$slope, by=list(result_all$region), FUN=mean)
sd<-aggregate(result_all$slope, by=list(result_all$region), FUN=sd)
len<-aggregate(result_all$slope, by=list(result_all$region), FUN=length)

df_res <- data.frame(mean, sd=sd$x, len=len$x)
colnames(df_res)<-c("region","Mean","Sd","Count")


str(df_res)
df_res$Se <- df_res$Sd/sqrt(df_res$Count) ### 计算标准差


df_res$region<-factor(df_res$region,levels=c("AR","AU","ET","FR","TH","US"))

df_res$Mean<-df_res$Mean
df_res$Sd<-df_res$Sd
df_res$Se<-df_res$Se

df_res[,"positive"]<-NA
df_res$positive[df_res$Mean>=0]<-1
df_res$positive[df_res$Mean<0]<-0

df_res$positive<-factor(df_res$positive,levels=c(0,1))
y_max<-round(max(df_res$Mean+df_res$Sd))+1
y_min<-round(min(df_res$Mean-df_res$Sd))

PR<-ggplot(df_res, aes(x=region, y=Mean,color=positive,fill=positive))+
  geom_rect(aes(ymin=y_min, ymax=0,xmin=0.5,xmax=6.5), fill='#ECF0F4', color=NA, alpha=0.2) +
  geom_rect(aes(ymin=0, ymax=y_max,xmin=0.5,xmax=6.5), fill='#FEEFE2', color=NA, alpha=0.2)+
  geom_hline(yintercept=0, linetype='dashed', col = 'black',size=1)+
  geom_pointrange(aes(ymin=Mean-Sd, ymax=Mean+Sd),linewidth=2,shape=21,size=2,fatten=2)+
  scale_color_manual(values = c("#0369B5","#EB6D0F"))+
  scale_fill_manual(values = c("#0369B5","#EB6D0F"))+
  xlab("")+
  ylab(expression(paste("Isolation degree (g C ", m^{-2}, " ", yr^{-2}, ")")))+
  theme_classic()+
  theme( legend.position =" none ")+
  theme( axis.title.x = element_blank())+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))

ggsave(paste0("PR_isolation_slope_regions_蓝.jpg"),PR,width=5.5,height=4,dpi=300,path="I:/Chapter1&2/4.Figures/Isolation")




###### pointrange
mean<-aggregate(result_all$abs_slope, by=list(result_all$region), FUN=mean)
sd<-aggregate(result_all$abs_slope, by=list(result_all$region), FUN=sd)
len<-aggregate(result_all$abs_slope, by=list(result_all$region), FUN=length)

df_res <- data.frame(mean, sd=sd$x, len=len$x)
colnames(df_res)<-c("region","Mean","Sd","Count")


str(df_res)
df_res$Se <- df_res$Sd/sqrt(df_res$Count) ### 计算标准差


df_res$region<-factor(df_res$region,levels=c("AR","AU","ET","FR","TH","US"))

df_res$Mean<-df_res$Mean
df_res$Sd<-df_res$Sd
df_res$Se<-df_res$Se


y_max<-max(df_res$Mean+df_res$Sd)
y_min<-min(df_res$Mean-df_res$Sd)

PR<-ggplot(df_res, aes(x=region, y=Mean,color="black",fill="black"))+
  geom_pointrange(aes(ymin=Mean-Sd, ymax=Mean+Sd),linewidth=2,shape=21,size=2,fatten=2)+
  ylab(expression(paste("Isolation degree (g C ", m^{-2}, " ", yr^{-2}, ")")))+
  scale_color_manual(values = c("black"))+
  scale_fill_manual(values = c("black"))+
  theme_classic()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))

ggsave(paste0("PR_isolation_absslope_regions_蓝.jpg"),PR,width=4,height=4,dpi=300,path="I:/Chapter1&2/4.Figures/Isolation")

# 
# #############   拟合分箱   ############
# ####### 用isolation
# df_plot <- isolation_all %>%
#   filter(slope_p < 0.05, area > 0) %>%
#   mutate(log_area = log(area)) %>%
#   mutate(bin = ntile(log_area, 20)) %>%
#   group_by(bin) %>%
#   summarise(
#     log_area_median = median(log_area, na.rm = TRUE),
#     slope_mean = mean(slope, na.rm = TRUE)
#   )
# 
# p <- ggplot(df_plot, aes(x = log_area_median, y = slope_mean)) +
#   geom_smooth(method = "gam", se = TRUE, linewidth=1.5, color = "black", fill = "#D6D6D6") +
#   geom_point(color = "#EAA360", size =4.5) +
#   labs(
#     x = "ln(Area)",
#     y = expression("Mean(Isolation degree)(gC/" * m^2 * "/yr)")
#   ) +
#   theme_minimal(base_size = 14) +
#   theme(
#     panel.grid = element_blank(),          # 去掉背景网格
#     panel.border = element_blank(),        # 去掉外框
#     axis.line = element_line(color = "black", size = 0.6),  # 黑色坐标轴
#     axis.ticks = element_line(color = "black", size = 0.6),
#     axis.text = element_text(color = "black")
#   )+
#   theme(axis.text = element_text(size=25,color="black"))+
#   theme(axis.title = element_text(size=25))+
#   theme(text=element_text(family="Arial"))
# 
# ggsave(
#   filename = "Bin_isolation-area.jpg",
#   plot = p,
#   width = 6, height = 6, dpi = 300,
#   path = "I:/Chapter1&2/4.Figures/Isolation"
# )
# 
# ##  用|isolation|
# # 数据处理
# df_plot <- isolation_all %>%
#   filter(slope_p < 0.05, area > 0) %>%
#   mutate(log_area = log(area)) %>%
#   mutate(bin = ntile(log_area, 20)) %>%
#   group_by(bin) %>%
#   summarise(
#     log_area_median = median(log_area, na.rm = TRUE),
#     slope_abs_mean = mean(abs(slope), na.rm = TRUE)
#   )
# 
# # 拟合线性模型
# model <- lm(slope_abs_mean ~ log_area_median, data = df_plot)
# 
# # 提取模型系数、p值、R²
# coef <- coef(summary(model))
# intercept <- coef[1, 1]
# slope <- coef[2, 1]
# p_value <- coef[2, 4]
# r2 <- summary(model)$r.squared
# 
# # 格式化输出
# eq_label <- sprintf("y = %.2f %s %.2fx, p %s %.3f, R² = %.2f",
#                     intercept,
#                     ifelse(slope >= 0, "+", "-"),
#                     abs(slope),
#                     ifelse(p_value < 0.001, "<", "="),
#                     ifelse(p_value < 0.001, 0.001, p_value),
#                     r2)
# 
# # 绘图
# p <- ggplot(df_plot, aes(x = log_area_median, y = slope_abs_mean)) +
#   geom_smooth(method = "lm", se = TRUE, color = "black", fill = "darkgrey",linewidth=1.5) +
#   geom_point(color = "#EAA360", size = 4.5) +
#   annotate("text", 
#            x = 7,  # 右上角偏移
#            y = min(df_plot$slope_abs_mean)+0.4,
#            label = eq_label,
#            hjust = 1, vjust = 1,
#            size = 7, color = "black") +
#   labs(
#     x = "ln(Area)",
#     y = expression("Mean|Isolation degree|(gC/" * m^2 * "/yr)")
#   ) +
#   theme_minimal(base_size = 20) +
#   theme(
#     panel.grid = element_blank(),
#     panel.border = element_blank(),
#     axis.line = element_line(color = "black", size = 0.6),
#     axis.ticks = element_line(color = "black", size = 0.6),
#     axis.text = element_text(color = "black")
#   )+
#   theme(axis.text = element_text(size=25,color="black"))+
#   theme(axis.title = element_text(size=25))+
#   theme(text=element_text(family="Arial"))
# 
# # 保存图
# ggsave(
#   filename = "Bin_abs_isolation-area.jpg",
#   plot = p,
#   width = 6, height = 6, dpi = 300,
#   path = "I:/Chapter1&2/4.Figures/Isolation"
# )


############# 不分箱：|isolation| ~ log(area) ############

# 数据处理
df_plot <- isolation_all %>%
  filter(slope_p < 0.05, area > 0, !is.na(slope), !is.na(area)) %>%
  mutate(
    log_area = log(area),
    slope_abs = abs(slope)
  )

# 线性模型：使用原始数据，不分箱
model <- lm(slope_abs ~ log_area, data = df_plot)

# 提取模型系数、p 值、R²
coef_model <- coef(summary(model))
intercept <- coef_model[1, 1]
slope_lm <- coef_model[2, 1]
p_value <- coef_model[2, 4]
r2 <- summary(model)$r.squared

# 格式化公式标签
eq_label <- sprintf(
  "y = %.2f %s %.2fx, p %s %.3f",
  intercept,
  ifelse(slope_lm >= 0, "+", "-"),
  abs(slope_lm),
  ifelse(p_value < 0.001, "<", "="),
  ifelse(p_value < 0.001, 0.001, p_value),
  r2
)

# 绘图
p <- ggplot(df_plot, aes(x = log_area, y = slope_abs)) +
  
  # heatmap形式显示点密度
  geom_bin2d(
    bins = 80,
    alpha = 0.95
  ) +
  
  # 线性拟合线，基于原始数据
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "black",
    fill = "#D6D6D6",
    linewidth = 1.5
  ) +
  
  # 让低密度边缘点更明显
  scale_fill_gradientn(
    colors = c("#F9E3D3", "#F2B985", "#D98445", "#A94712"),
    trans = "sqrt",
    name = "Density",
    breaks = c(1, 2, 3, 5),
    guide = guide_colorbar(
      barheight = unit(3, "cm"),
      barwidth = unit(0.6, "cm")
    )
  ) +
  
  annotate(
    "text",
    x = max(df_plot$log_area, na.rm = TRUE),
    y = max(df_plot$slope_abs, na.rm = TRUE),
    label = eq_label,
    hjust = 1.3,
    vjust = 1,
    size = 6,
    color = "black"
  ) +
  
  labs(
    x = "ln(Area)",
    y = expression("|Isolation degree| (gC/" * m^2 * "/yr)")
  ) +
  
  theme_minimal(base_size = 17) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    axis.text = element_text(size = 17, color = "black"),
    axis.title = element_text(size = 17),
    text = element_text(family = "Arial"),
    legend.title = element_text(size = 17),
    legend.text = element_text(size = 17)
  )

p
# 保存图
ggsave(
  filename = "Raw_abs_isolation-area_heatmap_lm.jpg",
  plot = p,
  width = 7,
  height = 4.5,
  dpi = 300,
  path = "I:/Chapter1&2/4.Figures/Isolation"
)
