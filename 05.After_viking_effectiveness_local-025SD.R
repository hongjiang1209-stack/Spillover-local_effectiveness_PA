rm(list=ls())

library(sp)
library(sf)
library(ggplot2)
library(dplyr)


setwd(paste0("I:/Chapter1&2/2.Data_processing/5.Matching&effectiveness_local/result_25SD_01_50km_noXY/results_50km_SD"))

eff<-readRDS("Effectiveness_1.rds")
  # if(ncol(eff)==8){
  #   eff[,"Eff_NPP_n"]<-NA
  # }
for(j in 2:10768){
  if(file.exists(paste0("Effectiveness_",j,".rds"))){
      eff_add<-readRDS(paste0("Effectiveness_",j,".rds"))
      # if(ncol(eff_add)==8){
      #   eff_add[,"Eff_NPP_n"]<-NA
      # }
      if(!is.na(eff_add$Eff_NPP)){
        eff<-rbind(eff,eff_add)
      }
    }
    
  print(paste0(j," finished"))
}


PA_all<-st_read(paste0("J:/Chapter3-local/Data_processing/1.Matching&effectiveness/PA_all.shp"))

eff<-merge(eff,PA_all,by=c("WDPA_PID"))
eff<-eff[,-57]
eff$Eff_NPP<-1000*eff$Eff_NPP

saveRDS(eff,paste0("I:/Chapter1&2/2.Data_processing/5.Matching&effectiveness_local/result_25SD_01_50km_noXY/Eff_local_50km_SD25.rds"))

write.csv(eff,"I:/Chapter1&2/2.Data_processing/5.Matching&effectiveness_local/result_25SD_01_50km_noXY/Eff_local_50km_SD25.csv",row.names=FALSE)


#############################################################################
########################## plot point range #################################
#############################################################################

data<-eff
data_all<-data
data_all$region<-data_all$region.x
data$region<-data$region.x

####################  plot pointrange NPP  ################
# data<-subset(data_all,!is.na(data_all$Eff_NPP))
mean<-aggregate(data$Eff_NPP, by=list(data$region), FUN=mean)
sd<-aggregate(data$Eff_NPP, by=list(data$region), FUN=sd)

colnames(mean)<-c("region","mean")
colnames(sd)<-c("region","sd")
eff_NPP<-inner_join(mean,sd, by = "region")

# eff_NPP$region<-factor(eff_NPP$region, levels=c("SA","AU","AF","EU","TH","US"))

NPP_max<-1.2*max(eff_NPP$mean+eff_NPP$sd)
NPP_min<-1.2*min(eff_NPP$mean-eff_NPP$sd)

eff_NPP[,"positive"]<-NA
eff_NPP$positive[eff_NPP$mean>=0]<-1
eff_NPP$positive[eff_NPP$mean<0]<-0

eff_NPP$positive<-factor(eff_NPP$positive,levels=c(0,1))  ## 0:eff<0  ;   1:eff>=0
eff_NPP$region<-factor(eff_NPP$region, levels=c("US","TH","EU","AF","AU","SA"))

# p_NPP<-ggplot(eff_NPP, aes(x=region, y=mean,color=positive,fill=positive))+
#   geom_rect(aes(ymin=NPP_min, ymax=0,xmin=0,xmax=6.5), fill='#EEE5F1', color=NA, alpha=0.2) +
#   geom_rect(aes(ymin=0, ymax=NPP_max,xmin=0,xmax=6.5), fill='#D8ECD9', color=NA, alpha=0.2)+
#   geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=0.5)+
#   geom_pointrange(aes(ymin=mean-sd, ymax=mean+sd),linewidth=2,shape=21,size=2,fatten=3)+
#   scale_color_manual(values = c("#3D7F42"))+   #"#772584",
#   scale_fill_manual(values = c("#3D7F42"))+
#   ggtitle("Effectiveness_NPP")+
#   labs(y="Effectiveness_NPP")+
#   theme_classic()+
#   theme( legend.position =" none ")+
#   theme(axis.text = element_text(size=20,color="black"))+
#   theme(axis.title = element_text(size=20))+
#   theme(text=element_text(family="Arial"))
# 
# ggsave("Point_range_eff_NPP_H.jpg",p_NPP,width=7,height=6.5,dpi=300,path="G:/Chapter2-spillover/Figures/Pointrange_Effectiveness")


p_NPP<-ggplot(eff_NPP, aes(x=region, y=mean,color=positive,fill=positive))+
  geom_rect(aes(ymin=NPP_min, ymax=0,xmin=0.5,xmax=6.5), fill='#EEE5F1', color=NA, alpha=0.2) +
  geom_rect(aes(ymin=0, ymax=NPP_max,xmin=0.5,xmax=6.5), fill='#D8ECD9', color=NA, alpha=0.2)+
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=0.5)+
  geom_pointrange(aes(ymin=mean-sd, ymax=mean+sd),linewidth=2,shape=21,size=2,fatten=3)+
  scale_color_manual(values = c("#3D7F42"))+   #"#772584",
  scale_fill_manual(values = c("#3D7F42"))+
  coord_flip()+
  labs(y="Effectiveness_NPP")+xlab(NULL)+ 
  theme_classic()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))


ggsave("Point_range_eff_NPP.jpg",p_NPP,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")


####################  plot pointrange THPI  ################3
data<-subset(data_all,!is.na(data_all$Eff_THPI))
mean<-aggregate(data$Eff_THPI, by=list(data$region), FUN=mean)
sd<-aggregate(data$Eff_THPI, by=list(data$region), FUN=sd)

colnames(mean)<-c("region","mean")
colnames(sd)<-c("region","sd")
eff_THPI<-inner_join(mean,sd, by = "region")

THPI_max<-1.2*max(eff_THPI$mean+eff_THPI$sd)
THPI_min<-1.2*min(eff_THPI$mean-eff_THPI$sd)

eff_THPI[,"positive"]<-NA
eff_THPI$positive[eff_THPI$mean>=0]<-1
eff_THPI$positive[eff_THPI$mean<0]<-0

eff_THPI$positive<-factor(eff_THPI$positive,levels=c(0,1))  ## 0:eff<0  ;   1:eff>=0
eff_THPI$region<-factor(eff_THPI$region, levels=c("US","TH","EU","AF","AU","SA"))

p_THPI<-ggplot(eff_THPI, aes(x=region, y=mean,color=positive,fill=positive))+
  geom_rect(aes(ymin=THPI_min, ymax=0,xmin=0.5,xmax=6.5), fill='#E7F0F9', color=NA, alpha=0.2) +
  geom_rect(aes(ymin=0, ymax=THPI_max,xmin=0.5,xmax=6.5), fill='#F9EDEE', color=NA, alpha=0.2)+
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=0.5)+
  geom_pointrange(aes(ymin=mean-sd, ymax=mean+sd),linewidth=2,shape=21,size=2,fatten=3)+
  scale_color_manual(values = c("#7DAFDD","#D77F87"))+
  scale_fill_manual(values = c("#7DAFDD","#D77F87"))+
  coord_flip()+
  labs(y="Effectiveness_THPI")+xlab(NULL)+ 
  theme_classic()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))

ggsave("Point_range_eff_THPI.jpg",p_THPI,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")



####################  plot pointrange POP  ################
data<-subset(data_all,!is.na(data_all$Eff_POP))
mean<-aggregate(data$Eff_POP, by=list(data$region), FUN=mean)
sd<-aggregate(data$Eff_POP, by=list(data$region), FUN=sd)

colnames(mean)<-c("region","mean")
colnames(sd)<-c("region","sd")
eff_POP<-inner_join(mean,sd, by = "region")

POP_max<-1.2*max(eff_POP$mean+eff_POP$sd)
POP_min<-1.2*min(eff_POP$mean-eff_POP$sd)

eff_POP[,"positive"]<-NA
eff_POP$positive[eff_POP$mean>=0]<-1
eff_POP$positive[eff_POP$mean<0]<-0

eff_POP$positive<-factor(eff_POP$positive,levels=c(0,1))  ## 0:eff<0  ;   1:eff>=0
eff_POP$region<-factor(eff_POP$region, levels=c("US","TH","EU","AF","AU","SA"))

p_POP<-ggplot(eff_POP, aes(x=region, y=mean,color=positive,fill=positive))+
  geom_rect(aes(ymin=POP_min, ymax=0,xmin=0.5,xmax=6.5), fill='#FCF5E4', color=NA, alpha=0.2) +
  geom_rect(aes(ymin=0, ymax=POP_max,xmin=0.5,xmax=6.5), fill='#F4F7E5', color=NA, alpha=0.2)+
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=0.5)+
  geom_pointrange(aes(ymin=mean-sd, ymax=mean+sd),linewidth=2,shape=21,size=2,fatten=3)+
  scale_color_manual(values = c("#D29E1C","#A4BC3E"))+
  scale_fill_manual(values = c("#D29E1C","#A4BC3E"))+
  coord_flip()+
  labs(y="Effectiveness_POP")+xlab(NULL)+ 
  theme_classic()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))

ggsave("Point_range_eff_POP.jpg",p_POP,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")


####################  plot pointrange NTL ################
data<-subset(data_all,!is.na(data_all$Eff_NTL))
mean<-aggregate(data$Eff_NTL, by=list(data$region), FUN=mean)
sd<-aggregate(data$Eff_NTL, by=list(data$region), FUN=sd)

colnames(mean)<-c("region","mean")
colnames(sd)<-c("region","sd")
eff_NTL<-inner_join(mean,sd, by = "region")

NTL_max<-1.2*max(eff_NTL$mean+eff_NTL$sd)
NTL_min<-1.2*min(eff_NTL$mean-eff_NTL$sd)

eff_NTL[,"positive"]<-NA
eff_NTL$positive[eff_NTL$mean>=0]<-1
eff_NTL$positive[eff_NTL$mean<0]<-0

eff_NTL$positive<-factor(eff_NTL$positive,levels=c(0,1))  ## 0:eff<0  ;   1:eff>=0
eff_NTL$region<-factor(eff_NTL$region, levels=c("US","TH","EU","AF","AU","SA"))

p_NTL<-ggplot(eff_NTL, aes(x=region, y=mean,color=positive,fill=positive))+
  geom_rect(aes(ymin=NTL_min, ymax=0,xmin=0.5,xmax=6.5), fill='#FCF5E4', color=NA, alpha=0.2) +
  geom_rect(aes(ymin=0, ymax=NTL_max,xmin=0.5,xmax=6.5), fill='#F4F7E5', color=NA, alpha=0.2)+
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=0.5)+
  geom_pointrange(aes(ymin=mean-sd, ymax=mean+sd),linewidth=2,shape=21,size=2,fatten=3)+
  scale_color_manual(values = c("#D29E1C","#A4BC3E"))+
  scale_fill_manual(values = c("#D29E1C","#A4BC3E"))+
  coord_flip()+
  labs(y="Effectiveness_NTL")+xlab(NULL)+ 
  theme_classic()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))

ggsave("Point_range_eff_NTL.jpg",p_NTL,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")


####################  plot pointrange CROP ################
data<-subset(data_all,!is.na(data_all$Eff_crop))
mean<-aggregate(data$Eff_crop, by=list(data$region), FUN=mean)
sd<-aggregate(data$Eff_crop, by=list(data$region), FUN=sd)

colnames(mean)<-c("region","mean")
colnames(sd)<-c("region","sd")
eff_crop<-inner_join(mean,sd, by = "region")

CROP_max<-1.2*max(eff_crop$mean+eff_crop$sd)
CROP_min<-1.2*min(eff_crop$mean-eff_crop$sd)

eff_crop[,"positive"]<-NA
eff_crop$positive[eff_crop$mean>=0]<-1
eff_crop$positive[eff_crop$mean<0]<-0

eff_crop$positive<-factor(eff_crop$positive,levels=c(0,1))  ## 0:eff<0  ;   1:eff>=0
eff_crop$region<-factor(eff_crop$region, levels=c("US","TH","EU","AF","AU","SA"))

p_CROP<-ggplot(eff_crop, aes(x=region, y=mean,color=positive,fill=positive))+
  geom_rect(aes(ymin=CROP_min, ymax=0,xmin=0.5,xmax=6.5), fill='#FCF5E4', color=NA, alpha=0.2) +
  geom_rect(aes(ymin=0, ymax=CROP_max,xmin=0.5,xmax=6.5), fill='#F4F7E5', color=NA, alpha=0.2)+
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=0.5)+
  geom_pointrange(aes(ymin=mean-sd, ymax=mean+sd),linewidth=2,shape=21,size=2,fatten=3)+
  scale_color_manual(values = c("#D29E1C","#A4BC3E"))+
  scale_fill_manual(values = c("#D29E1C","#A4BC3E"))+
  coord_flip()+
  labs(y="Effectiveness_CROP")+xlab(NULL)+ 
  theme_classic()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))

ggsave("Point_range_eff_CROP.jpg",p_CROP,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")









#################### boxplot

data<-eff

data$region.x<-factor(data$region.x,ordered=TRUE,levels=c("TH","US","EU","AF","AU","SA")) #修改因子水平 




eff_US<-subset(eff,eff$region.x=="US")
eff_AU<-subset(eff,eff$region.x=="AU")
eff_EU<-subset(eff,eff$region.x=="EU")
eff_TH<-subset(eff,eff$region.x=="TH")
eff_SA<-subset(eff,eff$region.x=="SA")
eff_AF<-subset(eff,eff$region.x=="AF")

data[,"positive"]<-NA

if(median(eff_US$Eff_NPP)>=0){
  data$positive[data$region.x=="US"]<-"Y"
}else{
  data$positive[data$region.x=="US"]<-"N"
}

if(median(eff_AU$Eff_NPP)>=0){
  data$positive[data$region.x=="AU"]<-"Y"
}else{
  data$positive[data$region.x=="AU"]<-"N"
}

if(median(eff_EU$Eff_NPP)>=0){
  data$positive[data$region.x=="EU"]<-"Y"
}else{
  data$positive[data$region.x=="EU"]<-"N"
}

if(median(eff_SA$Eff_NPP)>=0){
  data$positive[data$region.x=="SA"]<-"Y"
}else{
  data$positive[data$region.x=="SA"]<-"N"
}

if(median(eff_TH$Eff_NPP)>=0){
  data$positive[data$region.x=="TH"]<-"Y"
}else{
  data$positive[data$region.x=="TH"]<-"N"
}

if(median(eff_AF$Eff_NPP)>=0){
  data$positive[data$region.x=="AF"]<-"Y"
}else{
  data$positive[data$region.x=="AF"]<-"N"
}




p<-ggplot(data,aes(x=region.x,y=Eff_NPP,fill=positive,color=positive))+ #”fill=“设置填充颜色
  # stat_boxplot(geom = "errorbar",width=0.3,aes(color="black"))+ #由于自带的箱形图没有胡须末端没有短横线，使用误差条的方式补上
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=1)+
  geom_boxplot(width=0.3,size=0.7,outliers=FALSE)+ #size设置箱线图的边框线和胡须的线宽度，fill设置填充颜色，outlier.fill和outlier.color设置异常点的属性
  stat_summary(fun= median, geom = "point", shape="|",size=6,aes(ymax = ..y.., ymin = ..y..),
               width = 1, linetype = "solid", fill="white",color="white")+
  scale_fill_manual(values = c("#3D7F42"))+  #设置填充的颜色
  scale_color_manual(values=c("#3D7F42"))+ #设置散点图的圆圈的颜色为黑色
  theme_bw()+ #背景变为白色
  theme_classic()+
  coord_flip()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))+
  ylab("Effectiveness_NPP")+xlab(NULL)+ #设置x轴和y轴的标题
  theme(text=element_text(family="Arial"))

ggsave("Boxplot_eff_NPP.jpg",p,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")



################################# ##     THPI
data[,"positive"]<-NA

if(median(eff_US$Eff_THPI)>=0){
  data$positive[data$region.x=="US"]<-"Y"
}else{
  data$positive[data$region.x=="US"]<-"N"
}

if(median(eff_AU$Eff_THPI)>=0){
  data$positive[data$region.x=="AU"]<-"Y"
}else{
  data$positive[data$region.x=="AU"]<-"N"
}

if(median(eff_EU$Eff_THPI)>=0){
  data$positive[data$region.x=="EU"]<-"Y"
}else{
  data$positive[data$region.x=="EU"]<-"N"
}

if(median(eff_SA$Eff_THPI)>=0){
  data$positive[data$region.x=="SA"]<-"Y"
}else{
  data$positive[data$region.x=="SA"]<-"N"
}

if(median(eff_TH$Eff_THPI)>=0){
  data$positive[data$region.x=="TH"]<-"Y"
}else{
  data$positive[data$region.x=="TH"]<-"N"
}

if(median(eff_AF$Eff_THPI)>=0){
  data$positive[data$region.x=="AF"]<-"Y"
}else{
  data$positive[data$region.x=="AF"]<-"N"
}




p<-ggplot(data,aes(x=region.x,y=Eff_THPI,fill=positive,color=positive))+ #”fill=“设置填充颜色
  # stat_boxplot(geom = "errorbar",width=0.3,aes(color="black"))+ #由于自带的箱形图没有胡须末端没有短横线，使用误差条的方式补上
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=1)+
  geom_boxplot(width=0.3,size=0.7,outliers=FALSE)+ #size设置箱线图的边框线和胡须的线宽度，fill设置填充颜色，outlier.fill和outlier.color设置异常点的属性
  stat_summary(fun= median, geom = "point", shape="|",size=6,aes(ymax = ..y.., ymin = ..y..),
               width = 1, linetype = "solid", fill="white",color="white")+
  scale_fill_manual(values = c("#7DAFDD","#D77F87"))+  #设置填充的颜色
  scale_color_manual(values=c("#7DAFDD","#D77F87"))+ #设置散点图的圆圈的颜色为黑色
  theme_bw()+ #背景变为白色
  theme_classic()+
  coord_flip()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))+
  ylab("Effectiveness_THPI")+xlab(NULL)+ #设置x轴和y轴的标题
  theme(text=element_text(family="Arial"))

ggsave("Boxplot_eff_THPI.jpg",p,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")


################################# ##     POP
data[,"positive"]<-NA

if(median(eff_US$Eff_POP)>=0){
  data$positive[data$region.x=="US"]<-"Y"
}else{
  data$positive[data$region.x=="US"]<-"N"
}

if(median(eff_AU$Eff_POP)>=0){
  data$positive[data$region.x=="AU"]<-"Y"
}else{
  data$positive[data$region.x=="AU"]<-"N"
}

if(median(eff_EU$Eff_POP)>=0){
  data$positive[data$region.x=="EU"]<-"Y"
}else{
  data$positive[data$region.x=="EU"]<-"N"
}

if(median(eff_SA$Eff_POP)>=0){
  data$positive[data$region.x=="SA"]<-"Y"
}else{
  data$positive[data$region.x=="SA"]<-"N"
}

if(median(eff_TH$Eff_POP)>=0){
  data$positive[data$region.x=="TH"]<-"Y"
}else{
  data$positive[data$region.x=="TH"]<-"N"
}

if(median(eff_AF$Eff_POP)>=0){
  data$positive[data$region.x=="AF"]<-"Y"
}else{
  data$positive[data$region.x=="AF"]<-"N"
}




p<-ggplot(data,aes(x=region.x,y=Eff_POP,fill=positive,color=positive))+ #”fill=“设置填充颜色
  # stat_boxplot(geom = "errorbar",width=0.3,aes(color="black"))+ #由于自带的箱形图没有胡须末端没有短横线，使用误差条的方式补上
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=1)+
  geom_boxplot(width=0.3,size=0.7,outliers=FALSE)+ #size设置箱线图的边框线和胡须的线宽度，fill设置填充颜色，outlier.fill和outlier.color设置异常点的属性
  stat_summary(fun= median, geom = "point", shape="|",size=6,aes(ymax = ..y.., ymin = ..y..),
               width = 1, linetype = "solid", fill="white",color="white")+
  scale_fill_manual(values = c("#D29E1C","#A4BC3E"))+  #设置填充的颜色
  scale_color_manual(values=c("#D29E1C","#A4BC3E"))+ #设置散点图的圆圈的颜色为黑色
  theme_bw()+ #背景变为白色
  theme_classic()+
  coord_flip()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))+
  ylab("Effectiveness_POP")+xlab(NULL)+ #设置x轴和y轴的标题
  theme(text=element_text(family="Arial"))

ggsave("Boxplot_eff_POP.jpg",p,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")


################################# ##     NTL
data[,"positive"]<-NA

if(median(eff_US$Eff_NTL)>=0){
  data$positive[data$region.x=="US"]<-"Y"
}else{
  data$positive[data$region.x=="US"]<-"N"
}

if(median(eff_AU$Eff_NTL)>=0){
  data$positive[data$region.x=="AU"]<-"Y"
}else{
  data$positive[data$region.x=="AU"]<-"N"
}

if(median(eff_EU$Eff_NTL)>=0){
  data$positive[data$region.x=="EU"]<-"Y"
}else{
  data$positive[data$region.x=="EU"]<-"N"
}

if(median(eff_SA$Eff_NTL)>=0){
  data$positive[data$region.x=="SA"]<-"Y"
}else{
  data$positive[data$region.x=="SA"]<-"N"
}

if(median(eff_TH$Eff_NTL)>=0){
  data$positive[data$region.x=="TH"]<-"Y"
}else{
  data$positive[data$region.x=="TH"]<-"N"
}

if(median(eff_AF$Eff_NTL)>=0){
  data$positive[data$region.x=="AF"]<-"Y"
}else{
  data$positive[data$region.x=="AF"]<-"N"
}




p<-ggplot(data,aes(x=region.x,y=Eff_NTL,fill=positive,color=positive))+ #”fill=“设置填充颜色
  # stat_boxplot(geom = "errorbar",width=0.3,aes(color="black"))+ #由于自带的箱形图没有胡须末端没有短横线，使用误差条的方式补上
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=1)+
  geom_boxplot(width=0.3,size=0.7,outliers=FALSE)+ #size设置箱线图的边框线和胡须的线宽度，fill设置填充颜色，outlier.fill和outlier.color设置异常点的属性
  stat_summary(fun= median, geom = "point", shape="|",size=6,aes(ymax = ..y.., ymin = ..y..),
               width = 1, linetype = "solid", fill="white",color="white")+
  scale_fill_manual(values = c("#D29E1C","#A4BC3E"))+  #设置填充的颜色
  scale_color_manual(values=c("#D29E1C","#A4BC3E"))+ #设置散点图的圆圈的颜色为黑色
  theme_bw()+ #背景变为白色
  theme_classic()+
  coord_flip()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))+
  ylab("Effectiveness_NTL")+xlab(NULL)+ #设置x轴和y轴的标题
  theme(text=element_text(family="Arial"))

ggsave("Boxplot_eff_NTL.jpg",p,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")


################################# ##     CROP
data[,"positive"]<-NA

if(median(eff_US$Eff_crop)>=0){
  data$positive[data$region.x=="US"]<-"Y"
}else{
  data$positive[data$region.x=="US"]<-"N"
}

if(median(eff_AU$Eff_crop)>=0){
  data$positive[data$region.x=="AU"]<-"Y"
}else{
  data$positive[data$region.x=="AU"]<-"N"
}

if(median(eff_EU$Eff_crop)>=0){
  data$positive[data$region.x=="EU"]<-"Y"
}else{
  data$positive[data$region.x=="EU"]<-"N"
}

if(median(eff_SA$Eff_crop)>=0){
  data$positive[data$region.x=="SA"]<-"Y"
}else{
  data$positive[data$region.x=="SA"]<-"N"
}

if(median(eff_TH$Eff_crop)>=0){
  data$positive[data$region.x=="TH"]<-"Y"
}else{
  data$positive[data$region.x=="TH"]<-"N"
}

if(median(eff_AF$Eff_crop)>=0){
  data$positive[data$region.x=="AF"]<-"Y"
}else{
  data$positive[data$region.x=="AF"]<-"N"
}




p<-ggplot(data,aes(x=region.x,y=Eff_crop,fill=positive,color=positive))+ #”fill=“设置填充颜色
  # stat_boxplot(geom = "errorbar",width=0.3,aes(color="black"))+ #由于自带的箱形图没有胡须末端没有短横线，使用误差条的方式补上
  geom_hline(yintercept=0, linetype='dashed', col = 'grey',size=1)+
  geom_boxplot(width=0.3,size=0.7,outliers=FALSE)+ #size设置箱线图的边框线和胡须的线宽度，fill设置填充颜色，outlier.fill和outlier.color设置异常点的属性
  stat_summary(fun= median, geom = "point", shape="|",size=6,aes(ymax = ..y.., ymin = ..y..),
               width = 1, linetype = "solid", fill="white",color="white")+
  scale_fill_manual(values = c("#D29E1C","#A4BC3E"))+  #设置填充的颜色
  scale_color_manual(values=c("#D29E1C","#A4BC3E"))+ #设置散点图的圆圈的颜色为黑色
  theme_bw()+ #背景变为白色
  theme_classic()+
  coord_flip()+
  theme( legend.position =" none ")+
  theme(axis.text = element_text(size=20,color="black"))+
  theme(axis.title = element_text(size=20))+
  theme(text=element_text(family="Arial"))+
  ylab("Effectiveness_CROP")+xlab(NULL)+ #设置x轴和y轴的标题
  theme(text=element_text(family="Arial"))

ggsave("Boxplot_eff_CROP.jpg",p,width=3.5,height=6.5,dpi=300,path="I:/Chapter1&2/4.Figures/Pointrange_Effectiveness_Local")

