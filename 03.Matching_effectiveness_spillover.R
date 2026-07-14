# Example script for Ethiopia. The same workflow was run separately
# for US, AU, SA, EU and TH by changing the country code and input paths.

#### Script run on the University of York's HPC, Viking2.

#### This script is for matching and calculating effectiveness of protected areas in six countries or regions

# config ------------------------------------------------------------------

# Set working directory
directory <- '.' 

# Load packages
print("Loading libraries")
###libraries
library(sp); library(raster); library(sf); library(dplyr); library(MatchIt);
print('libraries loaded')


################################
###### array with realms #######
### 1 - $SLURM_ARRAY_TASK_ID ###
################################
cargs <- as.numeric(commandArgs(trailingOnly = TRUE))
array_index <- cargs[1]

################################
######## define  country #######
################################
### US / AU / SA / AF / EU / TH

country<-"AF"


# Set location for outputted data to be written to 
folder_save <- file.path(directory,paste0("results_50km_SD"))
folder_save2 <- file.path(directory,paste0("summary_match_50km_SD"))
folder_save3 <- file.path(directory,paste0("Grids_matched_50km_SD"))

if ( ! dir.exists(folder_save)){
  dir.create(folder_save, showWarnings = FALSE)
}

if ( ! dir.exists(folder_save2)){
  dir.create(folder_save2, showWarnings = FALSE)
}


if ( ! dir.exists(folder_save3)){
  dir.create(folder_save3, showWarnings = FALSE)
}


###############################################################################
###############################################################################
############################## input datasets  ################################
# 1. [.rds] points with all the variables and indicators in 2010 and 2020 for each country
# 2. [.shp] boundaries of SA or PA (SA for spillover effect; PA for local effect) of protected areas
#           (Group_ID for SA; WDPAID for PA)
# 3. [.shp] 50-km buffer for each SA and PA (to set the boundaries for control group selection)
###############################################################################
###############################################################################
############################## steps overview  ################################
# 1. read all the datasets
# 2. define a table for results
# 3. define two functions to get the extent of shp and judge whether a point is in the polygon
# 4. get set of points in the PA/SA; get set of points in the outside polygon
# 5. randomly selected 30% of the points in the PA/SA (100≤30%≤5000)
# 6. do the PSM and calculate propensity of the points
# 7. select points pairs
# 8. calculate the effectiveness including: NPP / POP / croopland ratio / NTL / HPI(human pressure index)
# 9. save the results with Group_ID or WDPAID; and all the effectiveness
# 10. save the matched point_ID with GroupID:   GroupID   Point_PA/SA   Point_Out
###############################################################################
###############################################################################


#定义一个函数，判断是否在多要素多边形内
#Define a function, to judge whether a point is inside a multi-element polygon
#input should be Polygon_US[i,]
point.in.multipolygon<-function(lat,lon,polygons){
  #library(sp);
  count<-0 #count of hole
  re<-0  #return value
  geo<-polygons$geometry[[1]]
  #one/multi_element
  for(i in 1:length(geo)){# number of elements
    #if the point is inside any single element, return 1
    if(!is.list(geo[[1]])){
      in_polygon<-point.in.polygon(lon,lat,geo[[i]][,1],geo[[i]][,2])
      if(in_polygon!=0){
        count<-count+1
      }
    }else{
      for(j in 1:length(geo[[i]])){#number of close polygon (including holes)
        #if inside number is double, not in this element; if inside number is single, in this element
        in_polygon<-point.in.polygon(lon,lat,geo[[i]][[j]][,1],geo[[i]][[j]][,2])
        if(in_polygon!=0){
          count<-count+1
        }
      }
    }
  }
  if(count%%2!=0){
    re<-1
  }
  return(re)
}



###############################################################
#定义一个函数，获取多要素多边形的经纬度范围（lat和lon的最大最小值范围）
#define a function, get the extent of lat and lon of a multi-element polygon
#input should be Polygon_US[i,]$geometry[[1]]
extent_multipoly<-function(shp){
  if(length(shp)==1){#只有一个list
    if(!is.list(shp[[1]])){#一个单独的元素，无孔,且一级[[1]]下就是A*2形式
      Xmin<-extent(shp[[1]])@xmin
      Xmax<-extent(shp[[1]])@xmax
      Ymin<-extent(shp[[1]])@ymin
      Ymax<-extent(shp[[1]])@ymax 
    }else{#一个单独的元素
      #如果一个元素，无孔，一级的[[1]]下为[[1]]，打开是A*2形式
      Xmin<-extent(shp[[1]][[1]])@xmin
      Xmax<-extent(shp[[1]][[1]])@xmax
      Ymin<-extent(shp[[1]][[1]])@ymin
      Ymax<-extent(shp[[1]][[1]])@ymax
      if(length(shp[[1]])>1){##如果该元素有孔
        for(i in 2:length(shp[[1]])){
          Xmin<-min(Xmin,extent(shp[[1]][[i]])@xmin);
          Xmax<-max(Xmax,extent(shp[[1]][[i]])@xmax);
          Ymin<-min(Ymin,extent(shp[[1]][[i]])@ymin);
          Ymax<-max(Ymax,extent(shp[[1]][[i]])@ymax);
        }
      }
    }
  }else{#多个要素
    if(!is.list(shp[[1]])){#第一个要素是无孔的,且[[1]]下面就是A*2
      Xmin<-extent(shp[[1]])@xmin
      Xmax<-extent(shp[[1]])@xmax
      Ymin<-extent(shp[[1]])@ymin
      Ymax<-extent(shp[[1]])@ymax 
    }else{#第一个要素
      #如果无孔，且[[1]]下面还有[[1]]，下面就是A*2
      Xmin<-extent(shp[[1]][[1]])@xmin
      Xmax<-extent(shp[[1]][[1]])@xmax
      Ymin<-extent(shp[[1]][[1]])@ymin
      Ymax<-extent(shp[[1]][[1]])@ymax
      if(length(shp[[1]])>1){##如果该元素有孔
        for(i in 2:lengths(shp)[1]){
          Xmin<-min(Xmin,extent(shp[[1]][[i]])@xmin);
          Xmax<-max(Xmax,extent(shp[[1]][[i]])@xmax);
          Ymin<-min(Ymin,extent(shp[[1]][[i]])@ymin);
          Ymax<-max(Ymax,extent(shp[[1]][[i]])@ymax);
        }
      }
    }
    #从第二个要素开始
    for(j in 2:length(shp)){
      if(!is.list(shp[[j]])){#第j个要素是无孔的,且[[1]]下面就是A*2
        Xmin<-min(Xmin,extent(shp[[j]])@xmin);
        Xmax<-max(Xmax,extent(shp[[j]])@xmax);
        Ymin<-min(Ymin,extent(shp[[j]])@ymin);
        Ymax<-max(Ymax,extent(shp[[j]])@ymax);
      }else{#第j个要素
        for(m in 1:lengths(shp)[j]){
          Xmin<-min(Xmin,extent(shp[[j]][[m]])@xmin);
          Xmax<-max(Xmax,extent(shp[[j]][[m]])@xmax);
          Ymin<-min(Ymin,extent(shp[[j]][[m]])@ymin);
          Ymax<-max(Ymax,extent(shp[[j]][[m]])@ymax);
        }
      }
    }
  }
  
  out<-list(xmin=Xmin, xmax=Xmax, ymin=Ymin, ymax=Ymax)
  return(out)
}
print("Two functions defined")

###############################################################
################### FINISH FUNCTION DEFINITION ################
###############################################################


#### read datasets

#points_in<-readRDS("Points_PA.rds")
points_in<-readRDS("Points_SA.rds")
points_out<-readRDS("Points_out.rds")

#Polygon_in<-st_read(paste0("PA_",country,".shp"))
Polygon_in<-st_read(paste0("SA_",country,".shp"))
Polygon_out<-st_read(paste0("Out_",country,".shp"))


### for array_index(th) PA/out

########### PA/SA  #########
poly_in<-Polygon_in[array_index,]
extent_in<-extent_multipoly(poly_in$geometry[[1]])
points_in[,"inside"]<-0


points_in<-subset(points_in,((points_in$Longitude>=extent_in$xmin)&(points_in$Longitude<=extent_in$xmax)&(points_in$Latitude>=extent_in$ymin)&(points_in$Latitude<=extent_in$ymax)))
print("subset_points_in finished")

if(nrow(points_in)>0){
  for(j in 1:nrow(points_in)){
    points_in$inside[j]<-point.in.multipolygon(points_in$Latitude[j],points_in$Longitude[j],poly_in)
    #print(paste0(j," in ",i," th PA"))
  }
  points_in<-subset(points_in,points_in$inside==1)
  if(nrow(points_in)>0){
    points_in[,"group"]<-1
  }
  print("subset_points_in_group finished")
}



############ out  #############
poly_out<-subset(Polygon_out,Polygon_out$WDPA_PID==poly_in$WDPA_PID[1])
extent_out<-extent_multipoly(poly_out$geometry[[1]])
points_out[,"inside"]<-0
points_out<-subset(points_out,((points_out$Longitude>=extent_out$xmin)&(points_out$Longitude<=extent_out$xmax)&(points_out$Latitude>=extent_out$ymin)&(points_out$Latitude<=extent_out$ymax)))
print("subset_points_out finished")

if(nrow(points_out)>0){
  for(j in 1:nrow(points_out)){
    points_out$inside[j]<-point.in.multipolygon(points_out$Latitude[j],points_out$Longitude[j],poly_out)
    #print(paste0(j," in ",i," th PA"))
  }
  points_out<-subset(points_out,points_out$inside==1)
  if(nrow(points_out)>0){
    points_out[,"group"]<-0
  }
  print("subset_points_out_group finished")
}



result<-data.frame(matrix(NA,1,22))
colnames(result)<-c("WDPA_PID","region","NPP_in","NPP_out","POP_in","POP_out","NTL_in","NTL_out","Crop_in","Crop_out","THPI_in","THPI_out","Eff_NPP","Eff_POP","Eff_NTL","Eff_crop","Eff_THPI","N_grids","N_grids_left","Distance_in","Distance_out","Distance_diff")

result$WDPA_PID[1]<-poly_in$WDPA_PID[1]

number<-0


############## select 50-5000 grids more than 100 and less than 1000
if(nrow(points_in)<50){#less than 50
  print("NO ENOUGH GRIDS (less than 50)")
}else if(nrow(points_in)>5000){# more than 5000
  number<-5000
}else{
  number<-nrow(points_in)
}

print("########################################")
print(paste0("Randomly selected ",number," grids"))
print("########################################")
result$N_grids[1]<-number


if(number>0){
  ##### randomly select before matching
  points_in<-points_in %>% sample_n( number )
  
  points_match<-rbind(points_in,points_out)
  
  
  ################  match  ###############
  po<-points_match
  model <- glm(group ~ z_NPP+z_ele+z_POP+z_urban+z_water+z_TPI, data = po, family = binomial)
  po$pscore <- predict(model, type = "response")
  pscore_sd <- sd(po$pscore)
  
  matching = matchit(group ~ z_NPP+z_ele+z_POP+z_urban+z_water+z_TPI, data=points_match, method="nearest", ratio=1,caliper = 0.25 * pscore_sd)
  summary_list<-summary(matching)
  saveRDS(summary_list,paste0(folder_save2,"/Summary_",array_index,".rds"))
  summary(matching)
  matched = match.data(matching)
  
  distance_list<-data.frame(matrix(NA,nrow(points_in),4))
  colnames(distance_list)<-c("subclass","distance_in","distance_out","difference")
  class<-unique(matched$subclass)
  for(i in 1:length(class)){
    class_n<-class[i]
    D<-subset(matched,matched$subclass==class_n)
    D_in<-subset(D,D$group==1)
    D_out<-subset(D,D$group==0)
    distance_list$subclass[i]<-class_n
    distance_list$distance_in[i]<-D_in$distance[1]
    distance_list$distance_out[i]<-D_out$distance[1]
  }
  distance_list$difference<-distance_list$distance_in-distance_list$distance_out
  
  distance_list<-subset(distance_list,abs(distance_list$difference)<=0.1)
  
  print("########################################")
  print(paste0(nrow(distance_list)," grids left after filter with difference of 0.1"))
  print("########################################")
  result$N_grids_left[1]<-nrow(distance_list)
  result$Distance_in[1]<-mean(distance_list$distance_in)
  result$Distance_out[1]<-mean(distance_list$distance_out)
  result$Distance_diff[1]<-mean(distance_list$difference)
  
  
  #### matched pairs of grids
  matched_filtered<-subset(matched,matched$subclass %in% distance_list$subclass)
  
  print(paste0("Number of grids matched is: ",nrow(matched_filtered)))
  if(nrow(matched_filtered)>10){
    #### matched_grids in and out
    matched_in<-subset(matched_filtered,matched_filtered$group==1)
    matched_out<-subset(matched_filtered,matched_filtered$group==0)
    
    saveRDS(matched_in,paste0(folder_save3,"/Grids_matched_in_",array_index,".rds"))
    saveRDS(matched_out,paste0(folder_save3,"/Grids_matched_out_",array_index,".rds"))
    
    #### calculate effectiveness
    
    result$NPP_in<-mean(matched_in$V_NPP)
    result$NPP_out<-mean(matched_out$V_NPP)
    result$POP_in<-mean(matched_in$nV_POP)
    result$POP_out<-mean(matched_out$nV_POP)
    result$NTL_in<-mean(matched_in$nV_NTL)
    result$NTL_out<-mean(matched_out$nV_NTL)
    result$Crop_in<-mean(matched_in$nV_CROP)
    result$Crop_out<-mean(matched_out$nV_CROP)
    result$THPI_in<-mean(matched_in$THPI)
    result$THPI_out<-mean(matched_out$THPI)
    result$Eff_NPP<-mean(matched_in$V_NPP)-mean(matched_out$V_NPP)
    result$Eff_POP<-mean(matched_out$nV_POP)-mean(matched_in$nV_POP)
    result$Eff_NTL<-mean(matched_out$nV_NTL)-mean(matched_in$nV_NTL)
    result$Eff_crop<-mean(matched_out$nV_CROP)-mean(matched_in$nV_CROP)
    result$Eff_THPI<-mean(matched_out$THPI)-mean(matched_in$THPI)

    saveRDS(result,paste0(folder_save,"/Effectiveness_",array_index,".rds"))  
  }
}



print("F I N I S H E D")