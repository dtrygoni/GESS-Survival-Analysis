############################################# QC SNP control for both scenarios  & Join all variables############################
rm(list=ls())
############## Libraries #############
library(SNPassoc)
library(reshape2)
library(dplyr)
library(readxl)

############## Functions ###################
snp_numeric_convert <-function(dataset,snp_columns,levels){
  dataset_no_snp<-dataset[! colnames(dataset) %in% snp_columns]
  dataset_snp<-dataset[colnames(dataset) %in% snp_columns]
  for(snp in snp_columns){
    levels_snp<-levels[[snp]]
    if(length(levels_snp)==2){
      level_0<-strsplit(levels_snp[1],split="-")[[1]]
      level_1<-strsplit(levels_snp[2],split="-")[[1]]
      dataset_snp[[snp]]<-as.factor(ifelse(dataset_snp[[snp]] %in% level_0,0,1))
    }else{
      level_0<-levels_snp[1]
      level_1<-levels_snp[2]
      dataset_snp[[snp]]<-as.factor(ifelse(dataset_snp[[snp]] %in% level_0,0,ifelse(dataset_snp[[snp]] %in% level_1,1,2)))
    }
    
  }
  
  df<-cbind(dataset_no_snp,dataset_snp)
  return(df)
}
quality_controlSNP_event<-function(snp_data_train,cols,genetic_modelling='Codominant',HWE_threshold=0.05,MAF_threshold=1){
  clinical_cols<-setdiff(colnames(snp_data_train),colnames(snp_data_train)[cols])
  snps<-setupSNP(data=snp_data_train,colSNPs=cols,sep="")
 
  ########### 1. HWE 0.05 p value
  hwe<-tableHWE(snps,Event)
  #Multiple testing correction: FDR
  p_vals <- hwe[,2]
  fdr_pvals <- p.adjust(p_vals, method = "fdr")
  threshold_p<-HWE_threshold
  snp_filtered<-rownames(hwe)[fdr_pvals < threshold_p | is.na(fdr_pvals)]
  snp_list<-setdiff(rownames(hwe),snp_filtered)
  snp_df<-snps[colnames(snps) %in% c(clinical_cols,snp_list)]
  ## 2. MAF < 1% (https://doi.org/10.1038/s41598-024-53310-x)
  summary_ss<-summary(snp_df,print=FALSE)
  MAF_thresh<-100-MAF_threshold
  snps_after_MAF<-rownames(summary_ss)[summary_ss[,2] < MAF_thresh]
  #no snp filtered with MAF filter (they were filtered before because those with p-values in HWE test, were eliminated)
  snp_df<-snps[colnames(snps) %in% c(clinical_cols,snps_after_MAF)]
  
  
  ## 3. LD R^2>0.5 (10.1002/gepi.20309)
  res<-SNPassoc::LD(snp_df[cols[1]:ncol(snp_df)],which=c("r"))
  r_matrix <- data.frame(res[["r"]]^2)  # Square to get r²
  snp_ld<-list()
  for(snp in colnames(r_matrix)){
    snp_matrix_temp<-r_matrix[snp]
    if(sum(snp_matrix_temp>0.5,na.rm=TRUE)>1){
      
      snp_names<-row.names(snp_matrix_temp)
      
      snps_in_ld_all<-row.names(snp_matrix_temp)[snp_matrix_temp>0.5]
      
      snps_in_ld<-snps_in_ld_all[!is.na(snps_in_ld_all)]
      snp_ld[[snp]]<-snps_in_ld
    } 
  }
  
  groups_snp <- list()
  i <- 0
  for (snp in names(snp_ld)) {
    group_temp <- c(snp, snp_ld[[snp]])
    matched_groups <- c()
    
    for (group in names(groups_snp)) {
      if (any(group_temp %in% groups_snp[[group]])) {
        matched_groups <- c(matched_groups, group)
      }
    }
    
    if (length(matched_groups) == 0) {
      i <- i + 1
      groups_snp[[as.character(i)]] <- group_temp
    } else {
      # Merge all matching groups into one
      merged_snps <- unique(c(group_temp, unlist(groups_snp[matched_groups])))
      
      # Remove old groups
      groups_snp[matched_groups] <- NULL
      
      # Add new merged group
      i <- i + 1
      groups_snp[[as.character(i)]] <- merged_snps
    }
  }
  clean_snps<-setdiff(colnames(snp_df)[cols[1]:ncol(snp_df)],unlist(groups_snp))
  snps_to_check<-groups_snp
  snp_without_ld<-snps[colnames(snps) %in% c(clinical_cols,clean_snps)]
  #606 samples/ 168 SNP columns / 41 clinical/ 3 target
  snp_ld_df<-snps[colnames(snps) %in% c(clinical_cols,unique(unlist(snps_to_check)))]
  #864 samples/ 42 SNP columns in high-LD (>0.5) / 3 target
  ### selected SNPs with high LD from the groups
  selected_snps<-c()
  if(genetic_modelling=='Codominant'){
    ind<-2
  }else if(genetic_modelling=='Dominant'){
    ind<-6
  }else if(genetic_modelling=='Recessive'){
    ind<-9
  }else if(genetic_modelling=='Optimal'){
    ind<-NA
  }
  
  
  for(group in names(snps_to_check)){
    group_snp<-snps_to_check[[group]]
    snp_temp<-snp_ld_df[colnames(snp_ld_df) %in% c('Event',group_snp)]
    aic_vals<-c()
    for(snp in group_snp){
      r<-SNPassoc::association(as.formula(paste0('Event ~ ',snp)),data=snp_ld_df)
      if(!is.na(ind)){
        aic_vals<-c(aic_vals,r[ind,"AIC"])
      }else{
        val<-min(r[,9],na.rm=TRUE)
        aic_vals<-c(aic_vals,val)
      }
    }
    snp_select<-group_snp[which.min(aic_vals)]
    selected_snps<-c(selected_snps,snp_select)
  }
  all_snps<-c(selected_snps,clean_snps)
  ###### Train/test snps set: 693 train / 171 test  (features depend on the seed)
  train_snps<-snps[colnames(snps) %in% c(clinical_cols,all_snps)]

  
  train_unconverted<-snp_data_train[colnames(snp_data_train) %in% c(clinical_cols,all_snps)]

  data_filtered<-train_unconverted
  
  
  # ######## Modelling - levels to numerical
  # snp_cols<-colnames(train_snps)[cols[1]:ncol(train_snps)]
  # levels_modelling<-list()
  # snps<-c()
  # for(snp in snp_cols){
  #   form<-as.formula(paste('Binary.SS ~',snp))
  #   res<-association(form,data=train_snps)
  #   if(length(res[,1])==15){
  #     snps<-c(snps,snp)
  #     levels_co<-names(res[,1])[2:4]
  #     levels_do<-names(res[,1])[6:7]
  #     levels_re<-names(res[,1])[9:10]
  #     levels_over<-names(res[,1])[12:13]
  #     
  #     if(genetic_modelling=='Codominant'){
  #       levels_modelling[[snp]]<-levels_co
  #     }else if(genetic_modelling=='Dominant'){
  #       levels_modelling[[snp]]<-levels_do
  #     }else if(genetic_modelling=='Recessive'){
  #       levels_modelling[[Snp]]<-levels_re
  #     }else if(genetic_modelling=='Optimal'){
  #       index<-which.min(res[1:12,9])
  #       if(index==2){
  #         levels_opt<-levels_co
  #       }else if(index==6){
  #         levels_opt<-levels_do
  #       }else if(index==9){
  #         levels_opt<-levels_re
  #       }else if(index==12){
  #         levels_opt<-levels_over
  #       }
  #       levels_modelling[[snp]]<-levels_opt
  #     }
  #     
  #     
  #   }
  # }
  # 
  # train_converted<-snp_numeric_convert(train_snps,snp_cols,levels_modelling)
  # test_converted<-snp_numeric_convert(test_snps,snp_cols,levels_modelling)
  
  
  return(data_filtered)
}
quality_controlSNP_MACCE<-function(snp_data_train,cols,genetic_modelling='Codominant',HWE_threshold=0.05,MAF_threshold=1){
  clinical_cols<-setdiff(colnames(snp_data_train),colnames(snp_data_train)[cols])
  snps<-setupSNP(data=snp_data_train,colSNPs=cols,sep="")
  
  ########### 1. HWE 0.05 p value
  hwe<-tableHWE(snps,MACCE)
  #Multiple testing correction: FDR
  p_vals <- hwe[,2]
  fdr_pvals <- p.adjust(p_vals, method = "fdr")
  threshold_p<-HWE_threshold
  snp_filtered<-rownames(hwe)[fdr_pvals < threshold_p | is.na(fdr_pvals)]
  snp_list<-setdiff(rownames(hwe),snp_filtered)
  snp_df<-snps[colnames(snps) %in% c(clinical_cols,snp_list)]
  ## 2. MAF < 1% (https://doi.org/10.1038/s41598-024-53310-x)
  summary_ss<-summary(snp_df,print=FALSE)
  MAF_thresh<-100-MAF_threshold
  snps_after_MAF<-rownames(summary_ss)[summary_ss[,2] < MAF_thresh]
  #no snp filtered with MAF filter (they were filtered before because those with p-values in HWE test, were eliminated)
  snp_df<-snps[colnames(snps) %in% c(clinical_cols,snps_after_MAF)]
  
  
  ## 3. LD R^2>0.5 (10.1002/gepi.20309)
  res<-SNPassoc::LD(snp_df[cols[1]:ncol(snp_df)],which=c("r"))
  r_matrix <- data.frame(res[["r"]]^2)  # Square to get r²
  snp_ld<-list()
  for(snp in colnames(r_matrix)){
    snp_matrix_temp<-r_matrix[snp]
    if(sum(snp_matrix_temp>0.5,na.rm=TRUE)>1){
      
      snp_names<-row.names(snp_matrix_temp)
      
      snps_in_ld_all<-row.names(snp_matrix_temp)[snp_matrix_temp>0.5]
      
      snps_in_ld<-snps_in_ld_all[!is.na(snps_in_ld_all)]
      snp_ld[[snp]]<-snps_in_ld
    } 
  }
  
  groups_snp <- list()
  i <- 0
  for (snp in names(snp_ld)) {
    group_temp <- c(snp, snp_ld[[snp]])
    matched_groups <- c()
    
    for (group in names(groups_snp)) {
      if (any(group_temp %in% groups_snp[[group]])) {
        matched_groups <- c(matched_groups, group)
      }
    }
    
    if (length(matched_groups) == 0) {
      i <- i + 1
      groups_snp[[as.character(i)]] <- group_temp
    } else {
      # Merge all matching groups into one
      merged_snps <- unique(c(group_temp, unlist(groups_snp[matched_groups])))
      
      # Remove old groups
      groups_snp[matched_groups] <- NULL
      
      # Add new merged group
      i <- i + 1
      groups_snp[[as.character(i)]] <- merged_snps
    }
  }
  clean_snps<-setdiff(colnames(snp_df)[cols[1]:ncol(snp_df)],unlist(groups_snp))
  snps_to_check<-groups_snp
  snp_without_ld<-snps[colnames(snps) %in% c(clinical_cols,clean_snps)]
  #606 samples/ 168 SNP columns / 41 clinical/ 3 target
  snp_ld_df<-snps[colnames(snps) %in% c(clinical_cols,unique(unlist(snps_to_check)))]
  #864 samples/ 42 SNP columns in high-LD (>0.5) / 3 target
  ### selected SNPs with high LD from the groups
  selected_snps<-c()
  if(genetic_modelling=='Codominant'){
    ind<-2
  }else if(genetic_modelling=='Dominant'){
    ind<-6
  }else if(genetic_modelling=='Recessive'){
    ind<-9
  }else if(genetic_modelling=='Optimal'){
    ind<-NA
  }
  
  
  for(group in names(snps_to_check)){
    group_snp<-snps_to_check[[group]]
    snp_temp<-snp_ld_df[colnames(snp_ld_df) %in% c('MACCE',group_snp)]
    aic_vals<-c()
    for(snp in group_snp){
      r<-SNPassoc::association(as.formula(paste0('MACCE ~ ',snp)),data=snp_ld_df)
      if(!is.na(ind)){
        aic_vals<-c(aic_vals,r[ind,"AIC"])
      }else{
        val<-min(r[,9],na.rm=TRUE)
        aic_vals<-c(aic_vals,val)
      }
    }
    snp_select<-group_snp[which.min(aic_vals)]
    selected_snps<-c(selected_snps,snp_select)
  }
  all_snps<-c(selected_snps,clean_snps)
  ###### Train/test snps set: 693 train / 171 test  (features depend on the seed)
  train_snps<-snps[colnames(snps) %in% c(clinical_cols,all_snps)]
  
  
  train_unconverted<-snp_data_train[colnames(snp_data_train) %in% c(clinical_cols,all_snps)]
  
  data_filtered<-train_unconverted
  
  
  # ######## Modelling - levels to numerical
  # snp_cols<-colnames(train_snps)[cols[1]:ncol(train_snps)]
  # levels_modelling<-list()
  # snps<-c()
  # for(snp in snp_cols){
  #   form<-as.formula(paste('Binary.SS ~',snp))
  #   res<-association(form,data=train_snps)
  #   if(length(res[,1])==15){
  #     snps<-c(snps,snp)
  #     levels_co<-names(res[,1])[2:4]
  #     levels_do<-names(res[,1])[6:7]
  #     levels_re<-names(res[,1])[9:10]
  #     levels_over<-names(res[,1])[12:13]
  #     
  #     if(genetic_modelling=='Codominant'){
  #       levels_modelling[[snp]]<-levels_co
  #     }else if(genetic_modelling=='Dominant'){
  #       levels_modelling[[snp]]<-levels_do
  #     }else if(genetic_modelling=='Recessive'){
  #       levels_modelling[[Snp]]<-levels_re
  #     }else if(genetic_modelling=='Optimal'){
  #       index<-which.min(res[1:12,9])
  #       if(index==2){
  #         levels_opt<-levels_co
  #       }else if(index==6){
  #         levels_opt<-levels_do
  #       }else if(index==9){
  #         levels_opt<-levels_re
  #       }else if(index==12){
  #         levels_opt<-levels_over
  #       }
  #       levels_modelling[[snp]]<-levels_opt
  #     }
  #     
  #     
  #   }
  # }
  # 
  # train_converted<-snp_numeric_convert(train_snps,snp_cols,levels_modelling)
  # test_converted<-snp_numeric_convert(test_snps,snp_cols,levels_modelling)
  
  
  return(data_filtered)
}


############# Input #########################
HWE_threshold<-0.05 
MAF_threshold<-5#percent
genetic_modelling<-'Optimal'#Codominant, Optimal



############## Data ######################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Clinical_dataset.Rda')
load("C:/Users/30697/Desktop/PhD/Working/Survival/Data/Allcausemortalify_data.Rda")
load("C:/Users/30697/Desktop/PhD/Code/Database_engineering/MACCE_survival_data.Rda")
load("C:/Users/30697/Desktop/PhD/Code/Database_engineering/MACCE_survival_data.Rda")
load("C:/Users/30697/Desktop/PhD/Working/Survival/Data/Allcausemortalify_6year_data.Rda")

all_cause<-full_join(x=full_dataset,y=survival_dataset_death,by="ID")
all_cause<-all_cause[!is.na(all_cause$Event),]

all_cause_6year<-full_join(x=full_dataset,y=survival_dataset_death_6year,by="ID")
all_cause_6year<-all_cause_6year[!is.na(all_cause_6year$Event),]

MACCE_clinical<-full_join(x=full_dataset,y=survival_dataset_MACCE,by="ID")
MACCE_clinical<-MACCE_clinical[!is.na(MACCE_clinical$MACCE),]

MACCE_clinical$MACCE<-as.factor(MACCE_clinical$MACCE)
all_cause$Event<-as.factor(all_cause$Event)
all_cause_6year$Event<-as.factor(all_cause_6year$Event)

# row_missing <- which(rowSums(is.na(all_cause))>200)
# 
# all_cause<-all_cause[-row_missing,]
# MACCE_clinical<-MACCE_clinical[-row_missing,]
# 
# 
# row_missing_6year <- which(rowSums(is.na(all_cause_6year))>200)
# all_cause_6year<-all_cause_6year[-row_missing_6year,]


all_cause<-all_cause[!is.na(all_cause$SYNTAX.SCORE),]
MACCE_clinical<-MACCE_clinical[!is.na(MACCE_clinical$SYNTAX.SCORE),]
all_cause_6year<-all_cause_6year[!is.na(all_cause_6year$SYNTAX.SCORE),]





######################### Include "other.other" and "ACS" we lose only 10 patients from 1 ###### 
path_data <- 'C:/Users/30697/Desktop/PhD/Data/GESS/PatientData_final_TD_ap_22.10.xlsx'
sheets <- readxl::excel_sheets(path_data) 
differential_table<-data.frame(read_excel(path_data,sheet=sheets[3]))
differential_table$ID<-differential_table$ΚΩΔΙΚΟΣ.ΑΣΘΕΝΗ
differential_table<-differential_table[colnames(differential_table) %in% c('ID','ACS','other.other')]

res<-left_join(all_cause,differential_table,by="ID")
res_1<-res[res$other.other==0,]
all_cause<- res_1[!colnames(res_1) %in% c('other.other')]


res<-left_join(MACCE_clinical,differential_table,by="ID")
res_1<-res[res$other.other==0,]
MACCE_clinical<- res_1[!colnames(res_1) %in% c('other.other')]


res<-left_join(all_cause_6year,differential_table,by="ID")
res_1<-res[res$other.other==0,]
all_cause_6year<- res_1[!colnames(res_1) %in% c('other.other')]



############# Code #########################
SNP_cols<-which(grepl("rs",colnames(all_cause_6year)))
SNP_cols<-SNP_cols[2:229]
all_cause_SNP_filtered<-quality_controlSNP_event(all_cause,SNP_cols,genetic_modelling=genetic_modelling,HWE_threshold=HWE_threshold,MAF_threshold=MAF_threshold)
MACCE_SNP_filtered<-quality_controlSNP_MACCE(MACCE_clinical,SNP_cols,genetic_modelling=genetic_modelling,HWE_threshold=HWE_threshold,MAF_threshold=MAF_threshold)
all_cause_SNP_filtered_6year<-quality_controlSNP_event(all_cause_6year,SNP_cols,genetic_modelling=genetic_modelling,HWE_threshold=HWE_threshold,MAF_threshold=MAF_threshold)


save(all_cause_SNP_filtered,file='C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_filtered.Rda')
save(MACCE_SNP_filtered,file='C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_MACCE_dataset_filtered.Rda')
save(all_cause_SNP_filtered_6year,file='C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_6year_filtered_MAF_5.Rda')















##################################### SMURF calculation ################################
#load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_filtered.Rda')
all_cause_SNP_filtered$SMuRF_less<-ifelse(all_cause_SNP_filtered$HYPERTENSION==1,0,
                                          ifelse(all_cause_SNP_filtered$SMOKING==1,0,
                                                 ifelse(all_cause_SNP_filtered$`DIABETES MELLITUS`==1,0,
                                                        ifelse(all_cause_SNP_filtered$DYSLIPIDAEMIA==1,0,1))))

all_cause_SNP_filtered$SMURF_number<-ifelse(all_cause_SNP_filtered$SMOKING==0,0,1)+ifelse(all_cause_SNP_filtered$DYSLIPIDAEMIA==0,0,1)+
  ifelse(all_cause_SNP_filtered$HYPERTENSION==0,0,1)+ifelse(all_cause_SNP_filtered$`DIABETES MELLITUS`==0,0,1)

all_cause_SNP_filtered$SMURF_number<-as.factor(all_cause_SNP_filtered$SMURF_number)
all_cause_SNP_filtered$MPV<-as.numeric(all_cause_SNP_filtered$MPV)
all_cause_SNP_filtered$PDW<-as.numeric(all_cause_SNP_filtered$PDW)
all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]


all_cause_SNP_filtered_6year$SMuRF_less<-ifelse(all_cause_SNP_filtered_6year$HYPERTENSION==1,0,
                                          ifelse(all_cause_SNP_filtered_6year$SMOKING==1,0,
                                                 ifelse(all_cause_SNP_filtered_6year$`DIABETES MELLITUS`==1,0,
                                                        ifelse(all_cause_SNP_filtered_6year$DYSLIPIDAEMIA==1,0,1))))

all_cause_SNP_filtered_6year$SMURF_number<-ifelse(all_cause_SNP_filtered_6year$SMOKING==0,0,1)+ifelse(all_cause_SNP_filtered_6year$DYSLIPIDAEMIA==0,0,1)+
  ifelse(all_cause_SNP_filtered_6year$HYPERTENSION==0,0,1)+ifelse(all_cause_SNP_filtered_6year$`DIABETES MELLITUS`==0,0,1)
all_cause_SNP_filtered_6year$SMURF_number<-as.factor(all_cause_SNP_filtered_6year$SMURF_number)
all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]



MACCE_SNP_filtered$SMuRF_less<-ifelse(MACCE_SNP_filtered$HYPERTENSION==1,0,
                                          ifelse(MACCE_SNP_filtered$SMOKING==1,0,
                                                 ifelse(MACCE_SNP_filtered$`DIABETES MELLITUS`==1,0,
                                                        ifelse(MACCE_SNP_filtered$DYSLIPIDAEMIA==1,0,1))))

MACCE_SNP_filtered$SMURF_number<-ifelse(MACCE_SNP_filtered$SMOKING==0,0,1)+ifelse(MACCE_SNP_filtered$DYSLIPIDAEMIA==0,0,1)+
  ifelse(MACCE_SNP_filtered$HYPERTENSION==0,0,1)+ifelse(MACCE_SNP_filtered$`DIABETES MELLITUS`==0,0,1)

MACCE_SNP_filtered$SMURF_number <- as.factor(MACCE_SNP_filtered$SMURF_number)
MACCE_SNP_filtered$MPV<-as.numeric(MACCE_SNP_filtered$MPV)
MACCE_SNP_filtered$PDW<-as.numeric(MACCE_SNP_filtered$PDW)
MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]




all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% c('SMURF_numbers')]
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% c('SMURF_numbers')]
MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% c('SMURF_numbers')]

save(all_cause_SNP_filtered,file='C:/Users/30697/Desktop/PhD/Διπλωματικες/SMURFless/Αργυρω/Data/SNP_Death_dataset_filtered.Rda')
save(MACCE_SNP_filtered,file='C:/Users/30697/Desktop/PhD/Διπλωματικες/SMURFless/Αργυρω/Data/SNP_MACCE_dataset_filtered.Rda')
save(all_cause_SNP_filtered_6year,file='C:/Users/30697/Desktop/PhD/Διπλωματικες/SMURFless/Αργυρω/Data/SNP_Death_dataset_6year_filtered.Rda')
