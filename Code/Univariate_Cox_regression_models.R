############################################ COX Regression models: univariate modelling and SNP optimal model selection ###################
rm(list=ls())
################### Libraries #####################
library(reshape2)
library(arsenal)
library(survival)
library(dplyr)
library(SNPassoc)





################## Functions ######################
univariate_model_results<-function(dataset,time_col,event_col,cols_exclud){
  
  all_cols <-colnames(dataset)
  
  cols_for_analysis <-all_cols[!all_cols %in% cols_exclud]
  
  for (col in cols_for_analysis){
    if( length(levels(dataset[[col]]))== 1){
      cols_for_analysis<-cols_for_analysis[!cols_for_analysis %in% c(col)]
    }
  }
  surv_obj <- Surv(dataset[[time_col]],dataset[[event_col]])
  
  univ_formulas <- sapply(cols_for_analysis,
                          function(x) as.formula(paste('surv_obj ~', x)))
  
  univ_models <- lapply(univ_formulas, function(x){coxph(x, data = dataset)})
  
  univ_models<-list()
  for(col in cols_for_analysis){
    form<-univ_formulas[[col]]
    model<-coxph(form,data=dataset)
    univ_models[[col]]<-model
  }
  
  res_all<-NULL
  for(col in cols_for_analysis){
    if(!is.factor(dataset[[col]])){
      
      model<-univ_models[[col]]
      x<-summary(model)
      
      Concordance.value <- signif(x$concordance["C"], digits=3)
      
      df.value <- x$wald["df"]
      
      test.value.Wald <- round(x$wald["test"], digits=3)
      
      p.value.Wald <- round(x$wald["pvalue"], digits=3)
      
      test.value.LR <- round(x$logtest ["test"], digits=3)
      
      p.value.LR <- round(x$logtest["pvalue"], digits=3)
      
      beta<-round(x$coef[1], digits=3)#coeficient beta
      
      HR <-round(x$coef[2], digits=3)#exp(beta)
      
      HR.confint.lower <- round(x$conf.int[,"lower .95"], 3)
      
      HR.confint.upper <- round(x$conf.int[,"upper .95"],3)
      
      res <-data.frame(col,Concordance.value,
                       beta,
                       HR,
                       HR.confint.lower,
                       HR.confint.upper,
                       df.value,
                       test.value.Wald, 
                       p.value.Wald,
                       test.value.LR, 
                       p.value.LR)
      
      names(res)<-c("Predictor","Concordance",
                    "beta",
                    "HR",
                    "HR Lower",
                    "HR Upper",
                    "df",
                    "Wald",
                    "p (Wald)",
                    "LRT",
                    "p (LRT)")
      
      res_all<-rbind(res,res_all)
    }else if(length(levels(dataset[[col]]))==2){
      model<-univ_models[[col]]
      x<-summary(model)
      
      Concordance.value <- signif(x$concordance["C"], digits=3)
      
      df.value <- x$wald["df"]
      
      test.value.Wald <- round(x$wald["test"], digits=3)
      
      p.value.Wald <- round(x$wald["pvalue"], digits=3)
      
      test.value.LR <- round(x$logtest ["test"], digits=3)
      
      p.value.LR <- round(x$logtest["pvalue"], digits=3)
      
      beta<-round(x$coef[1], digits=3)#coeficient beta
      
      HR <-round(x$coef[2], digits=3)#exp(beta)
      
      HR.confint.lower <- round(x$conf.int[,"lower .95"], 3)
      
      HR.confint.upper <- round(x$conf.int[,"upper .95"],3)
      
      res <-data.frame(col,Concordance.value,
                       beta,
                       HR,
                       HR.confint.lower,
                       HR.confint.upper,
                       df.value,
                       test.value.Wald, 
                       p.value.Wald,
                       test.value.LR, 
                       p.value.LR)
      
      names(res)<-c("Predictor","Concordance",
                    "beta",
                    "HR",
                    "HR Lower",
                    "HR Upper",
                    "df",
                    "Wald",
                    "p (Wald)",
                    "LRT",
                    "p (LRT)")
      
      res_all<-rbind(res,res_all)
      
      
    }else{
      model<-univ_models[[col]]
      x<-summary(model)
      df.value <- x$wald["df"]
      
      test.value.Wald <- round(x$wald["test"], digits=3)
      
      p.value.Wald <- round(x$wald["pvalue"], digits=3)
      
      test.value.LR <- round(x$logtest ["test"], digits=3)
      
      p.value.LR <- round(x$logtest["pvalue"], digits=3)
      
      beta<-round(x$coef[,1], digits=3)#coeficient beta
      
      HR <-round(x$coef[,2], digits=3)#exp(beta)
      
      HR.confint.lower <- round(x$conf.int[,"lower .95"], 3)
      
      HR.confint.upper <- round(x$conf.int[,"upper .95"],3)
      
      length_levels<- length(levels(dataset[[col]]))-1
      for(i in 1:length_levels){
        name_col<-paste0(col,': Ref vs ',i)
        res_i <-data.frame(name_col,Concordance.value,
                           beta[i],
                           HR[i],
                           HR.confint.lower[i],
                           HR.confint.upper[i],
                           df.value,
                           test.value.Wald, 
                           p.value.Wald,
                           test.value.LR, 
                           p.value.LR)
        
        names(res_i)<-c("Predictor","Concordance",
                        "beta",
                        "HR",
                        "HR Lower",
                        "HR Upper",
                        "df",
                        "Wald",
                        "p (Wald)",
                        "LRT",
                        "p (LRT)")
        res_all<-rbind(res_all,res_i)
      }
      
    }
    
  }
  # Extract data (construct the overall table)
  # useful for multiple univariate models Cox regression
  # http://www.sthda.com/english/wiki/cox-proportional-hazards-model
  
  
  
  
  return(res_all)
}

univariate_model_results_SNP<-function(dataset,time_col,event_col,cols_exclud){
  
  all_cols <-colnames(dataset)
  
  cols_for_analysis <-all_cols[!all_cols %in% cols_exclud]
  
  for (col in cols_for_analysis){
    if( length(levels(dataset[[col]]))== 1){
      cols_for_analysis<-cols_for_analysis[!cols_for_analysis %in% c(col)]
    }
  }
  
  
  surv_obj <- Surv(dataset[[time_col]],dataset[[event_col]])
  
  univ_formulas <- sapply(cols_for_analysis,
                          function(x) as.formula(paste('surv_obj ~', x)))
  
  ################### Selection of optimal inheritance mode ##################
  cols_SNP <-which(colnames(dataset) %in% cols_for_analysis)
  dataset_snp<-setupSNP(dataset,cols_SNP,sep="")
  levels_all<-list()
  
  for(col in cols_for_analysis){ 
    form<-as.formula(paste(event_col,'~',col))
    res<-association(form,data=dataset_snp)
    levels_dom<-list()
    levels_rec<-list()
    levels_codom<-list()
    if(length(res[,1])==15){
      levels_co<-names(res[,1])[2:4]
      levels_do<-names(res[,1])[6:7]
      levels_re<-names(res[,1])[9:10]
      levels_over<-names(res[,1])[12:13]
    }
    levels_dom[[col]]<-levels_do
    levels_rec[[col]]<-levels_re
    levels_codom[[col]]<-levels_co
    
    temp_set<-dataset_snp[c(col,'Time',event_col)]
    
    temp_set_dominant<-snp_numeric_convert(temp_set,col,levels_dom)
    temp_set_recessive<-snp_numeric_convert(temp_set,col,levels_rec)
    temp_set_additive<-snp_numeric_convert(temp_set,col,levels_codom)
    
    
    model_dominant<-coxph(univ_formulas[[col]],data=temp_set_dominant)
    model_recessive<-coxph(univ_formulas[[col]],data=temp_set_recessive)
    model_additive<-coxph(univ_formulas[[col]],data=temp_set_additive)
    
    #p_dominant<-as.numeric(summary(model_dominant)$logtest["pvalue"])
    #p_recessive<-as.numeric(summary(model_recessive)$logtest["pvalue"])
    #p_additive<-as.numeric(summary(model_additive)$logtest["pvalue"])
    aic_dom<-AIC(model_dominant)
    aic_rec<-AIC(model_recessive)
    aic_add<-AIC(model_additive)
    
    aics<-c("Dominant"=aic_dom,"Recessive"=aic_rec,"Additive"=aic_add)
    best_model<-names(which.min(aics))
    
    if(best_model=="Dominant"){
      levels_all[[col]]<-levels_dom[[col]]
    }else if(best_model=="Recessive"){
      levels_all[[col]]<-levels_rec[[col]]
    }else{
      levels_all[[col]]<-levels_codom[[col]]
    }
    
    
  }
  
  dataset_converted <- snp_numeric_convert(dataset_snp,cols_for_analysis,levels_all)
  
  univ_models<-list()
  for(col in cols_for_analysis){
    form<-univ_formulas[[col]]
    model<-coxph(form,data=dataset_converted)
    univ_models[[col]]<-model
  }
  
  res_all<-NULL
  dataset<-dataset_converted
  
  for(col in cols_for_analysis){
    if(!is.factor(dataset[[col]])){
      
      model<-univ_models[[col]]
      x<-summary(model)
      
      Concordance.value <- signif(x$concordance["C"], digits=3)
      
      df.value <- x$wald["df"]
      
      test.value.Wald <- round(x$wald["test"], digits=3)
      
      p.value.Wald <- round(x$wald["pvalue"], digits=3)
      
      test.value.LR <- round(x$logtest ["test"], digits=3)
      
      p.value.LR <- round(x$logtest["pvalue"], digits=3)
      
      beta<-round(x$coef[1], digits=3)#coeficient beta
      
      HR <-round(x$coef[2], digits=3)#exp(beta)
      
      HR.confint.lower <- round(x$conf.int[,"lower .95"], 3)
      
      HR.confint.upper <- round(x$conf.int[,"upper .95"],3)
      
      res <-data.frame(col,Concordance.value,
                       beta,
                       HR,
                       HR.confint.lower,
                       HR.confint.upper,
                       df.value,
                       test.value.Wald, 
                       p.value.Wald,
                       test.value.LR, 
                       p.value.LR)
      
      names(res)<-c("Predictor","Concordance",
                    "beta",
                    "HR",
                    "HR Lower",
                    "HR Upper",
                    "df",
                    "Wald",
                    "p (Wald)",
                    "LRT",
                    "p (LRT)")
      
      res_all<-rbind(res,res_all)
    }else if(length(levels(dataset[[col]]))==2){
      model<-univ_models[[col]]
      x<-summary(model)
      
      Concordance.value <- signif(x$concordance["C"], digits=3)
      
      df.value <- x$wald["df"]
      
      test.value.Wald <- round(x$wald["test"], digits=3)
      
      p.value.Wald <- round(x$wald["pvalue"], digits=3)
      
      test.value.LR <- round(x$logtest ["test"], digits=3)
      
      p.value.LR <- round(x$logtest["pvalue"], digits=3)
      
      beta<-round(x$coef[1], digits=3)#coeficient beta
      
      HR <-round(x$coef[2], digits=3)#exp(beta)
      
      HR.confint.lower <- round(x$conf.int[,"lower .95"], 3)
      
      HR.confint.upper <- round(x$conf.int[,"upper .95"],3)
      
      res <-data.frame(col,Concordance.value,
                       beta,
                       HR,
                       HR.confint.lower,
                       HR.confint.upper,
                       df.value,
                       test.value.Wald, 
                       p.value.Wald,
                       test.value.LR, 
                       p.value.LR)
      
      names(res)<-c("Predictor","Concordance",
                    "beta",
                    "HR",
                    "HR Lower",
                    "HR Upper",
                    "df",
                    "Wald",
                    "p (Wald)",
                    "LRT",
                    "p (LRT)")
      
      res_all<-rbind(res,res_all)
      
      
    }else{
      model<-univ_models[[col]]
      x<-summary(model)
      df.value <- x$wald["df"]
      
      test.value.Wald <- round(x$wald["test"], digits=3)
      
      p.value.Wald <- round(x$wald["pvalue"], digits=3)
      
      test.value.LR <- round(x$logtest ["test"], digits=3)
      
      p.value.LR <- round(x$logtest["pvalue"], digits=3)
      
      beta<-round(x$coef[,1], digits=3)#coeficient beta
      
      HR <-round(x$coef[,2], digits=3)#exp(beta)
      
      HR.confint.lower <- round(x$conf.int[,"lower .95"], 3)
      
      HR.confint.upper <- round(x$conf.int[,"upper .95"],3)
      
      length_levels<- length(levels(dataset[[col]]))-1
      for(i in 1:length_levels){
        name_col<-paste0(col,': Ref vs ',i)
        res_i <-data.frame(name_col,Concordance.value,
                           beta[i],
                           HR[i],
                           HR.confint.lower[i],
                           HR.confint.upper[i],
                           df.value,
                           test.value.Wald, 
                           p.value.Wald,
                           test.value.LR, 
                           p.value.LR)
        
        names(res_i)<-c("Predictor","Concordance",
                        "beta",
                        "HR",
                        "HR Lower",
                        "HR Upper",
                        "df",
                        "Wald",
                        "p (Wald)",
                        "LRT",
                        "p (LRT)")
        res_all<-rbind(res_all,res_i)
      }
      
    }
    
  }
  # Extract data (construct the overall table)
  # useful for multiple univariate models Cox regression
  # http://www.sthda.com/english/wiki/cox-proportional-hazards-model
  
  
  
  
  return(list(Result=res_all,Level_SNPs=levels_all))
}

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


################## Parameters #####################
cols_to_exclude<-c('Time','Event','ID')



################## Data ###########################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_filtered.Rda')
all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]
all_cause_SNP_filtered$MPV<-as.numeric(all_cause_SNP_filtered$MPV)
all_cause_SNP_filtered$PDW<-as.numeric(all_cause_SNP_filtered$PDW)

load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_MACCE_dataset_filtered.Rda')
MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]
MACCE_SNP_filtered$MPV<-as.numeric(MACCE_SNP_filtered$MPV)
MACCE_SNP_filtered$PDW<-as.numeric(MACCE_SNP_filtered$PDW)

#load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_6year_filtered.Rda')
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_6year_filtered_MAF_10.Rda')
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]
all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)




######################### Remove columns with lots of missings values >300 ###################
#sum(is.na(all_cause_SNP_filtered$Distalembolization)) #623
#cols_to_be_deleted<-colnames(all_cause_SNP_filtered)[colSums(is.na(all_cause_SNP_filtered))>300]
#all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% cols_to_be_deleted]
#MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% cols_to_be_deleted]

num_limit<-round(0.4*nrow(all_cause_SNP_filtered))
cols_to_be_deleted<-colnames(all_cause_SNP_filtered)[colSums(is.na(all_cause_SNP_filtered))>num_limit]
all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% cols_to_be_deleted]


num_limit<-round(0.4*nrow(MACCE_SNP_filtered))
cols_to_be_deleted<-colnames(MACCE_SNP_filtered)[colSums(is.na(MACCE_SNP_filtered))>num_limit]
MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% cols_to_be_deleted]

num_limit<-round(0.4*nrow(all_cause_SNP_filtered_6year))
cols_to_be_deleted<-colnames(all_cause_SNP_filtered_6year)[colSums(is.na(all_cause_SNP_filtered_6year))>num_limit]
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% cols_to_be_deleted]


################## 1. All cause mortality #######################
SNP_cols<-which(grepl("rs",colnames(all_cause_SNP_filtered)))
clinical_cols<-setdiff(colnames(all_cause_SNP_filtered),colnames(all_cause_SNP_filtered)[SNP_cols])
clinical_set<-all_cause_SNP_filtered[,clinical_cols]
snp_set<-all_cause_SNP_filtered[,c(colnames(all_cause_SNP_filtered)[SNP_cols],'Time','Event')]


######### Clinical#
names_clinical<-colnames(clinical_set)
colnames(clinical_set)<-make.names(colnames(clinical_set))
clinical_set$Event<-as.numeric(as.character(clinical_set$Event))
results_univ_cox <- univariate_model_results(clinical_set,'Time','Event',cols_to_exclude)
clinical_covariates<-results_univ_cox[results_univ_cox$`p (LRT)`<0.10,]
save(results_univ_cox,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/Clinical_univariate_results.Rda')
######## SNP #
names_snp<-colnames(snp_set)
snp_set$Event<-as.numeric(as.character(snp_set$Event))
results_univ_cox_snp <- univariate_model_results_SNP(snp_set,'Time','Event',cols_to_exclude)
levels_snp<-results_univ_cox_snp$Level_SNPs
results_univ_cox_snp<-results_univ_cox_snp$Result
snp_covariates<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`<0.10,]
save(results_univ_cox_snp,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_univariate_results.Rda')
save(levels_snp,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_levels.Rda')







################## 2. MACCE #######################
cols_to_exclude<-c('Time','MACCE','ID')
SNP_cols<-which(grepl("rs",colnames(MACCE_SNP_filtered)))
clinical_cols<-setdiff(colnames(MACCE_SNP_filtered),colnames(MACCE_SNP_filtered)[SNP_cols])
clinical_set<-MACCE_SNP_filtered[,clinical_cols]
snp_set<-MACCE_SNP_filtered[,c(colnames(MACCE_SNP_filtered)[SNP_cols],'MACCE','Time')]


######### Clinical
names_clinical<-colnames(clinical_set)
colnames(clinical_set)<-make.names(colnames(clinical_set))
clinical_set$MACCE<-as.numeric(as.character(clinical_set$MACCE))
results_univ_cox <- univariate_model_results(clinical_set,'Time','MACCE',cols_to_exclude)
save(results_univ_cox,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/Clinical_univariate_results.Rda')
######## SNP
names_snp<-colnames(snp_set)
snp_set$MACCE<-as.numeric(as.character(snp_set$MACCE))
results_univ_cox_snp <- univariate_model_results_SNP(snp_set,'Time','MACCE',cols_to_exclude)
levels_snp<-results_univ_cox_snp$Level_SNPs
results_univ_cox_snp<-results_univ_cox_snp$Result


#snp_covariates<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`<0.10,]
save(results_univ_cox_snp,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
save(levels_snp,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')







################## 3. All cause mortality-6year #######################
SNP_cols<-which(grepl("rs",colnames(all_cause_SNP_filtered_6year)))
clinical_cols<-setdiff(colnames(all_cause_SNP_filtered_6year),colnames(all_cause_SNP_filtered_6year)[SNP_cols])
clinical_set<-all_cause_SNP_filtered_6year[,clinical_cols]
snp_set<-all_cause_SNP_filtered_6year[,c(colnames(all_cause_SNP_filtered_6year)[SNP_cols],'Time','Event')]


######### Clinical #########
names_clinical<-colnames(clinical_set)
colnames(clinical_set)<-make.names(colnames(clinical_set))
clinical_set$Event<-as.numeric(as.character(clinical_set$Event))
results_univ_cox <- univariate_model_results(clinical_set,'Time','Event',c('Time','Event'))
clinical_covariates<-results_univ_cox[results_univ_cox$`p (LRT)`<0.10,]
save(results_univ_cox,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/Clinical_univariate_results_MAF_10.Rda')
######## SNP ##################
names_snp<-colnames(snp_set)
snp_set$Event<-as.numeric(as.character(snp_set$Event))
results_univ_cox_snp <- univariate_model_results_SNP(snp_set,'Time','Event',c('Time','Event'))
levels_snp<-results_univ_cox_snp$Level_SNPs
results_univ_cox_snp<-results_univ_cox_snp$Result
snp_covariates<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`<0.10,]
save(results_univ_cox_snp,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_univariate_results_MAF_10.Rda')
save(levels_snp,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_levels_MAF_10.Rda')





