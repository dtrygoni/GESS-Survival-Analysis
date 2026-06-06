############################# Code for Kaplan Meier - Statistics: Clinical ########################
rm(list=ls())
########## Libraries ###########
library(knitr)
library(reshape2)
library(psych)
library(ggplot2)
library(ggExtra)
library(ggthemes)
library(dplyr)
library(arsenal)
library(kableExtra)
library(readxl)
library(survival)
library(ggplot2)
library(ggExtra)
library(ggpubr)
library(ggsurvfit)
library("survminer")
library(coin)
library(pec)



########### Functions #############
#KM ANALYSIS
KM_survival <-function(dataset,time_col,event_col,factor_col){
  
  surv_obj <- Surv(dataset[[time_col]], dataset[[event_col]])
  if(!is.na(factor_col)){
    result<-list()
    
    km01 <- survfit(surv_obj ~ dataset[[factor_col]],
                    data = dataset,
                    type = 'kaplan-meier')
    
    ###### Logrank test #######################
    formula<-as.formula(paste('surv_obj ~',factor_col))
    
    if(length(levels(dataset[[factor_col]]))>1){
      result$logrank<-survdiff(formula,
                               data = dataset)
      ###### Breslow and Tarone-Ware test ###########
      result$breslow<-coin::logrank_test(formula,
                                         data = dataset,
                                         type = "Gehan-Breslow")
      
      result$tarone_ware<-coin::logrank_test(formula,
                                             data = dataset,
                                             type = "Tarone-Ware")
    }else{
      result$logrank<-NULL
      result$breslow<-NULL
      result$tarone_ware<-NULL
    }
    return(result)
  }
  else{
    km01 <- survfit(surv_obj ~ 1,
                    data = dataset,
                    type = 'kaplan-meier')
    return(summary(km01))
  }
}
KM_plot <-function(dataset,time_col,event_col,factor_col,labels_factor){
  
  surv_obj <- Surv(dataset[[time_col]], dataset[[event_col]])
  
  if(!is.na(factor_col)){
    km <- survfit(surv_obj ~ dataset[[factor_col]],
                  data = dataset,
                  type = 'kaplan-meier')
    num_levels <- length(unique(dataset[[factor_col]])) # Count unique levels
    dynamic_palette <- scales::hue_pal()(num_levels)
    
    plt <- ggsurvplot(km, data = dataset, 
                      conf.int = TRUE, risk.table = "abs_pct", tables.theme = theme_cleantable(), 
                      ggtheme = theme_minimal(), palette = dynamic_palette,
                      legend.labs =labels_factor,
                      ylim = c(0.70,1),
                      fontsize = 6,
                      font.main = c(30, "bold"),
                      font.y = c(25, "bold"),
                      font.x = c(25, "bold"),
                      font.caption = c(20, "bold"), 
                      font.legend = c(20, "bold"), 
                      font.tickslab = c(20, "bold"),                     
                      xlab = 'Time in Days',
                      title = paste('Survival Curves for levels of',factor_col))
    plt
    
  }
  else{
    km <- survfit(surv_obj ~ 1,
                  data = dataset,
                  type = 'kaplan-meier')
    
    plt <- ggsurvplot(km, data = dataset, 
                      conf.int = TRUE, risk.table = "abs_pct", tables.theme = theme_cleantable(), 
                      ggtheme = theme_minimal(), palette = c('royalblue'),
                      ylim = c(0.80,1),
                      fontsize = 6,
                      font.main = c(30, "bold"),
                      font.y = c(25, "bold"),
                      font.x = c(25, "bold"),
                      font.caption = c(20, "bold"), 
                      font.legend = c(20, "bold"), 
                      font.tickslab = c(20, "bold"),                     
                      title = 'Survival Curve for Death', xlab = 'Time in Days')
  }
  
  
  
}
summarize_survival_KM_tests <- function(dataset, time_col, event_col,factor_columns) {
  # Identify categorical columns
  
  # Initialize an empty list to collect results
  results_list <- list()
  
  # Loop through each factor column and apply KM_survival
  for (factor_col in factor_columns) {
    test_results <- KM_survival(dataset, time_col, event_col, factor_col)
    
    # Extract p-values or test statistics as needed
    logrank_p <- if (!is.null(test_results$logrank)) {test_results$logrank$pvalue }else{ NA}
    logrank_chi2 <- if (!is.null(test_results$logrank)) {test_results$logrank$chisq} else {NA}
    
    breslow_z <- if (!is.null(test_results$breslow)) {coin::statistic(test_results$breslow)}else {NA}
    breslow_p <- if (!is.null(test_results$breslow)) {coin::pvalue(test_results$breslow) }else {NA} # test statistic -- @statistic@teststatistic
    
    tarone_ware_z <- if (!is.null(test_results$tarone_ware)) {coin::statistic(test_results$tarone_ware)}else {NA}
    tarone_ware_p <- if (!is.null(test_results$tarone_ware)) {coin::pvalue(test_results$tarone_ware)} else {NA}
    
    # Store results in a data frame row
    results_list[[factor_col]] <- data.frame(
      Variable= factor_col,
      `Mantel-Haenszel_Log_Rank_chi-sqaure` = logrank_chi2,
      `Mantel-Haenszel_Log_Rank_p` = logrank_p,
      `Gehan_Breslow_Z` = breslow_z,
      `Gehan_Breslow_p` = breslow_p,
      `Tarone_Ware_Z` = tarone_ware_z,
      `Tarone_Ware_p` = tarone_ware_p
    )
  }
  final_table <- do.call(rbind, results_list)
  rownames(final_table)<-c()
  return(final_table)
  
}



########## Data ##############
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/Clinical_dataset.Rda')
load("C:/Users/30697/Desktop/PhD/Working/Survival/Data/Allcausemortalify_data.Rda")
load("C:/Users/30697/Desktop/PhD/Code/Database_engineering/MACCE_survival_data.Rda")

all_cause<-full_join(x=clinical_data,y=survival_dataset_death,by="ID")
all_cause<-all_cause[!is.na(all_cause$Event),]

MACCE_clinical<-full_join(x=clinical_data,y=survival_dataset_MACCE,by="ID")
MACCE_clinical<-MACCE_clinical[!is.na(MACCE_clinical$MACCE),]

MACCE_clinical$MACCE<-as.factor(MACCE_clinical$MACCE)
all_cause$Event<-as.factor(all_cause$Event)

all_cause$`number of diseased vessels`<-as.factor(all_cause$`number of diseased vessels`)
all_cause$WorstTIMIflow<-as.factor(all_cause$WorstTIMIflow)

MACCE_clinical$`number of diseased vessels`<-as.factor(MACCE_clinical$`number of diseased vessels`)
MACCE_clinical$WorstTIMIflow<-as.factor(MACCE_clinical$WorstTIMIflow)


######### Pipeline ################


################### 1. All cause mortality ############################################################
#### Different survival set - different Event column

## Factor columns ##

#Names #
factor_columns_clinical<-colnames(all_cause)[which(sapply(all_cause, is.factor))]
numerical_columns_clinical<-setdiff(colnames(all_cause),factor_columns_clinical)
numerical_columns_clinical<-numerical_columns_clinical[!numerical_columns_clinical %in% c("ID","Time")]



all_cause$Event<-as.numeric(all_cause$Event)
names_dataset <-names(all_cause)
names(all_cause) <- make.names(names(all_cause))
factor_columns_clinical <- factor_columns_clinical[! factor_columns_clinical %in% c('ID','Event')]


results_factor <-summarize_survival_KM_tests(all_cause,'Time','Event',make.names(factor_columns_clinical))
results_factor$Variable<-factor_columns_clinical
results_factor[2:7]<-round(results_factor[2:7],3)


##Numerical columns##
#numerical_columns_clinical<-setdiff(colnames(all_cause),make.names(factor_columns_clinical))
numerical_columns_clinical<-numerical_columns_clinical[!numerical_columns_clinical %in% c("culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM", "number.of.stents.in.culprit.vessels",
                                                                                          "Time","Event","ID")]
converted_set<-all_cause
for(col in make.names(numerical_columns_clinical)){
  converted_set[,col]<-cut(
    converted_set[,col],
    breaks = quantile(converted_set[,col], probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
    include.lowest = TRUE,
    labels = c("0", "1", "2")
  )
}
results_numerical<-summarize_survival_KM_tests(converted_set,'Time','Event',make.names(numerical_columns_clinical))
results_numerical$Variable<-numerical_columns_clinical
results_numerical[2:7]<-round(results_numerical[2:7],3)


results_KM<-rbind(results_factor,results_numerical)
write.csv(results_KM,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/Kaplan_Meier_Results_Clinical_Allcausemortality.csv',row.names=FALSE)





################### 2. MACCE ############################################################
#### Different survival set - different Event column

## Factor columns ##

#Names #
factor_columns_clinical<-colnames(MACCE_clinical)[which(sapply(MACCE_clinical, is.factor))]
numerical_columns_clinical<-setdiff(colnames(MACCE_clinical),factor_columns_clinical)
numerical_columns_clinical<-numerical_columns_clinical[!numerical_columns_clinical %in% c("ID","Time")]



MACCE_clinical$MACCE<-as.numeric(MACCE_clinical$MACCE)
names_dataset <-names(MACCE_clinical)
names(MACCE_clinical) <- make.names(names(MACCE_clinical))
factor_columns_clinical <- factor_columns_clinical[! factor_columns_clinical %in% c('ID','MACCE')]


results_factor <-summarize_survival_KM_tests(MACCE_clinical,'Time','MACCE',make.names(factor_columns_clinical))
results_factor$Variable<-factor_columns_clinical
results_factor[2:7]<-round(results_factor[2:7],3)


##Numerical columns##
#numerical_columns_clinical<-setdiff(colnames(all_cause),make.names(factor_columns_clinical))
numerical_columns_clinical<-numerical_columns_clinical[!numerical_columns_clinical %in% c("culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM", "number.of.stents.in.culprit.vessels",
                                                                                          "Time","MACCE","ID")]
converted_set<-MACCE_clinical
for(col in make.names(numerical_columns_clinical)){
  converted_set[,col]<-cut(
    converted_set[,col],
    breaks = quantile(converted_set[,col], probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
    include.lowest = TRUE,
    labels = c("0", "1", "2")
  )
}
results_numerical<-summarize_survival_KM_tests(converted_set,'Time','MACCE',make.names(numerical_columns_clinical))
results_numerical$Variable<-numerical_columns_clinical
results_numerical[2:7]<-round(results_numerical[2:7],3)


results_KM<-rbind(results_factor,results_numerical)
write.csv(results_KM,file='C:/Users/30697/Desktop/PhD/Working/Survival/Results/Kaplan_Meier_Results_Clinical_MACCE.csv',row.names=FALSE)



