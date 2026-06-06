###################### Script for models comparisons based on paper##########################
################################## Model comparison ###############################
rm(list=ls())
library(survival)
library(survAUC)
library(writexl)
library(timeROC)
library(dplyr)
library(ggplot2)

################## Dataset ################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/Dataset.Rda')
data<-all_cause_SNP_filtered_6year
rm(all_cause_SNP_filtered_6year)
################## Load models ############
load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/Data_driven_Clinical_model.Rda')
data_driven_clinical<-final_cox

load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/Data_driven_SNP_model.Rda')
data_driven_snp<-final_cox

load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/SYNTAX_model.Rda')
syntax_model<-final_cox

load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/SYNTAX_SNP_model.Rda')
syntax_snp_model<-final_cox

load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/SYNTAXII_model.Rda')
syntaxII_model<-final_cox

load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/SYNTAXII_SNP_model.Rda')
syntaxII_snp_model<-final_cox


Models<-list('Data driven clinical'=data_driven_clinical,'Data driven clinical+SNP'=data_driven_snp,
             'SYNTAX'=syntax_model,'SYNTAX+SNP'=syntax_snp_model,'SYNTAXII'=syntaxII_model,'SYNTAXII+SNP'=syntaxII_snp_model)
data$Event<-as.numeric(data$Event)
data$Event<-ifelse(data$Event==2,1,0)




############## 1. C-indexes and iAUCs with 95% CI ################
c_indexes<-c()
iaucs<-c()
names_all<-c()
times<-seq(100,2000,100)
iterations <- 999
n <- nrow(data)
load('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/Dataset.Rda')
data<-all_cause_SNP_filtered_6year
rm(all_cause_SNP_filtered_6year)

data$Event<-as.numeric(data$Event)
data$Event<-ifelse(data$Event==2,1,0)


for(model in names(Models)){
  model_i <- Models[[model]]
  surv1<-Surv(data$Time,data$Event)
  
  c_index <- round(as.numeric(summary(model_i)$concordance[1]),3)
  iauc<-round(AUC.cd(surv1,surv1,lp=predict(model_i),lpnew=predict(model_i),times=times)$iauc,3)
  cs<-c()
  iaucs_all<-c()

  for(i in 1:iterations){
    ids<-sample.int(n, size = n, replace = TRUE)
    data_i<-data[ids,]
    model_j<-coxph(model_i$formula,data=data_i)
    
    c_i<-round(as.numeric(summary(model_j)$concordance[1]),3)
    cs<-c(cs,c_i)
    
    surv1<-Surv(data_i$Time,data_i$Event)
    iauc_i<-round(AUC.cd(surv1,surv1,lp=predict(model_j),lpnew=predict(model_j),times=times)$iauc,3)
    iaucs_all<-c(iaucs_all,iauc_i)
  }
  
  c_CI<-round(as.numeric(quantile(cs,probs=c(0.025,0.975))),3)
  c_f<-paste0(c_index,' (',c_CI[1],' - ',c_CI[2],')')
  c_indexes<-c(c_indexes,c_f)
  
  iauc_CI<-round(as.numeric(quantile(iaucs_all,probs=c(0.025,0.975))),3)
  iauc_f<-paste0(iauc,' (',iauc_CI[1],' - ',iauc_CI[2],')')
  iaucs<-c(iaucs,iauc_f)
  }

res_primary<-data.frame(Models=names(Models),C_index=c_indexes,iAUC=iaucs)
writexl::write_xlsx(res_primary,path='./Results_paper/Primary_Results.xlsx')




############ Remaining a question about the comparison ###############
diff_c<-c()
diff_iauc<-c()
comparisons<-list("first"=c(names(Models)[1],names(Models)[2]),
                  "second"=c(names(Models)[3],names(Models)[4]),
                  "third"=c(names(Models)[5],names(Models)[6]))
comps<-c()

all_diffs_c<-list()
all_diffs_iauc<-list()

for(comp in comparisons){
  model1<-Models[[comp[1]]]
  model2<-Models[[comp[2]]]
  
  surv1<-Surv(data$Time,data$Event)
  
  c_index1 <- round(as.numeric(summary(model1)$concordance[1]),3)
  iauc1<-round(AUC.cd(surv1,surv1,lp=predict(model1),lpnew=predict(model1),times=times)$iauc,3)
  c_index2 <- round(as.numeric(summary(model2)$concordance[1]),3)
  iauc2<-round(AUC.cd(surv1,surv1,lp=predict(model2),lpnew=predict(model2),times=times)$iauc,3) 
  
  diff_c_all<-round(c_index2-c_index1,3)
  diff_iauc_all<-round(iauc2-iauc1,3)
  
  diffs_c<-c()
  diffs_iauc<-c()
  for(i in 1:iterations){
    ids<-sample.int(n, size = n, replace = TRUE)
    data_i<-data[ids,]
    model_j1<-coxph(model1$formula,data=data_i)
    model_j2<-coxph(model2$formula,data=data_i)
    
    
    c_i1<-round(as.numeric(summary(model_j1)$concordance[1]),3)
    c_i2<-round(as.numeric(summary(model_j2)$concordance[1]),3)
    diffs_c<-c(diffs_c,c_i2-c_i1)
    
    
    
    surv1<-Surv(data_i$Time,data_i$Event)
    
    iauc_i1<-round(AUC.cd(surv1,surv1,lp=predict(model_j1),lpnew=predict(model_j1),times=times)$iauc,3)
    iauc_i2<-round(AUC.cd(surv1,surv1,lp=predict(model_j2),lpnew=predict(model_j2),times=times)$iauc,3)
    
    diffs_iauc<-c(diffs_iauc,iauc_i2-iauc_i1)
    
  }
  
  ci_c<-quantile(diffs_c,probs=c(0.025,0.975))
  c_final<-paste0(diff_c_all,' (',round(as.numeric(ci_c[1]),3),'-',round(as.numeric(ci_c[2]),3),')')
  diff_c<-c(diff_c,c_final)
  
  ci_iauc<-quantile(diffs_iauc,probs=c(0.025,0.975))
  iauc_final<-paste0(diff_iauc_all,' (',round(as.numeric(ci_iauc[1]),3),'-',round(as.numeric(ci_iauc[2]),3),')')
  diff_iauc<-c(diff_iauc,iauc_final)
  
  
  comp<-paste0(comp[1],' vs ',comp[2])
  comps<-c(comps,comp)
  
  
  all_diffs_c[[comp]]<-diffs_c
  all_diffs_iauc[[comp]]<-diffs_iauc
}

res_comparisons<-data.frame(Comparisons=comps,C.index.Difference=diff_c,iAUC.Difference=diff_iauc)

#To find p-values
res<-wilcox.test(all_diffs_c$`Data driven clinical vs Data driven clinical+SNP`, mu = 0, alternative = "greater")
p_c<-c()
p_iauc<-c()
for(comp in names(all_diffs_c)){
  res<-wilcox.test(all_diffs_c[[comp]], mu = 0, alternative = "greater")
  p_c_i<-mean(c(all_diffs_c[[comp]]<=0,TRUE))
  
  res<-wilcox.test(all_diffs_iauc[[comp]], mu = 0, alternative = "greater")
  p_iauc_i<-mean(c(all_diffs_iauc[[comp]]<=0,TRUE))
  p_c<-c(p_c,p_c_i)
  p_iauc<-c(p_iauc,p_iauc_i)
}
#x<-all_diffs_c$`Data driven clinical vs Data driven clinical+SNP`

#binom.test(sum(x > 0), length(x), p = 0.5, alternative = "greater")
res_comparisons$P.value.C<-p_c
res_comparisons$P.value.iAUC<-p_iauc
writexl::write_xlsx(res_comparisons,path='C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results_paper/Primary_Results_Comparisons_Bootstrapp.xlsx')

############## 2. Nested model comparison - AIC, BIC, LRTs ##############
### AIC and BIC for each model
names_all<-c()
aics<-c()
bics<-c()
for(model in names(Models)){
  model_i <- Models[[model]]
  aic<-round(AIC(model_i),1)
  bic<-round(BIC(model_i),1)
  
  names_all<-c(names_all,model)
  aics<-c(aics,aic)
  bics<-c(bics,bic)
}
res_1 <-data.frame(Models=names_all,AIC=aics,BIC=bics)
writexl::write_xlsx(res_1,path='./Results_paper/Results_AIC_BIC.xlsx')

#### LRT tests
comparison1<-c('Data driven clinical','SYNTAX','SYNTAXII')
comparison2<-c('Data driven clinical+SNP','SYNTAX+SNP','SYNTAXII+SNP')
comparisons<-c()
chisqs<-c()
pvals<-c()
for(i in 1:3){
  comp1_i<-comparison1[i]
  comp2_i<-comparison2[i]
  
  comparison_i<-paste0(comp1_i,'/',comp2_i)
  
  model1<-Models[[comp1_i]]
  model2<-Models[[comp2_i]]
  
  res<-anova(model1,model2,test="LRT")
  
  
  comparisons<-c(comparisons,comparison_i)
  
  chisqs<-c(chisqs,round(res$Chisq[2],2))
  pvals<-c(pvals,res$`Pr(>|Chi|)`[2])
  
}
res_2<-data.frame(Comparison.Nested = comparisons,Chisq=chisqs,Pr.pvalue=pvals)
writexl::write_xlsx(res_2,path='./Results_paper/Results_Nested_models_LRT.xlsx')



################### 3. Time-depedent evaluation ################
timehorizons<-c(360,1080,1800)
comparisons<-c()
AUC1s_360<-c()
AUC1s_1080<-c()
AUC1s_1800<-c()

AUC2s_360<-c()
AUC2s_1080<-c()
AUC2s_1800<-c()

pvals_360<-c()
pvals_1080<-c()
pvals_1800<-c()
mods<-names(Models)

for(model1_nm in names(Models)){
  model_rest<-mods[!mods %in% model1_nm]
  for(model2_nm in model_rest){
    model1<-Models[[model1_nm]]
    model2<-Models[[model2_nm]]
    roc1 <- timeROC(T=data$Time, delta=data$Event,
                    marker=predict(model1),
                    cause=1,time=timehorizons,
                    iid=TRUE)
    roc2 <- timeROC(T=data$Time, delta=data$Event,
                    marker=predict(model2),
                    cause=1, times=timehorizons,
                    iid=TRUE)
    
    AUC1 <- roc1$AUC
    AUC1_360<-round(as.numeric(AUC1[1]),3)
    AUC1_1080<-round(as.numeric(AUC1[2]),3)
    AUC1_1800<-round(as.numeric(AUC1[3]),3)

    AUCS<-c(AUC1_360,AUC1_1080,AUC1_1800)
    AUCS1_complete<-c()
    for(i in 1:3){
      auc_i <- AUCS[i]
      conf_i<-as.numeric(confint(roc1)$CI_AUC[i,])
      
      auc_f <- paste0(auc_i,' (',round(conf_i[1]/100,3),' - ',round(conf_i[2]/100,3),')')
      AUCS1_complete<-c(AUCS1_complete,auc_f)
    }
    AUC1s_360<-c(AUC1s_360,AUCS1_complete[1])
    AUC1s_1080<-c(AUC1s_1080,AUCS1_complete[2])
    AUC1s_1800<-c(AUC1s_1800,AUCS1_complete[3])

    AUC2 <- roc2$AUC
    AUC2_360<-round(as.numeric(AUC2[1]),3)
    AUC2_1080<-round(as.numeric(AUC2[2]),3)
    AUC2_1800<-round(as.numeric(AUC2[3]),3)

    AUCS<-c(AUC2_360,AUC2_1080,AUC2_1800)
    AUCS2_complete<-c()
    for(i in 1:3){
      auc_i <- AUCS[i]
      conf_i<-as.numeric(confint(roc2)$CI_AUC[i,])
      
      auc_f <- paste0(auc_i,' (',round(conf_i[1]/100,3),' - ',round(conf_i[2]/100,3),')')
      AUCS2_complete<-c(AUCS2_complete,auc_f)
    }
    
    
    AUC2s_360<-c(AUC2s_360,AUCS2_complete[1])
    AUC2s_1080<-c(AUC2s_1080,AUCS2_complete[2])
    AUC2s_1800<-c(AUC2s_1800,AUCS2_complete[3])

    test <- compare(
      roc1,
      roc2,
      adjusted = TRUE   # recommended (accounts for correlation)
    )
    
    p_vals<-round(as.numeric(test$p_values_AUC[2,]),3)
    pvals_360<-c(pvals_360,p_vals[1])
    pvals_1080<-c(pvals_1080,p_vals[2])
    pvals_1800<-c(pvals_1800,p_vals[3])

    comparisons<-c(comparisons,paste0(model1_nm,' vs ',model2_nm))
    mods<-mods[!mods %in% model1_nm]
  }
}

res_time_ROC<-data.frame(Comparison=comparisons,AUC1_1year=AUC1s_360,AUC2_1year=AUC2s_360,pval.1year=pvals_360,
                         AUC1_3year=AUC1s_1080,AUC2_3year=AUC2s_1080,pval.3year=pvals_1080,
                         AUC1_5year=AUC1s_1800,AUC2_5year=AUC2s_1800,pval.5year=pvals_1800)
writexl::write_xlsx(res_time_ROC,path='./Results_paper/Results_Time_depend_ROC_res.xlsx')




################ Plot ROC for 1-year, 3-year and 5-year #############
timehorizons <- c(360, 1080, 1800)  # 1y, 3y, 5y (your units)

# Helper: compute timeROC once per model and return long ROC-point data
roc_points_for_model <- function(model, model_name, data, times, cause = 1) {
  roc <- timeROC(
    T      = data$Time,
    delta  = data$Event,             # must be 0/1 with 1=event of interest
    marker = predict(model, type="lp"),
    cause  = cause,
    times  = times,
    iid    = FALSE                   # not needed for plotting
  )
  
  # roc$FP and roc$TP are matrices: rows = thresholds, cols = times
  # Convert to long format (one row = one point on ROC curve)
  df <- data.frame(
    FPR = as.vector(roc$FP),
    TPR = as.vector(roc$TP),
    time = rep(roc$times, each = nrow(roc$FP)),
    Model = model_name
  )
  
  # remove NAs (sometimes appear at ends)
  df %>% filter(is.finite(FPR), is.finite(TPR))
}

# Build the combined ROC points dataframe for ALL models
df_roc_all <- bind_rows(lapply(names(Models), function(nm) {
  roc_points_for_model(Models[[nm]], nm, data, timehorizons, cause = 1)
}))

get_auc_labels <- function(model, model_name, data, times, cause = 1) {
  roc <- timeROC(
    T      = data$Time,
    delta  = data$Event,
    marker = predict(model, type = "lp"),
    cause  = cause,
    times  = times,
    iid    = TRUE
  )
  
  auc  <- roc$AUC
  ci   <- confint(roc)$CI_AUC  # matrix: rows=time, cols=lower/upper
  
  labels <- paste0(
    model_name, " — ",
    round(auc, 3),
    " (",
    round(ci[,1]/100, 3), "–",
    round(ci[,2]/100, 3), ")"
  )
  
  data.frame(
    Model = model_name,
    time  = times,
    Label = labels
  )
}

# Build label table for all models
label_table <- do.call(rbind, lapply(names(Models), function(nm) {
  get_auc_labels(Models[[nm]], nm, data, timehorizons)
}))

df_roc_all <- df_roc_all %>%
  left_join(label_table, by = c("Model", "time"))

plot_roc_time <- function(df_roc, title_txt) {
  ggplot(df_roc, aes(x = FPR, y = TPR, color = Label)) +
    geom_line(size=1) +
    geom_abline(slope=1, intercept=0, linetype="dashed") +
    labs(
         x = "False Positive Rate (1-Specificity)",
         y = "True Positive Rate (Sensitivity)") +
    theme_bw() +
    theme(
      legend.position = c(0.6, 0.1),
      legend.background = element_rect(fill="white", color="black"),
      legend.text = element_text(size=10, face="bold"),
      legend.title = element_blank(),
      axis.title = element_text(size=14, face="bold"),
      axis.text = element_text(size=12, face="bold"),
      plot.title = element_text(size=16, face="bold", hjust=0.5)
    )
}

library(patchwork)



models_names<-unique(df_roc_all$Model)

df_roc_1y <- df_roc_all %>% filter(time == timehorizons[1],Model %in% c("Data driven clinical","Data driven clinical+SNP"))
p1 <- plot_roc_time(df_roc_1y)
df_roc_1y_syntax <- df_roc_all %>% filter(time == timehorizons[1],Model %in% c("SYNTAX","SYNTAX+SNP"))
p1_syntax <- plot_roc_time(df_roc_1y_syntax)
df_roc_1y_syntaxII <- df_roc_all %>% filter(time == timehorizons[1],Model %in% c("SYNTAXII","SYNTAXII+SNP"))
p1_syntaxII <- plot_roc_time(df_roc_1y_syntaxII)



xlab <- "False Positive Rate (1-Specificity)"
ylab <- "True Positive Rate (Sensitivity)"

p1a <- p1 + labs(x = NULL, y = ylab)
p2a <- p1_syntax + labs(x = xlab, y = NULL)
p3a <- p1_syntaxII + labs(x = NULL, y = NULL)
p_all<-p1a | p2a | p3a
library(tidyverse)
tiff('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results_paper/ROC_curves_1year_all.jpeg',units="in",width=16,height=7,res=300)
p_all
dev.off()


df_roc_3y <- df_roc_all %>% filter(time == timehorizons[2],Model %in% c("Data driven clinical","Data driven clinical+SNP"))
p3 <- plot_roc_time(df_roc_3y)
df_roc_3y_syntax <- df_roc_all %>% filter(time == timehorizons[2],Model %in% c("SYNTAX","SYNTAX+SNP"))
p3_syntax <- plot_roc_time(df_roc_3y_syntax)
df_roc_3y_syntaxII <- df_roc_all %>% filter(time == timehorizons[2],Model %in% c("SYNTAXII","SYNTAXII+SNP"))
p3_syntaxII <- plot_roc_time(df_roc_3y_syntaxII)


xlab <- "False Positive Rate (1-Specificity)"
ylab <- "True Positive Rate (Sensitivity)"

p1a <- p3 + labs(x = NULL, y = ylab)
p2a <- p3_syntax + labs(x = xlab, y = NULL)
p3a <- p3_syntaxII + labs(x = NULL, y = NULL)
p_all<-p1a | p2a | p3a
#library(tidyverse)
tiff('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results_paper/ROC_curves_3year_all.jpeg',units="in",width=16,height=7,res=300)
p_all
dev.off()




df_roc_5y <- df_roc_all %>% filter(time == timehorizons[3],Model %in% c("Data driven clinical","Data driven clinical+SNP"))
p5 <- plot_roc_time(df_roc_5y)
df_roc_5y_syntax <- df_roc_all %>% filter(time == timehorizons[3],Model %in% c("SYNTAX","SYNTAX+SNP"))
p5_syntax <- plot_roc_time(df_roc_5y_syntax)
df_roc_5y_syntaxII <- df_roc_all %>% filter(time == timehorizons[3],Model %in% c("SYNTAXII","SYNTAXII+SNP"))
p5_syntaxII <- plot_roc_time(df_roc_5y_syntaxII)
p1a <- p5 + labs(x = NULL, y = ylab)
p2a <- p5_syntax + labs(x = xlab, y = NULL)
p3a <- p5_syntaxII + labs(x = NULL, y = NULL)
p_all<-p1a | p2a | p3a
#library(tidyverse)
tiff('C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results_paper/ROC_curves_5year_all.jpeg',units="in",width=16,height=7,res=300)
p_all
dev.off()

p1 <- plot_roc_time(df_roc_1y)
p3 <- plot_roc_time(df_roc_3y)
p5 <- plot_roc_time(df_roc_5y)
library(tidyverse)
tiff('./Results_paper/ROC_curves_1year.jpeg',units="in",width=10,height=7,res=300)
p1
dev.off()

tiff('./Results_paper/ROC_curves_3year.jpeg',units="in",width=10,height=7,res=300)
p3
dev.off()

tiff('./Results_paper/ROC_curves_5year.jpeg',units="in",width=10,height=7,res=300)
p5
dev.off()


############################ PLOT AUCs over time ####################
# 10 time points between 360 and 1800
times_grid <- as.numeric(seq(360, 2160, 120))

# Build a long dataframe with AUC(t) for each model
df_auc <- bind_rows(lapply(names(Models), function(nm) {
  m <- Models[[nm]]
  
  roc <- timeROC(
    T      = data$Time,
    delta  = data$Event,
    marker = predict(m, type = "lp"),
    cause  = 1,
    times  = times_grid,
    iid    = TRUE
  )
  
  data.frame(
    time  = roc$times,
    AUC   = as.numeric(roc$AUC),
    Model = nm
  )
})) %>%
  filter(is.finite(AUC), is.finite(time))

df_auc$time<-df_auc$time/360
# Plot AUC over time with your styling
p_auc <- ggplot(df_auc, aes(x = time, y = AUC, color = Model)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50", size = 0.8) +
  scale_y_continuous(limits = c(0.2, 1), breaks = seq(0, 1, by = 0.2)) +
  scale_x_continuous(breaks = c(1, 2,3,4,5,6)) +
  labs(
    x = "Time (years)",
    y = "AUC"
  ) +
  theme_bw() +
  theme(
    legend.position = c(0.7, 0.2),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.text = element_text(size = 14, face = "bold"),
    legend.title = element_blank(),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  )

tiff('./Results_paper/ROC_curves_overtime_years.jpeg',units="in",width=10,height=7,res=300)
p_auc
dev.off()



######################### Kaplan Meier--- for SNPs only?  Is anything that we need to do?##########
snp_list<-c()
preds1<-names(Models[[names(Models)[2]]]$coefficients)
preds2<-names(Models[[names(Models)[4]]]$coefficients)
preds3<-names(Models[[names(Models)[6]]]$coefficients)

snps_1<-preds1[grepl("rs",preds1)]
snps_2<-preds2[grepl("rs",preds2)]
snps_3<-preds3[grepl("rs",preds3)]

snp_list<-c(snps_1,snps_2,snps_3)
table(snp_list)


# rs115688201, rs120413311, rs22526411, rs25691901, rs95152031
snps_to_check<-c('rs115688201', 'rs120413311', 'rs22526411', 'rs25691901', 'rs95152031')
snps_to_check %in% snps_1
snps_to_check %in% snps_2
snps_to_check %in% snps_3


table(data$rs11568820)
table(data$rs9515203)






library(ggsurvfit)
library(ggsurvfit)
library("survminer")

KM_plot <-function(dataset,time_col,event_col,factor_col,labels_factor){
  
  surv_obj <- Surv(dataset[[time_col]], dataset[[event_col]])
  
  if(!is.na(factor_col)){
    km <- survfit(surv_obj ~ dataset[[factor_col]],
                  data = dataset,
                  type = 'kaplan-meier')
    num_levels <- length(unique(dataset[[factor_col]])) # Count unique levels
    dynamic_palette <- scales::hue_pal()(num_levels)
    
    plt <- ggsurvplot(km, data = dataset, 
                      conf.int = FALSE, risk.table = TRUE, tables.theme = theme_cleantable(), 
                      ggtheme = theme_minimal(), palette = dynamic_palette,
                      legend.labs =labels_factor,
                      ylim = c(0.70,1),
                      xlim = c(0,2000),
                      fontsize = 6,
                      font.y = c(25, "bold"),
                      font.x = c(25, "bold"),
                      font.caption = c(20, "bold"), 
                      font.legend = c(20, "bold"), 
                      font.tickslab = c(20, "bold"),                     
                      xlab = 'Time in Days')
    plt
    
  }
  else{
    km <- survfit(surv_obj ~ 1,
                  data = dataset,
                  type = 'kaplan-meier')
    
    plt <- ggsurvplot(km, data = dataset, 
                      conf.int = FALSE, risk.table = "abs_pct", tables.theme = theme_cleantable(), 
                      ggtheme = theme_minimal(), palette = c('royalblue'),
                      ylim = c(0.80,1),
                      xlim=c(0,2000),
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



load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_levels.Rda')
levels_1<-levels_snp[["rs12041331"]]
levels_2<-levels_snp[["rs2252641"]]
levels_3<-levels_snp[["rs2569190"]]



plot1<-KM_plot(data,'Time','Event',"rs12041331",levels_1)
test_results <- KM_survival(data, 'Time', 'Event', "rs12041331")

tiff('./Results_paper/KM_rs12041331.jpeg',units="in",width=15,height=7,res=300)
plot1
dev.off()




test_results <- KM_survival(data, 'Time', 'Event', "rs2252641")
plot2<-KM_plot(data,'Time','Event',"rs2252641",levels_2)
tiff('./Results_paper/KM_rs2252641.jpeg',units="in",width=15,height=7,res=300)
plot2
dev.off()


test_results <- KM_survival(data, 'Time', 'Event', "rs2569190")
plot3<-KM_plot(data,'Time','Event',"rs2569190",levels_3)
tiff('./Results_paper/KM_rs2569190.jpeg',units="in",width=15,height=7,res=300)
plot3
dev.off()



int1<-interaction(ifelse(data$rs12041331==1,levels_1[2],levels_1[1]),ifelse(data$rs2252641==1,levels_2[2],levels_2[1]))
int2<-interaction(ifelse(data$rs12041331==1,levels_1[2],levels_1[1]),ifelse(data$rs2569190==1,levels_3[2],levels_3[1]))
int3<-interaction(ifelse(data$rs2252641==1,levels_2[2],levels_2[1]),ifelse(data$rs2569190==1,levels_3[2],levels_3[1]))
data$Int1<-int1
data$Int2<-int2
data$Int3<-int3


level_wanted<-c()
for(lev in levels(int1)){
  r<-strsplit(lev,split="\\.")[[1]]
  lev_i<-paste0(r[1],' + ',r[2])
  level_wanted<-c(level_wanted,lev_i)
}
test_results <- KM_survival(data, 'Time', 'Event', "Int1")
pairwise_survdiff(
  Surv(Time, Event) ~ Int1,
  data = data,
  p.adjust.method = "none"  # or "bonferroni"
)
plot4<-KM_plot(data,'Time','Event',"Int1",level_wanted)
tiff('./Results_paper/KM_rs12041331_rs2252641.jpeg',units="in",width=15,height=7,res=300)
plot4
dev.off()



level_wanted<-c()
for(lev in levels(int2)){
  r<-strsplit(lev,split="\\.")[[1]]
  lev_i<-paste0(r[1],' + ',r[2])
  level_wanted<-c(level_wanted,lev_i)
}
test_results <- KM_survival(data, 'Time', 'Event', "Int2")
pairwise_survdiff(
  Surv(Time, Event) ~ Int2,
  data = data,
  p.adjust.method = "none"  # or "bonferroni"
)
plot5<-KM_plot(data,'Time','Event',"Int2",level_wanted)
tiff('./Results_paper/KM_rs12041331_rs2569190.jpeg',units="in",width=15,height=7,res=300)
plot5
dev.off()


level_wanted<-c()
for(lev in levels(int3)){
  r<-strsplit(lev,split="\\.")[[1]]
  lev_i<-paste0(r[1],' + ',r[2])
  level_wanted<-c(level_wanted,lev_i)
}
test_results <- KM_survival(data, 'Time', 'Event', "Int3")
pairwise_survdiff(
  Surv(Time, Event) ~ Int3,
  data = data,
  p.adjust.method = "none"  # or "bonferroni"
)
plot6<-KM_plot(data,'Time','Event',"Int3",level_wanted)
tiff('./Results_paper/KM_rs2252641_rs2569190.jpeg',units="in",width=15,height=7,res=300)
plot6
dev.off()




surv_obj <- Surv(data[['Time']], data[['Event']])

km01 <- survfit(surv_obj ~ data[["rs2569190"]],
                  data = data,
                  type = 'kaplan-meier')

summary(survfit(Surv(Time, Event) ~ rs2569190, data=data))

km_sum<-summary(km01, times = c(360,1080,1800))
data.frame(
  Time = km_sum$time,
  Group = km_sum$strata,
  CumInc = round(1 - km_sum$surv, 3),
  LowerCI = round(1 - km_sum$upper, 3),
  UpperCI = round(1 - km_sum$lower, 3)
)
