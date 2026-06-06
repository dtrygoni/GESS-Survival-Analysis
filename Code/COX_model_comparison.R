################################## Model comparison ###############################
rm(list=ls())
library(survival)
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


dataset<-data
p_vals_res<-c()
for(name in names(Models)){
  model<-Models[[name]]
  test.res<-cox.zph(model)
  p_vals_res<-c(p_vals_res,test.res$table['GLOBAL','p'])
}

# All p-valus for schoenfilds residulas are over .05 --> Excellent
#rm(final_cox)

####### 1. AIC/BIC/C-index ##########
names_all<-c()
c_indexes<-c()
aics<-c()
bics<-c()
for(model in names(Models)){
  model_i <- Models[[model]]
  c_index <- round(as.numeric(summary(model_i)$concordance[1]),3)
  aic<-round(AIC(model_i),1)
  bic<-round(BIC(model_i),1)
  
  names_all<-c(names_all,model)
  c_indexes<-c(c_indexes,c_index)
  aics<-c(aics,aic)
  bics<-c(bics,bic)
}
res_1 <-data.frame(Models=names_all,Concordance=c_indexes,AIC=aics,BIC=bics)



###### 2. Nested comparison ###########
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



########## Not-nested models: Time-depend AUC ################
library(timeROC)
library(survival)
data$Event<-as.numeric(data$Event)
data$Event<-ifelse(data$Event==2,1,0)

comparisons<-c()
AUC1s_360<-c()
AUC1s_720<-c()
AUC1s_1080<-c()
AUC1s_1440<-c()
AUC1s_1800<-c()
AUC1s_2160<-c()

AUC2s_360<-c()
AUC2s_720<-c()
AUC2s_1080<-c()
AUC2s_1440<-c()
AUC2s_1800<-c()
AUC2s_2160<-c()

pvals_360<-c()
pvals_720<-c()
pvals_1080<-c()
pvals_1440<-c()
pvals_1800<-c()
pvals_2160<-c()
mods<-names(Models)

for(model1_nm in names(Models)){
  model_rest<-mods[!mods %in% model1_nm]
  for(model2_nm in model_rest){
    model1<-Models[[model1_nm]]
    model2<-Models[[model2_nm]]
    roc1 <- timeROC(T=data$Time, delta=data$Event,
                    marker=predict(model1),
                    cause=1,time=c(360,720,1080,1440,1800,2160),
                    iid=TRUE)
    roc2 <- timeROC(T=data$Time, delta=data$Event,
                    marker=predict(model2),
                    cause=1, times=c(360,720,1080,1440,1800,2160),
                    iid=TRUE)
    
    AUC1 <- roc1$AUC
    AUC1_360<-round(as.numeric(AUC1[1]),3)
    AUC1_720<-round(as.numeric(AUC1[2]),3)
    AUC1_1080<-round(as.numeric(AUC1[3]),3)
    AUC1_1440<-round(as.numeric(AUC1[4]),3)
    AUC1_1800<-round(as.numeric(AUC1[5]),3)
    AUC1_2160<-round(as.numeric(AUC1[6]),3)
    
    AUCS<-c(AUC1_360,AUC1_720,AUC1_1080,AUC1_1440,AUC1_1800,AUC1_2160)
    AUCS1_complete<-c()
    for(i in 1:6){
      auc_i <- AUCS[i]
      conf_i<-as.numeric(confint(roc1)$CI_AUC[i,])
      
      auc_f <- paste0(auc_i,' (',round(conf_i[1]/100,3),' - ',round(conf_i[2],3),')')
      AUCS1_complete<-c(AUCS1_complete,auc_f)
    }
    AUC1s_360<-c(AUC1s_360,AUCS1_complete[1])
    AUC1s_720<-c(AUC1s_720,AUCS1_complete[2])
    AUC1s_1080<-c(AUC1s_1080,AUCS1_complete[3])
    AUC1s_1440<-c(AUC1s_1440,AUCS1_complete[4])
    AUC1s_1800<-c(AUC1s_1800,AUCS1_complete[5])
    AUC1s_2160<-c(AUC1s_2160,AUCS1_complete[6])
    
    AUC2 <- roc2$AUC
    AUC2_360<-round(as.numeric(AUC2[1]),3)
    AUC2_720<-round(as.numeric(AUC2[2]),3)
    AUC2_1080<-round(as.numeric(AUC2[3]),3)
    AUC2_1440<-round(as.numeric(AUC2[4]),3)
    AUC2_1800<-round(as.numeric(AUC2[5]),3)
    AUC2_2160<-round(as.numeric(AUC2[6]),3)
    
    AUCS<-c(AUC2_360,AUC2_720,AUC2_1080,AUC2_1440,AUC2_1800,AUC2_2160)
    AUCS2_complete<-c()
    for(i in 1:6){
      auc_i <- AUCS[i]
      conf_i<-as.numeric(confint(roc2)$CI_AUC[i,])
      
      auc_f <- paste0(auc_i,' (',round(conf_i[1]/100,3),' - ',round(conf_i[2]/100,3),')')
      AUCS2_complete<-c(AUCS2_complete,auc_f)
    }
    
    
    AUC2s_360<-c(AUC2s_360,AUCS2_complete[1])
    AUC2s_720<-c(AUC2s_720,AUCS2_complete[2])
    AUC2s_1080<-c(AUC2s_1080,AUCS2_complete[3])
    AUC2s_1440<-c(AUC2s_1440,AUCS2_complete[4])
    AUC2s_1800<-c(AUC2s_1800,AUCS2_complete[5])
    AUC2s_2160<-c(AUC2s_2160,AUCS2_complete[6])
    
    test <- compare(
      roc1,
      roc2,
      adjusted = TRUE   # recommended (accounts for correlation)
    )
    
    p_vals<-round(as.numeric(test$p_values_AUC[1,]),3)
    pvals_360<-c(pvals_360,p_vals[1])
    pvals_720<-c(pvals_720,p_vals[2])
    pvals_1080<-c(pvals_1080,p_vals[3])
    pvals_1440<-c(pvals_1440,p_vals[4])
    pvals_1800<-c(pvals_1800,p_vals[5])
    pvals_2160<-c(pvals_2160,p_vals[6])
    
    comparisons<-c(comparisons,paste0(model1_nm,' vs ',model2_nm))
    mods<-mods[!mods %in% model1_nm]
  }
}



res_auc<-data.frame(Comparisons=comparisons, `AUC(1): 1-year`=AUC1s_360,`AUC(2):1-year`=AUC2s_360,`p-value:1-year`=pvals_360,
                    `AUC(1):2-year`=AUC1s_720,`AUC(2):2-year`=AUC2s_720,`p-value:2-year`=pvals_720,
                    `AUC(1):3-year`=AUC1s_1080,`AUC(2):3-year`=AUC2s_1080,`p-value:3-year`=pvals_1080,
                    `AUC(1):4-year`=AUC1s_1440,`AUC(2):4-year`=AUC2s_1440,`p-value:4-year`=pvals_1440,
                    `AUC(1):5-year`=AUC1s_1800,`AUC(2):5-year`=AUC2s_1800,`p-value:5-year`=pvals_1800,
                    `AUC(1):6-year`=AUC1s_2160,`AUC(2):6-year`=AUC2s_2160,`p-value:6-year`=pvals_2160)


library(writexl)
writexl::write_xlsx(res_auc,path='C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/Time_AUC_ROC_res.xlsx')
writexl::write_xlsx(res_1,path='C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/AIC_BIC_C_res.xlsx')
writexl::write_xlsx(res_2,path='C:/Users/30697/Desktop/PhD/Working/Survival/Code/Results/LRT_nested.xlsx')













#################### Compare C models ###########
library(compareC)
comparisons<-c()
pvals<-c()
zscores<-c()
c1s<-c()
c2s<-c()
mods<-names(Models)
for(model1_nm in names(Models)){
  model_rest<-mods[!mods %in% model1_nm]
  for(model2_nm in model_rest){
    model1<-Models[[model1_nm]]
    model2<-Models[[model2_nm]]
    
    res<-compareC(data$Time,data$Event,-predict(model1),-predict(model2))
    zscores<-c(zscores,round(res$zscore,2))
    pvals<-c(pvals,round(res$pval,3))
    
    c1s<-c(c1s,res$est.c[1])
    c2s<-c(c2s,res$est.c[2])
    comparisons<-c(comparisons,paste0(model1_nm,' vs ',model2_nm))
    mods<-mods[!mods %in% model1_nm]
  }
}
res_C_models<-data.frame(Comparison=comparisons,Z.score=zscores,P.val=pvals,C1=round(c1s,3),C2=round(c2s,3))
############### integrated AUC of roc ##############
library(survAUC)
IntAUC(AUC_CD$auc,AUC_CD$times,runif(length(times),0,1),median(times),auc.type="cumulative")




times<-seq(300,2000,100)
iAUC_calculation<- function(model,times,data){
  surv1<-Surv(data$Time,data$Event)
  AUC_CD<-AUC.cd(surv1,surv1,predict(model),predict(model),times)
  km <- survfit(Surv(Time, Event) ~ 1, data = data)
  S_t <- summary(km, times = times, extend = TRUE)$surv
  IAUC_cum <- IntAUC(
    AUC   = AUC_CD$auc,
    times = AUC_CD$times,
    S     = S_t,
    tmax  = 2000,
    auc.type = "cumulative"
  )
  return(round(IAUC_cum,3))
}

# Compute ΔiAUC on a dataset (helper)
delta_iAUC <- function(d,model1,model2) {
  # Fit both models inside the bootstrap replicate (includes model-fit uncertainty)
  m1 <- coxph(model1$formula, data = d, x = TRUE, y = TRUE)
  m2 <- coxph(model2$formula, data = d, x = TRUE, y = TRUE)
  
  lp1 <- predict(m1, type = "lp")
  lp2 <- predict(m2, type = "lp")
  
  Sobs <- Surv(d$Time, d$Event)
  
  # AUC curve (cumulative/dynamic)
  auc1 <- AUC.cd(Sobs, Sobs, lp1, lp1, times = times)
  auc2 <- AUC.cd(Sobs, Sobs, lp2, lp2, times = times)
  
  # Survival function for weights S(t)
  km <- survfit(Surv(Time, Event) ~ 1, data = d)
  S_t <- summary(km, times = times, extend = TRUE)$surv
  
  iauc1 <- IntAUC(auc1$auc, auc1$times, S = S_t, tmax = 2000, auc.type = "cumulative")
  iauc2 <- IntAUC(auc2$auc, auc2$times, S = S_t, tmax = 2000, auc.type = "cumulative")
  
  iauc2 - iauc1
}

bootstra_res<-function(iterations,model1,model2){
  B <- iterations
  n <- nrow(data)
  Delta_b <- numeric(B)
  for (b in 1:B) {
    idx <- sample.int(n, size = n, replace = TRUE)
    Delta_b[b] <- delta_iAUC(data[idx, , drop = FALSE],model1,model2)
    
  }
  CI <- quantile(Delta_b, probs = c(0.025, 0.50,0.975), na.rm = TRUE)
  
  mean<-delta_iAUC(data,model1,model2)
  deltas<-Delta_b-mean
  
  p_val <- (1 + sum(abs(deltas) >= abs(mean), na.rm = TRUE)) / (1 + B)
  p_val
  
  #p_val <- (1 + sum(abs(Delta_b) >= mean)) / (1 + B)
}



install.packages("boot.pval")



library(boot.pval)
library(boot)
stat_delta <- function(d, indices, model1, model2) {
  dd <- d[indices, , drop = FALSE]
  delta_iAUC(dd, model1, model2)
}
set.seed(1)
B <- 2000

boot_res <- boot(
  data      = data,
  statistic = stat_delta,
  R         = B,
  model1    = model1,
  model2    = model2
)

boot_res$t0   # Δ_o

p <- boot.pval(boot_res, type = "perc", theta_null = 0, alternative = "two.sided")
p























