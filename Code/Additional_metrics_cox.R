###################### Calibration Plots, integrated Brier Scores, NRI, IDI##########################
################################## Model comparison ###############################
rm(list=ls())
library(survival)
library(survAUC)
library(writexl)
library(timeROC)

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
cox.zph(Models$`Data driven clinical`)
zph <- cox.zph(Models$`Data driven clinical`)
plot(zph, var = "SIRI")
cox.zph(Models$`Data driven clinical+SNP`)

cox.zph(Models$SYNTAX)

cox.zph(Models$`SYNTAX+SNP`)

cox.zph(Models$SYNTAXII)

cox.zph(Models$`SYNTAXII+SNP`)


res <- residuals(Models$`Data driven clinical`, type = "martingale")
plot(res)
residuals(Models$`Data driven clinical`, type="dfbeta")





################ Calibration plots ? ####################
library(riskRegression)

library(survival)
form1<-Models$`Data driven clinical`$formula
form2<-Models$`Data driven clinical+SNP`$formula
data$Event<-ifelse(as.numeric(data$Event)==2,1,0)
m1<-coxph(form1,data=data,x=TRUE)
m2<-coxph(form2,data=data,x=TRUE)
xs=Score(list(`Data driven Clinical`=m1,`Data driven clinical+SNP`=m2),
         Surv(Time,Event)~1,times=1800,data=data,plots="cal")

p1<-plotCalibration(xs,bandwidth = 0.05)

#p1<-plotCalibration(xs)
plotCalibration(xs,method="quantile",q=10)

png("calibration_quantile_datadriven_quantile.jpeg", width = 2000, height = 1400, res = 300)
plotCalibration(xs,method="quantile",q=10)
dev.off()










form1<-Models$SYNTAXII$formula
form2<-Models$`SYNTAXII+SNP`$formula
#data$Event<-ifelse(as.numeric(data$Event)==2,1,0)
m1<-coxph(form1,data=data,x=TRUE)
m2<-coxph(form2,data=data,x=TRUE)
xs=Score(list(`SYNTAX score II`=m1),
         Surv(Time,Event)~1,data=data,
         times=1800,plots="cal")

xs2=Score(list(`SYNTAX score II+SNP`=m2),
         Surv(Time,Event)~1,data=data,
         times=1800,plots="cal")

plotCalibration(xs,method="quantile",bars=TRUE)
plotCalibration(xs2,method="quantile",bars=TRUE)

png("calibration_quantile_SYNTAXII_quantile.jpeg", width = 2000, height = 1400, res = 300)
plotCalibration(xs,method="quantile",q=10)
dev.off()

form1<-Models$SYNTAX$formula
form2<-Models$`SYNTAX+SNP`$formula
data$Event<-ifelse(as.numeric(data$Event)==2,1,0)
m1<-coxph(form1,data=data,x=TRUE)
m2<-coxph(form2,data=data,x=TRUE)
xs=Score(list(`SYNTAX score`=m1),
         Surv(Time,Event)~1,data=data,
         times=1800,round=FALSE,plots="Calibration")
xs2=Score(list(`SYNTAX score+SNP`=m2),
         Surv(Time,Event)~1,data=data,
         times=1800,round=FALSE,plots="Calibration")

plotCalibration(xs2,method="quantile")
plotCalibration(xs,method="quantile",bars=TRUE)




png("calibration_SYNTAX_quantile.jpeg", width = 2000, height = 1400, res = 300)
plotCalibration(xs2,method="quantile",q=10)
dev.off()

plotCalibration(xs, method="quantile", q=2, round=FALSE, cens.method="local")
plotCalibration(xs, method="quantile", q=5, round=FALSE, cens.method="jackknife")

#################################  Integrated Brier Score from 60 days to 1800 #######

library(pec)
m2$formula
pec_fit <- pec(
  object = list(
    Clinical = m1,
    `Clinical+SNP` = m2
  ),
  formula = m2$formula,
  data = data,
  times = seq(60, 1800, by = 120),
  cens.model = "cox",
  exact = FALSE,
)
ibs <- crps(pec_fit, times = 1800)
plot(pec_fit)


## bootstrap on pec
comparisons<-list("first"=c(names(Models)[1],names(Models)[2]),
                  "second"=c(names(Models)[3],names(Models)[4]),
                  "third"=c(names(Models)[5],names(Models)[6]))
comps<-c()

all_diffs_ibs<-list()
iterations<-1000
n<-nrow(data)
comparison_i<-c()
final_ibs_clinical<-c()
final_ibs_snp<-c()
difference<-c()
pvalues<-c()
for(comp in comparisons){
  model1<-Models[[comp[1]]]
  model2<-Models[[comp[2]]]
  
  m1<-coxph(model1$formula,data=data,x=TRUE)
  m2<-coxph(model2$formula,data=data,x=TRUE)
  pec_fit <- pec(
    object = list(
      Clinical = m1,
      `Clinical+SNP` = m2
    ),
    formula = m2$formula,
    data = data,
    times = seq(60, 1800, by = 120),
    cens.model = "cox",
    exact = FALSE,
  )
  ibs <- crps(pec_fit, times = 1800)
  ibs_clinical<-round(as.numeric(ibs[,1][2]),3)
  ibs_snp<-round(as.numeric(ibs[,1][3]),3)
  diff_ibs<-ibs_clinical-ibs_snp
  
  diffs_ibs_it<-c()
  ibs_clinical_all<-c()
  ibs_clinical_snp_all<-c()
  
  for(i in 1:iterations){
    ids<-sample.int(n, size = n, replace = TRUE)
    data_i<-data[ids,]
    model_j1<-coxph(model1$formula,data=data_i,x=TRUE)
    model_j2<-coxph(model2$formula,data=data_i,x=TRUE)
    
    
    pec_fit <- pec(
      object = list(
        Clinical = m1,
        `Clinical+SNP` = m2
      ),
      formula = m2$formula,
      data = data_i,
      times = seq(60, 1800, by = 120),
      cens.model = "cox",
      exact = FALSE,
    )
    ibs <- crps(pec_fit, times = 1800)
    ibs_clinical_j<-round(as.numeric(ibs[,1][2]),3)
    ibs_clinical_all<-c(ibs_clinical_all,ibs_clinical_j)
    
    ibs_snp_j<-round(as.numeric(ibs[,1][3]),3)
    ibs_clinical_snp_all<-c(ibs_clinical_snp_all,ibs_snp_j)
    
    
    diffs_ibs_it<-c(diffs_ibs_it,ibs_clinical_j-ibs_snp_j)
    
  }
  
  quant_clinical<-quantile(ibs_clinical_all,probs=c(0.025,0.975))
  ibs_clinical_f<-paste0(ibs_clinical,' (',round(quant_clinical[1],3),'-',round(quant_clinical[2],3),')')

  quant_snp<-quantile(ibs_clinical_snp_all,probs=c(0.025,0.975))
  ibs_snp_f<-paste0(ibs_snp,' (',round(quant_snp[1],3),'-',round(quant_snp[2],3),')')
  
  diff_quant<-quantile(diffs_ibs_it,probs=c(0.025,0.975))
  ibs_diff_f<-paste0(diff_ibs,' (',round(diff_quant[1],3),'-',round(diff_quant[2],3),')')
  
  pval<-(sum(diffs_ibs_it<0)+1)/length(diffs_ibs_it)
}

comparison_i<-c(comparison_i,paste0(comp[1],'vs',comp[2]))
final_ibs_clinical<-c(final_ibs_clinical,ibs_clinical_f)
final_ibs_snp<-c(final_ibs_snp,ibs_snp_f)
difference<-c(difference,ibs_diff_f)
pvalues<-c(pvalues,pval)
res_comparisons<-data.frame(Comparisons=comps,C.index.Difference=diff_c,iAUC.Difference=diff_iauc)



######################### NRI  ######################
library(nricens)
## data-driven ##
t0<-1800
model1<-Models$`Data driven clinical`
m1<-coxph(model1$formula,data=data,x=TRUE)

model2<-Models$`Data driven clinical+SNP`
m2<-coxph(model2$formula,data=data,x=TRUE)
p_old <- as.numeric(predictRisk(m1, newdata = data, times = t0))
p_new <- as.numeric(predictRisk(m2, newdata = data, times = t0))

##### continuous NRI 
nri_idi <- nribin(
  event  = data$Event,
  p.std  = p_old,
  p.new  = p_new,
  updown = "diff",
  cut    = 0.01,      # <-- THIS is continuous NRI
  niter  = 1000     # bootstrap CI
)

round(nri_idi$nri,3)


##### categorical NRI  risk categories <1%, <5%, 5-10%,<20%
cuts <- quantile(p_old, probs = c(.25, .5, .75), na.rm = TRUE)
cuts<-c(0.1,0.15,0.2)
nri_idi <- nribin(
  event  = data$Event,
  p.std  = p_old,
  p.new  = p_new,
  updown = "category",
  cut    = cuts,      
  niter  = 1000     # bootstrap CI
)





## SYNTAX ##
t0<-1800
model1<-Models$SYNTAX
m1<-coxph(model1$formula,data=data,x=TRUE)

model2<-Models$`SYNTAX+SNP`
m2<-coxph(model2$formula,data=data,x=TRUE)
p_old <- as.numeric(predictRisk(m1, newdata = data, times = t0))
p_new <- as.numeric(predictRisk(m2, newdata = data, times = t0))

##### continuous NRI 
nri_idi <- nribin(
  event  = data$Event,
  p.std  = p_old,
  p.new  = p_new,
  updown = "diff",
  cut    = 0.01,      # <-- THIS is continuous NRI
  niter  = 1000     # bootstrap CI
)

round(nri_idi$nri,2)

##### categorical NRI  risk categories <1%, <5%, 5-10%,<20%
cuts <- quantile(p_old, probs = c(.25, .5, .75), na.rm = TRUE)
cuts<-c(0.1,0.15,0.2)
nri_idi <- nribin(
  event  = data$Event,
  p.std  = p_old,
  p.new  = p_new,
  updown = "category",
  cut    = cuts,      
  niter  = 1000     # bootstrap CI
)




## SYNTAX II ##
t0<-1800
model1<-Models$SYNTAXII
m1<-coxph(model1$formula,data=data,x=TRUE)

model2<-Models$`SYNTAXII+SNP`
m2<-coxph(model2$formula,data=data,x=TRUE)
p_old <- as.numeric(predictRisk(m1, newdata = data, times = t0))
p_new <- as.numeric(predictRisk(m2, newdata = data, times = t0))

##### continuous NRI 
nri_idi <- nribin(
  event  = data$Event,
  p.std  = p_old,
  p.new  = p_new,
  updown = "diff",
  cut    = 0.01,      # <-- THIS is continuous NRI
  niter  = 1000     # bootstrap CI
)

round(nri_idi$nri,2)

##### categorical NRI  risk categories <1%, <5%, 5-10%,<20%
cuts <- quantile(p_old, probs = c(.25, .5, .75), na.rm = TRUE)
cuts<-c(0.1,0.15,0.2)
nri_idi <- nribin(
  event  = data$Event,
  p.std  = p_old,
  p.new  = p_new,
  updown = "category",
  cut    = cuts,      
  niter  = 1000     # bootstrap CI
)

################################ IDI ######################

library(survIDINRI)
## data-driven ##

t0 <- 1800
model1<-Models$`Data driven clinical`
m1<-coxph(model1$formula,data=data,x=TRUE)

model2<-Models$`Data driven clinical+SNP`
m2<-coxph(model2$formula,data=data,x=TRUE)

indata<-data[,c('Time','Event')]
covs1<-m1$x
covs2<-m2$x

#--- inference ---
x<-IDI.INF(indata, covs1, covs2,t0=1800) 
#IDI 
round(x$m1,2)

## SYNTAX ##

t0 <- 1800
model1<-Models$SYNTAX
m1<-coxph(model1$formula,data=data,x=TRUE)

model2<-Models$`SYNTAX+SNP`
m2<-coxph(model2$formula,data=data,x=TRUE)

indata<-data[,c('Time','Event')]
covs1<-m1$x
covs2<-m2$x

#--- inference ---
x<-IDI.INF(indata, covs1, covs2,t0=1800) 
#IDI 
round(x$m1,2)


## SYNTAX II##

t0 <- 1800
model1<-Models$SYNTAXII
m1<-coxph(model1$formula,data=data,x=TRUE)

model2<-Models$`SYNTAXII+SNP`
m2<-coxph(model2$formula,data=data,x=TRUE)

indata<-data[,c('Time','Event')]
covs1<-m1$x
covs2<-m2$x

#--- inference ---
x<-IDI.INF(indata, covs1, covs2,t0=1800) 
#IDI 
round(x$m1,2)








########################### Kaplan Meier #########################
library(ggsurvfit)
library(ggsurvfit)
library("survminer")
##### SNP unique ###
snps<-c()
for(m in Models){
  preds<-names(m$coefficients)
  snp_m<-preds[grepl("rs",preds)]
  snps<-c(snps,snp_m)
}
uniques<-unique(snps)
snps <- sub("1$", "", uniques)
data$Event<-as.numeric(data$Event)
data$Event<-ifelse(data$Event==2,1,0)
KM_plot <-function(dataset,time_col,event_col,factor_col,labels_factor){
  
  surv_obj <- Surv(dataset[[time_col]], dataset[[event_col]])
  
  if(!is.na(factor_col)){
    km <- survfit(surv_obj ~ dataset[[factor_col]],
                  data = dataset,
                  type = 'kaplan-meier')
    
    # Log-rank p-value (explicit)
    formula<-as.formula(paste('surv_obj ~',factor_col))
    result<-survdiff(formula,
                             data = dataset)
    pval_lr<-result$pvalue
    
    ptxt <- ifelse(pval_lr < 0.001, "Log-rank p < 0.001",
                   paste0("Log-rank p = ", signif(pval_lr, 3)))
    
    num_levels <- length(unique(dataset[[factor_col]])) # Count unique levels
    dynamic_palette <- scales::hue_pal()(num_levels)
    
    plt <- ggsurvplot(km, data = dataset, 
                      conf.int = FALSE, risk.table = TRUE, tables.theme = theme_cleantable(), 
                      ggtheme = theme_minimal(), palette = dynamic_palette,
                      legend.labs =labels_factor,
                      ylim = c(0.5,1),
                      xlim = c(0,2192),
                      fontsize = 6,
                      break.time.by=365.26,
                      xscale="d_y",
                      font.y = c(25, "bold"),
                      font.x = c(25, "bold"),
                      font.caption = c(20, "bold"), 
                      font.legend = c(20, "bold"), 
                      font.tickslab = c(20, "bold"),
                      pval=ptxt,
                      pval.coord=c(1,0.55),
                      xlab = 'Time (years)')
    
    return(plt)
    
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
plts<-list()
for(snp in snps){
  levels<-levels_snp[[snp]]
  plot1<-KM_plot(data,'Time','Event',snp,levels)
  plts[[snp]]<-plot1
}



for(nm in names(plts)){
  tiff(paste0('./Results_paper/KM_',nm,'.jpeg'),units="in",width=10,height=7,res=300)
  plts[[nm]]
  dev.off()
}
