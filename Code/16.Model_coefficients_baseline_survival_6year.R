############################################ Reproducibility: full model coefficients and baseline survival - 6 year all cause mortality ###################
## Reviewer 3, comment 10 (reporting / reproducibility)
## For each of the six final Cox models:
##  - every term: beta, SE, HR (95% CI), P, and the cohort mean of the term (the centering value used by survival::coxph)
##  - baseline survival S0(t) at 1, 3, 5 and 6 years, for a patient with ALL covariates = 0
##    (continuous variables = 0, factors at their reference level, i.e. SNP reference genotype group)
##  - predicted risk formula: Risk(t | x) = 1 - S0(t) ^ exp(b1*x1 + b2*x2 + ...)
## Plus median follow-up (IQR) by the reverse Kaplan-Meier method.
## Output: ./Results_paper/Model_coefficients_baseline_survival_6year.xlsx
rm(list=ls())
library(survival)
library(openxlsx)

################## Paths ###########################
path_dataset<-'./Dataset.Rda'
path_models<-c('Data-driven: baseline'='./Data_driven_Clinical_model.Rda',
               'Data-driven: SNP-augmented'='./Data_driven_SNP_model.Rda',
               'SYNTAX score: baseline'='./SYNTAX_model.Rda',
               'SYNTAX score: SNP-augmented'='./SYNTAX_SNP_model.Rda',
               'SYNTAX score II: baseline'='./SYNTAXII_model.Rda',
               'SYNTAX score II: SNP-augmented'='./SYNTAXII_SNP_model.Rda')
path_results<-'./Results_paper/'
if(!dir.exists(path_results)){
  dir.create(path_results)
}
horizons<-c('1-year'=360,'3-year'=1080,'5-year'=1800,'6-year'=2160)   # days, as in the other scripts

################## Data ###########################
load(path_dataset)
data<-all_cause_SNP_filtered_6year
data$Event<-as.numeric(as.character(data$Event))

################## Median follow-up (reverse Kaplan-Meier) ###########################
rkm<-survfit(Surv(Time,1-Event)~1,data=data)
fu<-quantile(rkm,probs=c(0.25,0.5,0.75))$quantile/365.25
follow_up<-data.frame(Patients=nrow(data),Deaths=sum(data$Event),
                      Median.follow.up.years=round(fu[2],1),Q1=round(fu[1],1),Q3=round(fu[3],1),row.names=NULL)
print(follow_up)

################## Models ###########################
coef_table<-NULL
s0_table<-NULL
formula_table<-NULL
for(nm in names(path_models)){
  load(path_models[[nm]])
  # refit the saved formula on Dataset.Rda (as in Additional_metrics_cox.R)
  fit<-coxph(final_cox$formula,data=data)
  if(max(abs(coef(fit)-coef(final_cox)))>1e-6){
    print(paste0('Warning: coefficients of ',nm,' differ from the saved model'))
  }
  s<-summary(fit)
  ci<-s$conf.int
  # variable / level of each term (factor terms = variable + level)
  vars<-c()
  lev<-c()
  for(term in names(coef(fit))){
    v<-term
    l<-''
    for(f in names(fit$xlevels)){
      if(startsWith(term,f) & term!=f){
        v<-f
        l<-paste0(substring(term,nchar(f)+1),' vs ',fit$xlevels[[f]][1])
      }
    }
    vars<-c(vars,v)
    lev<-c(lev,l)
  }
  coef_table<-rbind(coef_table,data.frame(Model=c(nm,rep('',length(vars)-1)),
                                          Term=names(coef(fit)),Variable=vars,Level=lev,
                                          Beta=round(coef(fit),5),SE=round(s$coefficients[,'se(coef)'],5),
                                          HR=round(ci[,1],3),Lower.95=round(ci[,3],3),Upper.95=round(ci[,4],3),
                                          P.value=signif(s$coefficients[,'Pr(>|z|)'],3),
                                          Mean.in.cohort=round(fit$means,4),row.names=NULL))
  # baseline survival for all covariates = 0
  bh<-basehaz(fit,centered=FALSE)
  H0<-sapply(horizons,function(t) if(any(bh$time<=t)) max(bh$hazard[bh$time<=t]) else 0)
  s0_table<-rbind(s0_table,data.frame(Model=nm,t(round(exp(-H0),6)),check.names=FALSE))
  # predicted risk formula
  b<-coef(fit)
  lp_txt<-paste(paste0(ifelse(b<0,'- ','+ '),sprintf('%.5f',abs(b)),' x ',names(b)),collapse=' ')
  lp_txt<-sub('^\\+ ','',lp_txt)
  formula_table<-rbind(formula_table,data.frame(Model=nm,Linear.predictor=lp_txt))
}
colnames(s0_table)<-c('Model',paste0('S0 (',names(horizons),')'))
print(coef_table)
print(s0_table)

################## Excel (formatted) ###########################
wb<-createWorkbook()
header_style<-createStyle(textDecoration='bold',fgFill='#D9E1F2',border='TopBottomLeftRight',halign='center',valign='center',wrapText=TRUE)
body_style<-createStyle(border='TopBottomLeftRight',halign='center')
left_style<-createStyle(border='TopBottomLeftRight',halign='left',wrapText=TRUE)
note_style<-createStyle(textDecoration='italic',fontSize=9)
bold_style<-createStyle(textDecoration='bold')
write_block<-function(sheet,title,df,col_names,start_row){
  writeData(wb,sheet,title,startRow=start_row)
  addStyle(wb,sheet,bold_style,rows=start_row,cols=1)
  colnames(df)<-col_names
  writeData(wb,sheet,df,startRow=start_row+1,headerStyle=header_style)
  addStyle(wb,sheet,body_style,rows=(start_row+2):(start_row+1+nrow(df)),cols=1:ncol(df),gridExpand=TRUE)
  setRowHeights(wb,sheet,rows=start_row+1,heights=32)
  return(start_row+nrow(df)+3)
}

addWorksheet(wb,'Coefficients')
r<-write_block('Coefficients','Supplementary Table X. Coefficients of the final Cox models (6-year all-cause mortality)',coef_table,
               c('Model','Term','Variable','Level','Beta','SE','HR','Lower 95% CI','Upper 95% CI','P value','Mean in cohort'),1)
writeData(wb,'Coefficients','Factor terms compare the given level with the reference level (SNPs: risk vs reference genotype group of the selected inheritance model). Mean in cohort: centering value used by survival::coxph.',startRow=r)
addStyle(wb,'Coefficients',note_style,rows=r,cols=1)
setColWidths(wb,'Coefficients',cols=1:11,widths=c(30,24,24,12,11,10,9,11,11,10,12))
freezePane(wb,'Coefficients',firstActiveRow=3)

addWorksheet(wb,'Baseline survival')
r<-write_block('Baseline survival','Baseline survival S0(t) (all covariates = 0, factors at reference level)',s0_table,colnames(s0_table),1)
addStyle(wb,'Baseline survival',left_style,rows=3:(nrow(s0_table)+2),cols=1,gridExpand=TRUE)
r<-write_block('Baseline survival','Linear predictor of each model',formula_table,c('Model','Linear predictor (LP)'),r)
addStyle(wb,'Baseline survival',left_style,rows=(r-nrow(formula_table)-1):(r-2),cols=1:2,gridExpand=TRUE)
writeData(wb,'Baseline survival','Predicted risk of death by time t for a patient with covariates x: Risk(t | x) = 1 - S0(t) ^ exp(LP), with LP computed from the uncentered covariate values (factors coded 0/1). Times: 1, 3, 5, 6 years = 360, 1080, 1800, 2160 days.',startRow=r)
addStyle(wb,'Baseline survival',note_style,rows=r,cols=1)
r<-write_block('Baseline survival','Follow-up (reverse Kaplan-Meier)',follow_up,c('Patients','Deaths','Median follow-up (years)','Q1','Q3'),r+2)
setColWidths(wb,'Baseline survival',cols=1:5,widths=c(32,60,14,14,14))

saveWorkbook(wb,paste0(path_results,'Model_coefficients_baseline_survival_6year.xlsx'),overwrite=TRUE)
print('Saved: Model_coefficients_baseline_survival_6year.xlsx')
