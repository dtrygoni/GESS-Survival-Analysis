############################################ Missing data: missingness table and complete-case sensitivity analysis - 6 year all cause mortality ###################
## Reviewer 3, comment 9 (missing data)
##  Sheet "Missingness"   : % missing per candidate clinical / angiographic variable before imputation,
##                          overall and by survival status, and whether it was excluded (> 40% missing)
##  Sheet "Complete case" : for each comparison (baseline vs SNP-augmented: data-driven, SYNTAX, SYNTAX II) the two final model formulas
##                          refitted on the patients with complete observed data for all variables of both models (same patients for both),
##                          next to the main analysis (missForest-imputed data, Dataset.Rda):
##                          C-index, iAUC, IBS, AUC at 1, 3, 5 years (same settings as the repo / penalized script) + HR (95% CI) per predictor
## Apparent estimates only.
## Output: ./Results_paper/Missing_data_complete_case_6year.xlsx
rm(list=ls())
library(survival)
library(openxlsx)
library(timeROC)
library(survAUC)

################## Paths ###########################
path_data<-'./SNP_Death_dataset_6year_filtered_MAF_10.Rda'     # before imputation
path_imputed<-'./Dataset.Rda'                                  # imputed data used for the main analysis
path_snp_levels<-'./COX_univariate_Death_6year/SNP_levels_MAF_10.Rda'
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
missing_limit<-0.4
times_iauc<-seq(100,2000,100)            # as in Model_comparison_tables_plots.R
times_ibs<-seq(60,1800,by=120)           # as in Additional_metrics_cox.R
time_horizons<-c(360,1080,1800)          # 1-, 3-, 5-year AUC
comparisons<-list('Data-driven'=c('Data-driven: baseline','Data-driven: SNP-augmented'),
                  'SYNTAX score'=c('SYNTAX score: baseline','SYNTAX score: SNP-augmented'),
                  'SYNTAX score II'=c('SYNTAX score II: baseline','SYNTAX score II: SNP-augmented'))

################## Functions ######################
calculation_SYNTAXII<-function(dataset){
  term_ss<-0.308*as.numeric(dataset$SYNTAX.SCORE)
  term_age<-0.33*(dataset$AGE-40)
  term_age[term_age<0]<-0
  term_gfr<-0.26*(90-dataset$GFR)
  term_gfr[term_gfr<0]<-0
  term_lvef<-0.75*(50-dataset$LVEF.)
  term_lvef[term_lvef<0]<-0
  term_gender<-6.67*ifelse(dataset$Gender==0,1,0)
  term_copd<-4*as.numeric(as.character(dataset$CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE))
  term_pvd<-13.16*as.numeric(as.character(dataset$PERIPHERAL.VASCULAR.DISEASE))
  return(round(term_ss+term_age+term_gfr+term_lvef+term_gender+term_copd+term_pvd,2))
}

# genotype as sorted allele pair ("GA" / "G/A" -> "A/G"), missing stays NA
genotype_clean<-function(x){
  x<-toupper(gsub('[^A-Za-z]','',as.character(x)))
  x[is.na(x) | nchar(x)!=2]<-NA
  as.character(sapply(x,function(g) if(is.na(g)) NA else paste(sort(strsplit(g,'')[[1]]),collapse='/')))
}

# SNP coding with the selected inheritance model; missing genotype stays missing
snp_code<-function(x,levels_snp){
  g<-genotype_clean(x)
  code<-rep(NA,length(g))
  for(k in 1:length(levels_snp)){
    gts<-genotype_clean(strsplit(levels_snp[k],'-')[[1]])
    code[g %in% gts]<-k-1
  }
  factor(code)
}

# Breslow cumulative baseline hazard at 'times'
breslow_H0<-function(time,event,lp,times){
  risk<-exp(lp)
  event_times<-sort(unique(time[event==1]))
  dH<-sapply(event_times,function(t) sum(event[time==t])/sum(risk[time>=t]))
  H<-cumsum(dH)
  sapply(times,function(t) if(any(event_times<=t)) H[max(which(event_times<=t))] else 0)
}

# Integrated Brier score, IPCW with Kaplan-Meier censoring weights (as in Penalized_COX_sensitivity_6year.R)
ibs_calc<-function(time,event,surv_pred,times){
  cens<-survfit(Surv(time,1-event)~1)
  G<-stepfun(cens$time,c(1,cens$surv))
  G_ti<-G(time-1e-8)
  G_ti[G_ti<=0]<-NA
  bs<-c()
  for(k in 1:length(times)){
    t<-times[k]
    S<-surv_pred[,k]
    w_event<-ifelse(time<=t & event==1,1/G_ti,0)
    w_alive<-ifelse(time>t,1/G(t),0)
    bs<-c(bs,mean(w_event*S^2+w_alive*(1-S)^2,na.rm=TRUE))
  }
  sum(diff(times)*(head(bs,-1)+tail(bs,-1))/2)/(max(times)-min(times))
}

# apparent C-index, iAUC, IBS, AUC at 1/3/5 years of a fitted Cox model
performance<-function(fit,d){
  lp<-as.numeric(predict(fit,type='lp'))
  time<-d$Time
  event<-d$Event
  c_index<-concordance(Surv(time,event)~lp,reverse=TRUE)$concordance
  iauc<-AUC.cd(Surv(time,event),Surv(time,event),lp,lp,times_iauc)$iauc
  H0<-breslow_H0(time,event,lp,times_ibs)
  ibs<-ibs_calc(time,event,exp(-outer(exp(lp),H0)),times_ibs)
  aucs<-as.numeric(timeROC(T=time,delta=event,marker=lp,cause=1,times=time_horizons,iid=FALSE)$AUC)
  setNames(c(c_index,iauc,ibs,aucs),c('C-index','iAUC','IBS',paste0(time_horizons/360,'-year AUC')))
}

hr_text<-function(fit){
  ci<-summary(fit)$conf.int
  setNames(paste0(sprintf('%.2f',ci[,1]),' (',sprintf('%.2f',ci[,3]),'-',sprintf('%.2f',ci[,4]),')'),rownames(ci))
}

################## Data before imputation ###########################
load(path_data)
raw<-all_cause_SNP_filtered_6year
raw<-raw[!colnames(raw) %in% c("TOTAL.SS")]
raw$MPV<-as.numeric(raw$MPV)
raw$PDW<-as.numeric(raw$PDW)
raw$Event<-as.numeric(as.character(raw$Event))

################## 1. Missingness table ###########################
cand<-setdiff(colnames(raw),c('ID','Time','Event',colnames(raw)[grepl('^rs[0-9]+$',colnames(raw))]))
miss<-NULL
for(v in cand){
  m<-is.na(raw[[v]])
  miss<-rbind(miss,data.frame(Variable=v,
                              Missing.overall=paste0(sum(m),' (',sprintf('%.1f',100*mean(m)),')'),
                              Missing.survivors=paste0(sum(m[raw$Event==0]),' (',sprintf('%.1f',100*mean(m[raw$Event==0])),')'),
                              Missing.deaths=paste0(sum(m[raw$Event==1]),' (',sprintf('%.1f',100*mean(m[raw$Event==1])),')'),
                              Pct=100*mean(m),
                              Excluded=ifelse(sum(m)>round(missing_limit*nrow(raw)),'Yes (>40%)','No')))
}
miss<-miss[order(-miss$Pct),]
miss$Pct<-NULL
print(miss)

################## 2. Complete-case data (same variables as the models) ###########################
raw$culprit_vessel_LM<-ifelse(raw$`culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM`=='4',1,0)
raw$culprit_vessel_LM<-as.factor(raw$culprit_vessel_LM)
colnames(raw)<-make.names(colnames(raw))
raw$SYNTAX.SCORE.II<-calculation_SYNTAXII(raw)
load(path_snp_levels)
for(rs in intersect(names(levels_snp),colnames(raw))){
  raw[[rs]]<-snp_code(raw[[rs]],levels_snp[[rs]])
}

load(path_imputed)
imputed<-all_cause_SNP_filtered_6year
imputed$Event<-as.numeric(as.character(imputed$Event))

formulas<-list()
for(nm in names(path_models)){
  load(path_models[[nm]])
  formulas[[nm]]<-final_cox$formula
}

res<-NULL
summary_rows<-NULL
metrics<-NULL
for(comp in names(comparisons)){
  nms<-comparisons[[comp]]
  vars<-setdiff(unique(unlist(lapply(formulas[nms],all.vars))),c('Time','Event'))
  # make factor types of the raw data match the imputed data
  cc<-raw[,c('Time','Event',vars)]
  for(v in vars){
    if(is.factor(imputed[[v]])) cc[[v]]<-factor(cc[[v]],levels=levels(imputed[[v]]))
    if(is.numeric(imputed[[v]])) cc[[v]]<-as.numeric(as.character(cc[[v]]))
  }
  cc<-cc[complete.cases(cc),]   # same patients for baseline and SNP-augmented model
  perf<-list()
  for(nm in nms){
    fit_imp<-coxph(formulas[[nm]],data=imputed)
    fit_cc<-coxph(formulas[[nm]],data=cc)
    perf[[paste('imp',nm)]]<-performance(fit_imp,imputed)
    perf[[paste('cc',nm)]]<-performance(fit_cc,cc)
    hr_imp<-hr_text(fit_imp)
    hr_cc<-hr_text(fit_cc)
    preds<-names(hr_imp)
    res<-rbind(res,data.frame(Model=c(nm,rep('',length(preds)-1)),Predictor=preds,
                              HR.imputed=hr_imp[preds],HR.complete.case=hr_cc[preds],row.names=NULL))
  }
  summary_rows<-rbind(summary_rows,data.frame(Comparison=comp,N.imputed=nrow(imputed),Deaths.imputed=sum(imputed$Event),
                                              N.complete.case=nrow(cc),Deaths.complete.case=sum(cc$Event)))
  # Difference = SNP - baseline; for IBS (lower is better) baseline - SNP
  sign<-c(1,1,-1,1,1,1)
  b_imp<-perf[[paste('imp',nms[1])]]; s_imp<-perf[[paste('imp',nms[2])]]
  b_cc<-perf[[paste('cc',nms[1])]]; s_cc<-perf[[paste('cc',nms[2])]]
  metrics<-rbind(metrics,data.frame(Comparison=c(comp,rep('',5)),Metric=names(b_imp),
                                    Imputed.Baseline=round(b_imp,3),Imputed.SNP=round(s_imp,3),Imputed.Difference=round(sign*(s_imp-b_imp),3),
                                    CC.Baseline=round(b_cc,3),CC.SNP=round(s_cc,3),CC.Difference=round(sign*(s_cc-b_cc),3),row.names=NULL))
}
print(summary_rows)
print(metrics)
print(res)

################## Excel (formatted) ###########################
wb<-createWorkbook()
header_style<-createStyle(textDecoration='bold',fgFill='#D9E1F2',border='TopBottomLeftRight',halign='center',valign='center',wrapText=TRUE)
body_style<-createStyle(border='TopBottomLeftRight',halign='center')
note_style<-createStyle(textDecoration='italic',fontSize=9)
bold_style<-createStyle(textDecoration='bold')
write_block<-function(sheet,title,df,col_names,start_row,widths=NULL){
  writeData(wb,sheet,title,startRow=start_row)
  addStyle(wb,sheet,bold_style,rows=start_row,cols=1)
  colnames(df)<-col_names
  writeData(wb,sheet,df,startRow=start_row+1,headerStyle=header_style)
  addStyle(wb,sheet,body_style,rows=(start_row+2):(start_row+1+nrow(df)),cols=1:ncol(df),gridExpand=TRUE)
  setRowHeights(wb,sheet,rows=start_row+1,heights=32)
  return(start_row+nrow(df)+3)
}

addWorksheet(wb,'Missingness')
r<-write_block('Missingness',paste0('Supplementary Table 5. Missing data of candidate clinical and angiographic variables before imputation (n = ',nrow(raw),', ',sum(raw$Event),' deaths)'),
               miss,c('Variable','Missing overall, n (%)','Missing in survivors, n (%)','Missing in deaths, n (%)','Excluded (>40% missing)'),1)
writeData(wb,'Missingness','Variables with more than 40% missing values were excluded; the remaining missing values were imputed with missForest.',startRow=r)
addStyle(wb,'Missingness',note_style,rows=r,cols=1)
setColWidths(wb,'Missingness',cols=1:5,widths=c(38,18,20,18,16))

addWorksheet(wb,'Complete case')
r<-write_block('Complete case','Supplementary Table 6. Complete-case sensitivity analysis compared with the main (imputed) analysis',
               summary_rows,c('Comparison','N (imputed)','Deaths (imputed)','N (complete case)','Deaths (complete case)'),1)
r<-write_block('Complete case','Performance of baseline and SNP-augmented models',metrics,
               c('Comparison','Metric','Imputed: baseline','Imputed: SNP-augmented','Imputed: difference',
                 'Complete case: baseline','Complete case: SNP-augmented','Complete case: difference'),r)
r<-write_block('Complete case','Hazard ratios (95% CI)',res,c('Model','Predictor','HR (imputed data)','HR (complete case)'),r)
writeData(wb,'Complete case',paste0('Complete case: patients with observed values for all variables of both models of the comparison, model formulas as in the main analysis. ',
                                    'Difference = SNP-augmented minus baseline (for IBS, baseline minus SNP-augmented). iAUC: survAUC, 100-2000 days; IBS: 60-1800 days, IPCW with Kaplan-Meier weights; AUC: timeROC. Apparent estimates.'),startRow=r)
addStyle(wb,'Complete case',note_style,rows=r,cols=1)
setColWidths(wb,'Complete case',cols=1:8,widths=c(30,26,18,18,16,18,18,16))

saveWorkbook(wb,paste0(path_results,'Missing_data_complete_case_6year.xlsx'),overwrite=TRUE)
print('Saved: Missing_data_complete_case_6year.xlsx')
