############################################ Sensitivity analysis: penalized COX regression (LASSO / Elastic net) - 6 year all cause mortality ###################
## Reviewer 3, comment 2 (overfitting and variable selection)
##
## What this script does
##  1. Starts from the same input as the 6-year section of "Multivariate_COX_regression_modelling_Data_Driven.R":
##     the QC-filtered 6-year dataset + the univariate screening results (P < 0.10) + the SNP inheritance levels.
##  2. Builds the same candidate pools that the stepwise models used (sections 3.1, 3.2, 3.4, 3.6),
##     including the same manual exclusions.
##  3. Replaces bidirectional stepwise selection with penalized Cox regression (glmnet):
##       - LASSO        (alpha = 1)
##       - Elastic net  (alpha = 0.5)
##     lambda chosen by 10-fold cross-validation (partial likelihood deviance).
##     For the SYNTAX / SYNTAX II models the score is kept in the model a priori (penalty factor = 0),
##     and only the SNPs are penalized.
##  4. Compares baseline vs SNP-augmented model for data-driven, SYNTAX and SYNTAX II (apparent performance, full cohort):
##     Harrell's C-index, iAUC, IBS, AUC at 1, 3 and 5 years, and the difference (SNP-augmented vs baseline).
##  5. Reports the selected predictors (shrunken HR), the chosen lambda and the events per candidate parameter.
##  No bootstrap optimism correction here (that belongs to Reviewer 3, comment 4 / Table R1).
##
## Outputs (./Results_paper/):
##   Penalized_Cox_sensitivity_6year.xlsx  (one sheet per alpha with the model comparison + selected predictors + model summary + EPV)
rm(list=ls())
################### Libraries #####################
library(survival)
library(SNPassoc)
library(glmnet)
library(timeROC)
library(survAUC)
library(writexl)
set.seed(123)

################## Parameters #####################
alphas<-c('LASSO'=1,'Elastic net'=0.5)   # penalized models to run
lambda_rule<-'lambda.min'                # 'lambda.min' or 'lambda.1se'
nfolds<-10                               # folds for cross-validation of lambda
times_iauc<-seq(100,2000,100)            # same grid as Model_comparison_tables_plots.R
times_ibs<-seq(60,1800,by=120)           # same grid as Additional_metrics_cox.R
time_horizons<-c(360,1080,1800)          # 1-, 3-, 5-year AUC
use_saved_imputed_dataset<-TRUE          # TRUE: use ./Dataset.Rda (the imputed data used for Tables 1-3); FALSE: rebuild it here with missForest

################## Paths ###########################
path_data<-'./SNP_Death_dataset_6year_filtered_MAF_10.Rda'
path_imputed<-'./Dataset.Rda'
path_clinical_univ<-'./COX_univariate_Death_6year/Clinical_univariate_results_MAF_10.Rda'
path_snp_univ<-'./COX_univariate_Death_6year/SNP_univariate_results_MAF_10.Rda'         # used in 3.2 (data driven + SNP)
path_snp_levels<-'./COX_univariate_Death_6year/SNP_levels_MAF_10.Rda'
path_snp_univ_syntax<-'./COX_univariate_Death_6year/SNP_univariate_results.Rda'         # used in 3.4 / 3.6 (SYNTAX + SNP, SYNTAX II + SNP)
path_results<-'./Results_paper/'
if(!dir.exists(path_results)){
  dir.create(path_results)
}

################## Functions ######################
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
  syntax_II<-round(term_ss+term_age+term_gfr+term_lvef+term_gender+term_copd+term_pvd,2)
  return(syntax_II)
}

# Predictor names from the univariate tables ("X: Ref vs 1" -> "X")
candidate_names<-function(univ_table,p_threshold=0.10){
  candidates<-univ_table[univ_table$`p (LRT)`< p_threshold,]
  cols<-c()
  for(col in candidates$Predictor){
    splitted<-strsplit(col,": Ref")[[1]]
    if(!splitted[1] %in% cols){
      cols<-c(cols,splitted[1])
    }
  }
  return(cols)
}

# Design matrix (dummy coding for factors)
design_matrix<-function(dataset,predictors){
  form<-as.formula(paste('~',paste(predictors,collapse=' + ')))
  X<-model.matrix(form,data=dataset)[,-1,drop=FALSE]
  return(X)
}

# Fit one model.
#  type = 'cox'       : ordinary Cox with the given predictors (SYNTAX / SYNTAX II baseline)
#  type = 'penalized' : glmnet Cox, lambda by CV; columns in 'unpenalized' get penalty factor 0
fit_model<-function(X,time,event,type,alpha=1,unpenalized=c()){
  y<-Surv(time,event)
  if(type=='cox'){
    df<-data.frame(X,check.names=FALSE)
    fit<-coxph(y~.,data=df)
    beta<-coef(fit)
    names(beta)<-colnames(X)
    beta[is.na(beta)]<-0
    return(list(beta=beta,lambda=NA))
  }
  pf<-ifelse(colnames(X) %in% unpenalized,0,1)
  cvfit<-cv.glmnet(X,y,family='cox',alpha=alpha,nfolds=nfolds,penalty.factor=pf)
  beta<-as.numeric(coef(cvfit,s=lambda_rule))
  names(beta)<-colnames(X)
  return(list(beta=beta,lambda=cvfit[[lambda_rule]]))
}

linear_predictor<-function(fit,X){
  return(as.numeric(X %*% fit$beta))
}

# Breslow cumulative baseline hazard from the training data, evaluated at 'times'
breslow_H0<-function(time,event,lp,times){
  risk<-exp(lp)
  event_times<-sort(unique(time[event==1]))
  dH<-sapply(event_times,function(t) sum(event[time==t])/sum(risk[time>=t]))
  H<-cumsum(dH)
  H0<-sapply(times,function(t) if(any(event_times<=t)) H[max(which(event_times<=t))] else 0)
  return(H0)
}

# Integrated Brier score with inverse probability of censoring weights (Kaplan-Meier for censoring)
ibs_calc<-function(time,event,surv_pred,times){
  cens<-survfit(Surv(time,1-event)~1)
  G<-stepfun(cens$time,c(1,cens$surv))
  G_ti<-G(time-1e-8)
  G_ti[G_ti<=0]<-NA
  bs<-c()
  for(k in 1:length(times)){
    t<-times[k]
    G_t<-G(t)
    S<-surv_pred[,k]
    w_event<-ifelse(time<=t & event==1,1/G_ti,0)
    w_alive<-ifelse(time>t,1/G_t,0)
    bs<-c(bs,mean(w_event*S^2+w_alive*(1-S)^2,na.rm=TRUE))
  }
  # trapezoidal integration divided by the time range
  ibs<-sum(diff(times)*(head(bs,-1)+tail(bs,-1))/2)/(max(times)-min(times))
  return(ibs)
}

# All metrics of a model fitted in (train) and evaluated in (test)
performance<-function(fit,X_train,time_train,event_train,X_test,time_test,event_test){
  lp_train<-linear_predictor(fit,X_train)
  lp_test<-linear_predictor(fit,X_test)
  # 1. Harrell's C-index
  c_index<-concordance(Surv(time_test,event_test)~lp_test,reverse=TRUE)$concordance
  # 2. iAUC (survAUC, cumulative/dynamic)
  iauc<-AUC.cd(Surv(time_train,event_train),Surv(time_test,event_test),lp_train,lp_test,times_iauc)$iauc
  # 3. IBS
  H0<-breslow_H0(time_train,event_train,lp_train,times_ibs)
  surv_pred<-exp(-outer(exp(lp_test),H0))
  ibs<-ibs_calc(time_test,event_test,surv_pred,times_ibs)
  # 4. time dependent AUC at 1, 3, 5 years (timeROC)
  if(sd(lp_test)>0){
    roc<-timeROC(T=time_test,delta=event_test,marker=lp_test,cause=1,times=time_horizons,iid=FALSE)
    aucs<-as.numeric(roc$AUC)
  }else{
    aucs<-rep(0.5,length(time_horizons))
  }
  res<-c(c_index,iauc,ibs,aucs)
  names(res)<-c('C-index','iAUC','IBS',paste0(time_horizons/360,'-year AUC'))
  return(res)
}

# One comparison (baseline vs SNP-augmented), apparent performance in the full cohort
compare_models<-function(dataset,pred_base,pred_snp,type_base,alpha,unpenalized=c()){
  time<-dataset$Time
  event<-dataset$Event
  X_base<-design_matrix(dataset,pred_base)
  X_snp<-design_matrix(dataset,pred_snp)

  fit_base<-fit_model(X_base,time,event,type_base,alpha,unpenalized)
  fit_snp<-fit_model(X_snp,time,event,'penalized',alpha,unpenalized)
  perf_base<-performance(fit_base,X_base,time,event,X_base,time,event)
  perf_snp<-performance(fit_snp,X_snp,time,event,X_snp,time,event)

  # Difference = SNP - baseline; for IBS (lower is better) difference = baseline - SNP
  sign<-ifelse(names(perf_base)=='IBS',-1,1)
  table_res<-data.frame(Metric=names(perf_base),
                        Baseline=round(perf_base,3),
                        SNP.augmented=round(perf_snp,3),
                        Difference=round(sign*(perf_snp-perf_base),3),
                        row.names=NULL)

  coefs<-data.frame(Predictor=names(fit_snp$beta),beta=round(fit_snp$beta,4),HR=round(exp(fit_snp$beta),3),row.names=NULL)
  coefs_base<-data.frame(Predictor=names(fit_base$beta),beta=round(fit_base$beta,4),HR=round(exp(fit_base$beta),3),row.names=NULL)

  return(list(Table=table_res,Coef_SNP=coefs,Coef_base=coefs_base,
              lambda_base=fit_base$lambda,lambda_snp=fit_snp$lambda,
              n_selected_base=sum(fit_base$beta!=0),n_selected_snp=sum(fit_snp$beta!=0),
              n_candidates_base=ncol(X_base),n_candidates_snp=ncol(X_snp)))
}

################## Data (as in the 6 year section of the multivariate script) ###########################
load(path_data)
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% c("TOTAL.SS")]
all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)
all_cause_SNP_filtered_6year$culprit_vessel_LM<-ifelse(all_cause_SNP_filtered_6year$`culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM`=='4',1,0)
all_cause_SNP_filtered_6year$culprit_vessel_LM[is.na(all_cause_SNP_filtered_6year$culprit_vessel_LM)]<-0
all_cause_SNP_filtered_6year$culprit_vessel_LM<-as.factor(all_cause_SNP_filtered_6year$culprit_vessel_LM)

load(path_clinical_univ)
load(path_snp_univ)
cols_clinical<-candidate_names(results_univ_cox)
cols_snp<-candidate_names(results_univ_cox_snp)
load(path_snp_univ_syntax)
cols_snp_syntax<-candidate_names(results_univ_cox_snp)
load(path_snp_levels)

colnames(all_cause_SNP_filtered_6year)<-make.names(colnames(all_cause_SNP_filtered_6year))
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event',
                                                                                       cols_clinical,cols_snp,cols_snp_syntax,'AGE','Gender','GFR',
                                                                                       "LVEF.","CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE","PERIPHERAL.VASCULAR.DISEASE",
                                                                                       "SYNTAX.SCORE","culprit_vessel_LM",'ACS')]

saved_ok<-FALSE
if(use_saved_imputed_dataset & file.exists(path_imputed)){
  env_saved<-new.env()
  load(path_imputed,envir=env_saved)
  data_saved<-env_saved$all_cause_SNP_filtered_6year
  needed<-c(colnames(all_cause_SNP_filtered_6year),'SYNTAX.SCORE.II')
  if(all(needed %in% colnames(data_saved))){
    all_cause_SNP_filtered_6year<-data_saved
    saved_ok<-TRUE
    print('Using the saved imputed dataset (Dataset.Rda)')
  }else{
    print('Dataset.Rda does not contain all candidate columns -> rebuilding the imputed dataset with missForest')
    print(setdiff(needed,colnames(data_saved)))
  }
}
if(!saved_ok){
  #### SNP levels + recoding
  snps<-colnames(all_cause_SNP_filtered_6year)[which(grepl("rs",colnames(all_cause_SNP_filtered_6year)))]
  levels_wanted<-list()
  for(rs in snps){
    levels_wanted[[rs]]<-levels_snp[[rs]]
  }
  snp_nums<-which(colnames(all_cause_SNP_filtered_6year) %in% snps)
  data<-setupSNP(all_cause_SNP_filtered_6year,snp_nums,sep="")
  all_cause_SNP_filtered_6year<-snp_numeric_convert(data,snps,levels_wanted)
  all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
  all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)
  ########### Imputation
  library(missForest)
  set.seed(123)
  res_missforest <- missForest(all_cause_SNP_filtered_6year)
  all_cause_SNP_filtered_6year<-res_missforest$ximp
  all_cause_SNP_filtered_6year$SYNTAX.SCORE.II<-calculation_SYNTAXII(all_cause_SNP_filtered_6year)
}

data<-all_cause_SNP_filtered_6year
data$Event<-as.numeric(as.character(data$Event))
print(paste0('Patients: ',nrow(data),' / Deaths: ',sum(data$Event)))

################## Candidate pools (same as the stepwise models) ###########################
syntax_cols<-c('SYNTAX.SCORE','SYNTAX.RISK','SYNTAX.BINARY','SYNTAX.SCORE.II')

#### 3.1 Data driven clinical
pool_clinical<-setdiff(cols_clinical,c('ID','Time','Event',syntax_cols,
                                       'CCB','X....FAMILY.HISTORY','Briliique',
                                       'MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','PIV','Gender','CRUSADE.SCORE','B.BLOCKER'))
#### 3.2 Data driven clinical + SNP
pool_clinical_snp<-setdiff(c(cols_clinical,cols_snp),c('ID','Time','Event',syntax_cols,
                                                       'WorstTIMIflow','ATRIAL.FIBRILLATION','HEART.FAILURE','PIV',
                                                       'ACS',"X....FAMILY.HISTORY",'rs1042713',
                                                       'CCB','Briliique','MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','Gender','CRUSADE.SCORE','B.BLOCKER',
                                                       'rs6725887','rs1799945','rs17678683',
                                                       'rs16986953','rs11984041','rs12413409','ACEI'))
#### 3.4 / 3.6 SYNTAX (II) + SNP: only SNPs are candidates next to the score
excl_syntax<-c('rs6725887','rs1799945','rs17678683','rs16986953','rs11984041','rs12413409','rs11191416')
pool_snp_syntax<-setdiff(cols_snp_syntax[grepl("rs",cols_snp_syntax)],excl_syntax)

pool_clinical<-intersect(pool_clinical,colnames(data))
pool_clinical_snp<-intersect(pool_clinical_snp,colnames(data))
pool_snp_syntax<-intersect(pool_snp_syntax,colnames(data))

# drop predictors with a single level (cannot be estimated)
single_level<-function(cols){
  cols[sapply(cols,function(x) length(unique(data[[x]]))>1)]
}
pool_clinical<-single_level(pool_clinical)
pool_clinical_snp<-single_level(pool_clinical_snp)
pool_snp_syntax<-single_level(pool_snp_syntax)

comparisons<-list(
  'Data-driven'=list(base=pool_clinical,snp=pool_clinical_snp,type_base='penalized',unpenalized=c()),
  'SYNTAX score'=list(base='SYNTAX.SCORE',snp=c('SYNTAX.SCORE',pool_snp_syntax),type_base='cox',unpenalized=c('SYNTAX.SCORE')),
  'SYNTAX score II'=list(base='SYNTAX.SCORE.II',snp=c('SYNTAX.SCORE.II',pool_snp_syntax),type_base='cox',unpenalized=c('SYNTAX.SCORE.II'))
)

################## Events per candidate parameter (sample size justification) ###########################
epv<-NULL
for(comp in names(comparisons)){
  p_base<-ncol(design_matrix(data,comparisons[[comp]]$base))
  p_snp<-ncol(design_matrix(data,comparisons[[comp]]$snp))
  epv<-rbind(epv,data.frame(Comparison=comp,Events=sum(data$Event),
                            Candidate.parameters.base=p_base,EPV.base=round(sum(data$Event)/p_base,1),
                            Candidate.parameters.SNP=p_snp,EPV.SNP=round(sum(data$Event)/p_snp,1)))
}
print(epv)

################## Run ###########################
results_tables<-list()
coef_tables<-NULL
summary_runs<-NULL
for(alpha_nm in names(alphas)){
  alpha<-alphas[[alpha_nm]]
  table_alpha<-NULL
  for(comp in names(comparisons)){
    print(paste0(alpha_nm,' - ',comp))
    set.seed(123)
    cm<-comparisons[[comp]]
    res<-compare_models(data,cm$base,cm$snp,cm$type_base,alpha,cm$unpenalized)
    table_alpha<-rbind(table_alpha,data.frame(Comparison=comp,res$Table))

    coef_tables<-rbind(coef_tables,
                       data.frame(Method=alpha_nm,Comparison=comp,Model='Baseline',res$Coef_base[res$Coef_base$beta!=0,]),
                       data.frame(Method=alpha_nm,Comparison=comp,Model='SNP-augmented',res$Coef_SNP[res$Coef_SNP$beta!=0,]))
    summary_runs<-rbind(summary_runs,data.frame(Method=alpha_nm,Comparison=comp,
                                                Lambda.base=signif(res$lambda_base,3),Lambda.SNP=signif(res$lambda_snp,3),
                                                Candidates.base=res$n_candidates_base,Selected.base=res$n_selected_base,
                                                Candidates.SNP=res$n_candidates_snp,Selected.SNP=res$n_selected_snp))
  }
  results_tables[[alpha_nm]]<-table_alpha
  print(table_alpha)
}

coef_tables<-coef_tables[order(coef_tables$Method,coef_tables$Comparison,coef_tables$Model,-abs(coef_tables$beta)),]
row.names(coef_tables)<-NULL

out<-c(results_tables,list('Selected predictors'=coef_tables,'Model summary'=summary_runs,'EPV'=epv))
writexl::write_xlsx(out,path=paste0(path_results,'Penalized_Cox_sensitivity_6year.xlsx'))
