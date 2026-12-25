############################################ Full-pipeline bootstrap optimism - 6 year all cause mortality ###################
## Reviewer 1, comment 2 (and Reviewer 3: validation of the whole model-building procedure)
##
## Harrell's bootstrap optimism correction where the WHOLE model-building procedure is repeated
## in every bootstrap sample (not only the final formulas, as in 10.bootstrap_optimism.R):
##
##   0.  SNP QC (HWE with FDR, MAF, LD; one SNP per LD group; repeat_snp_qc)  -> as 3.SNP_QC_full_join.R
##   1.  > 40% missing rule + univariate Cox of every clinical variable,
##       candidate if LRT p < 0.10                                          -> as 4.Univariate_Cox_regression_models.R
##   2.  SNP encoding: optimal inheritance model per SNP (dominant /
##       recessive / codominant, lowest AIC) + univariate Cox, LRT p < 0.10   -> as 4.Univariate_Cox_regression_models.R
##   3.  SNP recoding with the selected models, missForest imputation,
##       SYNTAX score II                                                    -> as 5.Multivariate_..., 6-year section
##   4.  six Cox models: data-driven clinical / + SNP (stepwise),
##       SYNTAX / SYNTAX + SNP (stepwise), SYNTAX II / SYNTAX II + SNP        -> as 5.Multivariate_..., 6-year section
##   5.  C-index, iAUC, AUC at 1/3/5 years, IBS of each model in the bootstrap
##       sample (apparent) and in the original sample (test)                -> same settings as 10.bootstrap_optimism.R
##
##   optimism_b = metric(bootstrap model, bootstrap sample) - metric(bootstrap model, original sample)
##   corrected  = apparent (whole pipeline on the original sample) - mean(optimism_b)
##
## The variables selected in every bootstrap sample (clinical candidates, SNP candidates with their
## inheritance model, final variables of each model) are stored.
##
## Input needed (repeat_snp_qc = TRUE, default): the same three files that 3.SNP_QC_full_join.R reads for the 6-year branch
##               - SNP_Clinical_dataset.Rda            (from 1.Engineering_Data_tables_code.R, object full_dataset)
##               - Allcausemortalify_6year_data.Rda    (from 2.Engineering_outcomes_data_code.R, object survival_dataset_death_6year)
##               - PatientData_final_TD_ap_22.10.xlsx  (sheet 3: ACS / other.other)
##               The script rebuilds the pre-QC dataset exactly as 3.SNP_QC_full_join.R does (joins, Event, SYNTAX not missing,
##               other.other excluded) and runs the SNP QC inside every bootstrap sample.
##               Optionally path_data (SNP_Death_dataset_6year_filtered_MAF_10.Rda) is used only to check that the QC on the
##               full data keeps the same SNPs as the file used in the paper.
##               (repeat_snp_qc = FALSE: only SNP_Death_dataset_6year_filtered_MAF_10.Rda is needed; QC is not repeated.)
##
## Outputs (folder path_results):
##   Bootstrap_full_pipeline_optimism.xlsx  -> sheets:
##       Results               : baseline vs SNP-augmented, apparent / optimism / corrected and deltas (same layout as 10.bootstrap_optimism.R)
##       Optimism_by_model     : per model and metric, apparent, mean optimism (SD), corrected, n of replicates
##       Apparent_models       : final formulas of the pipeline run on the original data (check against Table 4)
##       Selected_features     : final formula of every model in every bootstrap sample
##       Selection_frequency   : how often each variable was selected per model (% of successful replicates)
##       SNP_model_summary     : % of replicates with >= 1 SNP, number of SNPs/variables per model
##       QC_SNP_frequency      : % of bootstrap samples in which each SNP passed the SNP QC (repeat_snp_qc = TRUE)
##       QC_check              : SNPs kept by the QC on the full data vs the SNPs in path_data (paper file)
##       Candidates            : clinical and SNP candidates (LRT p < 0.10) per bootstrap sample, with SNP inheritance model
##       Replicate_metrics     : metric on bootstrap sample, on original sample and optimism, per replicate and model
##       Diagnostics           : replicates/models that failed and why
##   Bootstrap_full_pipeline_optimism.rds   -> everything above as R objects
##   checkpoints/rep_XXXX.rds               -> one file per replicate (the run can be stopped and restarted, see 'resume')
##   batches/batch_XXXX_YYYY.rds            -> the replicates of one batch together
##   progress.txt                           -> how many replicates are finished, updated after every replicate
##   running/rep_XXXX.txt                   -> replicates running now: the step each one is in and since when
##                                             (deleted when the replicate finishes; a file that stays = that step is stuck)
##   Time limit: a replicate that runs longer than max_minutes_per_replicate is stopped, saved as 'timed out'
##               (sheet Diagnostics, with the step where it stopped) and the run continues with the next one.
##               To try it again, delete its checkpoints/rep_XXXX.rds and include it in run_replicates.
##
## Running in batches (e.g. 10 at a time):
##   run_replicates<-1:10;  summarise<-FALSE   -> runs and saves bootstrap samples 1-10, then stops
##   run_replicates<-11:20; summarise<-FALSE   -> next batch, and so on (any order, any batch size)
##   run_replicates<-NULL;  summarise<-TRUE    -> runs nothing, loads ALL saved replicates and writes the Excel/rds
##   (summarise<-TRUE after a batch gives interim results with the replicates finished so far)
##   Sample b is always the same resample (indices fixed by 'seed' and B), so batches can be run on different days.
##   Is it running? Open progress.txt in path_results, or in R:
##     length(list.files('./Results_paper/Bootstrap_full_pipeline/checkpoints','^rep_'))
##
## Run time: each replicate repeats 2 missForest runs (bootstrap + original sample), the SNP inheritance selection for
##           every SNP and 4 stepwise selections. Expect roughly 0.5-2 min per replicate on one core, i.e. many hours
##           for B = 500. Use n_cores > 1 and/or let it run overnight; finished replicates are kept in checkpoints/.
rm(list=ls())
################### Libraries #####################
library(survival)
library(SNPassoc)
library(missForest)
library(StepReg)
library(survAUC)
library(timeROC)
library(pec)
library(prodlim)
library(openxlsx)
library(parallel)
library(readxl)
library(dplyr)


################## Inputs (change only this part) ###########################
path_data<-'./SNP_Death_dataset_6year_filtered_MAF_10.Rda'   # post-QC file of the paper: input if repeat_snp_qc=FALSE, else only for QC_check
path_results<-'./Results_paper/Bootstrap_full_pipeline/'      # output folder

B<-500                 # number of bootstrap samples
seed<-123
n_cores<-1             # e.g. parallel::detectCores()-1 to run replicates in parallel
resume<-TRUE           # TRUE: replicates already in checkpoints/ are not run again
run_replicates<-NULL  # bootstrap samples to run NOW: 1:10, then 11:20, ... ; 1:B = all ; NULL = run nothing
summarise<-TRUE       # TRUE: load ALL replicates saved so far and write the results (Excel + rds)
max_minutes_per_replicate<-3   # a replicate still running after this is stopped, logged as 'timed out' and skipped
                       # (delete the checkpoints/ folder if you change any setting below)

## (0) SNP QC inside every bootstrap sample
repeat_snp_qc<-TRUE
pre_qc_source<-'build'   # 'build': rebuild the pre-QC data from the 3 files below (as 3.SNP_QC_full_join.R)
                         # 'rda'  : load a saved pre-QC data frame from path_data_pre_qc
path_snp_clinical<-'./SNP_Clinical_dataset.Rda'                 # object full_dataset
path_outcome_6year<-'./Allcausemortalify_6year_data.Rda'        # object survival_dataset_death_6year
path_patient_excel<-'./PatientData_final_TD_ap_22.10.xlsx'      # sheet 3 (ID, ACS, other.other)
patient_sheet<-3
patient_id_col<-NULL     # NULL = the Greek patient-code column used in script 3; set the column name here if it is not found
path_data_pre_qc<-'./All_cause_6year_before_QC.Rda'             # only for pre_qc_source='rda' (object all_cause_6year of script 3)
HWE_threshold<-0.05
MAF_threshold<-5       # percent (5% as in Methods)
qc_snp_positions<-2:229 # SNP columns = which(grepl("rs",colnames))[2:229], as in 3.SNP_QC_full_join.R

## 1-2. univariate screening
missing_limit<-0.4     # columns with > 40% missing are not screened
p_screen<-0.10         # LRT p-value for candidates
round_p<-3             # p-values were rounded to 3 decimals before the p < 0.10 rule in 4.Univariate_...
snp_pattern<-'rs'      # SNP columns: grepl("rs",colnames) as in 4.Univariate_...
non_predictors<-c('Time','Event','ID')
drop_cols<-c('TOTAL.SS','culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM')  # dropped before the univariate step
culprit_col<-'culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM'               # used to build culprit_vessel_LM

## 3. imputation / SYNTAX II
syntaxII_vars<-c('AGE','Gender','GFR','LVEF.','CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE','PERIPHERAL.VASCULAR.DISEASE',
                 'SYNTAX.SCORE','culprit_vessel_LM','ACS')   # kept in the imputation frame, as in 5.Multivariate_...
impute_with_outcome<-TRUE   # TRUE: Time and Event are in the missForest frame, as in 5.Multivariate_...
mf_ntree<-100               # missForest defaults
mf_maxiter<-10

## 4. models (variable exclusion lists copied from 5.Multivariate_..., 6-year section)
syntax_vars<-c('SYNTAX.SCORE','SYNTAX.RISK','SYNTAX.BINARY')
excl_dd_clinical<-c('CCB','X....FAMILY.HISTORY','Briliique','MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','PIV',
                    'Gender','CRUSADE.SCORE','B.BLOCKER')
excl_dd_snp<-c('WorstTIMIflow','ATRIAL.FIBRILLATION','HEART.FAILURE','PIV','ACS','X....FAMILY.HISTORY','rs1042713',
               'CCB','Briliique','MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','Gender','CRUSADE.SCORE','B.BLOCKER',
               'rs6725887','rs1799945','rs17678683','rs16986953','rs11984041','rs12413409','ACEI')
excl_score_snp<-c('CCB','X....FAMILY.HISTORY','Briliique','MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','Gender',
                  'rs6725887','rs1799945','rs17678683','rs16986953','rs11984041','rs12413409','rs11191416')
stepwise_sls<-0.05
force_score<-FALSE     # FALSE as in the code (SYNTAX/SYNTAX II not forced); TRUE keeps them in the + SNP models

## 5. metrics (same settings as 10.bootstrap_optimism.R)
auc_days<-c(360,1080,1800)            # 1-, 3-, 5-year AUC
iauc_days<-seq(300,2000,by=100)
ibs_horizon<-1800
ibs_days<-c(seq(60,ibs_horizon,by=120),ibs_horizon)


################## Settings that follow from the inputs ######################
model_names<-c('Data driven clinical','Data driven clinical+SNP','SYNTAX','SYNTAX+SNP','SYNTAXII','SYNTAXII+SNP')
pairs<-list('Data-driven clinical'=c('Data driven clinical','Data driven clinical+SNP'),
            'SYNTAX'=c('SYNTAX','SYNTAX+SNP'),
            'SYNTAX II'=c('SYNTAXII','SYNTAXII+SNP'))
discrimination_metrics<-c('C_index','iAUC','AUC_1y','AUC_3y','AUC_5y')
metric_names<-c(discrimination_metrics,'IBS')


################## Functions: data ######################
load_object<-function(path){
  env<-new.env()
  nm<-load(path,envir=env)
  dfs<-nm[sapply(nm,function(x) is.data.frame(env[[x]]))]
  if(length(dfs)==0) stop('No data frame in ',path)
  if(length(dfs)>1) message('More than one data frame in ',path,'; using ',dfs[1])
  env[[dfs[1]]]
}

check_event<-function(data){
  ev<-as.character(data$Event)
  if(anyNA(ev) || !all(ev %in% c('0','1'))) stop('Event must be coded 0/1 (factor or numeric).')
  if(!is.numeric(data$Time) || any(!is.finite(data$Time)) || any(data$Time<0)) stop('Time must be days >= 0.')
  invisible(TRUE)
}

# culprit_vessel_LM, drop TOTAL.SS / culprit column, MPV/PDW numeric, make.names (scripts 4 and 5)
prepare_raw<-function(data){
  data<-as.data.frame(data)
  rownames(data)<-NULL
  if(culprit_col %in% colnames(data)){
    lm<-ifelse(data[[culprit_col]]=='4',1,0)
    lm[is.na(lm)]<-0
    data$culprit_vessel_LM<-as.factor(lm)
  }
  data<-data[!colnames(data) %in% drop_cols]
  for(v in c('MPV','PDW')) if(v %in% colnames(data)) data[[v]]<-as.numeric(data[[v]])
  snp<-grepl(snp_pattern,colnames(data))
  colnames(data)[!snp]<-make.names(colnames(data)[!snp])
  data$Event<-factor(as.character(data$Event),levels=c('0','1'))
  data
}

snp_columns<-function(data) colnames(data)[grepl(snp_pattern,colnames(data))]


################## Functions: (0) SNP QC (copy of quality_controlSNP_event, 3.SNP_QC_full_join.R) ######################
quality_controlSNP_event<-function(snp_data_train,cols,genetic_modelling='Optimal',HWE_threshold=0.05,MAF_threshold=1){
  clinical_cols<-setdiff(colnames(snp_data_train),colnames(snp_data_train)[cols])
  snps<-setupSNP(data=snp_data_train,colSNPs=cols,sep="")
  ## 1. HWE, FDR
  hwe<-tableHWE(snps,Event)
  fdr_pvals<-p.adjust(hwe[,2],method="fdr")
  snp_filtered<-rownames(hwe)[fdr_pvals<HWE_threshold | is.na(fdr_pvals)]
  snp_list<-setdiff(rownames(hwe),snp_filtered)
  snp_df<-snps[colnames(snps) %in% c(clinical_cols,snp_list)]
  ## 2. MAF
  invisible(capture.output(summary_ss<-summary(snp_df,print=FALSE)))   # quiet inside the loop
  snps_after_MAF<-rownames(summary_ss)[summary_ss[,2]<100-MAF_threshold]
  snp_df<-snps[colnames(snps) %in% c(clinical_cols,snps_after_MAF)]
  ## 3. LD r^2 > 0.5
  res<-SNPassoc::LD(snp_df[cols[1]:ncol(snp_df)],which=c("r"))
  r_matrix<-data.frame(res[["r"]]^2)
  snp_ld<-list()
  for(snp in colnames(r_matrix)){
    snp_matrix_temp<-r_matrix[snp]
    if(sum(snp_matrix_temp>0.5,na.rm=TRUE)>1){
      snps_in_ld_all<-row.names(snp_matrix_temp)[snp_matrix_temp>0.5]
      snp_ld[[snp]]<-snps_in_ld_all[!is.na(snps_in_ld_all)]
    }
  }
  groups_snp<-list()
  i<-0
  for(snp in names(snp_ld)){
    group_temp<-c(snp,snp_ld[[snp]])
    matched_groups<-c()
    for(group in names(groups_snp)){
      if(any(group_temp %in% groups_snp[[group]])) matched_groups<-c(matched_groups,group)
    }
    if(length(matched_groups)==0){
      i<-i+1
      groups_snp[[as.character(i)]]<-group_temp
    }else{
      merged_snps<-unique(c(group_temp,unlist(groups_snp[matched_groups])))
      groups_snp[matched_groups]<-NULL
      i<-i+1
      groups_snp[[as.character(i)]]<-merged_snps
    }
  }
  clean_snps<-setdiff(colnames(snp_df)[cols[1]:ncol(snp_df)],unlist(groups_snp))
  snp_ld_df<-snps[colnames(snps) %in% c(clinical_cols,unique(unlist(groups_snp)))]
  ind<-switch(genetic_modelling,'Codominant'=2,'Dominant'=6,'Recessive'=9,'Optimal'=NA)
  selected_snps<-c()
  for(group in names(groups_snp)){
    group_snp<-groups_snp[[group]]
    aic_vals<-c()
    for(snp in group_snp){
      r<-SNPassoc::association(as.formula(paste0('Event ~ ',snp)),data=snp_ld_df)
      aic_vals<-c(aic_vals,if(!is.na(ind)) r[ind,"AIC"] else min(r[,9],na.rm=TRUE))
    }
    selected_snps<-c(selected_snps,group_snp[which.min(aic_vals)])
  }
  all_snps<-c(selected_snps,clean_snps)
  snp_data_train[colnames(snp_data_train) %in% c(clinical_cols,all_snps)]
}

# pre-QC 6-year dataset, same steps as 3.SNP_QC_full_join.R (6-year branch)
build_pre_qc_data<-function(){
  e1<-new.env(); load(path_snp_clinical,envir=e1)
  e2<-new.env(); load(path_outcome_6year,envir=e2)
  if(!exists('full_dataset',envir=e1)) stop(path_snp_clinical,' does not contain full_dataset')
  if(!exists('survival_dataset_death_6year',envir=e2)) stop(path_outcome_6year,' does not contain survival_dataset_death_6year')
  all_cause_6year<-full_join(x=e1$full_dataset,y=e2$survival_dataset_death_6year,by="ID")
  all_cause_6year<-all_cause_6year[!is.na(all_cause_6year$Event),]
  all_cause_6year$Event<-as.factor(all_cause_6year$Event)
  all_cause_6year<-all_cause_6year[!is.na(all_cause_6year$SYNTAX.SCORE),]
  sheets<-readxl::excel_sheets(path_patient_excel)
  differential_table<-data.frame(read_excel(path_patient_excel,sheet=sheets[patient_sheet]))
  # patient code column (Greek "KODIKOS ASTHENI", written with unicode escapes so the file works in any encoding)
  id_col<-if(!is.null(patient_id_col)) patient_id_col else "\u039a\u03a9\u0394\u0399\u039a\u039f\u03a3.\u0391\u03a3\u0398\u0395\u039d\u0397"
  if(!id_col %in% colnames(differential_table)) stop('Patient code column not found in sheet ',patient_sheet,' of ',path_patient_excel,
                                                    '. Set patient_id_col to one of: ',paste(colnames(differential_table),collapse=', '))
  differential_table$ID<-differential_table[[id_col]]
  differential_table<-differential_table[colnames(differential_table) %in% c('ID','ACS','other.other')]
  res<-left_join(all_cause_6year,differential_table,by="ID")
  res_1<-res[res$other.other==0,]
  res_1[!colnames(res_1) %in% c('other.other')]
}

run_snp_qc<-function(data_pre_qc){
  cols<-which(grepl("rs",colnames(data_pre_qc)))[qc_snp_positions]
  quality_controlSNP_event(data_pre_qc,cols,genetic_modelling='Optimal',
                           HWE_threshold=HWE_threshold,MAF_threshold=MAF_threshold)
}


################## Functions: 1. clinical univariate screening (4.Univariate_...) ######################
screen_clinical<-function(data){
  num_limit<-round(missing_limit*nrow(data))
  keep<-colnames(data)[colSums(is.na(data))<=num_limit]
  cols<-setdiff(keep,c(non_predictors,snp_columns(data)))
  Event<-as.numeric(as.character(data$Event))
  out<-NULL
  for(col in cols){
    x<-data[[col]]
    if(is.factor(x) && length(levels(x))==1) next
    fit<-tryCatch(suppressWarnings(coxph(Surv(data$Time,Event)~x)),error=function(e) if(is_timeout(e)) stop(e) else NULL)
    p<-if(is.null(fit)) NA else as.numeric(summary(fit)$logtest['pvalue'])
    out<-rbind(out,data.frame(variable=col,p_LRT=round(p,round_p),stringsAsFactors=FALSE))
  }
  out$candidate<-!is.na(out$p_LRT) & out$p_LRT<p_screen
  out
}


################## Functions: 2. SNP encoding + univariate screening (4.Univariate_...) ######################
# genotype -> 0/1(/2) with the selected grouping (same rule as snp_numeric_convert)
snp_code<-function(x,levels_snp){
  x<-as.character(x)
  if(length(levels_snp)==2){
    level_0<-strsplit(levels_snp[1],split="-")[[1]]
    factor(ifelse(x %in% level_0,0,1),levels=c(0,1))
  }else{
    factor(ifelse(x %in% levels_snp[1],0,ifelse(x %in% levels_snp[2],1,2)),levels=c(0,1,2))
  }
}

inheritance_label<-function(levels_snp){
  if(length(levels_snp)==3) return('Codominant')
  if(grepl('-',levels_snp[2])) 'Dominant' else 'Recessive'   # same labelling as Levels.docx in 5.Multivariate_...
}

screen_snps<-function(data){
  num_limit<-round(missing_limit*nrow(data))
  snps<-snp_columns(data)
  snps<-snps[colSums(is.na(data[snps]))<=num_limit]
  d<-data[c(snps,'Time','Event')]
  d$Event<-as.numeric(as.character(d$Event))
  dsnp<-setupSNP(d,which(colnames(d) %in% snps),sep="")
  out<-NULL
  levels_all<-list()
  for(snp in snps){
    res<-tryCatch(suppressWarnings(association(as.formula(paste('Event ~',snp)),data=dsnp)),error=function(e) if(is_timeout(e)) stop(e) else NULL)
    if(is.null(res) || length(res[,1])!=15){
      out<-rbind(out,data.frame(variable=snp,p_LRT=NA,inheritance=NA,risk_group=NA,
                                note='fewer than 3 genotypes / association() failed',stringsAsFactors=FALSE))
      next
    }
    lv<-list(Dominant=names(res[,1])[6:7],Recessive=names(res[,1])[9:10],Additive=names(res[,1])[2:4])
    fits<-lapply(lv,function(l){
      z<-snp_code(dsnp[[snp]],l)
      tryCatch(suppressWarnings(coxph(Surv(dsnp$Time,dsnp$Event)~z)),error=function(e) if(is_timeout(e)) stop(e) else NULL)
    })
    aics<-sapply(fits,function(f) if(is.null(f)) NA else AIC(f))
    if(all(is.na(aics))){
      out<-rbind(out,data.frame(variable=snp,p_LRT=NA,inheritance=NA,risk_group=NA,note='Cox failed',stringsAsFactors=FALSE))
      next
    }
    best<-names(which.min(aics))
    levels_all[[snp]]<-lv[[best]]
    p<-as.numeric(summary(fits[[best]])$logtest['pvalue'])
    out<-rbind(out,data.frame(variable=snp,p_LRT=round(p,round_p),inheritance=inheritance_label(lv[[best]]),
                              risk_group=paste(lv[[best]][-1],collapse=' | '),note='',stringsAsFactors=FALSE))
  }
  out$candidate<-!is.na(out$p_LRT) & out$p_LRT<p_screen
  list(table=out,levels=levels_all)
}


################## Functions: 3. recoding, imputation, SYNTAX II (5.Multivariate_...) ######################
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
  round(term_ss+term_age+term_gfr+term_lvef+term_gender+term_copd+term_pvd,2)
}

build_model_frame<-function(data,clin_cands,snp_cands,snp_levels){
  cols<-intersect(c('Time','Event',clin_cands,snp_cands,syntaxII_vars),colnames(data))
  frame<-data[cols]
  if(length(snp_cands)>0){
    dsnp<-setupSNP(frame,which(colnames(frame) %in% snp_cands),sep="")
    for(snp in snp_cands) frame[[snp]]<-snp_code(dsnp[[snp]],snp_levels[[snp]])
  }
  for(v in colnames(frame)){
    if(is.character(frame[[v]]) || is.logical(frame[[v]])) frame[[v]]<-as.factor(frame[[v]])
    if(is.factor(frame[[v]])) frame[[v]]<-droplevels(frame[[v]])
  }
  if(anyNA(frame)){
    to_impute<-if(impute_with_outcome) frame else frame[setdiff(colnames(frame),c('Time','Event'))]
    imp<-missForest(to_impute,ntree=mf_ntree,maxiter=mf_maxiter,verbose=FALSE)$ximp
    frame[colnames(imp)]<-imp
  }
  frame$SYNTAX.SCORE.II<-calculation_SYNTAXII(frame)
  frame$Event<-as.numeric(as.character(frame$Event))
  frame
}


################## Functions: 4. models (5.Multivariate_...) ######################
selected_formula<-function(res){
  if(!is.null(res$performance$model)) return(as.character(res$performance$model)[1])   # older StepReg versions
  fit<-res[['bidirection']][['SL']]                                                    # StepReg >= 1.6
  if(is.null(fit)) stop('Could not read the selected model from StepReg output.')
  paste(deparse(formula(fit),width.cutoff=500L),collapse='')
}

fit_cox<-function(formula,data){
  withCallingHandlers(
    coxph(formula,data=data,x=TRUE,y=TRUE,model=TRUE,singular.ok=FALSE),
    warning=function(w) stop(conditionMessage(w),call.=FALSE))
}

stepwise_cox<-function(data,candidates,include=NULL){
  candidates<-unique(candidates)
  if(length(candidates)==0) stop('no candidate variables')
  d<-data[c('Time','Event',candidates)]
  if(length(candidates)==1){
    form<-as.formula(paste('Surv(Time, Event) ~',candidates))
  }else{
    form<-as.formula(paste('Surv(Time, Event) ~',paste(candidates,collapse=' + ')))
    res<-suppressMessages(stepwise(form,data=d,type="cox",strategy="bidirection",metric="SL",
                                   sls=stepwise_sls,include=include))
    form<-as.formula(selected_formula(res))
  }
  vars<-all.vars(form)[-(1:2)]
  if(length(vars)==0) stop('no variable selected')
  form<-as.formula(paste('Surv(Time, Event) ~',paste(vars,collapse=' + ')))
  fit_cox(form,d)
}

build_models<-function(frame,clin_cands,snp_cands){
  cl<-intersect(clin_cands,colnames(frame))
  sn<-intersect(snp_cands,colnames(frame))
  inc_ss<-if(force_score) 'SYNTAX.SCORE' else NULL
  inc_ss2<-if(force_score) 'SYNTAX.SCORE.II' else NULL
  specs<-list(
    'Data driven clinical'=function() stepwise_cox(frame,setdiff(cl,c(syntax_vars,excl_dd_clinical))),
    'Data driven clinical+SNP'=function() stepwise_cox(frame,setdiff(c(cl,sn),c(syntax_vars,excl_dd_snp))),
    'SYNTAX'=function() fit_cox(Surv(Time,Event)~SYNTAX.SCORE,frame),
    'SYNTAX+SNP'=function() stepwise_cox(frame,c('SYNTAX.SCORE',setdiff(sn,excl_score_snp)),include=inc_ss),
    'SYNTAXII'=function() fit_cox(Surv(Time,Event)~SYNTAX.SCORE.II,frame),
    'SYNTAXII+SNP'=function() stepwise_cox(frame,c('SYNTAX.SCORE.II',setdiff(sn,excl_score_snp)),include=inc_ss2))
  out<-list()
  for(m in names(specs)){
    log_step(paste0('4. model: ',m))
    out[[m]]<-tryCatch(specs[[m]](),error=function(e) if(is_timeout(e)) stop(e) else e)
  }
  out
}

formula_text<-function(fit){
  if(inherits(fit,'error')) return(NA_character_)
  paste(attr(terms(fit),'term.labels'),collapse=' + ')
}


################## Functions: 5. metrics (as 10.bootstrap_optimism.R) ######################
scoring_sample<-function(data){
  outcome<-Surv(data$Time,data$Event)
  km<-survfit(outcome~1)
  list(data=data,outcome=outcome,survival=summary(km,times=iauc_days,extend=TRUE)$surv)
}

score_model<-function(lp_train,train,lp_eval,evaluation){
  if(any(!is.finite(lp_train)) || any(!is.finite(lp_eval))) stop('Non-finite predicted risk score.')
  data<-evaluation$data
  c_index<-concordance(Surv(Time,Event)~lp_eval,data=data,reverse=TRUE,timewt="n")$concordance
  auc_curve<-survAUC::AUC.cd(train$outcome,evaluation$outcome,lp_train,lp_eval,times=iauc_days)
  iauc<-survAUC::IntAUC(AUC=auc_curve$auc,times=auc_curve$times,S=evaluation$survival,
                        tmax=max(iauc_days),auc.type="cumulative")
  roc<-timeROC::timeROC(T=data$Time,delta=data$Event,marker=lp_eval,cause=1,weighting="marginal",
                        times=auc_days,ROC=FALSE,iid=FALSE)
  setNames(c(c_index,iauc,roc$AUC[match(auc_days,roc$times)]),discrimination_metrics)
}

score_fit<-function(fit,train,evaluation){
  lp_train<-predict(fit,newdata=train$data,type="lp",reference="sample")
  lp_eval<-predict(fit,newdata=evaluation$data,type="lp",reference="sample")
  score_model(lp_train,train,lp_eval,evaluation)
}

score_ibs_pair<-function(fits,train,evaluation){
  if(max(evaluation$data$Time)<ibs_horizon) stop("Evaluation follow-up does not reach the IBS horizon.")
  cox_formula<-formula(fits[[2]])
  names(fits)<-c("baseline","augmented")
  curve<-withCallingHandlers(
    pec::pec(object=fits,formula=cox_formula,data=evaluation$data,traindata=train$data,times=ibs_days,
             exact=FALSE,cens.model="cox",splitMethod="none",reference=FALSE,verbose=FALSE),
    warning=function(w){
      if(grepl("converg|infinite|singular",conditionMessage(w),ignore.case=TRUE)) stop(conditionMessage(w),call.=FALSE)
    })
  scores<-as.numeric(pec::crps(curve,models=names(fits),what="AppErr",times=ibs_horizon,start=0))
  if(length(scores)!=2L || any(!is.finite(scores))) stop("IBS is undefined for the baseline or augmented model.")
  scores
}


################## Functions: one run of the whole pipeline ######################
# train_raw: data on which the pipeline is built; eval_raw: original data (NULL = apparent run)
# time limit + 'which step is running' file
is_timeout<-function(e){
  dl<-getOption('bp_deadline')
  grepl('time limit',conditionMessage(e)) || (!is.null(dl) && Sys.time()>=dl)
}
log_step<-function(step){
  f<-getOption('bp_step_file')
  options(bp_step=step)
  if(!is.null(f)) try(writeLines(paste0('Replicate ',getOption('bp_rep'),'\nStep: ',step,'\nSince: ',
                                        format(Sys.time(),'%Y-%m-%d %H:%M:%S')),f),silent=TRUE)
}

run_pipeline<-function(train_raw,eval_raw=NULL,label){
  issues<-character(0)
  log_step('0. SNP QC')
  if(repeat_snp_qc){
    train_raw<-prepare_raw(run_snp_qc(train_raw))
    if(!is.null(eval_raw)) eval_raw<-prepare_raw(eval_raw)
  }
  qc_snps<-snp_columns(train_raw)   # SNPs that passed QC in this sample
  # 1-2. screening
  log_step('1. clinical univariate screening')
  clin<-screen_clinical(train_raw)
  log_step('2. SNP encoding + univariate screening')
  snp<-screen_snps(train_raw)
  clin_cands<-clin$variable[clin$candidate]
  snp_cands<-snp$table$variable[snp$table$candidate]
  candidates<-rbind(
    data.frame(replicate=label,type='Clinical',variable=clin$variable,p_LRT=clin$p_LRT,inheritance=NA,risk_group=NA,
               candidate=clin$candidate,note='',stringsAsFactors=FALSE),
    data.frame(replicate=label,type='SNP',variable=snp$table$variable,p_LRT=snp$table$p_LRT,
               inheritance=snp$table$inheritance,risk_group=snp$table$risk_group,
               candidate=snp$table$candidate,note=snp$table$note,stringsAsFactors=FALSE))
  candidates<-candidates[candidates$candidate | candidates$note!='',]
  # 3. recoding + imputation (bootstrap sample and, separately, original sample with the bootstrap SNP coding)
  log_step('3. missForest imputation (bootstrap sample)')
  train_frame<-build_model_frame(train_raw,clin_cands,snp_cands,snp$levels)
  log_step('3. missForest imputation (original sample)')
  eval_frame<-if(is.null(eval_raw)) train_frame else build_model_frame(eval_raw,clin_cands,snp_cands,snp$levels)
  # 4. models
  fits<-build_models(train_frame,clin_cands,snp_cands)
  # 5. metrics
  log_step('5. metrics (C-index, iAUC, AUC, IBS)')
  train<-scoring_sample(train_frame)
  evaluation<-scoring_sample(eval_frame)
  rows<-list()
  ok_fits<-list()
  for(m in model_names){
    fit<-fits[[m]]
    if(inherits(fit,'error')){
      issues<-c(issues,paste0(m,': ',conditionMessage(fit)))
      next
    }
    s<-tryCatch({
      a<-score_fit(fit,train,train)
      o<-if(is.null(eval_raw)) a else score_fit(fit,train,evaluation)
      list(a=a,o=o)
    },error=function(e) if(is_timeout(e)) stop(e) else e)
    if(inherits(s,'error')){
      issues<-c(issues,paste0(m,': ',conditionMessage(s)))
      next
    }
    ok_fits[[m]]<-fit
    rows[[m]]<-data.frame(replicate=label,model=m,metric=discrimination_metrics,
                          bootstrap=as.numeric(s$a),original=as.numeric(s$o),stringsAsFactors=FALSE)
  }
  for(pair in pairs){
    if(!all(pair %in% names(ok_fits))) next
    s<-tryCatch({
      a<-score_ibs_pair(ok_fits[pair],train,train)
      o<-if(is.null(eval_raw)) a else score_ibs_pair(ok_fits[pair],train,evaluation)
      list(a=a,o=o)
    },error=function(e) if(is_timeout(e)) stop(e) else e)
    if(inherits(s,'error')){
      issues<-c(issues,paste0(paste(pair,collapse=' vs '),' IBS: ',conditionMessage(s)))
      next
    }
    rows[[paste(pair,collapse='|')]]<-data.frame(replicate=label,model=pair,metric='IBS',
                                                 bootstrap=s$a,original=s$o,stringsAsFactors=FALSE)
  }
  metrics<-do.call(rbind,rows)
  if(!is.null(metrics)){
    metrics$optimism<-metrics$bootstrap-metrics$original
    rownames(metrics)<-NULL
  }
  selected<-data.frame(replicate=label,model=model_names,
                       formula=sapply(model_names,function(m) formula_text(fits[[m]])),
                       status=sapply(model_names,function(m) if(inherits(fits[[m]],'error')) conditionMessage(fits[[m]]) else 'ok'),
                       stringsAsFactors=FALSE)
  rownames(selected)<-NULL
  list(replicate=label,qc_snps=qc_snps,candidates=candidates,selected=selected,metrics=metrics,
       issues=if(length(issues)) data.frame(replicate=label,issue=issues,stringsAsFactors=FALSE) else NULL)
}

run_replicate<-function(b,data_raw,index,checkpoint_dir){
  file<-file.path(checkpoint_dir,sprintf('rep_%04d.rds',b))
  if(resume && file.exists(file)) return(readRDS(file))
  set.seed(seed+b)
  run_dir<-file.path(dirname(checkpoint_dir),'running')
  if(!dir.exists(run_dir)) dir.create(run_dir,showWarnings=FALSE)
  step_file<-file.path(run_dir,sprintf('rep_%04d.txt',b))
  options(bp_rep=b,bp_step_file=step_file,bp_step='start',
          bp_deadline=Sys.time()+60*max_minutes_per_replicate)
  setTimeLimit(elapsed=60*max_minutes_per_replicate,transient=TRUE)
  out<-tryCatch(run_pipeline(data_raw[index[,b],,drop=FALSE],eval_raw=data_raw,label=b),
                error=function(e){
                  msg<-if(is_timeout(e)) paste0('timed out after ',max_minutes_per_replicate,' min, during step: ',getOption('bp_step'))
                       else paste('pipeline failed:',conditionMessage(e))
                  list(replicate=b,candidates=NULL,selected=NULL,metrics=NULL,
                       issues=data.frame(replicate=b,issue=msg))
                })
  setTimeLimit(elapsed=Inf,transient=FALSE)
  options(bp_deadline=NULL,bp_step_file=NULL)
  unlink(step_file)
  if(!is.null(out$issues) && grepl('^timed out',out$issues$issue[1])) message('Replicate ',b,': ',out$issues$issue[1])
  saveRDS(out,file)
  write_progress(checkpoint_dir)
  out
}

write_progress<-function(checkpoint_dir){
  done<-length(list.files(checkpoint_dir,pattern='^rep_[0-9]+\\.rds$'))
  txt<-paste0('Finished bootstrap replicates: ',done,' / ',B,'\nLast update: ',format(Sys.time(),'%Y-%m-%d %H:%M:%S'),'\n')
  try(writeLines(txt,file.path(dirname(checkpoint_dir),'progress.txt')),silent=TRUE)
  done
}


################## Data ###########################
if(!dir.exists(path_results)) dir.create(path_results,recursive=TRUE)
checkpoint_dir<-file.path(path_results,'checkpoints')
if(!dir.exists(checkpoint_dir)) dir.create(checkpoint_dir)

if(repeat_snp_qc){
  # QC is done inside run_pipeline (on the full data for the apparent models, on each bootstrap sample)
  data_raw<-if(pre_qc_source=='build') build_pre_qc_data() else load_object(path_data_pre_qc)
}else{
  data_raw<-prepare_raw(load_object(path_data))
}
data_raw<-as.data.frame(data_raw)
rownames(data_raw)<-NULL
check_event(data_raw)
message('Data: ',nrow(data_raw),' patients, ',sum(as.character(data_raw$Event)=='1'),' deaths, ',
        length(snp_columns(data_raw)),' SNP columns.')


################## Apparent: whole pipeline on the original data ###########################
set.seed(seed)
apparent_file<-file.path(checkpoint_dir,'apparent.rds')
if(resume && file.exists(apparent_file)){
  apparent<-readRDS(apparent_file)
}else{
  apparent<-run_pipeline(data_raw,eval_raw=NULL,label=0)
  saveRDS(apparent,apparent_file)
}
message('Apparent models (check against Table 4 of the manuscript):')
print(apparent$selected[c('model','formula')],row.names=FALSE)
if(!is.null(apparent$issues)) print(apparent$issues)
# check: SNPs kept by the QC on the full data vs the QC'd file used in the paper
qc_check<-NULL
if(repeat_snp_qc && file.exists(path_data)){
  paper_snps<-snp_columns(load_object(path_data))
  qc_check<-data.frame(SNP=sort(union(paper_snps,apparent$qc_snps)))
  qc_check$in_paper_file<-qc_check$SNP %in% paper_snps
  qc_check$kept_by_QC_here<-qc_check$SNP %in% apparent$qc_snps
  n_diff<-sum(qc_check$in_paper_file!=qc_check$kept_by_QC_here)
  message('SNP QC on the full data: ',length(apparent$qc_snps),' SNPs kept; paper file: ',length(paper_snps),
          ' SNPs; ',n_diff,' differ',if(n_diff>0) ' (see sheet QC_check; e.g. MAF_threshold 5 vs 10)' else '')
}


################## Bootstrap ###########################
set.seed(seed)
index<-replicate(B,sample.int(nrow(data_raw),replace=TRUE))
saveRDS(index,file.path(path_results,'bootstrap_indices.rds'))

t0<-Sys.time()
todo<-run_replicates[run_replicates>=1 & run_replicates<=B]
if(length(todo)==0){
  message('No replicates to run (run_replicates is NULL or outside 1:B).')
}else if(n_cores>1){
  message('Running bootstrap samples ',min(todo),'-',max(todo),' on ',n_cores,' cores ...')
  cl<-makeCluster(n_cores)
  clusterEvalQ(cl,{library(survival);library(SNPassoc);library(missForest);library(StepReg)
    library(survAUC);library(timeROC);library(pec);library(prodlim);library(dplyr)})
  clusterExport(cl,ls(globalenv()),envir=globalenv())
  batch<-parLapplyLB(cl,todo,run_replicate,data_raw=data_raw,index=index,checkpoint_dir=checkpoint_dir)
  stopCluster(cl)
}else{
  batch<-vector('list',length(todo))
  for(i in seq_along(todo)){
    batch[[i]]<-run_replicate(todo[i],data_raw,index,checkpoint_dir)
    el<-as.numeric(difftime(Sys.time(),t0,units='mins'))
    message('Bootstrap sample ',todo[i],' done (',i,'/',length(todo),' of this batch, ',round(el,1),' min)')
  }
}
if(length(todo)>0){
  batch_dir<-file.path(path_results,'batches')
  if(!dir.exists(batch_dir)) dir.create(batch_dir)
  saveRDS(batch,file.path(batch_dir,sprintf('batch_%04d_%04d.rds',min(todo),max(todo))))
  done<-write_progress(checkpoint_dir)
  message('Batch finished in ',round(as.numeric(difftime(Sys.time(),t0,units='mins')),1),' min. Replicates saved so far: ',done,'/',B)
}


################## Results (all replicates saved so far) ###########################
if(summarise){
rep_files<-sort(list.files(checkpoint_dir,pattern='^rep_[0-9]+\\.rds$',full.names=TRUE))
reps<-lapply(rep_files,readRDS)
n_loaded<-length(reps)
if(n_loaded==0) stop('No saved replicates in ',checkpoint_dir)
message('Summarising ',n_loaded,' of ',B,' bootstrap replicates.')
replicate_metrics<-do.call(rbind,lapply(reps,`[[`,'metrics'))
selected<-do.call(rbind,lapply(reps,`[[`,'selected'))
candidates<-do.call(rbind,lapply(reps,`[[`,'candidates'))
diagnostics<-do.call(rbind,c(list(apparent$issues),lapply(reps,`[[`,'issues')))
if(is.null(diagnostics)) diagnostics<-data.frame(replicate=integer(0),issue=character(0))

app<-apparent$metrics
app_value<-function(model,metric){
  v<-app$bootstrap[app$model==model & app$metric==metric]
  if(length(v)==0) NA_real_ else v
}
opt_draws<-function(model,metric){
  r<-replicate_metrics[replicate_metrics$model==model & replicate_metrics$metric==metric,]
  setNames(r$optimism,r$replicate)
}

# per model
optimism_by_model<-do.call(rbind,lapply(model_names,function(m) do.call(rbind,lapply(metric_names,function(k){
  o<-opt_draws(m,k)
  o<-o[is.finite(o)]
  a<-app_value(m,k)
  data.frame(model=m,metric=k,apparent=a,mean_optimism=if(length(o)) mean(o) else NA,
             sd_optimism=if(length(o)>1) sd(o) else NA,corrected=a-(if(length(o)) mean(o) else NA),
             successful_replicates=length(o),loaded_replicates=n_loaded)
}))))

# baseline vs SNP-augmented (same replicates for both, as in 10.bootstrap_optimism.R)
results<-do.call(rbind,lapply(names(pairs),function(pair_name){
  base<-pairs[[pair_name]][1]
  aug<-pairs[[pair_name]][2]
  do.call(rbind,lapply(metric_names,function(k){
    ob<-opt_draws(base,k)
    oa<-opt_draws(aug,k)
    common<-intersect(names(ob)[is.finite(ob)],names(oa)[is.finite(oa)])
    opt_b<-if(length(common)) mean(ob[common]) else NA
    opt_a<-if(length(common)) mean(oa[common]) else NA
    ab<-app_value(base,k)
    aa<-app_value(aug,k)
    direction<-if(k=='IBS') -1 else 1      # positive deltas favour the SNP-augmented model for every metric
    d_app<-direction*(aa-ab)
    d_opt<-direction*(opt_a-opt_b)
    data.frame(comparison=pair_name,metric=k,
               apparent_baseline=ab,apparent_augmented=aa,
               optimism_baseline=opt_b,optimism_augmented=opt_a,
               corrected_baseline=ab-opt_b,corrected_augmented=aa-opt_a,
               delta_apparent=d_app,delta_optimism=d_opt,delta_corrected=d_app-d_opt,
               successful_replicates=length(common),loaded_replicates=n_loaded)
  }))
}))

# selected variables
ok_sel<-selected[selected$status=='ok',]
sel_long<-do.call(rbind,lapply(seq_len(nrow(ok_sel)),function(i){
  v<-trimws(strsplit(ok_sel$formula[i],'+',fixed=TRUE)[[1]])
  data.frame(replicate=ok_sel$replicate[i],model=ok_sel$model[i],variable=v,stringsAsFactors=FALSE)
}))
app_sel<-apparent$selected
selection_frequency<-do.call(rbind,lapply(model_names,function(m){
  s<-sel_long[sel_long$model==m,]
  n_ok<-sum(ok_sel$model==m)
  if(nrow(s)==0) return(NULL)
  tab<-sort(table(s$variable),decreasing=TRUE)
  app_vars<-trimws(strsplit(app_sel$formula[app_sel$model==m],'+',fixed=TRUE)[[1]])
  data.frame(model=m,variable=names(tab),n_selected=as.integer(tab),
             percent=round(100*as.integer(tab)/n_ok,1),
             in_apparent_model=names(tab) %in% app_vars,successful_replicates=n_ok,stringsAsFactors=FALSE)
}))
# SNP inheritance model of the selected SNPs (from that replicate's encoding)
snp_cand<-candidates[candidates$type=='SNP' & candidates$candidate,c('replicate','variable','inheritance')]
snp_sel<-merge(sel_long[grepl(snp_pattern,sel_long$variable),],snp_cand,by=c('replicate','variable'),all.x=TRUE)
if(nrow(snp_sel)>0){
  inh<-aggregate(replicate~model+variable+inheritance,data=snp_sel,FUN=length)
  inh<-reshape(inh,idvar=c('model','variable'),timevar='inheritance',direction='wide')
  colnames(inh)<-sub('^replicate\\.','n_',colnames(inh))
  selection_frequency<-merge(selection_frequency,inh,by=c('model','variable'),all.x=TRUE)
  selection_frequency<-selection_frequency[order(match(selection_frequency$model,model_names),-selection_frequency$percent),]
}

snp_model_summary<-do.call(rbind,lapply(model_names,function(m){
  s<-ok_sel[ok_sel$model==m,]
  if(nrow(s)==0) return(NULL)
  vars<-lapply(strsplit(s$formula,'+',fixed=TRUE),trimws)
  n_snp<-sapply(vars,function(v) sum(grepl(snp_pattern,v)))
  data.frame(model=m,successful_replicates=nrow(s),
             percent_with_at_least_1_SNP=round(100*mean(n_snp>0),1),
             median_SNPs=median(n_snp),IQR_SNPs=paste(quantile(n_snp,c(.25,.75)),collapse='-'),
             median_variables=median(lengths(vars)),IQR_variables=paste(quantile(lengths(vars),c(.25,.75)),collapse='-'))
}))

qc_frequency<-NULL
if(repeat_snp_qc){
  qc_all<-unlist(lapply(reps,`[[`,'qc_snps'))
  n_qc<-sum(sapply(reps,function(r) length(r$qc_snps)>0))
  if(length(qc_all)){
    tab<-sort(table(qc_all),decreasing=TRUE)
    qc_frequency<-data.frame(SNP=names(tab),n_replicates_passed_QC=as.integer(tab),
                             percent=round(100*as.integer(tab)/n_qc,1),passed_QC_full_data=names(tab) %in% apparent$qc_snps)
  }
}

candidate_summary<-aggregate(replicate~type+variable,data=candidates[candidates$candidate,],FUN=length)
names(candidate_summary)[3]<-'n_replicates_candidate'
candidate_summary$percent<-round(100*candidate_summary$n_replicates_candidate/n_loaded,1)
candidate_summary<-candidate_summary[order(candidate_summary$type,-candidate_summary$percent),]


################## Save ###########################
round_df<-function(df,d=4){ for(v in names(df)) if(is.numeric(df[[v]])) df[[v]]<-round(df[[v]],d); df }
wb<-createWorkbook()
sheets<-list(Results=round_df(results),Optimism_by_model=round_df(optimism_by_model),
             Apparent_models=apparent$selected[c('model','formula','status')],
             Selected_features=selected,Selection_frequency=selection_frequency,
             SNP_model_summary=snp_model_summary,Candidate_frequency=candidate_summary,
             QC_SNP_frequency=qc_frequency,QC_check=qc_check,
             Candidates=candidates,Replicate_metrics=round_df(replicate_metrics,5),Diagnostics=diagnostics)
for(s in names(sheets)){
  addWorksheet(wb,s)
  if(!is.null(sheets[[s]]) && nrow(sheets[[s]])>0) writeData(wb,s,sheets[[s]])
}
saveWorkbook(wb,file.path(path_results,'Bootstrap_full_pipeline_optimism.xlsx'),overwrite=TRUE)
saveRDS(list(settings=list(B=B,n_loaded=n_loaded,seed=seed,repeat_snp_qc=repeat_snp_qc,p_screen=p_screen,stepwise_sls=stepwise_sls,
                           force_score=force_score,impute_with_outcome=impute_with_outcome,
                           StepReg=as.character(packageVersion('StepReg')),SNPassoc=as.character(packageVersion('SNPassoc'))),
             apparent=apparent,results=results,optimism_by_model=optimism_by_model,selected=selected,
             selection_frequency=selection_frequency,snp_model_summary=snp_model_summary,
             qc_frequency=qc_frequency,qc_check=qc_check,qc_snps=lapply(reps,`[[`,'qc_snps'),
             candidates=candidates,replicate_metrics=replicate_metrics,diagnostics=diagnostics),
        file.path(path_results,'Bootstrap_full_pipeline_optimism.rds'))

print(round_df(results,3),row.names=FALSE)
print(snp_model_summary,row.names=FALSE)
message('Done in ',round(as.numeric(difftime(Sys.time(),t0,units='hours')),2),' h. Results in ',path_results)
} else {
  message('summarise = FALSE: results not written. Set run_replicates<-NULL and summarise<-TRUE to combine the saved replicates.')
}
