############################################ COX Regression models: multivariate modelling -> Data Driven Clinical/ Data Driven Clinical + SNP ###################
rm(list=ls())
################### Libraries #####################
library(reshape2)
library(arsenal)
library(survival)
library(dplyr)
library(SNPassoc)
set.seed(123)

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


################## Data ###########################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_filtered.Rda')
all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% c("TOTAL.SS")]
all_cause_SNP_filtered$MPV<-as.numeric(all_cause_SNP_filtered$MPV)
all_cause_SNP_filtered$PDW<-as.numeric(all_cause_SNP_filtered$PDW)


load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_MACCE_dataset_filtered.Rda')
MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% c("TOTAL.SS")]
MACCE_SNP_filtered$MPV<-as.numeric(MACCE_SNP_filtered$MPV)
MACCE_SNP_filtered$PDW<-as.numeric(MACCE_SNP_filtered$PDW)

#load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_6year_filtered.Rda')
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_6year_filtered_MAF_10.Rda')
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% c("TOTAL.SS")]
all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)

######################## Engineering the culprit vessel (LM or Not) ######################
all_cause_SNP_filtered$culprit_vessel_LM<-ifelse(all_cause_SNP_filtered$`culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM`=='4',1,0)
MACCE_SNP_filtered$culprit_vessel_LM<-ifelse(MACCE_SNP_filtered$`culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM`=='4',1,0)
all_cause_SNP_filtered_6year$culprit_vessel_LM<-ifelse(all_cause_SNP_filtered_6year$`culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM`=='4',1,0)

all_cause_SNP_filtered$culprit_vessel_LM[is.na(all_cause_SNP_filtered$culprit_vessel_LM)]<-0
MACCE_SNP_filtered$culprit_vessel_LM[is.na(MACCE_SNP_filtered$culprit_vessel_LM)]<-0
all_cause_SNP_filtered_6year$culprit_vessel_LM[is.na(all_cause_SNP_filtered_6year$culprit_vessel_LM)]<-0

all_cause_SNP_filtered$culprit_vessel_LM<-as.factor(all_cause_SNP_filtered$culprit_vessel_LM)
MACCE_SNP_filtered$culprit_vessel_LM<-as.factor(MACCE_SNP_filtered$culprit_vessel_LM)
all_cause_SNP_filtered_6year$culprit_vessel_LM<-as.factor(all_cause_SNP_filtered_6year$culprit_vessel_LM)




#################### 3-year All cause mortality #################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/Clinical_univariate_results.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

colnames(all_cause_SNP_filtered)<-make.names(colnames(all_cause_SNP_filtered))

all_cause_SNP_filtered<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event',
                                                                                       cols_multpl_factors,cols_multpl_factors_snp,'AGE','Gender','GFR',
                                                                                       "LVEF.","CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE","PERIPHERAL.VASCULAR.DISEASE",
                                                                                       "SYNTAX.SCORE","culprit_vessel_LM",'ACS')]

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(all_cause_SNP_filtered)[which(grepl("rs",colnames(all_cause_SNP_filtered)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}

library(SNPassoc)
snp_nums<-which(colnames(all_cause_SNP_filtered) %in% snps)
data<-setupSNP(all_cause_SNP_filtered,snp_nums,sep="")
all_cause_SNP_filtered<-snp_numeric_convert(data,snps,levels_wanted)

########### Imputation 
library(missForest)
all_cause_SNP_filtered$MPV<-as.numeric(all_cause_SNP_filtered$MPV)
all_cause_SNP_filtered$PDW<-as.numeric(all_cause_SNP_filtered$PDW)
res_missforest <- missForest(all_cause_SNP_filtered)
all_cause_SNP_filtered<-res_missforest$ximp
calculation_SYNTAXII<-function(dataset){
  term_ss<-0.308*as.numeric(dataset$SYNTAX.SCORE)
  term_age<-0.33*(dataset$AGE-40)
  term_age[term_age<0]<-0
  
  term_gfr<-0.26*(90-dataset$GFR)
  term_gfr[term_gfr<0]<-0
  
  term_lvef<-0.75*(50-dataset$LVEF.)
  term_lvef[term_lvef<0]<-0
  
  term_culprit<-2.5*as.numeric(as.character(dataset$culprit_vessel_LM))
  term_gender<-6.67*ifelse(dataset$Gender==0,1,0)
  term_copd<-4*as.numeric(as.character(dataset$CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE))
  term_pvd<-13.16*as.numeric(as.character(dataset$PERIPHERAL.VASCULAR.DISEASE))
  
  syntax_II<-round(term_ss+term_age+term_gfr+term_lvef+term_culprit+term_gender+term_copd+term_pvd,2)
  return(syntax_II)
  }
syntaxII<-calculation_SYNTAXII(all_cause_SNP_filtered)
all_cause_SNP_filtered$SYNTAX.SCORE.II<-syntaxII






########### 1.1 Data driven Clinical model #################
## Load candidate features from univariate results 
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/Clinical_univariate_results.Rda')

candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]
cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

names_dataset<-colnames(all_cause_SNP_filtered)
colnames(all_cause_SNP_filtered)<-make.names(colnames(all_cause_SNP_filtered))

dataset<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event',cols_multpl_factors)]

#Exclude SYNTAX SCORE 
dataset<-dataset[!colnames(dataset) %in% c('SYNTAX.SCORE')]

dataset$Event<-as.numeric(as.character(dataset$Event))


#Exclude variables here
dataset<-dataset[!colnames(dataset) %in% c('CCB','ACS','chronic.coronary1',"CHRONIC.KIDNEY.FAILURE","SMOKING")]

library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ X....FAMILY.HISTORY"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  if(!candidate %in% c("SMOKING","AGE")){
  formula <- paste0(formula, " + ", candidate)
  }
}
form <- as.formula(formula)
res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric=c("SL"),sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)

# Schoenfield residuals
test.res<-cox.zph(final_cox)
test.res
library(survminer)
ggcoxzph(test.res)


# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)



predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
 HR_med<-round(res_row$HR,2)
 HR_low<-round(res_row$X2.5..,2)
 HR_upper<-round(res_row$X97.5..,2)
 p_value<-round(res_row$p_value,3)
 
 HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
 
 predictors<-c(predictors,predictor)
 HRs<-c(HRs,HR)
 p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table
#################### ACS not chosen 

### Univariate same 
predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$`HR Lower`,2)
  HR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]


library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")

########### 1.2 Data Driven Clinical + SNP model #####################
## Load candidate features from univariate results 
set.seed(123)
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/Clinical_univariate_results.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]


cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}


dataset<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event',cols_multpl_factors,cols_multpl_factors_snp)]
#Exclude SYNTAX SCORE 
dataset<-dataset[!colnames(dataset) %in% c('SYNTAX.SCORE','WorstTIMIflow')]

dataset$Event<-as.numeric(as.character(dataset$Event))
#Exclude variables here
dataset<-dataset[!colnames(dataset) %in% c('CCB','ACS','chronic.coronary1','SMOKING','rs1330344',
                                           'rs515135','rs12413409','rs11984041','rs11568820',
                                           'rs4244285','AGE','chronic.coronary')]

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}

library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ Gender"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)


res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)
final_formula_str <- res$performance$model

# Convert to formula
final_formula <- as.formula(final_formula_str)

# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Schoenfield residuals
test.res<-cox.zph(final_cox)
test.res
#library(survminer)
#ggcoxzph(test.res)
#ggcoxdiagnostics(final_cox, type = "dfbeta",
       #          linear.predictions = FALSE, ggtheme = theme_bw())

#ggcoxfunctional(Surv(Time, Event) ~ LVEF. + log(LVEF.) + sqrt(LVEF.), data = dataset)

# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))


res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table







### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)

#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL

# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")





########### 1.3 SYNTAX SCORE model #################
dataset<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event','SYNTAX.SCORE')]
dataset$Event<-as.numeric(as.character(dataset$Event))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE"
form <- as.formula(formula)

final_cox <- coxph(form, data = dataset)

summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))





########### 1.4 SYNTAX SCORE model + SNPs #########################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event','SYNTAX.SCORE',cols_multpl_factors_snp)]
dataset$Event<-as.numeric(as.character(dataset$Event))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
candidates<-candidates[!candidates %in% c('rs515135','rs1330344','rs5918','rs11568820',
                                          'rs9818870','rs12413409','rs4244285','rs11984041',
                                          'rs11191416','rs12205331','rs12976411','rs663129','rs4845625',
                                          'rs6689306')]
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)
res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)

final_formula_str <- res$performance$model

# Convert to formula
final_formula <- as.formula(final_formula_str)

# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)

# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table


#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL

### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors), ]


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")




library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")







########### 1.5 SYNTAX SCORE II model ############################
dataset<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event','SYNTAX.SCORE.II')]
dataset$Event<-as.numeric(as.character(dataset$Event))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE.II"
form <- as.formula(formula)

final_cox <- coxph(form, data = dataset)

summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

########### 1.6 SYNTAX SCORE II model + SNPS ##############################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-all_cause_SNP_filtered[colnames(all_cause_SNP_filtered) %in% c('Time','Event','SYNTAX.SCORE.II',cols_multpl_factors_snp)]
dataset$Event<-as.numeric(as.character(dataset$Event))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE.II"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)

res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)
# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table


#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL





### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")


















#################### 3-year MACCE #################
################## Data
set.seed(123)
#load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_filtered.Rda')
#all_cause_SNP_filtered<-all_cause_SNP_filtered[!colnames(all_cause_SNP_filtered) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_MACCE_dataset_filtered.Rda')
MACCE_SNP_filtered<-MACCE_SNP_filtered[!colnames(MACCE_SNP_filtered) %in% c("TOTAL.SS","WorstTIMIflow")]
MACCE_SNP_filtered$culprit_vessel_LM<-ifelse(MACCE_SNP_filtered$`culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM`=='4',1,0)
MACCE_SNP_filtered$culprit_vessel_LM[is.na(MACCE_SNP_filtered$culprit_vessel_LM)]<-0
MACCE_SNP_filtered$culprit_vessel_LM<-as.factor(MACCE_SNP_filtered$culprit_vessel_LM)

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/Clinical_univariate_results.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]


cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

colnames(MACCE_SNP_filtered)<-make.names(colnames(MACCE_SNP_filtered))

MACCE_SNP_filtered<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE',
                                                                                       cols_multpl_factors,cols_multpl_factors_snp,'AGE','Gender','GFR',
                                                                                       "LVEF.","CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE","PERIPHERAL.VASCULAR.DISEASE",
                                                                                       "SYNTAX.SCORE","culprit_vessel_LM",'ACS')]


#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(MACCE_SNP_filtered)[which(grepl("rs",colnames(MACCE_SNP_filtered)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}


library(SNPassoc)
snp_nums<-which(colnames(MACCE_SNP_filtered) %in% snps)
data<-setupSNP(MACCE_SNP_filtered,snp_nums,sep="")
MACCE_SNP_filtered<-snp_numeric_convert(data,snps,levels_wanted)



########### Imputation 
library(missForest)
res_missforest <- missForest(MACCE_SNP_filtered)

MACCE_SNP_filtered<-res_missforest$ximp


calculation_SYNTAXII<-function(dataset){
  term_ss<-0.308*as.numeric(dataset$SYNTAX.SCORE)
  term_age<-0.33*(dataset$AGE-40)
  term_age[term_age<0]<-0
  
  term_gfr<-0.26*(90-dataset$GFR)
  term_gfr[term_gfr<0]<-0
  
  term_lvef<-0.75*(50-dataset$LVEF.)
  term_lvef[term_lvef<0]<-0
  
  term_culprit<-2.5*as.numeric(as.character(dataset$culprit_vessel_LM))
  term_gender<-6.67*ifelse(dataset$Gender==0,1,0)
  term_copd<-4*as.numeric(as.character(dataset$CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE))
  term_pvd<-13.16*as.numeric(as.character(dataset$PERIPHERAL.VASCULAR.DISEASE))
  
  syntax_II<-round(term_ss+term_age+term_gfr+term_lvef+term_culprit+term_gender+term_copd+term_pvd,2)
  return(syntax_II)
}

syntaxII<-calculation_SYNTAXII(MACCE_SNP_filtered)
MACCE_SNP_filtered$SYNTAX.SCORE.II<-syntaxII







########### 2.1 Data driven Clinical model######################
## Load candidate features from univariate results 
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/Clinical_univariate_results.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]
cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

names_dataset<-colnames(MACCE_SNP_filtered)
colnames(MACCE_SNP_filtered)<-make.names(colnames(MACCE_SNP_filtered))

dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE',cols_multpl_factors)]

#Exclude SYNTAX SCORE 
dataset<-dataset[!colnames(dataset) %in% c('SYNTAX.SCORE','SYNTAX.SCORE.II','SYNTAX.RISK','WorstTIMIflow')]

dataset$MACCE<-as.numeric(as.character(dataset$MACCE))

library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','MACCE'))
formula <- "Surv(Time, MACCE) ~ Gender"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)
res<-stepwise(form,data=dataset,type="cox",strategy = "backward",metric="AIC",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table

### Univariate same 
predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$`HR Lower`,2)
  HR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]


library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")




















########### 2.2 Data Driven Clinical + SNP model ############
## Load candidate features from univariate results 
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/Clinical_univariate_results.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]


cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}


dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE',cols_multpl_factors,cols_multpl_factors_snp)]
#Exclude SYNTAX SCORE 
dataset<-dataset[!colnames(dataset) %in% c('SYNTAX.SCORE','SYNTAX.RISK','SYNTAX.SCORE.II')]

dataset$MACCE<-as.numeric(as.character(dataset$MACCE))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}




library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','MACCE'))
candidates<-candidates[!candidates %in% c("rs2070600","Gender")]
formula <- "Surv(Time, MACCE) ~ SMOKING"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)
res<-stepwise(form,data=dataset,type="cox",strategy = "backward",metric="SL",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)
# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table




### Univariate same 
predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$`HR Lower`,2)
  HR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table_un[res_table_un$Predictors %in% res_table$Predictors,]



### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)

#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL

# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")





########### 2.3 SYNTAX SCORE model  ##########################
dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE')]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))
formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE"
form <- as.formula(formula)

final_cox<- coxph(form, data = dataset)

summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
########### 2.4 SYNTAX SCORE model + SNPs
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE',cols_multpl_factors_snp)]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
dataset<-dataset[!colnames(dataset) %in% c("rs2070600")]
candidates<-setdiff(colnames(dataset),c('Time','MACCE'))
formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)


res<-stepwise(form,data=dataset,type="cox",strategy = "backward",metric="SL",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))


res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table

########### 2.5 SYNTAX SCORE II model
dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE.II')]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))
formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE.II"
form <- as.formula(formula)
final_cox <- coxph(form, data = dataset)
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
########### 2.6 SYNTAX SCORE II model + SNPs
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE.II',cols_multpl_factors_snp)]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
#dataset<-dataset[!colnames(dataset) %in% c("rs2070600")]
candidates<-setdiff(colnames(dataset),c('Time','MACCE'))
formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE.II"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)
res<-stepwise(form,data=dataset,type="cox",strategy = "backward",metric="SL",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))


res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table

### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]

library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[3:length(form_init)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")












########### 2.4 SYNTAX SCORE model + SNPs #########################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE',cols_multpl_factors_snp)]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','MACCE'))

formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)


res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05,include="SYNTAX.SCORE")

final_formula_str <- res$performance$model

# Convert to formula
final_formula <- as.formula(final_formula_str)

# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)

# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table


#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL

### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]



##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")




library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")







########### 2.5 SYNTAX SCORE II model ############################
dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE.II')]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))
formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE.II"
form <- as.formula(formula)

final_cox <- coxph(form, data = dataset)

summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

########### 2.6 SYNTAX SCORE II model + SNPS ##############################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-MACCE_SNP_filtered[colnames(MACCE_SNP_filtered) %in% c('Time','MACCE','SYNTAX.SCORE.II',cols_multpl_factors_snp)]
dataset$MACCE<-as.numeric(as.character(dataset$MACCE))

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_MACCE/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','MACCE'))
formula <- "Surv(Time, MACCE) ~ SYNTAX.SCORE.II"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)

res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)
# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table


#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL





### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")



















####################### All cause mortality - 6 years ##############################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/Clinical_univariate_results_MAF_10.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_univariate_results_MAF_10.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

colnames(all_cause_SNP_filtered_6year)<-make.names(colnames(all_cause_SNP_filtered_6year))

all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event',
                                                                                       cols_multpl_factors,cols_multpl_factors_snp,'AGE','Gender','GFR',
                                                                                       "LVEF.","CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE","PERIPHERAL.VASCULAR.DISEASE",
                                                                                       "SYNTAX.SCORE","culprit_vessel_LM",'ACS')]

#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_levels_MAF_10.Rda')
levels_wanted<-list()
snps<-colnames(all_cause_SNP_filtered_6year)[which(grepl("rs",colnames(all_cause_SNP_filtered_6year)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}

library(SNPassoc)
snp_nums<-which(colnames(all_cause_SNP_filtered_6year) %in% snps)
data<-setupSNP(all_cause_SNP_filtered_6year,snp_nums,sep="")
all_cause_SNP_filtered_6year<-snp_numeric_convert(data,snps,levels_wanted)


all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)

########### Imputation 
library(missForest)
res_missforest <- missForest(all_cause_SNP_filtered_6year)
all_cause_SNP_filtered_6year<-res_missforest$ximp


calculation_SYNTAXII<-function(dataset){
  term_ss<-0.308*as.numeric(dataset$SYNTAX.SCORE)
  term_age<-0.33*(dataset$AGE-40)
  term_age[term_age<0]<-0
  
  term_gfr<-0.26*(90-dataset$GFR)
  term_gfr[term_gfr<0]<-0
  
  term_lvef<-0.75*(50-dataset$LVEF.)
  term_lvef[term_lvef<0]<-0
  
  #term_culprit<-2.5*as.numeric(as.character(dataset$culprit_vessel_LM))
  term_gender<-6.67*ifelse(dataset$Gender==0,1,0)
  term_copd<-4*as.numeric(as.character(dataset$CHRONIC.PULMONARY.OBSTRUCTIVE.DISEASE))
  term_pvd<-13.16*as.numeric(as.character(dataset$PERIPHERAL.VASCULAR.DISEASE))
  
  syntax_II<-round(term_ss+term_age+term_gfr+term_lvef+term_gender+term_copd+term_pvd,2)
  return(syntax_II)
}

syntaxII<-calculation_SYNTAXII(all_cause_SNP_filtered_6year)
all_cause_SNP_filtered_6year$SYNTAX.SCORE.II<-syntaxII






########### 3.1 Data driven Clinical model#########################
## Load candidate features from univariate results 
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/Clinical_univariate_results_MAF_10.Rda')

candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]
cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

names_dataset<-colnames(all_cause_SNP_filtered_6year)
colnames(all_cause_SNP_filtered_6year)<-make.names(colnames(all_cause_SNP_filtered_6year))

dataset<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event',cols_multpl_factors)]

#Exclude SYNTAX SCORE 
dataset<-dataset[!colnames(dataset) %in% c('SYNTAX.SCORE','SYNTAX.RISK','SYNTAX.BINARY')]

dataset$Event<-as.numeric(as.character(dataset$Event))


#Exclude variables here
dataset<-dataset[!colnames(dataset) %in% c('CCB','X....FAMILY.HISTORY','Briliique',
                                           'MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','PIV','Gender','CRUSADE.SCORE','B.BLOCKER')]
#dataset$PIV<-log(dataset$PIV)


library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ HYPERTENSION"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)
res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)

final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)

# Schoenfield residuals
test.res<-cox.zph(final_cox)
test.res
#library(survminer)
#ggcoxzph(test.res)


# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)



predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table

### Univariate same 
predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$`HR Lower`,2)
  HR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]


library(officer)
library(flextable)


# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")

########### 3.2 Data Driven Clinical + SNP model #########################
## Load candidate features from univariate results 
set.seed(123)
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/Clinical_univariate_results_MAF_10.Rda')
candidates_clinical<-results_univ_cox[results_univ_cox$`p (LRT)`< 0.10,]

load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_univariate_results_MAF_10.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]


cols_multpl_factors<-c()
for(col in candidates_clinical$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors){
      next
    }
    cols_multpl_factors<-c(cols_multpl_factors,splitted[1])
  }else{
    cols_multpl_factors<-c(cols_multpl_factors,col)
  }
}

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}


dataset<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event',cols_multpl_factors,cols_multpl_factors_snp)]
#Exclude SYNTAX SCORE 
dataset<-dataset[!colnames(dataset) %in% c('SYNTAX.SCORE','WorstTIMIflow','SYNTAX.RISK','SYNTAX.BINARY',
                                           'ATRIAL.FIBRILLATION','HEART.FAILURE','PIV',
                                           'ACS',"X....FAMILY.HISTORY",'rs1042713')]
#dataset$PIV<-log(dataset$PIV)
dataset$Event<-as.numeric(as.character(dataset$Event))

#Exclude variables here
dataset<-dataset[!colnames(dataset) %in% c('CCB','X....FAMILY.HISTORY','Briliique',
                                           'MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','Gender','CRUSADE.SCORE','B.BLOCKER',
                                           'rs6725887','rs1799945','rs17678683',
                                           'rs16986953','rs11984041','rs12413409','ACEI')]
#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_levels_MAF_10.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}

library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ HYPERTENSION"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)


res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)
final_formula_str <- res$performance$model

# Convert to formula
final_formula <- as.formula(final_formula_str)

# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)

# Schoenfield residuals
test.res<-cox.zph(final_cox)
test.res
#library(survminer)
#ggcoxzph(test.res)
#ggcoxdiagnostics(final_cox, type = "dfbeta",
#          linear.predictions = FALSE, ggtheme = theme_bw())

#ggcoxfunctional(Surv(Time, Event) ~ LVEF. + log(LVEF.) + sqrt(LVEF.), data = dataset)

# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))


res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table







### Univariate same 
### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)


# Create a Word document
#Re-arrange the rows to keep clinical and rs seperate
rs_rows<-grepl("rs",res_table$Predictors)
rs_names<-res_table$Predictors[rs_rows]
rs_names<-rs_names[order(rs_names)]
clinical_names<-res_table$Predictors[!rs_rows]
row.names(res_table)<-res_table$Predictors
res_table<-res_table[c(clinical_names,rs_names),]
row.names(res_table)<-NULL

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")


##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")


########### 3.3 SYNTAX SCORE model ##############
dataset<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event','SYNTAX.SCORE')]
dataset$Event<-as.numeric(as.character(dataset$Event))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE"
form <- as.formula(formula)

final_cox <- coxph(form, data = dataset)

summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))





########### 3.4 SYNTAX SCORE model + SNPs ###############
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event','SYNTAX.SCORE',cols_multpl_factors_snp)]
dataset$Event<-as.numeric(as.character(dataset$Event))
dataset<-dataset[!colnames(dataset) %in% c('CCB','X....FAMILY.HISTORY','Briliique',
                                           'MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','Gender',
                                           'rs6725887','rs1799945','rs17678683',
                                           'rs16986953','rs11984041','rs12413409',' rs11191416',
                                           'rs11191416')]
#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)


res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)

final_formula_str <- res$performance$model

# Convert to formula
final_formula <- as.formula(final_formula_str)

# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)

# Look at results
summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))
res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table


### Univariate same 
### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)

res_table<-res_table[order(res_table$Predictors),]
# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")



##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")


########### 3.5 SYNTAX SCORE II model #########
dataset<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event','SYNTAX.SCORE.II')]
dataset$Event<-as.numeric(as.character(dataset$Event))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE.II"
form <- as.formula(formula)

final_cox <- coxph(form, data = dataset)

summary(final_cox)

# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

########### 3.6 SYNTAX SCORE II model + SNPS ################
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_univariate_results.Rda')
candidates_snp<-results_univ_cox_snp[results_univ_cox_snp$`p (LRT)`< 0.10,]

cols_multpl_factors_snp<-c()
for(col in candidates_snp$Predictor){
  splitted<-strsplit(col,": Ref")[[1]]
  if(length(splitted)>1){
    if(splitted[1] %in% cols_multpl_factors_snp){
      next
    }
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,splitted[1])
  }else{
    cols_multpl_factors_snp<-c(cols_multpl_factors_snp,col)
  }
}

dataset<-all_cause_SNP_filtered_6year[colnames(all_cause_SNP_filtered_6year) %in% c('Time','Event','SYNTAX.SCORE.II',cols_multpl_factors_snp)]
dataset$Event<-as.numeric(as.character(dataset$Event))
dataset<-dataset[!colnames(dataset) %in% c('CCB','X....FAMILY.HISTORY','Briliique',
                                           'MHR','SMOKING','CHRONIC.KIDNEY.FAILURE','Gender',
                                           'rs6725887','rs1799945','rs17678683',
                                           'rs16986953','rs11984041','rs12413409',' rs11191416',
                                           'rs11191416')]
#### Load SNP levels ###
load('C:/Users/30697/Desktop/PhD/Working/Survival/Results/COX_univariate_Death_6year/SNP_levels.Rda')
levels_wanted<-list()
snps<-colnames(dataset)[which(grepl("rs",colnames(dataset)))]
length_snps<-length(snps)
for(rs in snps){
  levels_wanted[[rs]]<-levels_snp[[rs]]
}



library(StepReg)
candidates<-setdiff(colnames(dataset),c('Time','Event'))
formula <- "Surv(Time, Event) ~ SYNTAX.SCORE.II"
length_candidates<-length(candidates)
for (candidate in candidates[2:length_candidates]){
  formula <- paste0(formula, " + ", candidate)
}
form <- as.formula(formula)

res<-stepwise(form,data=dataset,type="cox",strategy = "bidirection",metric="SL",sls=0.05)
final_formula_str <- res$performance$model
# Convert to formula
final_formula <- as.formula(final_formula_str)
# Fit Cox model
final_cox <- coxph(final_formula, data = dataset)
# Look at results
summary(final_cox)
cox.zph(final_cox)
# Hazard ratios with 95% CI
exp(cbind(HR = coef(final_cox), confint(final_cox)))

res_HR<-data.frame(exp(cbind(HR = coef(final_cox), confint(final_cox))))
res_p<-summary(final_cox)$coefficients[,5]
res_HR$p_value<-res_p
res_HR<-round(res_HR,3)

predictors<-c()
HRs<-c()
p_values<-c()
for(row in 1:nrow(res_HR)){
  res_row<-res_HR[row,]
  predictor<-row.names(res_row)
  
  HR_med<-round(res_row$HR,2)
  HR_low<-round(res_row$X2.5..,2)
  HR_upper<-round(res_row$X97.5..,2)
  p_value<-round(res_row$p_value,3)
  
  HR<-paste0(HR_med,"(",HR_low,"-",HR_upper,")")
  
  predictors<-c(predictors,predictor)
  HRs<-c(HRs,HR)
  p_values<-c(p_values,p_value)
}

res_table<-data.frame(Predictors=predictors,HR=HRs,p_value=p_values)
res_table



### Univariate same 
predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox_snp)){
  res_row<-results_univ_cox_snp[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un$Predictors<-paste0(res_table_un$Predictors,1)

predictors<-c()
ORs<-c()
p_values<-c()
for(row in 1:nrow(results_univ_cox)){
  res_row<-results_univ_cox[row,]
  predictor<-res_row$Predictor
  
  OR_med<-round(res_row$HR,2)
  OR_low<-round(res_row$`HR Lower`,2)
  OR_upper<-round(res_row$`HR Upper`,2)
  p_value<-round(res_row$`p (LRT)`,3)
  
  OR<-paste0(OR_med,"(",OR_low,"-",OR_upper,")")
  
  predictors<-c(predictors,predictor)
  ORs<-c(ORs,OR)
  p_values<-c(p_values,p_value)
}
res_table_un_cl<-data.frame(Predictors=predictors,HR=ORs,p_value=p_values)

res_table_un<-rbind(res_table_un_cl,res_table_un)
res_table_un_wanted<-res_table_un[res_table_un$Predictors %in% res_table$Predictors,]
res_table_un_wanted<-res_table_un_wanted[order(res_table_un_wanted$Predictors),]
library(officer)
library(flextable)

res_table<-res_table[order(res_table$Predictors),]
# Create a Word document
doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Multivariate_table.docx")

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(res_table_un_wanted)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Univar_table.docx")

##### SNP levels
form_init<-strsplit(final_formula_str,split="\\+")[[1]]
wanted<-form_init[grepl("rs",form_init)]
wanted<-wanted[order(wanted)]
form_init <- trimws(wanted)
levels_wanted<-c()
model_wanted<-c()
for(snp in form_init){
  levels_i<-levels_snp[[snp]]
  
  levels_wanted<-c(levels_wanted,levels_i[2])
  
  splitted<-strsplit(levels_i[2],split='-')[[1]]
  if(length(splitted)==2){
    model_wanted<-c(model_wanted,'Dominant')
  }else{
    model_wanted<-c(model_wanted,'Recessive')
  }
}

rows<-c()
for(i in 1:length(form_init)){
  snp<-form_init[i]
  levels<-levels_wanted[i]
  model<-model_wanted[i]
  setence<-paste0(snp,' (',model,') ','[',levels,']')
  rows<-c(rows,setence)
}
df<-data.frame(Predictors=rows)

doc <- read_docx() |> 
  body_add_par("Example Data Table", style = "heading 1") |> 
  body_add_flextable(flextable(df)) |> 
  body_add_par("Generated automatically in R.", style = "Normal")

print(doc, target = "C:/Users/30697/Desktop/Levels.docx")






