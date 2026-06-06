############################################# Merging and managing clinical dataset - GESS #############################
rm(list=ls())
####### Libraries ######
library(readxl)
library("tidyverse")
###### Functions #######
merge_tables <- function(tables){
  data_table<-full_join(x=tables[1][[1]],y=tables[2][[1]],by="ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ")
  for (i in 3:length(tables)){
    data_table<-full_join(x=data_table,y=tables[i][[1]],by="ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ")
  }
  return(data_table)
}

columns_renaming<-function(old_columns,new_columns,dataset){
  for(i in 1:length(new_columns)){
    names(dataset)[names(dataset)==old_columns[i]] <- new_columns[i]
  }
  return(dataset)
}
###### Code databook
path_book <- 'C:/Users/30697/Desktop/PhD/Data/GESS/Coding Book for Survival Analysis_ap.xlsx'
data_book <-read_xlsx(path_book)

survival_all <-data_book[data_book$`Selection for Survival Analysis`%in% c("Selected",'To be selected as well'),]
features <-c('ID',"TOTAL SS",survival_all$`Variable Name`,'other.other','ACS')

###### Main code #########
path_data <- 'C:/Users/30697/Desktop/PhD/Data/GESS/PatientData_final_TD_ap_22.10.xlsx'
sheets <- readxl::excel_sheets(path_data) 
### Patient, History, differential, entry, biochemical, syntax tables only
#Colnames different -> need to read first without header and then use header
patient_table_names <-data.frame(read_excel(path_data,sheet=sheets[1],col_names = FALSE))[1,]
patient_table<-data.frame(read_excel(path_data,sheet=sheets[1]))
colnames(patient_table)<-patient_table_names
patient_table<-patient_table[colnames(patient_table) %in% c('ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ','Gender')]




history_names <-data.frame(read_excel(path_data,sheet=sheets[2],col_names = FALSE))[1,]
history_table<-data.frame(read_excel(path_data,sheet=sheets[2]))
colnames(history_table)<-history_names
history_table<-history_table[colnames(history_table) %in% c('ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ','HYPERTENSION','DIABETES MELLITUS','DYSLIPIDAEMIA', '(+) FAMILY HISTORY',
                                                            'SMOKING','AGE','PREVIOUS STROKE','CHRONIC KIDNEY FAILURE','PERIPHERAL VASCULAR DISEASE',
                                                            'AORTIC ANEURYSMS', 'CHRONIC PULMONARY OBSTRUCTIVE DISEASE','AUTOIMMUNE DISEASE',
                                                            'ATRIAL FIBRILLATION','Known CAD')]

history_table<-history_table[1:1046,]

differential_names <-data.frame(read_excel(path_data,sheet=sheets[3],col_names=FALSE))[1,]
differential_table<-data.frame(read_excel(path_data,sheet=sheets[3]))
colnames(differential_table)<-differential_names
differential_table<-differential_table[colnames(differential_table) %in% c('ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ','STEMI',"chronic coronary" ,'ΚΑΡΔΙΑΚΗ ΑΝΕΠΑΡΚΕΙΑ')]
colnames(differential_table)[4]<-'HEART FAILURE'



entry_names<-data.frame(read_excel(path_data,sheet=sheets[4],col_names = FALSE))[1,]
entry_table<-data.frame(read_excel(path_data,sheet=sheets[4]))
colnames(entry_table)<-entry_names
entry_table<-entry_table[colnames(entry_table) %in% c("ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","CHEST PAIN","DYSPNEA","EASY FATIGUE","ST-T CHANGES",
                                                      "BMI","CRUSADE SCORE","GRACE SCORE","Q wave in ECG" 
  
)]





biochemical_names<-data.frame(read_excel(path_data,sheet=sheets[5],col_names = FALSE))[1,]
biochemical_table<-data.frame(read_excel(path_data,sheet=sheets[5]))
colnames(biochemical_table)<-biochemical_names
biochemical_table<-biochemical_table[,!is.na(colnames(biochemical_table))]
biochemical_table<-biochemical_table[colnames(biochemical_table) %in% c(
  "ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","GFR","CHOL","LDL","TG","HDL","SGOT","SGPT","GLU"
)]



blood_names<-data.frame(read_excel(path_data,sheet=sheets[6],col_names = FALSE))[1,]
blood_table<-data.frame(read_excel(path_data,sheet=sheets[6]))
colnames(blood_table)<-blood_names
blood_table<-blood_table[colnames(blood_table) %in% c(
  "ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","NEU%","EOS%","HGB","HCT","BASO%","RDW-CV","MPV","WBC","LYM%","MONO%","PLT",
  "PDW"
  
)]

new_data_names<-data.frame(read_excel(path_data,sheet="new data",col_names=FALSE,))[1,]
new_data_table<-data.frame(read_excel(path_data,sheet="new data"))
colnames(new_data_table) <-new_data_names
new_data_table<-new_data_table[colnames(new_data_table) %in% c(
  "ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM","number of diseased vessels",
  "multivessel disease: 1=yes, 0=no","PCI-stent: 1=yes, 0=no","number of stents in culprit vessels",
  "PRECISE-DAPT SCORE"
)]

angio_names<-data.frame(read_excel(path_data,sheet="angiograph+stemi",col_names=FALSE,))[1,]
angio_table<-data.frame(read_excel(path_data,sheet="angiograph+stemi",))
age_col <-angio_table$AGE...6
colnames(angio_table)<-angio_names
angio_table<-angio_table[,!colnames(angio_table) %in% c("AGE")]
angio_table$AGE <-age_col
angio_table$`ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ` <- angio_table$CORLIPID_ID
angio_table<-angio_table[colnames(angio_table) %in% c(
  "ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","NUMBER OF DISEASED ARTERIES","LM","LAD","LCx",
  "RCA","WorstTIMIflow","Myocardial_noreflow","Distalembolization",
  "stent_delivered1YES2NO","RESIDUAL THROMBUS","THROMBUSACLASSIFICATION_SIANOS"
)]


therapy_names<-data.frame(read_excel(path_data,sheet="THERAPY (INITIATION)",col_names=FALSE))[1,]
therapy_table<-data.frame(read_excel(path_data,sheet="THERAPY (INITIATION)"))
colnames(therapy_table) <-therapy_names
therapy_table$`ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ`<-as.numeric(therapy_table$`ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ`)
therapy_table<-therapy_table[colnames(therapy_table) %in% c(
  "ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","ASPIRIN","CLOPIDOGREL","ANTICOAGULANT","Briliique","B-BLOCKER","ACEI",
  "STATIN","CCB","ARB","DIURETICS"
)]




ecco_names<-data.frame(read_excel(path_data,sheet="ECHO",col_names=TRUE))[1,]
ecco_table<-data.frame(read_excel(path_data,sheet="ECHO"))
colnames(ecco_table) <-ecco_names
ecco_table<-ecco_table[2:nrow(ecco_table),]
ecco_table<-ecco_table[colnames(ecco_table) %in% c("ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","LVEF%")]
ecco_table$`ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ`<-as.numeric(ecco_table$`ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ`)
ecco_table$`LVEF%`<-as.numeric(ecco_table$`LVEF%`)

syntax_names<-data.frame(read_excel(path_data,sheet="SYNTAX SCORE",col_names = FALSE))[1,]
syntax_table <-data.frame(read_excel(path_data,sheet="SYNTAX SCORE"))
colnames(syntax_table)<-syntax_names
subset_syntax<-subset(syntax_table,select=c("ΚΩΔΙΚΟΣ ΑΣΘΕΝΗ","TOTAL SS","CHRONIC"))



##Merge table function
data_table <-merge_tables(list(patient_table,history_table,differential_table,entry_table,biochemical_table,
                               blood_table,subset_syntax,new_data_table,angio_table,therapy_table,ecco_table))

colnames(data_table)[1]<-'ID'
colnames(data_table)[which(colnames(data_table)=="TOTAL SS")]<-'SYNTAX.SCORE'


### Engineering data
data_table$RATIO1 <-(data_table$`MONO%`*data_table$WBC)/data_table$HDL
data_table$RATIO2 <-data_table$`LYM%`/data_table$`MONO%`
data_table$RATIO3 <- log10(data_table$TG/data_table$HDL)
data_table$RATIO4 <-data_table$SGOT/data_table$SGPT

######### Novel ratios ##########
#### 1.SII #####
data_table$SII<-(data_table$PLT*data_table$`NEU%`)/data_table$`LYM%`

#### 2. SIRI ####
data_table$SIRI <-(data_table$`NEU%`*data_table$`MONO%`)/data_table$`LYM%`

### 3. PIV ####
data_table$PIV <-(data_table$`NEU%`*data_table$PLT * data_table$`MONO%`)/data_table$`LYM%`


### 4. NLR #####
data_table$NLR <-data_table$`NEU%`/data_table$`LYM%`

### 5. PLR ####
data_table$PLR <- data_table$PLT/data_table$`LYM%`

### 6. GLR ####
data_table$GLR <- data_table$GLU/data_table$`LYM%`

### 7. PHR #####
data_table$PHR <- data_table$PLT/data_table$HGB
#(data_table$`MONO%`*data_table$WBC)/data_table$HDL

### 8. MHR ####
data_table$MHR <- data_table$`MONO%`/data_table$HDL

### 9. NHR ###
data_table$NHR <- data_table$`NEU%`/data_table$HDL

### 10. LHR ###
data_table$LHR <- data_table$`LYM%`/data_table$HDL


### 11. TyG ###
data_table$TyG <-log(data_table$TG*data_table$GLU/2)


### 12. TyG-BMI ####
data_table$TyG_BMI <- data_table$TyG*data_table$BMI

### 13. 
data_table$ePVS <- 100 * (1-data_table$HCT)/data_table$HGB

data_table<-data_table[!colnames(data_table) %in% c("MONO%","WBC","HDL","SGOT","SGPT","LYM%","TG","GLU",
                                                    "BMI","NEU%","HGB","PLT","HDL","HCT")]

data_table$`ATYPICAL ANGINA SYMPTOMS`<-ifelse(data_table$`EASY FATIGUE`==1,1,ifelse(data_table$DYSPNEA==1,1,0))
data_table<-data_table[!colnames(data_table) %in% c('EASY FATIGUE','DYSPNEA')]


#### factor columns identification ###
factor_cols<-c()
for(col in colnames(data_table)){
  if(length(unique(data_table[,col]))<5){
    factor_cols<-c(factor_cols,col)
  }
}
data_table[,factor_cols]<-lapply(data_table[factor_cols],factor)

##### Include galectin #####
path_galectin <- 'C:/Users/30697/Desktop/PhD/Data/GESS/Galectin.xlsx'
galectin<-read_excel(path_galectin)
galectin$ID<-as.numeric(galectin$ID)
clinical_data<-full_join(x=data_table,y=galectin,by="ID")


#### SYNTAX encoding
clinical_data$`SYNTAX.BINARY` <-as.factor(ifelse(clinical_data$`SYNTAX.SCORE`>0,1,0))
clinical_data$`SYNTAX.RISK` <-as.factor(ifelse(clinical_data$`SYNTAX.SCORE`==0,0,ifelse(clinical_data$`SYNTAX.SCORE`<23,1,ifelse(clinical_data$`SYNTAX.SCORE`<=32,2,3))))




save(clinical_data,file='C:/Users/30697/Desktop/PhD/Working/Survival/Data/Clinical_dataset.Rda')


snps<-read_excel('C:/Users/30697/Desktop/PhD/Data/GESS/GESS_SNPs_final.xlsx')
snps<-snps[!colnames(snps) %in% c('TOTAL SS')]
full_dataset<-merge(clinical_data,snps,by="ID")
save(full_dataset,file='C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Clinical_dataset.Rda')
