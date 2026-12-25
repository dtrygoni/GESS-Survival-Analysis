############################################ rs4244285 (CYP2C19*2): HR for 6-year all cause mortality by clopidogrel and PCI ###################
## Reviewer 3, comment 8
## Unadjusted Cox HR of rs4244285 (coded with its selected inheritance model, as in the multivariate script),
## overall and separately within: CLOPIDOGREL = 0 / 1 and PCI-stent = 0 / 1. No interaction terms.
## Output: console + ./Results_paper/rs4244285_clopidogrel_PCI_HR.xlsx
rm(list=ls())
library(survival)
library(SNPassoc)
library(writexl)

################## Paths ###########################
path_data<-'./SNP_Death_dataset_6year_filtered_MAF_10.Rda'
path_snp_levels<-'./COX_univariate_Death_6year/SNP_levels_MAF_10.Rda'
path_results<-'./Results_paper/'
if(!dir.exists(path_results)){
  dir.create(path_results)
}

snp<-'rs4244285'
col_clopidogrel<-'CLOPIDOGREL'
col_pci<-'PCI-stent: 1=yes, 0=no'          # column name from the "new data" sheet (Engineering_Data_tables_code.R)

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

hr_row<-function(d,subgroup){
  n<-nrow(d)
  deaths<-sum(d$Event)
  n_risk<-sum(d$SNP==1)
  deaths_risk<-sum(d$Event[d$SNP==1])
  res<-tryCatch({
    fit<-coxph(Surv(Time,Event)~SNP,data=d)
    s<-summary(fit)
    c(round(s$conf.int[1,c(1,3,4)],2),signif(s$coefficients[1,5],3))
  },error=function(e) rep(NA,4))
  data.frame(Subgroup=subgroup,
             N=n,Deaths=deaths,
             N.risk.genotype=n_risk,Deaths.risk.genotype=deaths_risk,
             N.reference=n-n_risk,Deaths.reference=deaths-deaths_risk,
             HR=res[1],Lower.95=res[2],Upper.95=res[3],P.value=res[4],row.names=NULL)
}

################## Data ###########################
load(path_data)
load(path_snp_levels)
data<-all_cause_SNP_filtered_6year
data<-setupSNP(data,which(colnames(data)==snp),sep="")
data<-snp_numeric_convert(data,snp,levels_snp[snp])
print(paste0(snp,' coding: reference = ',levels_snp[[snp]][1],' / risk group = ',paste(levels_snp[[snp]][-1],collapse=', ')))

d<-data.frame(Time=data$Time,
              Event=as.numeric(as.character(data$Event)),
              SNP=as.numeric(as.character(data[[snp]])),
              Clopidogrel=as.numeric(as.character(data[[col_clopidogrel]])),
              PCI=as.numeric(as.character(data[[col_pci]])))
print(paste0('Missing clopidogrel: ',sum(is.na(d$Clopidogrel)),' / missing PCI: ',sum(is.na(d$PCI))))

################## HRs ###########################
res<-rbind(hr_row(d,'Overall'),
           hr_row(d[d$Clopidogrel %in% 0,],'Clopidogrel: no'),
           hr_row(d[d$Clopidogrel %in% 1,],'Clopidogrel: yes'),
           hr_row(d[d$PCI %in% 0,],'PCI: no'),
           hr_row(d[d$PCI %in% 1,],'PCI: yes'))
print(res)
write_xlsx(res,path=paste0(path_results,'rs4244285_clopidogrel_PCI_HR.xlsx'))
