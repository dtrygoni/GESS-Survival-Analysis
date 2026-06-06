library(arsenal)
rm(list=ls())
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/SNP_Death_dataset_6year_filtered.Rda')
all_cause_SNP_filtered_6year<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% c("TOTAL.SS","culprit vessel: 1=RCA, 2=LCx, 3=LAD, 4=LM")]
all_cause_SNP_filtered_6year$MPV<-as.numeric(all_cause_SNP_filtered_6year$MPV)
all_cause_SNP_filtered_6year$PDW<-as.numeric(all_cause_SNP_filtered_6year$PDW)
rs_cols<-colnames(all_cause_SNP_filtered_6year)[grepl("rs",colnames(all_cause_SNP_filtered_6year))]
clinical_set<-all_cause_SNP_filtered_6year[!colnames(all_cause_SNP_filtered_6year) %in% rs_cols]
# Convert character variables to factors
clinical_set[] <- lapply(clinical_set, function(x) {
  if (is.character(x)) factor(x) else x
})

clinical_set<-clinical_set[!colnames(clinical_set) %in% c('ID')]
clinical_set$ACS<-as.factor(clinical_set$ACS)
tb_ctrl <- tableby.control(
  test = TRUE,                   # compute p-values
  numeric.stats = c("medianq1q3"),
  numeric.test = "kwt",        # nonparametric test
  cat.stats = c("countpct"),
  cat.test = "chisq"
)
table1 <- tableby(
  Event ~ .,
  data = clinical_set,
  control = tb_ctrl
)
summary(table1,text=TRUE)
summary(
  table1,
  text = TRUE,
  digits = 2
)
tab_sum <- summary(
  table1,
  digits = 2,
  digits.nonzero = 2,
  digits.integer = 0,
  text = FALSE
)
write2word(tab_sum, file = "C:/Users/30697/Desktop/Table2_Event.docx")



