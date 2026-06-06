############### Code for descriptive statistics ##############
rm(list=ls())


#### libraries #########
library(arsenal)


###### data ##########
load('C:/Users/30697/Desktop/PhD/Working/Survival/Data/Clinical_dataset.Rda')
load("C:/Users/30697/Desktop/PhD/Working/Survival/Data/Allcausemortalify_data.Rda")
load("C:/Users/30697/Desktop/PhD/Code/Database_engineering/MACCE_survival_data.Rda")

all_cause<-full_join(x=clinical_data,y=survival_dataset_death,by="ID")
all_cause<-all_cause[!is.na(all_cause$Event),]

MACCE_clinical<-full_join(x=clinical_data,y=survival_dataset_MACCE,by="ID")
MACCE_clinical<-MACCE_clinical[!is.na(MACCE_clinical$MACCE),]

MACCE_clinical$MACCE<-as.factor(MACCE_clinical$MACCE)
all_cause$Event<-as.factor(all_cause$Event)
############ Summary ########


tab <- tableby(Event ~ ., data = all_cause[!colnames(all_cause) %in% c('ID')], numeric.stats=c("medianq1q3"),digits= 2L)
summary(tab, text = TRUE)


tab <- tableby(MACCE ~ ., data = MACCE_clinical[!colnames(MACCE_clinical) %in% c('ID')], numeric.stats=c("medianq1q3"),digits= 2L)
summary(tab, text = TRUE)




num_cols <- colnames(all_cause)[sapply(all_cause, is.numeric)]
num_cols<-num_cols[!num_cols %in% c("ID")]
shapiro_res<-c()
for(num_col in num_cols){
  res<-shapiro.test(all_cause[,num_col])
  shapiro_res<-c(shapiro_res,res$p.value)
}

shapiro_res_macce<-c()
num_cols<-num_cols[!num_cols %in% c("Event")]
for(num_col in num_cols){
  res<-shapiro.test(MACCE_clinical[,num_col])
  shapiro_res_macce<-c(shapiro_res_macce,res$p.value)
}

############# All numerical columns have p values < 0.05 all not normal distribution

pick_stats <- function(x, group) {
  if (shapiro.test(x)$p.value > 0.05) {
    # normal
    return(summary.continuous(x, group, stats = c("meansd"), test = "anova"))
  } else {
    # non-normal
    return(summary.continuous(x, group, stats = c("median","q1q3"), test = "kwt"))
  }
}

# Register it
summary.continuous.pick <- pick_stats

# Death
ctrl <- tableby.control(continuous = list(stats = c("pick")))
tab <- tableby(Event ~ ., data = all_cause[!colnames(all_cause) %in% c('ID')], numeric.stats=c("medianq1q3"),cat.stats=c("countpct"),digits= 2L,numeric.test="kwt")
summary(tab, text = TRUE)
write2word(tab, "C:/Users/30697/Desktop/PhD/Working/Survival/Results/Descriptive_Statistics_Allcausemortality", title="Descriptive_Statistics_Allcausemortality")

# MACCE

ctrl <- tableby.control(continuous = list(stats = c("pick")))
tab <- tableby(MACCE ~ ., data = MACCE_clinical[!colnames(MACCE_clinical) %in% c('ID')], numeric.stats=c("medianq1q3"),cat.stats=c("countpct"),digits= 2L,numeric.test="kwt")
summary(tab, text = TRUE)
write2word(tab, "C:/Users/30697/Desktop/PhD/Working/Survival/Results/Descriptive_Statistics_MACCE", title="Descriptive_Statistics_MACCE")




