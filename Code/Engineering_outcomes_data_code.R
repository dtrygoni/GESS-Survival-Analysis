library(readxl)
library(lubridate)
#######Read_files
path <- 'C:/Users/30697/Desktop/PhD/Data/GESS/Survival Data revised_DT_ap_corrected.xlsx'
path_enrollment <- 'C:/Users/30697/Desktop/PhD/Data/GESS/Enrollment Data_revised.xlsx'

survival_data <- read_excel(path,col_types = c("numeric", "text", "date", 
                                               "text",'text',"date", "text", "date",
                                               "text",
                                               "date" #date
                                               ,"text", "date", "text",
                                               "date"))
enrollment_data <-read_excel(path_enrollment,col_types=c("numeric","date"))
final_date <-ymd('2022-8-31')


death_dataset <- survival_data[!is.na(survival_data$`Death Date`),]
enrollment_dataset <-enrollment_data[enrollment_data$ID %in% death_dataset$ID,]
merged_death <- merge(death_dataset,enrollment_dataset,by="ID")
library(dplyr)
merged_death<- merged_death %>%
  mutate(
  Time=as.duration(ymd(Enrollment)%--% ymd(`Death Date`) )/ddays(1)
  )

merged_death_f <- merged_death[,c("ID","Time")]
merged_death_f$Event<-1

alive_dataset <- survival_data[is.na(survival_data$`Death Date`),]
enrollment_dataset_alive <-enrollment_data[enrollment_data$ID %in% alive_dataset$ID,]
merged_alive <-merge(alive_dataset,enrollment_dataset_alive,by="ID")
merged_alive<-merged_alive %>%
  mutate(
    Time=as.duration(ymd(Enrollment) %--% ymd('2022-08-01'))/ddays(1)
  )
merged_alive_all <-merged_alive[,c("ID","Time")]
merged_alive_all$Event <- 0

############ Survival dataset --- ID, Time, Event
all_death_survival <-rbind(merged_death_f,merged_alive_all) 
### ID 892 patient should be excluded from Survival
survival_dataset_death<-data.frame(all_death_survival[!(all_death_survival$ID %in% c(892,216,373,904)),])
save(survival_dataset_death,file="C:/Users/30697/Desktop/PhD/Working/Survival/Data/Allcausemortalify_data.Rda")









############# MACCE Dataset next 
#Includes (a) Myocardial Infarction, (b) Stroke, (c), Hospitalization for cardiovascular causes, (d) Repeat coronary angiography
#and (e) cardiac death (only)

Myocardial_event <- survival_data[!is.na(survival_data$`Myocardial Infraction Date`),]
enrollment <-enrollment_data[enrollment_data$ID %in% Myocardial_event$ID,]
merged <- merge(Myocardial_event,enrollment,by="ID")
merged<- merged %>%
  mutate(
    Time=as.duration(ymd(Enrollment)%--% ymd(`Myocardial Infraction Date`) )/ddays(1)
  )
merged_myo <- merged[,c("ID","Time")]




Stroke_event <-survival_data[!is.na(survival_data$`Stroke Date`),]
enrollment <-enrollment_data[enrollment_data$ID %in% Stroke_event$ID,]
merged <- merge(Stroke_event,enrollment,by="ID")
merged<- merged %>%
  mutate(
    Time=as.duration(ymd(Enrollment)%--% ymd(`Stroke Date`) )/ddays(1)
  )

merged_stroke <- merged[,c("ID","Time")]


Hosp_event <-survival_data[!is.na(survival_data$`Hospitalisation Date`),]
enrollment <-enrollment_data[enrollment_data$ID %in% Hosp_event$ID,]
merged <- merge(Hosp_event,enrollment,by="ID")
merged<- merged %>%
  mutate(
    Time=as.duration(ymd(Enrollment)%--% ymd(`Hospitalisation Date`) )/ddays(1)
  )
merged_hosp <- merged[,c("ID","Time")]



Angio_event<-survival_data[!is.na(survival_data$`Angiography Date`),]
enrollment <-enrollment_data[enrollment_data$ID %in% Angio_event$ID,]
merged <- merge(Angio_event,enrollment,by="ID")
merged<- merged %>%
  mutate(
    Time=as.duration(ymd(Enrollment)%--% ymd(`Angiography Date`) )/ddays(1)
  )
merged_angio <- merged[,c("ID","Time")]


#### cardiac death ######
survival_data$Cardiac_death <- ifelse(is.na(survival_data$`Death Etiology`),'No',ifelse(survival_data$`Death Etiology`=='Cardiac','Yes','No'))
survival_data$`Cardiac Death Death`<-survival_data$`Death Date`
cardiac_death_data <-survival_data[survival_data$Cardiac_death=='Yes',]
non_cardiac_death_data<-survival_data[survival_data$Cardiac_death=='No',]
non_cardiac_death_data$`Cardiac Death Death`<-NA
cardiac_data<-rbind(cardiac_death_data,non_cardiac_death_data)

enrollment <-enrollment_data[enrollment_data$ID %in% cardiac_data$ID,]
cardiac_event<-cardiac_data[!is.na(cardiac_data$`Cardiac Death Death`),]
merged <- merge(cardiac_event,enrollment,by="ID")
merged<- merged %>%
  mutate(
    Time=as.duration(ymd(Enrollment)%--% ymd(`Cardiac Death Death`) )/ddays(1)
  )

merged_death <- merged[,c("ID","Time")]





combined_data <- bind_rows(merged_death, merged_stroke,merged_myo,merged_hosp,merged_angio)
final_data <- combined_data %>%
  group_by(ID) %>%
  summarize(Time = min(Time))

final_data$MACCE <-1

no_MACE_data <-survival_data[!(survival_data$ID %in% final_data$ID),]
enrollment_no <-enrollment_data[enrollment_data$ID %in% no_MACE_data$ID,]
no_MACE_data <-merge(no_MACE_data,enrollment_no,by="ID")
no_MACE_data <-no_MACE_data %>%
  mutate(
    Time=as.duration(ymd(Enrollment) %--% ymd('2022-08-01'))/ddays(1)
  )
no_MACE_data$MACCE <- 0

dataset_no_MACE <- no_MACE_data[,c("ID","Time","MACCE")]


final_set <-rbind(final_data,dataset_no_MACE)
### ID 892 patient should be excluded from Survival
survival_dataset_MACCE<-data.frame(final_set[!(final_set$ID %in% c(892,216,373,904)),])
save(survival_dataset_MACCE,file="C:/Users/30697/Desktop/PhD/Working/Survival/Data/MACCE_survival_data.Rda")


















################################# 6 year mortality ##########################
library(dplyr)
final_date <-ymd('2025-12-22')
survival_data<-read_excel('C:/Users/30697/Desktop/PhD/Working/Survival/6_year mortality_GESS.xlsx',col_types=c("numeric","numeric","date"))
#survival_extra<-read_excel('C:/Users/30697/Desktop/PhD/Working/Survival/6_year mortality_GESS_recheck.xlsx',col_types=c("numeric","numeric","numeric","date"))
sum(!is.na(survival_data$`Death (yes =1, no=0)`))
colnames(survival_data)<-c('ID','Death','Date')

death_dataset <- survival_data[!is.na(survival_data$Date),]
enrollment_dataset <-enrollment_data[enrollment_data$ID %in% death_dataset$ID,]
merged_death <- merge(death_dataset,enrollment_dataset,by="ID")



merged_death<- merged_death %>%
  mutate(
    Time=as.duration(ymd(Enrollment)%--% ymd(Date) )/ddays(1)
  )

merged_death_f <- merged_death[,c("ID","Time")]
merged_death_f$Event<-1

alive_dataset <- survival_data[survival_data$Death==0,]
enrollment_dataset_alive <-enrollment_data[enrollment_data$ID %in% alive_dataset$ID,]
merged_alive <-merge(alive_dataset,enrollment_dataset_alive,by="ID")
merged_alive<-merged_alive %>%
  mutate(
    Time=as.duration(ymd(Enrollment) %--% final_date)/ddays(1)
  )
merged_alive_all <-merged_alive[,c("ID","Time")]
merged_alive_all$Event <- 0


all_death_survival <-rbind(merged_death_f,merged_alive_all) 
### ID 892 patient should be excluded from Survival
survival_dataset_death_6year<-data.frame(all_death_survival[!(all_death_survival$ID %in% c(892,216,373,904)),])

save(survival_dataset_death_6year,file="C:/Users/30697/Desktop/PhD/Working/Survival/Data/Allcausemortalify_6year_data.Rda")






