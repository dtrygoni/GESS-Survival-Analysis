############################################ Calibration and decision curve analysis - 6 year all cause mortality ###################
## Reviewer 3, comment 6 (model calibration and clinical utility)
##
## For the 6 final models (baseline vs SNP-augmented: data-driven, SYNTAX score, SYNTAX score II),
## at 1, 3 and 5 years (360, 1080, 1800 days, as in Model_comparison_tables_plots.R):
##  1. Calibration
##     - Observed/expected ratio (O/E): Kaplan-Meier risk at t / mean predicted risk at t
##     - Calibration slope at t: Cox regression of the outcome (administratively censored at t) on the linear predictor
##     - Integrated calibration index (ICI), E50, E90 (Austin et al., Stat Med 2020): observed risk from a Cox model
##       on a natural spline of the complementary log-log of the predicted risk
##     - Calibration plots: deciles of predicted risk (mean predicted vs Kaplan-Meier observed risk with 95% CI)
##       + smoothed calibration curve
##  2. Decision curve analysis (Vickers et al., 2008, survival version): net benefit at t over a range of
##     threshold probabilities, for each model, "treat all" and "treat none"
## All estimates are apparent (models evaluated in the cohort in which they were developed).
##
## Outputs (./Results_paper/):
##   Calibration_DCA_6year.xlsx            (calibration metrics, decile table, net benefit at selected thresholds)
##   Calibration_plots_<horizon>.jpeg      (one figure per horizon, 3 panels: data-driven / SYNTAX / SYNTAX II)
##   DCA_<horizon>.jpeg                    (one figure per horizon, 3 panels)
rm(list=ls())
################### Libraries #####################
library(survival)
library(splines)
library(ggplot2)
library(openxlsx)

################## Paths ###########################
path_dataset<-'./Dataset.Rda'
path_models<-c('Data driven clinical'='./Data_driven_Clinical_model.Rda',
               'Data driven clinical+SNP'='./Data_driven_SNP_model.Rda',
               'SYNTAX'='./SYNTAX_model.Rda',
               'SYNTAX+SNP'='./SYNTAX_SNP_model.Rda',
               'SYNTAXII'='./SYNTAXII_model.Rda',
               'SYNTAXII+SNP'='./SYNTAXII_SNP_model.Rda')
path_results<-'./Results_paper/'
if(!dir.exists(path_results)){
  dir.create(path_results)
}

################## Parameters ######################
horizons<-c('1-year'=360,'3-year'=1080,'5-year'=1800)
n_groups<-10                                   # deciles for calibration plots
thresholds<-seq(0.01,0.60,by=0.01)             # threshold probabilities for DCA
thresholds_table<-c(0.05,0.10,0.15,0.20,0.25,0.30)
comparisons<-list('Data-driven'=c('Data driven clinical','Data driven clinical+SNP'),
                  'SYNTAX score'=c('SYNTAX','SYNTAX+SNP'),
                  'SYNTAX score II'=c('SYNTAXII','SYNTAXII+SNP'))
model_type<-c('Data driven clinical'='Baseline','Data driven clinical+SNP'='SNP-augmented',
              'SYNTAX'='Baseline','SYNTAX+SNP'='SNP-augmented',
              'SYNTAXII'='Baseline','SYNTAXII+SNP'='SNP-augmented')

################## Data and models ######################
load(path_dataset)
data<-all_cause_SNP_filtered_6year
rm(all_cause_SNP_filtered_6year)
data$Event<-as.numeric(as.character(data$Event))

Models<-list()
for(nm in names(path_models)){
  load(path_models[[nm]])
  # refit the saved formula on Dataset.Rda (as in Additional_metrics_cox.R), so that survfit() can predict
  refit<-coxph(final_cox$formula,data=data,x=TRUE,y=TRUE)
  if(max(abs(coef(refit)-coef(final_cox)))>1e-6){
    print(paste0('Warning: coefficients of ',nm,' differ from the saved model'))
  }
  Models[[nm]]<-refit
}
print(paste0('Patients: ',nrow(data),' / Deaths: ',sum(data$Event)))

################## Functions ######################
# predicted risk of death by time t for every patient
predicted_risk<-function(model,data,t){
  sf<-survfit(model,newdata=data)
  s<-summary(sf,times=t,extend=TRUE)$surv
  return(as.numeric(1-s))
}

# Kaplan-Meier risk at t (with 95% CI)
km_risk<-function(time,event,t){
  km<-survfit(Surv(time,event)~1)
  s<-summary(km,times=t,extend=TRUE)
  return(c(risk=1-s$surv,lower=1-s$upper,upper=1-s$lower))
}

# calibration metrics at horizon t
calibration_metrics<-function(model,data,t){
  pred<-predicted_risk(model,data,t)
  lp<-predict(model,newdata=data,type='lp')
  obs<-km_risk(data$Time,data$Event,t)
  # O/E
  oe<-obs['risk']/mean(pred)
  # calibration slope with follow-up truncated at t
  time_t<-pmin(data$Time,t)
  event_t<-ifelse(data$Time<=t & data$Event==1,1,0)
  fit_slope<-coxph(Surv(time_t,event_t)~lp)
  slope<-coef(fit_slope)
  slope_ci<-confint(fit_slope)
  # smoothed calibration (Austin et al. 2020)
  cll<-log(-log(1-pmin(pmax(pred,1e-6),1-1e-6)))
  fit_cal<-coxph(Surv(time_t,event_t)~ns(cll,df=3),x=TRUE)
  obs_smooth<-1-summary(survfit(fit_cal,newdata=data.frame(cll=cll)),times=t,extend=TRUE)$surv
  obs_smooth<-as.numeric(obs_smooth)
  abs_diff<-abs(obs_smooth-pred)
  res<-data.frame(Observed.risk.KM=round(obs['risk'],3),
                  Mean.predicted.risk=round(mean(pred),3),
                  O.E=round(oe,2),
                  Calibration.slope=round(slope,2),
                  Slope.lower=round(slope_ci[1],2),
                  Slope.upper=round(slope_ci[2],2),
                  ICI=round(mean(abs_diff),3),
                  E50=round(median(abs_diff),3),
                  E90=round(as.numeric(quantile(abs_diff,0.9)),3),
                  row.names=NULL)
  return(list(metrics=res,pred=pred,obs_smooth=obs_smooth))
}

# deciles: mean predicted vs KM observed
calibration_groups<-function(pred,data,t,n_groups){
  grp<-cut(pred,breaks=unique(quantile(pred,probs=seq(0,1,length.out=n_groups+1))),include.lowest=TRUE,labels=FALSE)
  res<-NULL
  for(g in sort(unique(grp))){
    idx<-which(grp==g)
    o<-km_risk(data$Time[idx],data$Event[idx],t)
    res<-rbind(res,data.frame(Group=g,N=length(idx),Deaths.by.t=sum(data$Time[idx]<=t & data$Event[idx]==1),
                              Mean.predicted=mean(pred[idx]),Observed=o['risk'],Observed.lower=max(0,o['lower']),Observed.upper=min(1,o['upper']),
                              row.names=NULL))
  }
  return(res)
}

# net benefit at t (Vickers et al. 2008): risk among patients above the threshold from Kaplan-Meier
net_benefit<-function(pred,data,t,thresholds){
  n<-nrow(data)
  nb<-c()
  for(pt in thresholds){
    high<-pred>=pt
    p_high<-mean(high)
    if(sum(high)==0){
      nb<-c(nb,0)
      next
    }
    risk_high<-km_risk(data$Time[high],data$Event[high],t)['risk']
    tp<-risk_high*p_high
    fp<-(1-risk_high)*p_high
    nb<-c(nb,tp-fp*pt/(1-pt))
  }
  return(as.numeric(nb))
}

################## 1. Calibration ######################
cal_table<-NULL
decile_table<-NULL
plot_points<-NULL
plot_smooth<-NULL
predictions<-list()
for(h in names(horizons)){
  t<-horizons[[h]]
  for(comp in names(comparisons)){
    for(nm in comparisons[[comp]]){
      cm<-calibration_metrics(Models[[nm]],data,t)
      predictions[[paste(h,nm)]]<-cm$pred
      cal_table<-rbind(cal_table,data.frame(Horizon=h,Comparison=comp,Model=model_type[[nm]],cm$metrics))
      dec<-calibration_groups(cm$pred,data,t,n_groups)
      decile_table<-rbind(decile_table,data.frame(Horizon=h,Comparison=comp,Model=model_type[[nm]],dec))
      plot_points<-rbind(plot_points,data.frame(Horizon=h,Comparison=comp,Model=model_type[[nm]],dec))
      ord<-order(cm$pred)
      plot_smooth<-rbind(plot_smooth,data.frame(Horizon=h,Comparison=comp,Model=model_type[[nm]],
                                                Predicted=cm$pred[ord],Observed=cm$obs_smooth[ord]))
    }
  }
}
print(cal_table)

model_colors<-c('Baseline'='#1f4e79','SNP-augmented'='#c55a11')
for(h in names(horizons)){
  pp<-plot_points[plot_points$Horizon==h,]
  ps<-plot_smooth[plot_smooth$Horizon==h,]
  lim<-max(c(pp$Mean.predicted,pp$Observed.upper,ps$Predicted),na.rm=TRUE)
  lim<-min(1,ceiling(lim*10)/10)
  plt<-ggplot()+
    geom_abline(intercept=0,slope=1,linetype='dashed',colour='grey50')+
    geom_line(data=ps,aes(x=Predicted,y=Observed,colour=Model),linewidth=0.8,alpha=0.8)+
    geom_errorbar(data=pp,aes(x=Mean.predicted,ymin=Observed.lower,ymax=Observed.upper,colour=Model),width=0.01,alpha=0.6)+
    geom_point(data=pp,aes(x=Mean.predicted,y=Observed,colour=Model,shape=Model),size=2.5)+
    facet_wrap(~factor(Comparison,levels=names(comparisons)),nrow=1)+
    scale_colour_manual(values=model_colors)+
    coord_cartesian(xlim=c(0,lim),ylim=c(0,lim))+
    labs(x=paste0('Predicted ',h,' mortality risk'),y=paste0('Observed ',h,' mortality risk (Kaplan-Meier)'),colour='',shape='')+
    theme_bw(base_size=14)+
    theme(legend.position='bottom',strip.text=element_text(face='bold'))
  tiff(paste0(path_results,'Calibration_plots_',h,'.jpeg'),units='in',width=15,height=5.5,res=300)
  print(plt)
  dev.off()
}

################## 2. Decision curve analysis ######################
dca_all<-NULL
for(h in names(horizons)){
  t<-horizons[[h]]
  # treat all: everybody above any threshold
  risk_all<-km_risk(data$Time,data$Event,t)['risk']
  nb_all<-as.numeric(risk_all-(1-risk_all)*thresholds/(1-thresholds))
  for(comp in names(comparisons)){
    for(nm in comparisons[[comp]]){
      nb<-net_benefit(predictions[[paste(h,nm)]],data,t,thresholds)
      dca_all<-rbind(dca_all,data.frame(Horizon=h,Comparison=comp,Strategy=model_type[[nm]],Threshold=thresholds,Net.benefit=nb))
    }
    dca_all<-rbind(dca_all,data.frame(Horizon=h,Comparison=comp,Strategy='Treat all',Threshold=thresholds,Net.benefit=nb_all))
    dca_all<-rbind(dca_all,data.frame(Horizon=h,Comparison=comp,Strategy='Treat none',Threshold=thresholds,Net.benefit=0))
  }
}

dca_colors<-c(model_colors,'Treat all'='grey40','Treat none'='black')
for(h in names(horizons)){
  dd<-dca_all[dca_all$Horizon==h,]
  risk_all<-km_risk(data$Time,data$Event,horizons[[h]])['risk']
  plt<-ggplot(dd,aes(x=Threshold,y=Net.benefit,colour=Strategy,linetype=Strategy))+
    geom_line(linewidth=0.9)+
    facet_wrap(~factor(Comparison,levels=names(comparisons)),nrow=1)+
    scale_colour_manual(values=dca_colors)+
    scale_linetype_manual(values=c('Baseline'='solid','SNP-augmented'='solid','Treat all'='dashed','Treat none'='dotted'))+
    coord_cartesian(ylim=c(-0.02,max(0.05,risk_all*1.1)))+
    labs(x=paste0('Threshold probability of ',h,' mortality'),y='Net benefit',colour='',linetype='')+
    theme_bw(base_size=14)+
    theme(legend.position='bottom',strip.text=element_text(face='bold'))
  tiff(paste0(path_results,'DCA_',h,'.jpeg'),units='in',width=15,height=5.5,res=300)
  print(plt)
  dev.off()
}

# net benefit at selected thresholds (wide: baseline / SNP / difference / treat all)
dca_table<-NULL
for(h in names(horizons)){
  for(comp in names(comparisons)){
    for(pt in thresholds_table){
      sel<-dca_all[dca_all$Horizon==h & dca_all$Comparison==comp & abs(dca_all$Threshold-pt)<1e-9,]
      nb_b<-sel$Net.benefit[sel$Strategy=='Baseline']
      nb_s<-sel$Net.benefit[sel$Strategy=='SNP-augmented']
      nb_a<-sel$Net.benefit[sel$Strategy=='Treat all']
      dca_table<-rbind(dca_table,data.frame(Horizon=h,Comparison=comp,Threshold=paste0(100*pt,'%'),
                                            NB.Baseline=round(nb_b,3),NB.SNP.augmented=round(nb_s,3),
                                            Difference=round(nb_s-nb_b,3),
                                            Net.true.positives.per.100=round(100*(nb_s-nb_b),1),
                                            NB.Treat.all=round(nb_a,3)))
    }
  }
}
print(dca_table)

################## Excel (formatted) ######################
wb<-createWorkbook()
header_style<-createStyle(textDecoration='bold',fgFill='#D9E1F2',border='TopBottomLeftRight',halign='center',valign='center',wrapText=TRUE)
body_style<-createStyle(border='TopBottomLeftRight',halign='center')
note_style<-createStyle(textDecoration='italic',fontSize=9)
bold_style<-createStyle(textDecoration='bold')

write_sheet<-function(wb,sheet,title,df,col_names,note,widths){
  addWorksheet(wb,sheet)
  writeData(wb,sheet,title,startRow=1)
  addStyle(wb,sheet,bold_style,rows=1,cols=1)
  colnames(df)<-col_names
  writeData(wb,sheet,df,startRow=3,headerStyle=header_style)
  addStyle(wb,sheet,body_style,rows=4:(nrow(df)+3),cols=1:ncol(df),gridExpand=TRUE)
  writeData(wb,sheet,note,startRow=nrow(df)+5)
  addStyle(wb,sheet,note_style,rows=nrow(df)+5,cols=1)
  setColWidths(wb,sheet,cols=1:ncol(df),widths=widths)
  setRowHeights(wb,sheet,rows=3,heights=32)
  freezePane(wb,sheet,firstActiveRow=4)
}

cal_out<-cal_table
cal_out$Slope.95CI<-paste0(sprintf('%.2f',cal_out$Calibration.slope),' (',sprintf('%.2f',cal_out$Slope.lower),'-',sprintf('%.2f',cal_out$Slope.upper),')')
cal_out<-cal_out[,c('Horizon','Comparison','Model','Observed.risk.KM','Mean.predicted.risk','O.E','Slope.95CI','ICI','E50','E90')]
write_sheet(wb,'Calibration','Supplementary Table 5. Calibration of baseline and SNP-augmented models at 1, 3 and 5 years',cal_out,
            c('Horizon','Comparison','Model','Observed risk (KM)','Mean predicted risk','O/E','Calibration slope (95% CI)','ICI','E50','E90'),
            'O/E: observed (Kaplan-Meier) to expected (mean predicted) risk ratio. Calibration slope: Cox regression of the outcome, censored at the horizon, on the linear predictor (ideal = 1). ICI, E50, E90: mean, median and 90th percentile of the absolute difference between smoothed observed and predicted risk. Apparent estimates in the development cohort.',
            c(10,16,15,13,13,8,22,8,8,8))

dec_out<-decile_table
dec_out$Mean.predicted<-round(dec_out$Mean.predicted,3)
dec_out$Observed<-paste0(sprintf('%.3f',dec_out$Observed),' (',sprintf('%.3f',dec_out$Observed.lower),'-',sprintf('%.3f',dec_out$Observed.upper),')')
dec_out<-dec_out[,c('Horizon','Comparison','Model','Group','N','Deaths.by.t','Mean.predicted','Observed')]
write_sheet(wb,'Calibration deciles','Calibration by decile of predicted risk (data of the calibration plots)',dec_out,
            c('Horizon','Comparison','Model','Decile','N','Deaths by horizon','Mean predicted risk','Observed risk, KM (95% CI)'),
            'Observed risk estimated with the Kaplan-Meier method within each decile of predicted risk.',
            c(10,16,15,8,8,12,13,24))

write_sheet(wb,'Decision curve','Supplementary Table 6. Net benefit of baseline and SNP-augmented models at selected threshold probabilities',dca_table,
            c('Horizon','Comparison','Threshold probability','Net benefit: baseline','Net benefit: SNP-augmented','Difference','Net true positives per 100 patients','Net benefit: treat all'),
            'Net benefit = (true positives - false positives x pt/(1-pt)) / n, with the risk among patients above the threshold estimated by Kaplan-Meier (Vickers et al., 2008). Treat none = 0. Apparent estimates.',
            c(10,16,12,13,15,11,15,13))

addWorksheet(wb,'DCA all thresholds')
writeData(wb,'DCA all thresholds',dca_all,headerStyle=header_style)

saveWorkbook(wb,paste0(path_results,'Calibration_DCA_6year.xlsx'),overwrite=TRUE)
print('Saved: Calibration_DCA_6year.xlsx, Calibration_plots_*.jpeg, DCA_*.jpeg')
