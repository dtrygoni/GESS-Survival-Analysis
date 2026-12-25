############################################ Supplementary table: SNP quality control and genotype-specific event counts ###################
## Reviewer 3, comment 5 (genetic methodology): call rates, allele frequencies, HWE, genotype-specific event counts
##
## Sheet 1 "QC all SNPs"      : the 228 SNPs of the panel in the 6-year all-cause mortality cohort (n = 529, before QC):
##                               alleles, call rate, genotype counts, MAF (all / survivors / deaths), HWE exact P
##                               (all and survivors, + FDR) and whether the SNP was retained after QC (HWE, MAF, LD pruning)
## Sheet 2 "Selected SNPs"    : the SNPs in the final SNP-augmented models: genotype-specific numbers of patients and deaths,
##                               person-years and mortality rate, for each genotype and for the groups of the selected
##                               inheritance model (reference vs risk group)
## Cohort: same steps as SNP_QC_full_join.R (6-year outcome, SYNTAX score available, "other.other" excluded)
## Genotypes are summarized as observed (before any imputation).
rm(list=ls())
################### Libraries #####################
library(dplyr)
library(readxl)
library(survival)
library(openxlsx)

################## Paths ###########################
path_snp_clinical<-'./SNP_Clinical_dataset.Rda'
path_outcome<-'./Allcausemortalify_6year_data.Rda'
path_patient_data<-'./GESS/PatientData_final_TD_ap_22.10.xlsx'
path_qc_filtered<-'./SNP_Death_dataset_6year_filtered_MAF_10.Rda'          # dataset after HWE/MAF/LD (to flag retained SNPs)
path_snp_levels<-'./COX_univariate_Death_6year/SNP_levels_MAF_10.Rda'
path_models<-c('Data-driven'='./Data_driven_SNP_model.Rda',
               'SYNTAX score'='./SYNTAX_SNP_model.Rda',
               'SYNTAX score II'='./SYNTAXII_SNP_model.Rda')
path_results<-'./Results_paper/'
output_file<-paste0(path_results,'Supplementary_Table_SNP_QC.xlsx')
if(!dir.exists(path_results)){
  dir.create(path_results)
}

################## Parameters ######################
HWE_threshold<-0.05
MAF_threshold<-0.05
# used only if the model .Rda files are not found (SNPs of Table 4)
selected_snps_fallback<-list('Data-driven'=c('rs1128503','rs11568820','rs12041331','rs2252641','rs2569190','rs6801273','rs9515203'),
                             'SYNTAX score'=c('rs1061781','rs11568820','rs12041331','rs17087335','rs2252641','rs2569190','rs2895811','rs4244285','rs9515203'),
                             'SYNTAX score II'=c('rs1128503','rs11568820','rs12041331','rs1866389','rs2252641','rs2306374','rs2569190','rs4244285','rs6801273','rs9515203'))

################## Functions ######################
# genotype as sorted allele pair, e.g. "GA" / "G/A" / "A/G" -> "A/G"; missing -> NA
genotype_clean<-function(x){
  x<-toupper(gsub('[^A-Za-z]','',as.character(x)))
  x[is.na(x) | nchar(x)!=2]<-NA
  out<-sapply(x,function(g){
    if(is.na(g)) return(NA)
    a<-sort(strsplit(g,'')[[1]])
    paste0(a[1],'/',a[2])
  })
  return(as.character(out))
}

# Exact HWE test (Wigginton et al., 2005)
hwe_exact<-function(n_AA,n_Aa,n_aa){
  n<-n_AA+n_Aa+n_aa
  if(n==0) return(NA)
  n_rare<-min(2*n_AA+n_Aa,2*n_aa+n_Aa)
  if(n_rare==0) return(1)
  probs<-rep(0,n_rare+1)
  mid<-floor(n_rare*(2*n-n_rare)/(2*n))
  if((n_rare %% 2)!=(mid %% 2)) mid<-mid+1
  probs[mid+1]<-1
  het<-mid
  hom_r<-(n_rare-mid)/2
  hom_c<-n-het-hom_r
  while(het>=2){
    probs[het-1]<-probs[het+1]*het*(het-1)/(4*(hom_r+1)*(hom_c+1))
    het<-het-2; hom_r<-hom_r+1; hom_c<-hom_c+1
  }
  het<-mid
  hom_r<-(n_rare-mid)/2
  hom_c<-n-het-hom_r
  while(het<=n_rare-2){
    probs[het+3]<-probs[het+1]*4*hom_r*hom_c/((het+2)*(het+1))
    het<-het+2; hom_r<-hom_r-1; hom_c<-hom_c-1
  }
  probs<-probs/sum(probs)
  obs_het<-min(n_Aa,n_rare)
  p<-sum(probs[probs<=probs[obs_het+1]+1e-12])
  return(min(1,p))
}

# genotype counts (major hom, het, minor hom) + alleles for one SNP
snp_summary<-function(g){
  g<-g[!is.na(g)]
  alleles<-unlist(strsplit(g,'/'))
  if(length(alleles)==0){
    return(list(major=NA,minor=NA,n_AA=0,n_Aa=0,n_aa=0,maf=NA))
  }
  tab<-sort(table(alleles),decreasing=TRUE)
  major<-names(tab)[1]
  minor<-ifelse(length(tab)>1,names(tab)[2],NA)
  hom_major<-paste0(sort(c(major,major)),collapse='/')
  n_AA<-sum(g==hom_major)
  n_aa<-ifelse(is.na(minor),0,sum(g==paste0(sort(c(minor,minor)),collapse='/')))
  n_Aa<-length(g)-n_AA-n_aa
  maf<-(2*n_aa+n_Aa)/(2*length(g))
  return(list(major=major,minor=minor,n_AA=n_AA,n_Aa=n_Aa,n_aa=n_aa,maf=maf))
}

# allele-specific counts for a group of patients, using the alleles of the whole cohort
maf_group<-function(g,minor){
  g<-g[!is.na(g)]
  if(length(g)==0 | is.na(minor)) return(NA)
  n_minor<-sapply(strsplit(g,'/'),function(a) sum(a==minor))
  return(sum(n_minor)/(2*length(g)))
}

fmt_pct<-function(x,n){
  paste0(x,' (',sprintf('%.1f',100*x/n),')')
}

################## Data (as in SNP_QC_full_join.R) ###########################
load(path_snp_clinical)
load(path_outcome)
all_cause_6year<-full_join(x=full_dataset,y=survival_dataset_death_6year,by="ID")
all_cause_6year<-all_cause_6year[!is.na(all_cause_6year$Event),]
all_cause_6year<-all_cause_6year[!is.na(all_cause_6year$SYNTAX.SCORE),]

sheets <- readxl::excel_sheets(path_patient_data)
differential_table<-data.frame(read_excel(path_patient_data,sheet=sheets[3]))
differential_table$ID<-differential_table$ΚΩΔΙΚΟΣ.ΑΣΘΕΝΗ
differential_table<-differential_table[colnames(differential_table) %in% c('ID','other.other')]
res<-left_join(all_cause_6year,differential_table,by="ID")
all_cause_6year<-res[res$other.other==0,]

all_cause_6year$Event<-as.numeric(as.character(all_cause_6year$Event))
snp_cols<-colnames(all_cause_6year)[grepl('^rs[0-9]+$',colnames(all_cause_6year))]
print(paste0('Patients: ',nrow(all_cause_6year),' / Deaths: ',sum(all_cause_6year$Event),' / SNPs: ',length(snp_cols)))

# SNPs retained after HWE / MAF / LD
load(path_qc_filtered)
retained<-colnames(all_cause_SNP_filtered_6year)[grepl('^rs[0-9]+$',colnames(all_cause_SNP_filtered_6year))]

################## 1. QC table for all SNPs ###########################
event<-all_cause_6year$Event
n<-nrow(all_cause_6year)
qc<-NULL
for(snp in snp_cols){
  g<-genotype_clean(all_cause_6year[[snp]])
  s<-snp_summary(g)
  s0<-snp_summary(g[event==0])
  # survivors' counts with the alleles of the whole cohort
  g0<-g[event==0 & !is.na(g)]
  n0_AA<-sum(g0==paste0(s$major,'/',s$major))
  n0_aa<-ifelse(is.na(s$minor),0,sum(g0==paste0(s$minor,'/',s$minor)))
  n0_Aa<-length(g0)-n0_AA-n0_aa
  qc<-rbind(qc,data.frame(
    SNP=snp,
    Major.allele=s$major,
    Minor.allele=s$minor,
    N.genotyped=sum(!is.na(g)),
    Call.rate=round(100*mean(!is.na(g)),1),
    Major.homozygous=s$n_AA,
    Heterozygous=s$n_Aa,
    Minor.homozygous=s$n_aa,
    MAF=round(s$maf,3),
    MAF.survivors=round(maf_group(g[event==0],s$minor),3),
    MAF.deaths=round(maf_group(g[event==1],s$minor),3),
    HWE.P.all=hwe_exact(s$n_AA,s$n_Aa,s$n_aa),
    HWE.P.survivors=hwe_exact(n0_AA,n0_Aa,n0_aa)
  ))
}
qc$HWE.P.survivors.FDR<-p.adjust(qc$HWE.P.survivors,method='fdr')
qc$Pass.HWE<-ifelse(!is.na(qc$HWE.P.survivors.FDR) & qc$HWE.P.survivors.FDR>=HWE_threshold,'Yes','No')
qc$Pass.MAF<-ifelse(!is.na(qc$MAF) & qc$MAF>=MAF_threshold,'Yes','No')
qc$Retained.after.QC<-ifelse(qc$SNP %in% retained,'Yes','No')
qc$Excluded.reason<-ifelse(qc$Retained.after.QC=='Yes','',
                           ifelse(qc$Pass.HWE=='No','HWE',
                                  ifelse(qc$Pass.MAF=='No','MAF','LD (r2 > 0.5)')))
qc$HWE.P.all<-signif(qc$HWE.P.all,3)
qc$HWE.P.survivors<-signif(qc$HWE.P.survivors,3)
qc$HWE.P.survivors.FDR<-signif(qc$HWE.P.survivors.FDR,3)

################## 2. Selected SNPs: genotype-specific events ###########################
selected<-list()
for(m in names(path_models)){
  if(file.exists(path_models[[m]])){
    load(path_models[[m]])
    preds<-names(coef(final_cox))
    preds<-preds[grepl('^rs',preds)]
    selected[[m]]<-unique(sub('[0-9]$','',preds))
  }else{
    selected[[m]]<-selected_snps_fallback[[m]]
  }
}
selected_all<-sort(unique(unlist(selected)))
if(any(!selected_all %in% snp_cols)){
  print(paste('Not found in the genotype data:',paste(setdiff(selected_all,snp_cols),collapse=', ')))
}
selected_all<-intersect(selected_all,snp_cols)
load(path_snp_levels)

time_years<-all_cause_6year$Time/365.25
ev_rows<-NULL
for(snp in selected_all){
  g<-genotype_clean(all_cause_6year[[snp]])
  s<-snp_summary(g)
  models_in<-paste(names(selected)[sapply(selected,function(x) snp %in% x)],collapse=', ')
  levels_i<-levels_snp[[snp]]
  model_name<-ifelse(length(levels_i)==3,'Codominant',ifelse(grepl('-',levels_i[2]),'Dominant',
                     ifelse(grepl('-',levels_i[1]),'Recessive','')))

  # rows per genotype
  genos<-c(paste0(s$major,'/',s$major),paste(sort(c(s$major,s$minor)),collapse='/'),paste0(s$minor,'/',s$minor))
  groups<-list()
  for(gt in genos) groups[[gt]]<-which(g==gt)
  if(any(is.na(g))) groups[['Missing']]<-which(is.na(g))
  # rows per inheritance model group (levels from the univariate script)
  if(!is.null(levels_i)){
    for(k in 1:length(levels_i)){
      gts<-sapply(strsplit(levels_i[k],'-')[[1]],function(x) genotype_clean(x))
      lab<-paste0(ifelse(k==1,'Reference: ','Risk group: '),paste(gts,collapse=' + '))
      groups[[lab]]<-which(g %in% gts)
    }
  }
  first<-TRUE
  for(lab in names(groups)){
    idx<-groups[[lab]]
    nn<-length(idx)
    d<-sum(event[idx])
    py<-sum(time_years[idx])
    ev_rows<-rbind(ev_rows,data.frame(
      SNP=ifelse(first,snp,''),
      Models=ifelse(first,models_in,''),
      Inheritance.model=ifelse(first,model_name,''),
      Genotype=lab,
      Patients=ifelse(nn>0,fmt_pct(nn,n),'0'),
      Deaths=ifelse(nn>0,paste0(d,' (',sprintf('%.1f',100*d/nn),')'),'0'),
      Person.years=round(py,1),
      Rate.per.100.PY=ifelse(py>0,round(100*d/py,2),NA)
    ))
    first<-FALSE
  }
}

################## Excel (formatted) ###########################
wb<-createWorkbook()
header_style<-createStyle(textDecoration='bold',fgFill='#D9E1F2',border='TopBottomLeftRight',halign='center',valign='center',wrapText=TRUE)
body_style<-createStyle(border='TopBottomLeftRight',halign='center')
left_style<-createStyle(border='TopBottomLeftRight',halign='left')
note_style<-createStyle(textDecoration='italic',fontSize=9)
bold_style<-createStyle(textDecoration='bold')

## Sheet 1
names_qc<-c('SNP','Major allele','Minor allele','N genotyped','Call rate (%)','Major homozygous','Heterozygous','Minor homozygous',
            'MAF','MAF survivors','MAF deaths','HWE P (all)','HWE P (survivors)','HWE P survivors (FDR)',
            'Pass HWE','Pass MAF','Retained after QC','Excluded due to')
addWorksheet(wb,'QC all SNPs')
writeData(wb,'QC all SNPs',paste0('Supplementary Table X. Quality control of the 228-SNP panel (n = ',n,', ',sum(event),' deaths)'),startRow=1)
addStyle(wb,'QC all SNPs',bold_style,rows=1,cols=1)
qc_out<-qc; colnames(qc_out)<-names_qc
writeData(wb,'QC all SNPs',qc_out,startRow=3,headerStyle=header_style)
addStyle(wb,'QC all SNPs',body_style,rows=4:(nrow(qc_out)+3),cols=1:ncol(qc_out),gridExpand=TRUE)
conditionalFormatting(wb,'QC all SNPs',cols=17,rows=4:(nrow(qc_out)+3),rule='Yes',style=createStyle(fontColour='#006100',bgFill='#C6EFCE'),type='contains')
writeData(wb,'QC all SNPs',paste0('MAF: minor allele frequency. HWE: Hardy-Weinberg equilibrium, exact test; exclusion based on FDR-adjusted P < ',HWE_threshold,
                                  ' in survivors. MAF threshold: ',100*MAF_threshold,'%. LD pruning: r2 > 0.5, one SNP kept per LD group. Genotypes as observed before imputation.'),
          startRow=nrow(qc_out)+5)
addStyle(wb,'QC all SNPs',note_style,rows=nrow(qc_out)+5,cols=1)
setColWidths(wb,'QC all SNPs',cols=1:ncol(qc_out),widths=c(13,rep(11,ncol(qc_out)-1)))
setRowHeights(wb,'QC all SNPs',rows=3,heights=32)
freezePane(wb,'QC all SNPs',firstActiveRow=4,firstActiveCol=2)

## Sheet 2
names_ev<-c('SNP','SNP-augmented model(s)','Inheritance model','Genotype','Patients, n (%)','Deaths, n (%)','Person-years','Deaths per 100 person-years')
addWorksheet(wb,'Selected SNPs')
writeData(wb,'Selected SNPs','Supplementary Table Y. Genotype-specific numbers of patients and deaths for the SNPs in the final SNP-augmented models',startRow=1)
addStyle(wb,'Selected SNPs',bold_style,rows=1,cols=1)
ev_out<-ev_rows; colnames(ev_out)<-names_ev
writeData(wb,'Selected SNPs',ev_out,startRow=3,headerStyle=header_style)
addStyle(wb,'Selected SNPs',body_style,rows=4:(nrow(ev_out)+3),cols=c(1,3,5:8),gridExpand=TRUE)
addStyle(wb,'Selected SNPs',left_style,rows=4:(nrow(ev_out)+3),cols=c(2,4),gridExpand=TRUE)
# bold first row of every SNP block
first_rows<-which(ev_out$SNP!='')+3
addStyle(wb,'Selected SNPs',createStyle(textDecoration='bold',border='TopBottomLeftRight',halign='center'),rows=first_rows,cols=1,gridExpand=TRUE)
writeData(wb,'Selected SNPs','Deaths (%) are percentages of the patients with that genotype. Reference and risk groups follow the inheritance model selected for each SNP.',
          startRow=nrow(ev_out)+5)
addStyle(wb,'Selected SNPs',note_style,rows=nrow(ev_out)+5,cols=1)
setColWidths(wb,'Selected SNPs',cols=1:8,widths=c(13,34,16,30,16,14,13,16))
setRowHeights(wb,'Selected SNPs',rows=3,heights=32)
freezePane(wb,'Selected SNPs',firstActiveRow=4)

saveWorkbook(wb,output_file,overwrite=TRUE)
print(paste0('Saved: ',output_file))
