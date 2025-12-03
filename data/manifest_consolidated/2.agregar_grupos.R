library(vegan)
library(tidyverse)
library(magrittr)
library(kableExtra)
library(gridExtra)
library(diverse)
library(reshape2)
library(ggpmisc)  # para stat_cor y stat_poly_eq
library(dplyr)

my_wd<-"/home/biolab/Dropbox/research/beta_analysis/"

tsv_files<-list.files(paste0(my_wd, "2. files tsv"), pattern = "tsv")
man_files<-list.files(paste0(my_wd, "1. manifest/"), pattern = "csv")
meta_file<-list.files(paste0(my_wd, "4. metadata/"), pattern = "csv")
i=1

for(THE_FILE_NAME in tsv_files){
  myproject <- THE_FILE_NAME %>% str_remove("\\..*")

  latabla<-read_delim(paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), 
                      delim = NULL, escape_double = FALSE, 
                      trim_ws = TRUE)
  
#1
if (myproject=="106_infant_singapore"){
  if(only_two_groups==TRUE) {
    RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `Library Name`) %>% 
      mutate(group = case_when(str_detect(`Library Name`, "3M") ~ "gr1",
                               str_detect(`Library Name`, "24M") ~ "gr2",
                               T ~ "ngr"))
  } else {
    #clustering of the paper:
    RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `Library Name`) %>% 
      mutate(group = case_when(str_detect(`Library Name`, "3M") ~ "3M",
                               str_detect(`Library Name`, "6M") ~ "6M",
                               str_detect(`Library Name`, "12M") ~ "12M",
                               str_detect(`Library Name`, "24M") ~ "24M",
                               T ~ "ngr"))
  }
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

#2
if (myproject=="126rural_af_urban_usa"){
  if(only_two_groups==TRUE) {
    RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `ethnicity`) %>% 
      mutate(group = case_when(str_detect(`ethnicity`, "USA") ~ "gr1",
                               !str_detect(`ethnicity`, "USA") ~ "gr2",
                               T ~ "ngr"))
  } else {
    #clustering of the paper:
    RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `ethnicity`) %>% 
      mutate(group = case_when(str_detect(`ethnicity`, "Bantu") ~ "Bantu",
                               str_detect(`ethnicity`, "Burunge") ~ "Burunge",
                               str_detect(`ethnicity`, "Sandawe") ~ "Sandawe",
                               str_detect(`ethnicity`, "San") ~ "San",
                               str_detect(`ethnicity`, "Hadza") ~ "Hadza",
                               str_detect(`ethnicity`, "Herero") ~ "Herero",
                               str_detect(`ethnicity`, "Maasai") ~ "Maasai",
                               str_detect(`ethnicity`, "USA") ~ "USA",
                               T ~ "ngr"))
  }
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

#3
if (myproject=="147_cameroon"){
  if(only_two_groups==TRUE) {
    RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `group`) %>% 
      mutate(group = case_when(str_detect(`group`, "not_rural") ~ "gr1",
                               str_detect(`group`, "rural") ~ "gr2",
                               T ~ "ngr"))
  } else {
    #clustering of the paper:
    RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `group`) %>% 
      mutate(group = case_when(str_detect(`group`, "not_rural") ~ "not_rural",
                               str_detect(`group`, "rural") ~ "rural",
                               T ~ "ngr"))
  }
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

#4
if (myproject=="153_italian"){
  if(only_two_groups==TRUE) {
    RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
      select(Run, `groups`) %>% 
      mutate(group = case_when(str_detect(`groups`, "VG") ~ "gr1",
                               str_detect(`groups`, "O") ~ "gr2",
                               T ~ "ngr"))
  } else {  
    #clustering of the paper:
    #RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
    #  select(Run, `groups`) %>% 
    #  mutate(group = case_when(str_detect(`groups`, "O") ~ "O",
    #                           str_detect(`groups`, "V") ~ "V",
    #                         str_detect(`groups`, "VG") ~ "VG",
    #                         T ~ "ngr"))
    RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv"))
    RunTable$group<-RunTable$groups
  }
  
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

#5
if (myproject=="161_lcarb_lfat"){
  # data do not contain if samples are "discovery cohorot" or "validation cohorot"
  # "color" column is considered as "low-fat"/"low-carb" clusters but we dont know. Perhaps those colors are related to discovery/validation cluster. 
  ops<-1
  if (ops==1) {
    #clustering of the paper:
    #op1: Low-carb
    RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
    RunTable<-RunTable[RunTable$color=="Blue",]
    RunTable<-RunTable[!is.na(RunTable$Weight_BL),]
    RunTable<-RunTable[!is.na(RunTable$Weight_12Mo),]
    RunTable$group<-{}
    RunTable[RunTable$Weight_BL*.9>RunTable$Weight_12Mo,"group"]<-"VS"
    RunTable[(RunTable$Weight_BL*.9<RunTable$Weight_12Mo & RunTable$Weight_BL*.97>RunTable$Weight_12Mo),"group"]<-"MS"
    RunTable[RunTable$Weight_BL*.97<RunTable$Weight_12Mo ,"group"]<-"US"
  } else {
    #op2: Low-fat
    RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
    RunTable<-RunTable[RunTable$color=="Purple",]
    RunTable<-RunTable[!is.na(RunTable$Weight_BL),]
    RunTable<-RunTable[!is.na(RunTable$Weight_12Mo),]
    RunTable$group<-{}
    RunTable[RunTable$Weight_BL*.9>RunTable$Weight_12Mo,"group"]<-"VS"
    RunTable[(RunTable$Weight_BL*.9<RunTable$Weight_12Mo & RunTable$Weight_BL*.97>RunTable$Weight_12Mo),"group"]<-"MS"
    RunTable[RunTable$Weight_BL*.97<RunTable$Weight_12Mo ,"group"]<-"US"
  }
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

#6
# falta correr este proyecto porque no me alcanza la memoria
if (myproject=="174_healthy_fibers"){
  # this paper does not perform beta diversity analysis. 
  # samples can be grouped by: 
  # table(RunTable$semester)
  # table(RunTable$status)
  # combined status & semester
  
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
    select(Run, `semester`, `status`) %>% 
    mutate(group = case_when(str_detect(`semester`, "wint17") & str_detect(`status`, "before") ~ "before",
                             str_detect(`semester`, "wint17") & str_detect(`status`, "during") ~ "during",
                             T ~ "ngr"))
  
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

# falta correr este proyecto porque no me alcanza la memoria
if (myproject=="192_infant"){
  if (only_two_groups==TRUE) {
    RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
    RunTable$group<-{}
    RunTable[which(substr(RunTable$Birthmode,1,2)=="FT"),"group"]<-"gr1"
    RunTable[which(substr(RunTable$Birthmode,1,2)=="PT"),"group"]<-"gr2"
  }else{
    #clustering of the paper:
    RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
    RunTable$group<-{}
    # week_studed==0 if Breastfeeding plot are required
    week_studed<-1
    
    # Breastfeeding=0 if greater than 4, Breastfeeding=1 if less than 4 months # Breastfeeding=-1 if week_studed required. 
    Breastfeeding<-1
    
    if(Breastfeeding==1){
      if(week_studed==1) {
        RunTable<-RunTable[RunTable$Time_point=="week1",]    
      }
      if(week_studed==4) {
        RunTable<-RunTable[RunTable$Time_point=="week4",]    
      }
      if(week_studed==8) {
        RunTable<-RunTable[RunTable$Time_point=="week8",]    
      }
      if(week_studed==24) {
        RunTable<-RunTable[RunTable$Time_point=="week24",]    
      }
      RunTable$group<-RunTable$Birthmode
    }
    
    if(Breastfeeding==0){
      RunTable<-RunTable[RunTable$Birthmode=="FT-CS",]    
      RunTable<-RunTable[!is.na(RunTable$breastfeeding_duration),]
      RunTable[RunTable$breastfeeding_duration=="Greater than 4 months","group"]<-"greater"
      RunTable[RunTable$breastfeeding_duration!="Greater than 4 months","group"]<-"less"
    }
    
    if(Breastfeeding==1){
      RunTable<-RunTable[RunTable$Birthmode=="FT-SVD",]    
      RunTable<-RunTable[!is.na(RunTable$breastfeeding_duration),]
      RunTable[RunTable$breastfeeding_duration=="Greater than 4 months","group"]<-"greater"
      RunTable[RunTable$breastfeeding_duration!="Greater than 4 months","group"]<-"less"
    }
  }
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}


if (myproject=="23_obese"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable[which(substring(RunTable$`Library Name`,6,25)=="baseline"),"group"]<-"baseline"
  RunTable[which(substring(RunTable$`Library Name`,6,9)=="post"),"group"]<-"post"
  
  # we do not have control samples. 
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

# falta correr este proyecto porque no me alcanza la memoria
if (myproject=="248_citizen"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable$group<-{}
  opsi<-1
  
  if (opsi==1) {
    #op1: x permatype
    RunTable<-RunTable[!is.na(RunTable$Permatype),]
    RunTable$group<-as.character(RunTable$Permatype)
  } else {
    #op2: x diet
    RunTable$group<-RunTable$diet
  }
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

if (myproject=="29_children_eu_africa"){
  RunTable <-read.delim(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable$group<-substring(as.character(RunTable[,8]),nchar(as.character(RunTable[,8]))-5,nchar(as.character(RunTable[,8]))-4)
  RunTable$group[RunTable$group=="EU"]<-"EU"
  RunTable$group[RunTable$group=="BF"]<-"BF"
  colnames(RunTable)[4]<-"Run"
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

if (myproject=="34_L_H"){
  RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable$group<-{}
  
  optio<-1
  if (optio==1) {
    #op1: Low dietary fibre
    RunTable<-RunTable[RunTable$Host_diet=="Low dietary fibre intake",]
  } else {
    #op2: High dietary fibre
    RunTable<-RunTable[RunTable$Host_diet=="High dietary fibre intake",]
  }
  
  RunTable$group<-RunTable$Sample_type
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

# no lo pude correr por falta de memoria
if (myproject=="346_asian"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable$group<-{}
  
  RunTable$group<-RunTable$city
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}


if (myproject=="350_hadza"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable$group<-{}
  
  #checks to observe data:
  # table(RunTable$seasonality, RunTable$Season)
  
  #RunTable<-RunTable[RunTable$sample_type_field_notes=="HUMAN FECES",]
  RunTable$group<-RunTable$Season
  
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

# no anda xq limpia bien los códs de samples el regex de manifest
if (myproject=="367_healthy_japanese"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  RunTable$group<-{}
  
  RunTable$group<-RunTable$age_segment 
  
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

if (myproject=="471_swedish"){
  RunTable <-read_tsv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
    select(Run, `Sequencing_method`) %>% 
    mutate(group = case_when(str_detect(`Sequencing_method`, "5Y") ~ "5Y",
                             str_detect(`Sequencing_method`, "NB") ~ "NB",
                             T ~ "ngr"))
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

if (myproject=="95_ovese"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) %>% 
    select(Run, `groups`) %>% 
    mutate(group = case_when(str_detect(`groups`, "M0_inulin") ~ "M0_inulin",
                             str_detect(`groups`, "M3_inulin") ~ "M3_inulin",
                             T ~ "ngr"))
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

# no está resuelta la generación de clusters de este proyecto. Una opción es la de samples_analysis_98_COMBO_diet.R
if (myproject=="98_combo_diet"){
  RunTable <-read_csv(paste0(METADATA_PATH,myproject,"_metadata.csv")) 
  
  # to observe: 
  # table(RunTable$`gene (exp)`)
  
  ### el paper no clusteriza por alguna categoría. "descubre"/asocia a las muestras por enterotipos. 
  pruebin <- left_join(latabla, RunTable, by = c("fastqname" = "Run"))
  write.table(pruebin, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}

  print(i)
  i=i+1
}


