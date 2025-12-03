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

tsv_files<-list.files(paste0(my_wd, "7.manifest_consolidated/"), pattern = "tsv")


for(THE_FILE_NAME in tsv_files[-17]){
  myproject <- THE_FILE_NAME %>% str_remove("\\..*")
  
  latabla<-read_delim(paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), 
                      delim = NULL, escape_double = FALSE, 
                      trim_ws = TRUE)
  
  #1
  if (myproject=="106_infant_singapore"){
    # ok!
  }
  
  #2
  if (myproject=="126rural_af_urban_usa"){
  # ok
  }
  
  #3
  if (myproject=="147_cameroon"){
    # ok
  }
  
  #4
  if (myproject=="153_italian"){
    # ok
  }
    
  #5
  if (myproject=="161_lcarb_lfat"){
    latabla<-latabla[!is.na(latabla$group),]
    write.table(latabla, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  
  #6
  # falta correr este proyecto porque no me alcanza la memoria
  if (myproject=="174_healthy_fibers"){
    latabla<-latabla[!latabla$group=="ngr",]
    write.table(latabla, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  
  # falta correr este proyecto porque no me alcanza la memoria
  if (myproject=="192_infant"){
  latabla<-latabla[!is.na(latabla$group),]
  write.table(latabla, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
 }
  
  if (myproject=="23_obese"){
    # ok
  }
  
  # falta correr este proyecto porque no me alcanza la memoria
  if (myproject=="248_citizen"){
    latabla<-latabla[!is.na(latabla$group),]
    write.table(latabla, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  
  if (myproject=="29_children_eu_africa"){
    # ok
  }
  
  if (myproject=="34_L_H"){
    latabla<-latabla[!is.na(latabla$group),]
    write.table(latabla, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  
  # no lo pude correr por falta de memoria
  if (myproject=="346_asian"){
  }
  
  
  if (myproject=="350_hadza"){
  }
  
  # no anda xq limpia bien los códs de samples el regex de manifest
  if (myproject=="367_healthy_japanese"){
  }
  
  if (myproject=="471_swedish"){
 }
  
  if (myproject=="95_ovese"){
    latabla<-latabla[!latabla$group=="ngr",]
    write.table(latabla, file = paste0(my_wd, "7.manifest_consolidated/", myproject, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  
  # no está resuelta la generación de clusters de este proyecto. Una opción es la de samples_analysis_98_COMBO_diet.R
  if (myproject=="98_combo_diet"){
 }
  
}  
