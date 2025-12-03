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

for(THE_FILE_NAME in tsv_files){
  project <- THE_FILE_NAME %>% str_remove("\\..*")
  
  asvtable <- read_tsv(paste0(my_wd,"2. files tsv/",THE_FILE_NAME), comment = "#", skip=1) %>%  column_to_rownames(var = "OTU ID")

  prue_df <- data.frame(`sample.id` = colnames(asvtable))
  
  manfile <- read_delim(paste0(my_wd,"1. manifest/",man_files[grep(project, man_files)]), 
                                               delim = NULL, escape_double = FALSE, 
                                               trim_ws = TRUE)
  
  man_merged <- semi_join(manfile, prue_df, by = c("sample-id" = "sample.id"))
  
  if (project=="29_children_eu_africa" || project == "95_ovese"|| project == "153_italian"){
    man_merged$fastqname<-stringr::str_extract(man_merged$`absolute-filepath`, "(?<=/ena_files/)[^._]+")  
  } else {
    man_merged$fastqname<-stringr::str_extract(man_merged$`absolute-filepath`, "(?<=FASTQ/)[^._]+")  
  }

  if (project=="367_healthy_japanese"){
    man_merged$fastqname<-stringr::str_remove(man_merged$fastqname, "^SRA")
  }
  
  metafile <- read_delim(paste0(my_wd,"4. metadata/",meta_file[grep(project, meta_file)]), 
                        delim = NULL, escape_double = FALSE, 
                        trim_ws = TRUE)

  merged_data <- left_join(man_merged, metafile, by = c("fastqname" = "Run"))

  write.table(merged_data, file = paste0(my_wd, "7.manifest_consolidated/", project, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  
}  
