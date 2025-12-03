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

metadata_summary <- data.frame(
  project = character(),
  groups = character(),
  nsamples = character()
)

for(THE_FILE_NAME in tsv_files[-17]){
  project <- THE_FILE_NAME %>% str_remove("\\..*")
  
  latabla<-read_delim(paste0(my_wd, "7.manifest_consolidated/", project, ".tsv"), 
                      delim = NULL, escape_double = FALSE, 
                      trim_ws = TRUE)
  print(project)
  print(table(latabla$group))
  metadata_summary<-rbind(metadata_summary, c(project, table(latabla$group) %>%
                                                as.data.frame() %>%
                                                mutate(out = paste0(Var1, ": ", Freq)) %>%
                                                pull(out) %>%
                                                paste(collapse = ", "), dim(latabla)[1]))
}  
