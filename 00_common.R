library(dplyr); library(tidyr); library(ggplot2); library(lubridate); library(purrr); library(broom)
species_keep <- c("Battus philenor","Papilio glaucus","Papilio troilus","Papilio polyxenes","Limenitis arthemis astyanax")
model_species <- species_keep[1]; mimic_species <- species_keep[-1]
species_colors <- c("Battus philenor"="royalblue","Papilio glaucus"="magenta","Papilio troilus"="orange","Papilio polyxenes"="firebrick","Limenitis arthemis astyanax"="olivedrab")
theme_set(theme_classic(base_size=12)+theme(strip.text=element_text(size=12),axis.text=element_text(size=10),legend.text=element_text(size=10)))
italic_species <- function(x) parse(text=paste0("italic('",gsub("'","",x),"')"))
write_table <- function(x, name, folder) write.csv(x,file.path(folder,name),row.names=FALSE)
