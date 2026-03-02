# Ksenia Klar
# January 30th 2026
# In this script I will attempt to filter merBs, merAs and merABs from supplementaey data in Christakis et. al.
# Expanded Diversity and Phylogeny of mer Genes Broadens Mercury Resistance Paradigms and Reveals an Origin for MerA Among Thermophilic Archaea

### To work with the documents created in this script: merB only, merA only or merAB only datasets open merX_Christakis_et_al.R ###

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)
library(ggplot2)
library(readr)

# The dataset
mer_R <- read_csv("Christakis CSV/sup_data_Christakis.csv")
View(mer_R)

# getting to know the dataset -------------------------------------------------

# Finding out the contents of the columns
names(mer_R)

# Separating by merA and merB ---------------------------------------------

mer_R$has_merA <- mer_R$merA_copies > 0
mer_R$has_merB <- (mer_R$`merB copies` > 0) | (mer_R$`merB-like copies` > 0)


# Creating csv with MerAs, MerBs, and both --------------------------------
merB_R <- mer_R %>%
  dplyr::filter(has_merB == TRUE & !has_merA)
write.csv(merB_R, "MerB_R.csv", row.names = FALSE)

merA_R <- mer_R %>%
  dplyr::filter(has_merA == TRUE & !has_merB)
write.csv(merA_R, "MerA_R.csv", row.names = FALSE)

merAB_R <- mer_R %>%
  dplyr::filter(has_merB & has_merA)
write.csv(merAB_R, "MerAB_R.csv", row.names = FALSE)


# Separating by domains -------------------------------------

# Creating levels in the content in mer genes column
mer_R$Domain <- factor(
  mer_R$Domain,
  levels = c(
    "Bacteria",
    "Archaea",
    "Plasmid:Bacteria"
  )
)

# Seeing how many of each level exist
table(mer_R$Domain)

# Finding names of organisms from acession code ---------------------------

# To get a whole classification:
Organism <- function(x) {
  p <- mer_R$Phylum[ mer_R$merB.IMG.gene.ID.1 == x ]
  c <- mer_R$Class[ mer_R$merB.IMG.gene.ID.1 == x ]
  o <- mer_R$Order[ mer_R$merB.IMG.gene.ID.1 == x ]
  f <- mer_R$Family[ mer_R$merB.IMG.gene.ID.1 == x ]
  g <- mer_Rr$Genus[ mer_R$merB.IMG.gene.ID.1 == x ]
  s <- mer_R$Species[ mer_R$merB.IMG.gene.ID.1 == x ]
  gs <- mer_R$Genome.Name...Sample.Name[ mer_R$merB.IMG.gene.ID.1 == x ]
  print(c(Phylum = p,
          Class  = c,
          Order  = o,
          Family = f,
          Genus  = g,
          Species = s,
          Sample = gs))
}

Organism(2869835165)

# To get the genome and sample names
Genome_sample <- function(x) {
  gs <- mer_R$Genome.Name...Sample.Name[ mer_R$merB.IMG.gene.ID.1 == x ]
  print("The Genome name and Sample name are:")
  print(gs)
}

Genome_sample(2869835165)

