# Ksenia Klar
# January 30th 2026
# In this script I rename merBs from Christakis et. al. so that they are distinguishable in my allignment
# Expanded Diversity and Phylogeny of mer Genes Broadens Mercury Resistance Paradigms and Reveals an Origin for MerA Among Thermophilic Archaea

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)

# Reading the file and importing to R -------------------------------------

Allmyfiles<- list.files("FASTA")



# Read FASTA (temporary StringSet)
seqs_o <- readAAStringSet("FASTA/orphanedMerB.faa")

# Build a regular data.frame with id, description and sequences
df_o <- data.frame(
  id = sub("^([^ ]+).*", "\\1", names(seqs_o)),
  description = sub("^[^ ]+ ?", "", names(seqs_o)),
  sequence = as.character(seqs_o),
  stringsAsFactors = FALSE
)

# Writing a new fasta file with the filtered sequences --------------------

# Create FASTA headers: ">id description"
headers_o <- paste0(">", df_o$id, " ", df_o$description)

# Create AAStringSet
seqs_to_write_o <- AAStringSet(df_o$sequence)
names(seqs_to_write_o) <- headers_o

# Writing the fasta
writeXStringSet(seqs_to_write_o, "orphanedMerB_renamed.faa")







# Reading the file and importing to R -------------------------------------


# Read FASTA (temporary StringSet)
seqs_c <- readAAStringSet("FASTA/coupledMerB.faa")

# Build a regular data.frame with id, description and sequences
df_c <- data.frame(
  id = sub("^([^ ]+).*", "\\1", names(seqs_c)),
  description = sub("^[^ ]+ ?", "", names(seqs_c)),
  sequence = as.character(seqs_c),
  stringsAsFactors = FALSE
)

# Writing a new fasta file with the filtered sequences --------------------

# Create FASTA headers: ">id description"
headers_c <- paste0("**", df_c$id, " ", df_c$description)

# Create AAStringSet
seqs_to_write_c <- AAStringSet(df_c$sequence)
names(seqs_to_write_c) <- headers_c

# Writing the fasta
writeXStringSet(seqs_to_write_c, "coupledMerB_renamed.faa")