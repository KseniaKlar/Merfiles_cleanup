# Ksenia Klar
# January 30th 2026
# In this script I will attempt to remove merBs from Christakis et. al. that are too long or too short
# Expanded Diversity and Phylogeny of mer Genes Broadens Mercury Resistance Paradigms and Reveals an Origin for MerA Among Thermophilic Archaea

### To work with the documents created in this script: merAB sequences, upload to Geneious ###

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)
library(ggplot2)


# Reading the fasta file -------------------------------------------------------

# Reading the fasta sequence
fasta_seqs <- readAAStringSet("FASTA/coupledMerB.faa")

# Creating a dataframe from the fasta file
df <- data.frame(
  id = sub("^([^ ]+).*", "\\1", names(fasta_seqs)),
  description = sub("^[^ ]+ ?", "", names(fasta_seqs)),
  sequence = as.character(fasta_seqs),
  length = nchar(as.character(fasta_seqs)),
  stringsAsFactors = FALSE
)

# Tidying the dataframe ---------------------------------------------------

# Setting the minimum and maximum lengths of sequences (expected for merB)
min_len <- 180
max_len <- 260

# Filtering sequences to be in that range
seqs_filt <- df %>% mutate(right.length = length >= min_len & length <= max_len)

# Seeing how many fit the required length
table(seqs_filt$right.length)

# Removing the sequences that don't fit the requirments
seqs_filt <- subset(seqs_filt, right.length == TRUE)


# removing the column right.length to tidy the dataframe
seqs_filt <- select(seqs_filt, -right.length)


# Writing a new fasta file with the filtered sequences --------------------

# Create FASTA headers: ">id description"
headers <- paste0(" ", seqs_filt$id, " ", seqs_filt$description)

# Create AAStringSet
seqs_to_write <- AAStringSet(seqs_filt$sequence)
names(seqs_to_write) <- headers

# Writing the fasta
writeXStringSet(seqs_to_write, "coupledMerB_filtered.faa")

