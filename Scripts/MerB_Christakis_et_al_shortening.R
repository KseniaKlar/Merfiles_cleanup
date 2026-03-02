# Ksenia Klar
# January 30th 2026
# In this script I will attempt to remove merBs from Christakis et. al. that are too long or too short
# Expanded Diversity and Phylogeny of mer Genes Broadens Mercury Resistance Paradigms and Reveals an Origin for MerA Among Thermophilic Archaea

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)
library(ggplot2)

# I exported the fasta file as a txt file so that its easier to deal with in R


# Reading the file and importing to R -------------------------------------


# Read FASTA (temporary StringSet)
seqs <- readAAStringSet("sequences.txt")

# Build a regular data.frame with id, description and sequences
df <- data.frame(
  id = sub("^([^ ]+).*", "\\1", names(seqs)),
  description = sub("^[^ ]+ ?", "", names(seqs)),
  sequence = as.character(seqs),
  stringsAsFactors = FALSE
)


# Tidying the dataframe ---------------------------------------------------


# Add sequence length
df$length <- nchar(df$sequence)

# Setting the minimum and maximum lengths of sequences (expected for merB)
min_len <- 180
max_len <- 260

# Filtering to be in that range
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
writeXStringSet(seqs_to_write, "orphanedMerB_filtered.faa")


# Trying some stuff -------------------------------------------------------
rm(df)
# Reading the fasta sequence
fasta_seqs <- readAAStringSet("orphanedMerB.faa")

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
writeXStringSet(seqs_to_write, "orphanedMerB_filtered.faa")




