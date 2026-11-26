#! /bin/bash 

# Author: Nina Short
# Purpose: Script that formats gut peptide sequences in preparation for submission
# to signalp for secretion prediction 

### 1. Add a unique identifier (Seq1, Seq2) to the header 
# of each sequence you want to analyse (make sure it is after the >)

awk '/^>/{gsub(/^>/,">Seq"i++" ");}1' i=1 gut_input.fasta > gut_unique_input.fasta

### 2. For clarity when viewing signalp output, it's best if you shorten
# the sequence headers to just the unique identifier

 egrep "^[A-Z]" gut_input.fasta > gut_seq.fasta # this produces a fasta
 # file containing only your sequences (no header)
 
 awk '{print ">Seq" NR; print $0}' gut_seq.fasta > gut_unique_seq.fasta # this adds a header to each sequence
 # note that the uniqe identifier will be the same as in 1. since all this is done
 # in order.
