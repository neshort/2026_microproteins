## Purpose of script:
Of the 165,510 gut-derived smORFs from **Sberro, Cell, 2019**,
extract those classified as SP(Sec/SPI) by SignalP for Gram-positive 
and Gram-negative predictions, using the union of both prediction sets.

## How to run:
Set your working directory to the one containing this README file, and run post_signalp_.sh
from the command line as follows: 

```bash
./post_signalp.sh
```


## Explanation of input and output files:

gram_positive_sp.signalp5
> + SignalP output for 19,314 smORFs with predicted annotation SP(Sec/SPI) in Gram positive bacteria

gram_negative_sp.signalp5
> + SignalP output for 11,314 smORFs with predicted annotation SP(Sec/SPI) in Gram negative bacteria

gram_positive_array_input.txt
> + Sequence identifiers of 19,314 smORFs 

gram_negative_array_input.txt
> + Sequence identifiers of 11,314 smORFs 

gram_positive_sp_aa.fasta
> + Amino acid sequence of 19,314 smORFs

gram_negative_sp_aa.fasta
> + Amino acid sequence of 11,314 smORFs

gram_positive_unique_sp_prot_seq.fasta
> + Amino acid sequence of 2,257 smORFs
> + Unique sequences (in terms of amino acids) from 19,314 smORFs

gram_negative_unique_sp_prot_seq.fasta
> + Amino acid sequence of 1,296 smORFs
> + Unique sequences (in terms of amino acids) from 11,314 smORFs

total_secreted_combined.fasta
> + Combined 2,257 & 1,296 smORFs = 3,553 combined smORFs
> + smORFs predicted to be secreted in both Gram positive **and** Gram negative bacteria

total_secreted_unique.fasta
> + 2,412 unique sequences (in terms of amino acids) from 3,553 combined smORFs

total_secreted_unique_dna.fasta
> + DNA sequences corresponding to the 2,412 shortlisted sequences