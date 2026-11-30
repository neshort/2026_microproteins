## Purpose of script:
Assign a unique header to all smORF sequences derived from 'Stool' samples in the **Sberro et al, 
Cell**, 2019 smORF dataset.

## How to run:
Set your working directory to the one containing this README file, and run pre_signalp.sh
from the command line as follows: 

```bash
./pre_signalp.sh
```

## Explanation of input & output files:

Small_proteins_prot_play.txt
> + 467,538 protein sequences

gut_input.fasta
> + 165,510 protein sequences
> + all sequences from Small_proteins_prot_play that contain 'Stool' as sample origin

gut_unique_input.fasta
> + 165,510 protein sequences
> + identical to gut_input.fasta, but each sequence has been assigned a unique identifier in the form 'Seq#'

gut_seq.fasta
> + 165,510 protein sequences ONLY (no header)
> + identical to gut_input.fasta, but with headers removed

gut_unique_seq.fasta
> + 165,510 protein sequences with unique ID
> + identical to gut_seq.fasta, but each sequence has been given the same unique
identifier as in gut_unique_input.fasta (but without the remainder of the header info)

## Next step:
> Submit gut_unique_seq.fasta to SignalP 5.0 for secretion status prediction