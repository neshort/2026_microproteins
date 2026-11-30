## Purpose of script:
Use SignalP 5.0 to predict secretion status of the 165,510 gut-derived smORFs from 
Sberro, Cell, 2019 smORF dataset.

## How to run:
To run run_signalp.sh, you need to be able to run SignalP 5.0, which can be downloaded from:
> https://services.healthtech.dtu.dk/services/SignalP-5.0/

Follow the installation instructions in the downloaded files.

Once you've installed SignalP 5.0 and successfully tested the signalp command, 
set your working directory to the one containing this README file, and run run_signal.sh
using an HPC wrapper (e.g. run_signal.pbs provided as an example).

## Run on the HPC:

Set `SIGNALP_HOME` if SignalP is installed somewhere other than the default path, then submit the PBS wrapper from `2_signalp/`:

```bash
export SIGNALP_HOME="$HOME/signalp/signalp-5.0b"
qsub run_signalp.pbs
```

The PBS file contains the cluster-specific settings and calls `run_signalp.sh`. The SignalP command itself is kept in `run_signalp.sh`, which can also be run outside PBS if SignalP 5.0 is installed and available on `PATH`:

```bash
bash run_signalp.sh \
    ../1_presignalp/gut_unique_input.fasta \
    results \
    signalp_output_gram
```

The default workflow uses:

- SignalP 5.0
- organism mode: `gram-`
- batch size: `100`
- mature-peptide mode: `-mature`

SignalP 5.0 itself is not redistributed in this repository. Users must obtain and install it according to its licence and installation requirements.

## Explanation of input & output files:

#### Overview of file structure:

```text
library_shortlisting/
├── 1_presignalp/
│   └── gut_unique_input.fasta
└── 2_signalp/
    ├── README_2_signalp.md
    ├── run_signalp.pbs
    ├── run_signalp.sh
    └── results/
```

gut_unique_input.fasta
> + 165,510 protein sequences
> + all sequences from Small_proteins_prot_play that contain 'Stool' as sample origin, 
each with a unique identifier in the form 'Seq#' in the header

gut_input_gram_negative_mature.fasta
> + 18,341 protein sequences
> + mature form of smORFs predicted to be secreted in gram negative bacteria

gut_input_gram_negative_summary.signalp5
> + signalp output for 165,510 smORFs (gram negative settings)

gut_input_gram_positive_mature.fasta
> + 31,127 protein sequences
> + mature form of smORFS predicted to be secreted in gram positive bacteria

gut_input_gram_positive_summary.signalp5
> + signalp output for 165,510 smORFs (gram positive settings)

## Next step:
Select for smORFs annotated as secreted (category SP(Sec/SPI)) in Gram positive and Gram negative bacteria. Remove
redundant sequences, and identify DNA sequences encoding the resulting unique non-redundant shortlist.
