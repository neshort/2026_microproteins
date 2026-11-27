# SignalP 5.0 workflow

Recommended structure:

```text
library_shortlisting/
├── 1_presignalp/
│   └── gut_unique_input.fasta
└── 2_signalp/
    ├── README.md
    ├── run_signalp.pbs
    ├── run_signalp.sh
    └── results/
```

## Run on the HPC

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
    210414_gut_gramn2
```

The workflow uses:

- SignalP 5.0
- organism mode: `gram-`
- batch size: `100`
- mature-peptide mode: `-mature`

SignalP 5.0 itself is not redistributed in this repository. Users must obtain and install it according to its licence and installation requirements.
