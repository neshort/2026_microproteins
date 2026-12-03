## Purpose of script:
Run processing and QC steps on Tierpsy output of behavioural screens.

The script:

<ol>
	<li>Processes Tierpsy feature, filename, and metadata files for one or more screens.</li>
	<li>Aligns bluelight conditions and filters low-skeleton wells.</li>
	<li>Removes annotated bad wells and sample/features with excessive missing values.</li>
	<li>Imputes remaining missing or infinite feature values.</li>
	<li>Saves processed metadata, features, combined data, replicate counts, and well annotations.</li> 
	<li>Merges annotation and replicate-count summaries across screens.</li>
	<li>Detects potentially faulty cameras and exports clean/problem datasets.</li>
</ol>

## How to run:



```bash
python process_and_qc.py
```

## Explanation of input & output files:



## Next step:
Visualise behavioural fingerprints as heatmaps.