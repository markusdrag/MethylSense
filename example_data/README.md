# MethylSense example data

Thirty simulated chicken samples for the Quick start in the main README. Ten are Control, ten are Suspected, and ten are Infected. Three more samples in `unknown_samples/` have no group label, for the prediction step.

## Files the tutorial uses

- `control_*.CpG.bed`, `suspected_*.CpG.bed`, `infected_*.CpG.bed` are the bedMethyl files.
- `sample_metadata_30.csv` is the sample sheet. Point `--bed_dir` at this folder.
- `windows/windows_5kb.bed` is the window file for analysis.
- `simulated_annotations.gtf` is the gene annotation for the CpG report.
- `unknown_samples/` holds three mystery samples and `unknown_samples_metadata.csv`.

Birds differ in overall methylation, coverage and how many CpGs are kept, so the load overview is not a row of identical bars. The strong marker windows used by the example model are left as they were.

The tutorial uses these bedMethyl files and the CSV sample sheet. Older 8-column beds and extra sheets are not in this folder.
