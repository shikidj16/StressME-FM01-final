# Manuscript differential-expression and FACS analysis

This directory contains the analysis scripts and notebooks used for the
manuscript's RNA-seq differential-expression and fluorescence-activated cell
sorting (FACS) analyses.

## Files

- `DESeq_RNAlibrary_example_3groups.r`: three-group differential-expression
  analysis using DESeq2.
- `DEseq_normalised_visualisation.ipynb`: normalized RNA-seq expression
  visualization and downstream tabulation.
- `Ecoli_annotation_file_generation.ipynb`: generation of the *E. coli*
  annotation table used by the expression analysis.
- `STAR_alignment(reference_genome).ipynb`: reference-genome alignment
  workflow using STAR.
- `FeatureCounts.ipynb`: read-count generation from STAR-aligned BAM files
  using featureCounts.
- `FACS_analysis_final_betaxanthin.ipynb`: processing and visualization of
  betaxanthin FACS measurements.
- `FACS_analysis_final_mCherry.ipynb`: processing and visualization of mCherry
  FACS measurements.

## Dependencies

The Python notebooks require Jupyter and, depending on the notebook:

```text
numpy
pandas
matplotlib
seaborn
scipy
requests
flowkit
```

The R script requires R with `DESeq2` and `ggplot2`. The sequencing workflow
also uses STAR for alignment and featureCounts from the Subread package for
read counting.

Input paths in the notebooks may need to be changed to match the local
locations of the sequencing, count or FCS input files. Notebook outputs saved
inside the `.ipynb` files are retained as part of the manuscript analysis
record.
