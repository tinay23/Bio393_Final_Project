Yanit Vasquez — BIO 393

This project tests how DNA fragment length and missing reference species affect fish identification using COI sequences from five tuna species. It returns a species prediction or “uncertain.”

## Files
- data/: GenBank records from NCBI and prepared sequences.
- scripts/prepare_dna.py: prepares reference and test sequences.
- scripts/fish_dna.py: compares DNA and saves predictions.
- scripts/analyze_results.R: summarizes results and creates graphs.
- results/: prediction and summary CSV files.
- figures/: the two-panel results graph.

## How to run
Requires Python, Biopython 1.88, and R. 

```bash
python3 scripts/prepare_dna.py
python3 scripts/fish_dna.py
Rscript scripts/analyze_results.R
```

Saved GenBank files allow the analysis to run without downloading. If files are missing, downloading requires internet access and an email set in prepare_dna.py