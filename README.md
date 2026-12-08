# Functional Burden Framework

**A Functional Burden Framework for Comparative Genomic Profiling Across One Health Source Categories**

Adeel Farooq and Gisèle LaPointe  
Canadian Research Institute for Food Safety, Department of Food Science, University of Guelph, Guelph, Ontario, Canada.

## Overview

The framework integrates antimicrobial resistance, virulence and stress-response genomic features for comparative analysis of 67,104 genomes across One Health source categories. It includes functional burden scoring, principal component analysis, predictive modelling, model interpretation, source-distribution distances, exploratory Gaussian mixture components and statistical analysis.

## Repository contents

- 19 R and 14 Python analytical scripts organized by workflow.
- A local `example.csv` in each analytical script directory containing synthetic demonstration data.
- Nine manuscript graphics in their original EMF format.
- An interactive GitHub Pages website and links to FunAtlas.
- Script inventory, feature definitions and workflow provenance.

The analytical scripts comprise manuscript-aligned implementations and adaptations of the original Python workflows, including R translations and statistical workflows. The study summary reports manuscript values; the example datasets are synthetic demonstrations.

## Run examples

Create an environment with `conda env create -f environment.yml` or install Python dependencies with `pip install -r requirements.txt`. The R statistical workflows use vegan, rcompanion and FSA. Enter the relevant script directory and use its local `example.csv`.

```bash
python species_blocked_models.py --input example.csv --outdir results
```

```bash
Rscript integrated_pca.R example.csv results
```

## Workflow

See `provenance/script_manifest.csv` for the numbered methods and their origins; `provenance/original_inventory.csv` maps the 42 original scripts to the organized workflows. Steps 01–09 cover quality filtering, feature engineering, FBS and PCA. Steps 10–19 cover clinical source-label models, ablation, interpretation and calibration. Steps 20–21 cover source distribution distances. Steps 22–25 cover exploratory GMM components. Steps 26–30 cover concordance, statistics and exploratory networks. Steps 31–33 provide additional within-species models and figure generation.

For a linked run, use the filtered assembly and category-count table, then the feature output from step 03, burden output from step 04 and integrated PCA output from step 05. Step 06 is independent richness PCA. Steps 10–17 use the unstandardized feature table, not globally standardized predictors. Join predictions and coordinates by unique genome_id for step 19. Use the integrated coordinates for proximity and GMM; use step 22 assignments for steps 23–25. Step 26 takes step 17 species SHAP summaries. Use actual model metric tables (reshape to the supplied example schema) for step 32 and step 22 information criteria for step 33.

## Analytical conventions

Functional burden is calculated as the sum of standardized Shannon diversity values from the three functional domains. Integrated PCA uses explicitly selected functional and assembly features. Predictive workflows use fold-specific preprocessing where applicable. Source-blocked modelling pairs held-out non-human sources with disjoint clinical subsets. Source proximity uses multivariate empirical Wasserstein and energy distances; the bootstrap holds the clinical reference fixed. GMM evaluates 2–12 components using 100 initializations. Component enrichment uses cellwise standardized residuals with Bonferroni adjustment. Dunn comparisons use Benjamini–Hochberg adjustment. The assembly-filter workflow consumes a precomputed quality-control table, and feature engineering consumes category counts.

## Interactive website

Enable GitHub Pages from the main branch `/docs` directory in Settings → Pages. The site includes study summaries, a synthetic functional-landscape explorer, the manuscript figure gallery and the analytical workflow index.

[Launch FunAtlas](https://genomics-workbench.shinyapps.io/funatlas/)

## Citation

Please cite the associated manuscript when using this framework:

> Farooq, A., & LaPointe, G. (n.d.). A Functional Burden Framework for Comparative Genomic Profiling Across One Health Source Categories. Manuscript, University of Guelph.

Citation files: [BibTeX](CITATION.bib) · [GitHub citation metadata](CITATION.cff).
