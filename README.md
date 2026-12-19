# Analysis code: whole-genome resequencing of *Squaliobarbus curriculus* across four river basins in China

This repository archives the analysis and figure-generation scripts used for the manuscript **"Whole-genome resequencing of *Squaliobarbus curriculus* across four river basins in China"**. The final dataset comprises **118 wild individuals from 15 sampling sites** across the Pearl, Yangtze, Yellow, and Huai River basins (Pearl, 41; Yangtze, 23; Yellow, 26; Huaihe, 28).

The repository is intended to accompany the paper and the archived derived datasets. It is not a one-command end-to-end pipeline: scripts preserve the original analysis logic and path conventions, with user-identifying path components replaced by `USER`. Edit the path constants at the top of each script to match your local environment before re-running.

## Data and accession numbers

- Raw paired-end FASTQ files (236 files, 118 individuals): NCBI SRA, BioProject **PRJNA1581127**; BioSamples **SAMN66302441–SAMN66302558**. SRA run accessions (`SRR...`) will be added after SRA processing is complete.
- Reference genome: *S. curriculus* **GCA_046118805.1** (ASM4611880v1).
- Outgroup: *Ctenopharyngodon idella* **GCF_019924925.1**.
- Derived data and result tables: to be archived in a public repository (Dryad/Zenodo DOI to be added). Raw FASTQ files and large intermediate VCF/BAM files are not stored in GitHub.

## Repository layout

```
scripts/
  corrected118/       Final 118-individual corrected analyses and figure data generation
  me_supplementary/   Additional sensitivity analyses, TreeMix, FEEMS, ADMIXTURE K=1-10, SnpEff
  cytb_bpp/           Cytb extraction/haplotype analyses, nuclear SNP tree, BPP input/summaries
  lfmm2/              LFMM2 genotype-environment association on the 118-individual panel
environment/
  software_versions.tsv       Exact versions recorded in the analysis environments
  software_manifest_zh.txt    Original Chinese software/data/installation manifest
  00_install.sh               Environment installation helper (paths anonymised)
docs/
  analysis_modules.md         Script-to-analysis mapping
```

## What the scripts do

### `scripts/corrected118/`

| Script | Purpose |
|---|---|
| `00_build_metadata.py` | Build the verified metadata tables for the 118-individual cohort (`samples118.tsv`, sample/site/basin maps) |
| `01_cnv_corrected.py` | Length-normalized CNV deletion/duplication analysis from per-window depth |
| `02_pca_roh_consolidate.py` | Consolidate final 118-individual PCA results and ROH summary tables |
| `03_baypass_enrichment_corrected.py` | Summarize BayPass outlier results and genomic-island enrichment |
| `04_landscape_corrected.py` | Mantel / partial Mantel and variance partitioning with synchronized matrix permutations (14 sites, 9,999 permutations) |
| `05_enrichment_islands_corrected.R` | GO enrichment for candidate genes in high-divergence islands |
| `06_pearl_internal.py` | Pearl-internal FST, PCA/PERMANOVA-style summaries and related exploratory statistics |
| `07_pearl_qc_sensitivity.py` | Pearl-internal sensitivity analyses |
| `08_build_results_db.py` | Assemble the final results database |
| `09_origin_corrected_figures.py` | OriginPro automation for corrected final figures (Fig. 3, 6, 8, 9) |
| `14_pearl_independent_pca.py` | Independent PCA of the Pearl River subset |

### `scripts/me_supplementary/`

Additional analyses used for the *Molecular Ecology* revision: VIF/collinearity sensitivity (`01_vif_env.R`), sampling-time sensitivity (`02_time_sensitivity.R`), ADMIXTURE consistency (`03_admix_consistency.R`), window-size sensitivity (`04_window_consistency.R`), relatedness/kinship subset (`05_kinship_subset.R`), LFMM sensitivity (`06_lfmm_sensitivity.R`), TreeMix (`08_treemix.sh`, `10_make_treemix_input.R`, `11_treemix_counts.R`, `12_run_tm.sh`, `17_batch_treemix.R`), balanced resampling (`09_balanced_resample.R`), SnpEff annotation (`14_snpeff_build.sh`, `15_snpeff_ann.sh`, `26_snpeff_candidates.py`), 104-individual sensitivity (`13_pixy104.sh`, `18a_plink104.sh`, `19_sub104.R`), island permutation (`20_island_perm.R`), ADMIXTURE K=1-10 (`21_prep_admix10.sh`, `22_run_admix10.sh`, `34_admix10_modes.R`), and FEEMS (`25_prep_feems.sh`, `27_feems03.sh`, `29_prep_feems.sh`, `30_run_feems.py`, `36_replot_edges.py`, `feems_io.py`).

### `scripts/cytb_bpp/`

Cytb extraction from mitochondrial reads/assembly (`01_prep.sh`, `02_run_mpileup.sh`, `02b_extract_mt.sh`, `03_find_mito_in_assembly.py`, `04c_cytb_consensus.sh`), alignment/haplotype statistics and tree plotting (`08_build_cytb118.py`, `11_align_and_stats.py`, `12_cytb_tree.sh`, `14_plot_trees.R`, `15c_haplonet.R`, `25_figs_v5.R`), nuclear SNP tree and sensitivity checks (`05_snp_tree.sh`, `07_cytb_snp_only.sh`, `30_snp_sensitivity.sh`, `32_compare_sens.py`), and BPP input/processing (`50_locus_stats.py`, `51_build_bpp_v2.py`, `101_summarize_bpp.py`, `104_theta_tau.py`, `vcf2phy.py`).

### `scripts/lfmm2/`

`run_LFMM2_118.R` runs LFMM2 on the 118-individual panel (K = 3, GIF calibration, per-environment BH correction).

## Environment

Software versions recorded from the original analysis environments are listed in `environment/software_versions.tsv`. The original installation manifest (in Chinese) is preserved in `environment/software_manifest_zh.txt`; `environment/00_install.sh` is the path-anonymised installation helper. A minimal reading guide:

- Variant processing: GATK 4.6.2, bcftools 1.24, samtools 1.24, VCFtools 0.1.17
- Population structure and summary statistics: PLINK 1.90 / plink2 2.0.0a, ADMIXTURE 1.3.0, pixy 2.2.4
- Selection / introgression / landscape: selscan 1.1.0b, ANGSD 0.940, BayPass 2.4, TreeMix 1.13, FEEMS 0.11.13
- Demography / species delimitation: PSMC, fastsimcoal2 (fsc27), moments 2.0 / 1.6.1, BPP
- R 4.3.2 for statistical summaries and figures; Python 3.10/3.11 for custom scripts; OriginPro 2024 for specified final figures

## Reproducibility notes

1. Scripts were written for the Henan Normal University HPC cluster and a local Windows workstation. Replace `/home/USER/chiyanzunchuli` and `C:\Users\USER\...` path constants with local paths.
2. Raw data are available from NCBI SRA under BioProject `PRJNA1581127`; sample accessions are listed in the BioSample table (`SAMN66302441-SAMN66302558`).
3. Within-script assertions (for example, 118 unique samples, 24 chromosomes, expected input dimensions) were used during the analysis to guard against silent sample or file mismatches.
4. Random seeds are fixed where stated in the scripts (for example `20261130` for landscape permutations).
5. Some scripts invoke OriginPro through `originpro`/COM (Windows) or environment-specific R/Python installations. These external dependencies are documented in `environment/software_manifest_zh.txt`.

## Citation and License

Citation information will be updated after publication. No open-source license has been assigned yet; the authors should add an appropriate license before public release.
