# Analysis module map

This repository groups scripts by the final analysis they support. File names retain the original analysis-run names, so they can be matched against the manuscript methods and the local analysis logs.

## Corrected 118-individual core
- Metadata / cohort definition: `corrected118/00_build_metadata.py`
- CNV: `corrected118/01_cnv_corrected.py`
- PCA / ROH consolidation: `corrected118/02_pca_roh_consolidate.py`
- BayPass outlier and island enrichment: `corrected118/03_baypass_enrichment_corrected.py`
- Landscape genomics (Mantel, partial Mantel, variation partitioning): `corrected118/04_landscape_corrected.py`
- GO enrichment: `corrected118/05_enrichment_islands_corrected.R`
- Pearl-internal analyses and sensitivity: `corrected118/06_pearl_internal.py`, `07_pearl_qc_sensitivity.py`, `14_pearl_independent_pca.py`
- Results database: `corrected118/08_build_results_db.py`
- Corrected Origin figures: `corrected118/09_origin_corrected_figures.py`

## ME supplementary analyses
- Environmental collinearity: `me_supplementary/01_vif_env.R`
- Time / window / admixture / kinship / LFMM sensitivity: `me_supplementary/02_time_sensitivity.R` to `06_lfmm_sensitivity.R`
- TreeMix: `me_supplementary/08_treemix.sh`, `10_make_treemix_input.R`, `11_treemix_counts.R`, `12_run_tm.sh`, `17_batch_treemix.R`
- Balanced resampling and island permutation: `me_supplementary/09_balanced_resample.R`, `20_island_perm.R`
- 104-individual sensitivity: `me_supplementary/13_pixy104.sh`, `18a_plink104.sh`, `19_sub104.R`, `19a_plink118.sh`
- SnpEff annotation: `me_supplementary/14_snpeff_build.sh`, `15_snpeff_ann.sh`, `16_fix_run.sh`, `26_snpeff_candidates.py`
- ADMIXTURE K=1-10: `me_supplementary/21_prep_admix10.sh`, `22_run_admix10.sh`, `34_admix10_modes.R`
- FEEMS: `me_supplementary/25_prep_feems.sh`, `27_feems03.sh`, `29_prep_feems.sh`, `30_run_feems.py`, `36_replot_edges.py`, `feems_io.py`

## Cytb / phylogenetic / BPP
- Cytb extraction: `cytb_bpp/01_prep.sh`, `02_run_mpileup.sh`, `02b_extract_mt.sh`, `03_find_mito_in_assembly.py`, `04c_cytb_consensus.sh`
- Cytb alignment, haplotype network and tree: `cytb_bpp/08_build_cytb118.py`, `11_align_and_stats.py`, `12_cytb_tree.sh`, `14_plot_trees.R`, `15c_haplonet.R`, `25_figs_v5.R`
- Nuclear SNP tree and sensitivity: `cytb_bpp/05_snp_tree.sh`, `07_cytb_snp_only.sh`, `30_snp_sensitivity.sh`, `32_compare_sens.py`, `vcf2phy.py`
- BPP input and summaries: `cytb_bpp/50_locus_stats.py`, `51_build_bpp_v2.py`, `101_summarize_bpp.py`, `104_theta_tau.py`

## LFMM2
- `lfmm2/run_LFMM2_118.R`
