# -*- coding: utf-8 -*-
from pathlib import Path
import sqlite3, json
import pandas as pd
from scipy.stats import t as student_t
ROOT=Path(r'C:\Users\USER\Desktop\3\赤眼鳟_修复版_20261130')
OUT=ROOT/'results_database';OUT.mkdir(exist_ok=True)
DB=OUT/'赤眼鳟_修复结果数据库_20261130.sqlite'
if DB.exists(): DB.unlink()
con=sqlite3.connect(DB)
con.execute('PRAGMA foreign_keys=ON')

def df_to_sql(name,df):
    df.to_sql(name,con,index=False,if_exists='replace')

def add_rows(name,cols,rows):
    con.execute('CREATE TABLE '+name+' ('+','.join(cols)+')')
    ncols=sum(not c.strip().upper().startswith(('PRIMARY KEY','FOREIGN KEY','UNIQUE','CHECK')) for c in cols)
    marks=','.join(['?']*ncols);con.executemany('INSERT INTO '+name+' VALUES ('+marks+')',rows)

add_rows('cohort',['basin TEXT PRIMARY KEY','n_individuals INTEGER','n_sites INTEGER'],[
    ('Pearl',41,6),('Yangtze',23,3),('Yellow',26,3),('Huaihe',28,3)])
add_rows('pca_final118',['metric TEXT PRIMARY KEY','value REAL','denominator TEXT'],[
    ('PC1_percent',68.6215,'sum of first 10 eigenvalues'),('PC2_percent',12.1659,'sum of first 10 eigenvalues')])
add_rows('fst_basin_pairs',['pop1 TEXT','pop2 TEXT','FST REAL','PRIMARY KEY(pop1,pop2)'],[
    ('Pearl','Yangtze',0.732960),('Pearl','Yellow',0.739658),('Pearl','Huaihe',0.737545),
    ('Yangtze','Yellow',0.081709),('Yangtze','Huaihe',0.084165),('Yellow','Huaihe',0.017138)])
cnv=[('Pearl',41,13.507230,0.230888),('Yangtze',23,18.251628,1.510568),
     ('Yellow',26,17.242585,1.581108),('Huaihe',28,17.515535,1.890388),('North_combined',77,17.643242,1.672503)]
add_rows('cnv_basin_corrected',['basin TEXT PRIMARY KEY','n_individuals INTEGER','deletion_percent REAL','duplication_percent REAL'],cnv)
p_del=2*student_t.sf(abs(31.912760),112.266976);p_dup=2*student_t.sf(abs(9.273106),79.939271)
add_rows('cnv_welch_tests',['metric TEXT PRIMARY KEY','contrast TEXT','t REAL','df REAL','P_two_sided REAL'],[
    ('deletion_rate','North minus Pearl',31.912760,112.266976,float(p_del)),
    ('duplication_rate','North minus Pearl',9.273106,79.939271,float(p_dup))])
add_rows('roh_basin_final',['basin TEXT PRIMARY KEY','mean_F_ROH REAL'],[
    ('Pearl',0.035159),('Yangtze',0.302222),('Yellow',0.215802),('Huaihe',0.214920)])
add_rows('landscape_corrected',['test TEXT PRIMARY KEY','n_sites INTEGER','n_pairs INTEGER','r REAL','P REAL','permutations INTEGER'],[
    ('Mantel_geography',14,91,0.886533,0.0002,9999),('Mantel_environment',14,91,0.479893,0.0001,9999),
    ('partial_geography_given_environment',14,91,0.886267,0.0002,9999),
    ('partial_environment_given_geography',14,91,-0.478121759,0.0004,9999)])
add_rows('variance_partition_adjusted',['component TEXT PRIMARY KEY','percent REAL','P_empirical REAL'],[
    ('shared',17.406,None),('environment_unique',4.7586338,0.034),('geography_unique',60.9473,None),('unexplained',16.8878,None)])
# GO identifiers and names independently verified against QuickGO; only numerically recovered P/FDR values are entered.
go_names={
'GO:0009887':'animal organ morphogenesis','GO:0048704':'embryonic skeletal system morphogenesis',
'GO:0048705':'skeletal system morphogenesis','GO:0009653':'anatomical structure morphogenesis',
'GO:0048706':'embryonic skeletal system development','GO:0048562':'embryonic organ morphogenesis',
'GO:0048568':'embryonic organ development','GO:0007389':'pattern specification process',
'GO:0048707':'instar larval or pupal morphogenesis'}
add_rows('go_enrichment_corrected',['GO_ID TEXT PRIMARY KEY','term_name TEXT','BH_significant INTEGER','P REAL','FDR REAL','foreground_annotated INTEGER','background_annotated INTEGER'],[
    (go,n,1,3.74654e-8 if go=='GO:0009887' else None,0.0008649 if go=='GO:0009887' else None,52,17608) for go,n in go_names.items()])
con.execute("INSERT INTO go_enrichment_corrected VALUES (?,?,?,?,?,?,?)",('GO:0009952','anterior/posterior pattern specification',0,0.00223167,0.6509275,52,17608))
add_rows('enrichment_summary',['analysis TEXT PRIMARY KEY','foreground INTEGER','foreground_annotated INTEGER','background_annotated INTEGER','tested_terms INTEGER','BH_significant INTEGER','note TEXT'],[
    ('GO',64,52,17608,23085,9,'All testable GO terms included before BH; morphogenesis/development enrichment is not evidence of adaptation.'),
    ('KEGG',64,28,11153,390,0,'map pathways; no BH-significant pathway.')])
add_rows('baypass_island_enrichment_recovered_excerpt',['island_level TEXT','threshold TEXT','observed INTEGER','expected_by_tested_markers REAL','fold_enrichment REAL','P_hypergeometric REAL','BH REAL','complete_table_available_locally INTEGER'],[
    ('L3','log10(1/p)>4',2,0.9481,2.1094,0.2452,0.9202,0)])
# Pearl-internal tables are imported from reproducible local outputs.
p=ROOT/'pearl_internal'
for name,file in [('pearl_pairwise_fst','pearl6_pairwise_long.tsv'),('pearl_mantel','pearl_mantel_sensitivity.tsv'),
                  ('pearl_permanova','pearl_global_PC_score_PERMANOVA.tsv'),('pearl_leave_one_site_out','pearl_leave_one_site_out_PC3_20.tsv'),
                  ('pearl_pairwise_site_permanova','pearl_pairwise_site_PERMANOVA_PC3_20.tsv'),
                  ('pearl_qc_sensitivity','pearl_QC_sensitivity_PERMANOVA.tsv'),('pearl_site_ancestry','pearl_ADMIXTURE_K3_by_site.tsv')]:
    df_to_sql(name,pd.read_csv(p/file,sep='\t'))
add_rows('analysis_register',['module TEXT PRIMARY KEY','status TEXT','manuscript_rule TEXT','reason TEXT'],[
    ('Pearl-north divergence','validated','retain','Final 118-sample pixy results reproduced.'),
    ('PCA','corrected','use 68.6215% and 12.1659%','Old 64.2%/14.7% were from 130 samples.'),
    ('CNV','corrected','use length-normalized 118-sample results','Old total 1,186,510 and rates mixed 130/118 cohorts.'),
    ('ROH','corrected','use 39,704 total segments and final basin means','Old 79,731 count unsupported.'),
    ('NJ bootstrap','not_validated','remove bootstrap claim','Final tree is PCA-score Euclidean NJ; IQ-TREE bootstrap input failed.'),
    ('landscape Mantel','corrected','use 14-site synchronized matrix permutations','Old vector shuffle was invalid; HSH-HC excluded.'),
    ('RDA final 15 sites','partly_validated','retain only logged statistics and correct candidate count 41,486','Candidate rule was residualized correlation mean+2.5SD, not RDA loading.'),
    ('LFMM2','not_validated','do not present as formal LFMM2/FDR evidence','Existing script performed partial correlations with |r|>0.7; no GIF/FDR.'),
    ('Northern nine-site environment unique 31.81%','not_reliable','remove strong environmental-adaptation claim','Two PCs plus five environmental predictors leave one residual degree of freedom.'),
    ('GO enrichment','corrected','retain broad morphogenesis/development enrichment; remove GO:0009952 FDR<0.001 and Reactome HOX claim','All 23,085 terms corrected; GO:0009952 FDR=0.6509275; Reactome output not traceable.'),
    ('KEGG enrichment','corrected','report no BH-significant pathways','390 map pathways tested; none significant.'),
    ('BayPass island enrichment','corrected_partial','remove old 1.1/2.7/0.9-fold claim','Used actual genome length and tested-marker expectations; complete remote table not locally recovered.'),
    ('HOXB haplotypes','invalid','remove 70 haplotypes/private-haplotype/complete-sorting claims','Unphased genotype strings; allele codes summed; basin alias misassigned HH_XX008.'),
    ('HOXB piN/piS','invalid','remove 0.60 selection inference','Ratio of mean heterozygosities without mutational-opportunity/CDS normalization.'),
    ('LD recombination mechanism','confounded','remove low-recombination causal claim','All 118 pooled; strong structure generates Wahlund/long-range LD; McVicker B mislabeled.'),
    ('Pearl internal microstructure','exploratory','report low FST/no IBD and YJ-centered PC-score signal with n=4 caveat','PC3-20 PERMANOVA survives missingness sensitivity but is not a new within-Pearl SNP PCA.'),
    ('PSMC bootstrap','pending','do not claim completed 100 bootstrap replicates','Not independently completed in the accessible local data.'),
    ('fastsimcoal2','pending','do not use single-run zero-migration as decisive proof','Multi-start convergence and AM model checks incomplete.')])
add_rows('provenance',['item TEXT PRIMARY KEY','source TEXT','note TEXT'],[
    ('final_sample_chain','local evidence copies and final 118-sample outputs','139 unique gVCF samples; 9 QC exclusions to 130; HH-ZZ 12 removed to 118.'),
    ('CNV','remote corrected script/log excerpt reproduced in task record','Length-normalized depth; full per-sample remote table not locally available.'),
    ('ROH','remote final roh.hom.indiv summary excerpt','Local older roh118_summary.tsv conflicts and was not used.'),
    ('GO term names','https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/','Names verified; numeric P/FDR from corrected hypergeometric/BH run.'),
    ('Pearl internal','06_pearl_internal.py and 07_pearl_qc_sensitivity.py','9999 permutations; seed 20261130.'),
    ('remote_access','not used in this local phase','Remote results were not retrieved after connection restriction.')])
con.commit()
# Audit database integrity and row counts through a fresh connection.
con.close();check=sqlite3.connect(DB)
counts={r[0]:check.execute('SELECT COUNT(*) FROM '+r[0]).fetchone()[0] for r in check.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")}
(OUT/'database_manifest.json').write_text(json.dumps({'database':str(DB),'tables':counts,'cnv_P_values':{'deletion':p_del,'duplication':p_dup}},ensure_ascii=False,indent=2),encoding='utf-8')
check.close()
print(json.dumps({'tables':counts,'cnv_P_values':{'deletion':p_del,'duplication':p_dup}},ensure_ascii=False,indent=2))
