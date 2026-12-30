12/30/2026
Latest slides for this project are at: https://pfizer.sharepoint.com/:p:/r/sites/ORU-Rancho-MOBER/Shared%20Documents/General/meeting_slides/OTAv3_alignment_12302026.pptx?d=w46f85746bb784ceba7dc0a320c1130ad&csf=1&web=1&e=N5Gj47
Repo is at: https://github.com/TracyBalling/OTAv3_data_processing

12/29/2026
Reran CPTAC, GTEX and TCGA alignment to Tempus using updated create_cellixv11_ref_Tempus_jobs.sh which use only Tumor samples for MNN subset when running cellix.  Also reran the prep_cellixv11_input.R on every data source in order to keep a record of how many genes are filtered out because of missing values.  
The steps for generating OTAv3_proj_Tempus_green_inter.h5ad are the following: 

> cd cellixv11
> ../scripts/create_cellixv11_ref_Tempus_jobs.sh <- this creates the two jobs lists and files below: 
  1. cellixv11_ref_Tempus_jobs_step1.sh <- contains one job for projecting DMC26Q1_cell_line to Tempus
  2. cellixv11_ref_Tempus_jobs_step2.sh <- contains 20 jobs, one for aligned each of the other data sources to Tempus
  3. cellixv11_ref_Tempus_jobs_skipped.txt <- contains a list of data sources that were skipped because their output already exists
  4. cellixv11_ref_Tempus_jobs_table.tsv <- contains a list of all the jobs and the options used in running Cellix

Then run these scripts using qsub with the following commands.  You must wait for cellixv11_ref_Tempus_jobs_step1.sh to be finished before you can run any of the step2 jobs. 
> /data/scbiod/CompBio/scripts/common/util_scripts/qsub_array_for_cmdfile.sh cellixv11_ref_Tempus_jobs_step1.sh -q weekly -l mem=20G -l nodes=1:ppn=12
> /data/scbiod/CompBio/scripts/common/util_scripts/qsub_array_for_cmdfile.sh cellixv11_ref_Tempus_jobs_step2.sh -q weekly -l mem=20G -l nodes=1:ppn=12

To combine the .Rdata files created by the above pipeline, do the following: 
> BASEDIR=/LJ/CompBio2/work/ballit03/OTAv3_data
> docker run --rm --entrypoint "" --user $(id -u):$(id -g) -e HOME=/tmp -v $BASEDIR:/data -w /data combine_h5ad_ballit03 python3 scripts/combine_rdata_to_h5ad.py --expr_dir cellixv11/proj_Tempus/output --expr_suffix corrected --metadata_file OTAv3_metadata/summary_files/OTAv3_meta.tsv --outfile cellixv11/proj_Tempus/OTAv3_proj_Tempus_green_inter.h5ad --privacy green --genes intersection --nan_to_zero

12/23/2026
Slides of results and the pipeline are here: https://pfizer.sharepoint.com/:p:/r/sites/ORU-Rancho-MOBER/Shared%20Documents/General/meeting_slides/OTAv3_alignment_12232026.pptx?d=wec44885d1c74453a82328e8cba18ceb1&csf=1&web=1&e=QvN6Tj

scripts/create_cellixv11_ref_Tempus_job.sh creates 

/data/scbiod/CompBio/scripts/common/util_scripts/qsub_array_for_cmdfile.sh cellixv11_ref_Tempus_jobs_step2.sh -q weekly

12/17/2026
- Reran all processing with TCGA and TARGET split into two data sources.  Had to add a function to otav3_common.R to select samples based on TCGA or TARGET in sample_ids.  Removed the genemap.rdata file for TCGATarget and ran the following commands: 
1. Rscript scripts/align_genenames_v2.R > align_genenames_12172026.log 2>&1
2. Rscript scripts/examine_gene_union.R
3. Rscript scripts/qn_from_genemaps.R ref > qn_from_genemaps_12172026.log 2>&1
4. Rscript scripts/align_metadata.R > align_metadata_12172026.log 2>&1
5. Rscript scripts/correct_duplicated_sample_ids.R OTAv3_qn_ref > correct_dup_sampids_12172026.log 2>&1


To combine *.Rdata files into an .h5ad file, use the following command and docker image.  The docker image is names combine_h5ad_ballit03 and has the minimal installations to run scripts/combine_rdata_to_h5ad.py. 

 docker run --rm --entrypoint "" --user $(id -u):$(id -g) -e HOME=/tmp -v $BASEDIR:/data -w /data combine_h5ad_ballit03 python3 scripts/combine_rdata_to_h5ad.py --genes union --outfile OTAv3_qn_ref_union_green.h5ad --privacy green

Note that this is how to build the docker image: 
docker build -t combine_h5ad_ballit03 -f scripts/Dockerfile.combine_rdata_to_h5ad scripts


12/7/2026
Checking and cleaning up metadata for XenoSTART (/LJ/CompBio2/share/data/omics/XenoSTART/v20210305/metadata/XenoSTART XPDX Annotation Table.v20220525.xlsx)
Most of the excel sheets have a SUBTYPE_KEY table alongside the metadata table with long form names of codes used as the clinical_subtype annotations in the table.  Some sheets are missing this key, so I asked Claude to check if the codes used on those sheets were found in the SUBTYPE_KEY tables in other sheets.  Below are the results: 

Only for adenocarcinoma (`AC`) and cholangiocarcinoma (`CCA`). Of the subtypes left unmapped or partly mapped by their own sheet's key, these match a code from another sheet:

| Sheet | Clinical subtype | Models | Code found on other sheets |
|---|---|---|---|
| GASTRIC (no key) | `AC` | 25 | `AC` = Adenocarcinoma (7 sheets: AMPULLARY, CERVICAL, COLORECTAL, ESOPHAGEAL, HEADNECK, LUNG, UTERINE) |
| PROSTATE (no key) | `AC` | 4 | `AC` = Adenocarcinoma |
| SMALL BOWEL (no key) | `AC` | 3 | `AC` = Adenocarcinoma |
| SMALL BOWEL (no key) | `Duodenal AC` | 2 | `AC` = Adenocarcinoma |
| LIVER (no key) | `HCCA/CCA` | 1 | `CCA` = Cholangiocarcinoma (BILE DUCT) |
| OVARY (key has no `AC`) | `CS (AC)` | 2 | `AC` = Adenocarcinoma, so it would become `Carinosarcoma (Adenocarcinoma)` |

`AC` means Adenocarcinoma on all 7 sheets whose key lists it, so filling these in is safe. The one code that differs between sheets is `CS`: OVARY's key says "Carinosarcoma" (a typo) and UTERINE's says "Carcinosarcoma".

**No match on any sheet:**
- **OVARY:** `SC` (85), `SC*` (7), `SC**` (8), `OT` (1). Probably serous carcinoma and "other", but no sheet defines them.
- **UTERINE:** `PC` (19).
- **LIVER:** `HCC` and the `HCCA` part of `HCCA/CCA`.
- **LUNG:** `NSCLC` in `NSCLC-AC`/`NSCLC-SCC` (90). The LUNG key spells it `NSCL`; no sheet has `NSCLC`.
- **SARCOMA:** `LU Sarcoma` (`LU` is the lung site code, not a subtype code).
- **BREAST and RENAL:** their subtypes are written out in full (LUMINAL A, Clear Cell Renal Cell Carcinoma, …), so there's nothing to look up.
- **Leftovers that aren't codes:** `(Adult)`/`(Ped)` in sarcoma subtypes and the site part of `NE-PR`, `NE-BR`, etc.


11/18/2026

To run analysis from beginning, these are the steps: 
1. align_genenames_v2.R : creates OTAv3_genemaps, which are used for downstream analysis (qn_from_genemaps.R and examine_gene_union.R)
2. examine_gene_union.R: creates OTAv3_genemaps/gene_dataset_membership.tsv which is used for qn_from_genemaps.R with the ref option
3. qn_from_genemaps.R 

4. align_metadata.R : relies on aligned expression matrices, output from qn_from_genemaps.R for the sample names
5. compare_duplicate_samples.R : uses output from align_metadata.R and *_aligned.Rdata files for expression

11/10/2026
  - ran check_and_align_genenames_v2.R to perform quantile normalization on OTAv3 datasets and to harmonize the gene names.  The output is in OTAv2_aligned. 
  
> nohup Rscript scripts/check_and_align_genenames_v2.R > check_and_align_genenames_11092026.log 2>&1 &

10/29/2026

Starting from data used to create OTAv1, which is at /LJ/CompBio2/share/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data

Combined old Tempus data with new Tempus.  
First, combined the three new Tempus datasets Pfizer_Pancan_KRASi, Pfizer_spatial-pilot-q126, and Pfizer_UT_2026 (found at /LJ/CompBio2/share/data/omics/TEMPUS).  This is done in combine_tempus_2026.R. 
The gene names are standardized and all data is quantile normalized with the 
1. check_and_align_genenames.R
2. quantile_normalize_OTAv1_std.R.  

Then the new Tempus data is combined with the old Tempus data in combine_tempus_qn.R.  Here there are 483 duplicate samples from Tempus_UT, which are removed from the old data and kept in the new. 

Output from check_and_align_genenames.R (applied to OTAv1 data)

Before standardization: 59337 unique genes; 16690 in all datasets; 58388 in >=2 datasets
                B7H4  C3V3 ChampionPDX CPTAC   PRC PRC25Q1_hg38 TcgaTargetGTEX Tempus
B7H4           19881 19168       17811 19373 19377        19353          19236  17230
C3V3           19168 19205       17678 19174 19179        19161          19048  17130
ChampionPDX    17811 17678       18207 18043 18069        18087          18030  16931
CPTAC          19373 19174       18043 41237 40807        41116          40404  17294
PRC            19377 19179       18069 40807 58297        57985          40104  17312
PRC25Q1_hg38   19353 19161       18087 41116 57985        58296          40404  17321
TcgaTargetGTEX 19236 19048       18030 40404 40104        40404          40404  17286
Tempus         17230 17130       16931 17294 17312        17321          17286  17364

After standardization: 59222 unique genes; 16701 in all datasets; 58328 in >=2 datasets
                B7H4  C3V3 ChampionPDX CPTAC   PRC PRC25Q1_hg38 TcgaTargetGTEX Tempus
B7H4           19880 19167       17838 19392 19377        19372          19255  17241
C3V3           19167 19204       17706 19187 19179        19175          19061  17141
ChampionPDX    17838 17706       18179 18062 18096        18101          18047  16929
CPTAC          19392 19187       18062 41233 40846        41112          40400  17302
PRC            19377 19179       18096 40846 58269        57997          40143  17324
PRC25Q1_hg38   19372 19175       18101 41112 57997        58265          40400  17328
TcgaTargetGTEX 19255 19061       18047 40400 40143        40400          40400  17293
Tempus         17241 17141       16929 17302 17324        17328          17293  17362

These are the files being standardized: 
[1] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.B7H4_log2TPM_mat.RData"          
[2] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.C3V3_log2TPM_mat.RData"          
[3] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.ChampionPDX_log2TPM_mat.RData"   
[4] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.CPTAC_log2TPM_mat.RData"         
[5] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.PRC2023Q4_log2TPM_mat.RData"     
[6] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.PRC25Q1_log2TPM_mat.RData"       
[7] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.TcgaTargetGTEX_log2TPM_mat.RData"
[8] "Z:/work/wenj18/LJ_projects2/DataMining/OTA/202508.OTAv1/0.data/0.1.Tempus_log2TPM_mat.RData"      
