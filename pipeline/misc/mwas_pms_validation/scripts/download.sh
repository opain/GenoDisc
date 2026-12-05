#!/bin/bash
#SBATCH --job-name=mpv_download
#SBATCH --partition=neurohack_cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=4:00:00
# Download the GWAS and Generation Scotland EWAS summary statistics into $MPV_DATA/raw.
# Usage: sbatch --output=$MPV_DATA/logs/download_%j.out scripts/download.sh
set -euo pipefail
: "${MPV_DATA:=/scratch/prj/neurohackpain/GenoDisc/analyses/mwas_pms_validation}"
mkdir -p $MPV_DATA/raw; cd $MPV_DATA/raw
get() { if [ ! -s "$2" ]; then curl -fsSL --retry 3 "$1" -o "$2.part"; mv "$2.part" "$2"; fi; echo "got $2 $(stat -c %s "$2")"; }
N=https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2
# Generation Scotland EWAS + EpiScores (Smith et al. 2024): https://datashare.ed.ac.uk/items/c4b2f1b4-00a5-4c55-b06b-4f1ba072f636
get https://datashare.ed.ac.uk/server/api/core/bitstreams/c22d1b53-d123-477f-8052-1ac7d1c3c85d/content GS_EWAS_and_EpiScore.zip
# Neale lab UK Biobank round 2 (both sexes, inverse-rank-normal) + variant annotation (rsID, AF, INFO)
get $N/annotations/variants.tsv.bgz neale_variants.tsv.bgz
get $N/additive-tsvs/21001_irnt.gwas.imputed_v3.both_sexes.tsv.bgz neale_21001_irnt.tsv.bgz
get $N/additive-tsvs/50_irnt.gwas.imputed_v3.both_sexes.tsv.bgz neale_50_irnt.tsv.bgz
get $N/additive-tsvs/23099_irnt.gwas.imputed_v3.both_sexes.tsv.bgz neale_23099_irnt.tsv.bgz
get $N/additive-tsvs/30690_irnt.gwas.imputed_v3.both_sexes.varorder.tsv.bgz neale_30690_irnt.tsv.bgz
get $N/additive-tsvs/30760_irnt.gwas.imputed_v3.both_sexes.varorder.tsv.bgz neale_30760_irnt.tsv.bgz
get $N/additive-tsvs/30740_irnt.gwas.imputed_v3.both_sexes.varorder.tsv.bgz neale_30740_irnt.tsv.bgz
# Consortium GWAS without UK Biobank
get https://portals.broadinstitute.org/collaboration/giant/images/1/15/SNP_gwas_mc_merge_nogc.tbl.uniq.gz giant2015_bmi.txt.gz
get https://portals.broadinstitute.org/collaboration/giant/images/0/01/GIANT_HEIGHT_Wood_et_al_2014_publicrelease_HapMapCeuFreq.txt.gz giant2014_height.txt.gz
get http://csg.sph.umich.edu/willer/public/lipids2013/jointGwasMc_HDL.txt.gz glgc2013_hdl.txt.gz
get http://csg.sph.umich.edu/willer/public/lipids2013/jointGwasMc_TC.txt.gz glgc2013_tc.txt.gz
# Pulit et al. 2019 WHR (GIANT 2015 + UKB)
get "https://zenodo.org/records/1251813/files/whr.giant-ukbb.meta-analysis.combined.23May2018.txt.gz?download=1" pulit2019_whr.txt.gz
md5sum *.zip *.bgz *.gz > MD5SUMS
mkdir -p gs_ewas && (cd gs_ewas && unzip -oq ../GS_EWAS_and_EpiScore.zip)
echo DOWNLOAD_DONE
