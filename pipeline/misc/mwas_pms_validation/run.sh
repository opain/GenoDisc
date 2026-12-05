#!/bin/bash
#SBATCH --job-name=mwas_pms_validation
#SBATCH --partition=neurohack_cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=24:00:00
# MIMOSA MWAS polymethylation-score validation: format GWAS + GS EWAS, run the
# GenoDisc MWAS + PMS rules for every GWAS in gwas.tsv, then validate.R.
# Every step is skipped when its output exists, so re-running only does new work.
# Usage: sbatch --output=$MPV_DATA/logs/run_%j.out run.sh   (MPV_DATA = data dir, outside the repo)
set -euo pipefail
: "${MPV_DATA:=/scratch/prj/neurohackpain/GenoDisc/analyses/mwas_pms_validation}"
HERE=/scratch/prj/neurohackpain/GenoDisc/repo/current/pipeline/misc/mwas_pms_validation
PIPE=$HERE/../..
RESDIR=/scratch/prj/neurohackpain/GenoDisc/resources/v-dense
ENV=/scratch/prj/neurohackpain/GenoDisc/conda-envs/5e1ce56f62e02a552e9ca11e5ee3ea64_
set +u; source /scratch/prj/neurohackpain/GenoDisc/bin/activate_genodisc.sh >/dev/null 2>&1; set -u
R="$ENV/bin/Rscript --vanilla"
cd $MPV_DATA; mkdir -p gwas ewas logs

# 1. GWAS
tail -n +2 $HERE/gwas.tsv | while IFS=$'\t' read -r name raw type label note; do
  out=gwas/$name.tsv.gz
  [ -s $out ] && continue
  extra=""
  [ $type = neale ] && extra=raw/neale_variants.tsv.bgz
  [ $type = giant ] && extra=$RESDIR/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr
  $R $HERE/scripts/format_gwas.R $type raw/$raw $out.part.gz $extra && mv $out.part.gz $out
done

# 2. GS EWAS
[ -s ewas/GS_WHR_pcs.tsv.gz ] || $R $HERE/scripts/format_gs_ewas.R raw/gs_ewas/EWAS_and_EpiScore ewas

# 3. MWAS + PMS (GenoDisc rules)
{ echo "name path population n sampling prevalence mean sd label"
  tail -n +2 $HERE/gwas.tsv | while IFS=$'\t' read -r name raw type label note; do
    echo "$name $MPV_DATA/gwas/$name.tsv.gz EUR NA NA NA 0 1 \"$label\""; done; } > gwas_list.txt
cat > config.yaml <<EOF
outdir: $MPV_DATA/out
config_file: $MPV_DATA/config.yaml
gwas_list: $MPV_DATA/gwas_list.txt
resdir: $RESDIR
mwas_mimosa: T
mwas_mimosa_pms: T
EOF
cd $PIPE
snakemake mwas_mimosa_pms_all --configfile config.yaml $MPV_DATA/config.yaml \
  --use-conda --conda-prefix /scratch/prj/neurohackpain/GenoDisc/conda-envs \
  --cores 16 --resources mem_mb=150000 --keep-going --rerun-incomplete

# 4. Validation
$R $HERE/scripts/validate.R $MPV_DATA $HERE/comparisons.tsv \
  $RESDIR/data/predicted_methylation/MIMOSA.BLOOD.DNAM/MIMOSA.BLOOD.DNAM.CorMat.RDS
echo RUN_DONE
