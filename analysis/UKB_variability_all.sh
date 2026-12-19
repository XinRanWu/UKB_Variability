#!/usr/bin/env bash
# ===========================================================================
#  UKB_variability_all.sh
#  Shell / PLINK2 / LDSC / PHESANT driver.  MATLAB and R analyses live in
#  UKB_variability_all.m and UKB_variability_all.R.
#
#  ORDER OF THIS SCRIPT
#      1. GWAS        (PLINK2, one array job per chromosome, both phenotypes
#                      in the same run; variant QC inside PLINK2)
#      2. heritability (LDSC: SNP h2 for Vpos and Vneg, then the 9 rg tests)
#      3. PheWAS      (PHESANT, 8 jobs)
#
#  USAGE
#      bash UKB_variability_all.sh all        # 1 -> 2 -> 3, chained by SLURM
#      bash UKB_variability_all.sh gwas       # step 1 only (22-job array)
#      bash UKB_variability_all.sh gwas-merge # concatenate chr*.glm.linear
#      bash UKB_variability_all.sh ldsc       # step 2 only
#      bash UKB_variability_all.sh phewas     # step 3 only
#      bash UKB_variability_all.sh status     # what is running / what exists
#
#  GWAS DESIGN (identical to SECTION 5 of the MATLAB script)
#      --keep  UKB_GeneMRI_keep.txt              (British ancestry, <=10 3rd-degree)
#      --maf 0.01 --geno 0.05 --hwe 1e-6         (variant QC, applied after --keep)
#      --glm hide-covar                          (additive, both phenotypes at once)
#      --covar-name Sex,Age,Age^2,BMI,HeadMotion,SNR,TIV,Centre,PC1-PC20
#      --covar-variance-standardize
# ===========================================================================

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ------------------------------------------------------------------ SECTION 0
# CONFIG -- edit once. Every path used below is defined here.
export UKB_ROOT="${UKB_ROOT:-/public/home/zhangjie/ZJLab/UKBiobank_Project}"
export UKB_PROJ="${UKB_PROJ:-${UKB_ROOT}/project/Variability_Aging}"
export UKB_DATA="${UKB_DATA:-${UKB_ROOT}/data}"
export UKB_RES="${UKB_RES:-${UKB_PROJ}/results_pipeline}"
export UKB_LOG="${UKB_LOG:-${UKB_RES}/logs}"
export UKB_TAB="${UKB_TAB:-${UKB_DATA}/table}"
export UKB_GENE="${UKB_GENE:-${UKB_DATA}/gene}"

export PLINK2="${PLINK2:-/home1/zhangjie/DataAnalysis/wxr_toolbox/toobox_other/plink2_linux_x86_64_20191030/plink2}"
export GWAS_BFILE_PREFIX="${GWAS_BFILE_PREFIX:-${UKB_GENE}/ukb_imp_chr}"
export GWAS_BFILE_SUFFIX="${GWAS_BFILE_SUFFIX:-_MRI_v4_qc_final}"
export GWAS_COVAR="${GWAS_COVAR:-Sex_0_0,AgeAttend_2_0,AgeAttend_2_0_c2,BMI_2_0,HeadMotion_2_0,SNR_2_0,Vol_WB_TIV_2_0,Centre_2_0,PC1-PC20}"
export GWAS_MAF="${GWAS_MAF:-0.01}"
export GWAS_GENO="${GWAS_GENO:-0.05}"
export GWAS_HWE="${GWAS_HWE:-1e-6}"

export PHESANT_DIR="${PHESANT_DIR:-${UKB_ROOT}/code/PHESANT-master}"
export PHESANT_PHENO="${PHESANT_PHENO:-${UKB_PROJ}/PHESANT}"
export LDSC_PY="${LDSC_PY:-/home1/zhangjie/.conda/envs/ldsc/bin/python}"
export LDSC_DIR="${LDSC_DIR:-/home1/zhangjie/ldsc}"
export LDSC_REF="${LDSC_REF:-/home1/zhangjie/ZJLab/ZJLab_Toolset/eur_w_ld_chr}"
export HM3="${HM3:-${LDSC_REF}/w_hm3.snplist}"
export PGC_DIR="${PGC_DIR:-/home1/zhangjie/ZJLab/ZJLab_Toolset/GWAS_sumstats}"

# trait label : file in PGC_DIR  (same nine summary statistics as SM 10)
export PGC_TRAITS="${PGC_TRAITS:-ADHD:ADHD2022_iPSYCH_deCODE_PGC;anxiety:anxiety.meta.full.cc.tbl;bipolar:daner_bip_pgc3_nm_noukbiobank;ASD:iPSYCH-PGC_ASD_Nov2017;SCZ:daner_PGC_SCZ_w3_90_0418b_ukbbdedupe;addiction:Hatoum2023AddictionEuropean;OCD:ocd_aug2017.gz;AD:Kunkle_etal_Stage1_results;MDD:daner_pgc_mdd_meta_w2_no23andMe_rmUKBB}"
# this account can submit to lowmem / blade (DCU rejects the account), and the
# default partition is blade which is booked days ahead -> pin lowmem
export SLURM_PART="${SLURM_PART:-lowmem}"

mkdir -p "${UKB_RES}" "${UKB_LOG}"
log() { echo "[$(date '+%F %T')] $*" | tee -a "${UKB_LOG}/pipeline.log"; }

# ------------------------------------------------------------------ SECTION 1
# GWAS -- 22 array tasks, one chromosome each, 8 threads each.
# Both phenotypes are analysed inside every task (--pheno-name Pos,Neg), so
# nothing is recomputed per trait.
cmd_gwas() {
  local pheno="${UKB_RES}/phenotypes/GWAS_pheno_PosNeg.txt"
  [[ -s "${pheno}" ]] || { echo "run MATLAB SECTION 3 first: ${pheno} missing"; exit 1; }
  mkdir -p "${UKB_RES}/gwas"

  local runner="${UKB_RES}/gwas/_gwas_one_chr.sh"
  cat > "${runner}" <<'RUNNER'
#!/usr/bin/env bash
#SBATCH -J var_gwas
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --mem 24G
#SBATCH -t 08:00:00
set -euo pipefail
CHR="${SLURM_ARRAY_TASK_ID:?run as a job array}"
BFILE="${GWAS_BFILE_PREFIX}${CHR}${GWAS_BFILE_SUFFIX}"
OUT="${UKB_RES}/gwas/chr${CHR}"
echo "[$(date)] chr${CHR}  bfile=${BFILE}"
"${PLINK2}" \
  --bfile "${BFILE}" \
  --keep "${UKB_GENE}/UKB_GeneMRI_keep.txt" \
  --maf "${GWAS_MAF}" --geno "${GWAS_GENO}" --hwe "${GWAS_HWE}" \
  --threads 8 --glm hide-covar \
  --pheno "${PHENO}" --pheno-name Pos,Neg \
  --covar "${UKB_GENE}/UKB_GeneCov_MRI.txt" --covar-name "${GWAS_COVAR}" \
  --covar-variance-standardize --out "${OUT}"
echo "[$(date)] chr${CHR} done"
RUNNER
  chmod +x "${runner}"

  log "submitting 22-chromosome GWAS array (8 threads each, both phenotypes per task)"
  local jid
  jid=$(PHENO="${pheno}" UKB_RES="${UKB_RES}" UKB_GENE="${UKB_GENE}" \
        PLINK2="${PLINK2}" GWAS_BFILE_PREFIX="${GWAS_BFILE_PREFIX}" \
        GWAS_BFILE_SUFFIX="${GWAS_BFILE_SUFFIX}" GWAS_MAF="${GWAS_MAF}" \
        GWAS_GENO="${GWAS_GENO}" GWAS_HWE="${GWAS_HWE}" GWAS_COVAR="${GWAS_COVAR}" \
        sbatch --parsable -p "${SLURM_PART}" --export=ALL -a 1-22 \
          -o "${UKB_LOG}/gwas_%A_%a.out" -e "${UKB_LOG}/gwas_%A_%a.err" "${runner}")
  log "GWAS array job = ${jid}"
  echo "${jid}"
}

# ------------------------------------------------------------------ SECTION 2
# Merge the per-chromosome outputs and write gwas_qc.txt.
cmd_merge() {
  local dir="${UKB_RES}/gwas"
  for V in Pos Neg; do
    local outf="${dir}/gwas.${V}.glm.linear"
    printf 'CHR\tPOS\tID\tREF\tALT\tPROVISIONAL_REF\tA1\tOMITTED\tA1_FREQ\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP\tERRCODE\n' > "${outf}"
    for c in $(seq 1 22); do
      local f="${dir}/chr${c}.${V}.glm.linear"
      [[ -s "${f}" ]] || { log "missing ${f}"; continue; }
      tail -n +2 "${f}" >> "${outf}"
    done
    gzip -f "${outf}"
    log "merged $(zcat "${outf}.gz" | wc -l) lines -> ${outf}.gz"
  done

  # quick QC: SNP count, N, lambda, lead SNP
  {
    for V in Pos Neg; do
      echo "== ${V}"
      zcat "${dir}/gwas.${V}.glm.linear.gz" | awk -F'\t' '
        NR>1 { n++; if ($11>m) m=$11; if ($15<5e-8) g++; if ($15<5e-6) s++;
               if ($15<best) { best=$15; line=$0 } }
        END { printf "SNPs: %d\nOBS_CT max: %d\np<5e-8: %d\np<5e-6: %d\nlead: %s\n", n, m, g, s, line }'
    done
  } | tee "${dir}/gwas_qc.txt"
}

# ------------------------------------------------------------------ SECTION 3
# FUMA / LDSC input files from the merged sumstats (delegates to MATLAB S6,
# which is the tested implementation of the same export).
cmd_export() {
  module load matlab/R2018b >/dev/null 2>&1 || true
  ( cd "${HERE}" && UKB_SKIP="S1,S2,S3,S4,S5,S7,S8,S9" \
      matlab -nodisplay -nosplash -nodesktop -r "run('${HERE}/UKB_variability_all.m'); exit" )
}

# ------------------------------------------------------------------ SECTION 4
# LDSC: SNP heritability of Vpos and Vneg, then rg with the 9 disorders.
cmd_ldsc() {
  local OUT="${UKB_RES}/ldsc"; mkdir -p "${OUT}"
  [[ -f "${LDSC_DIR}/ldsc.py" ]] || { echo "ERROR: LDSC not found at ${LDSC_DIR}"; exit 1; }
  [[ -f "${HM3}" ]] || { echo "ERROR: HapMap3 snplist not found at ${HM3}"; exit 1; }

  for V in Pos Neg; do
    [[ -s "${UKB_RES}/gwas/ldsc_V${V}.sumstats" ]] || { echo "run the merge/export step first"; exit 1; }
    log "munge ${V}"
    "${LDSC_PY}" "${LDSC_DIR}/munge_sumstats.py" \
      --sumstats "${UKB_RES}/gwas/ldsc_V${V}.sumstats" \
      --N-col N --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats Z,0 \
      --merge-alleles "${HM3}" --out "${OUT}/V${V}"
    log "h2 ${V}"
    "${LDSC_PY}" "${LDSC_DIR}/ldsc.py" --h2 "${OUT}/V${V}.sumstats.gz" \
      --ref-ld-chr "${LDSC_REF}/" --w-ld-chr "${LDSC_REF}/" --out "${OUT}/h2_V${V}"
  done

  IFS=';' read -r -a pairs <<< "${PGC_TRAITS}"
  for pair in "${pairs[@]}"; do
    D="${pair%%:*}"; F="${pair#*:}"
    if [[ ! -f "${PGC_DIR}/${F}.sumstats.gz" ]]; then
      log "skip ${D} (missing ${PGC_DIR}/${F}.sumstats.gz)"; continue
    fi
    for V in Pos Neg; do
      log "rg ${D} x ${V}"
      "${LDSC_PY}" "${LDSC_DIR}/ldsc.py" \
        --rg "${OUT}/V${V}.sumstats.gz,${PGC_DIR}/${F}.sumstats.gz" \
        --ref-ld-chr "${LDSC_REF}/" --w-ld-chr "${LDSC_REF}/" --out "${OUT}/rg_${D}_V${V}"
    done
  done
}

# ------------------------------------------------------------------ SECTION 5
# PheWAS (PHESANT), 8 jobs. Needs the confounder file, not the GWAS.
cmd_conf() {
  local conf="${UKB_RES}/phewas/confounders.csv"
  mkdir -p "$(dirname "${conf}")"
  [[ -s "${UKB_RES}/phenotypes/UKB_VPosNeg_z.csv" ]] || { echo "run MATLAB SECTION 3 first"; exit 1; }
  log "building ${conf}"
  awk -F',' '
    NR==FNR { if (FNR>1) keep[$1]=1; next }
    FNR==1  {
      for (i=1;i<=NF;i++) { gsub(/"/,"",$i); h[$i]=i }
      print "userId,x31_0_0,x21003_0_0,x21003_2_0,x54_0_0,x25741_2_0,x25744_2_0"
      next
    }
    (h["eid"] && ($(h["eid"]) in keep)) {
      printf "%s,%s,%s,%s,%s,%s,%s\n", $(h["eid"]), $(h["Sex_0_0"]), \
        $(h["AgeAttend_0_0"]), $(h["AgeAttend_2_0"]), $(h["Centre_0_0"]), \
        $(h["HeadMotion_2_0"]), $(h["SNR_2_0"])
    }
  ' "${UKB_RES}/phenotypes/UKB_VPosNeg_z.csv" "${UKB_TAB}/UKB_BrainMRICov.txt" > "${conf}"
  log "confounder rows: $(( $(wc -l < "${conf}") - 1 ))"
}

cmd_phewas() {
  local mode="${1:-submit}"
  [[ -s "${UKB_RES}/phewas/confounders.csv" ]] || cmd_conf
  if [[ "${mode}" == "--local" ]]; then
    for V in Pos Neg; do for C in 0A 0B 2A 2B; do run_phewas_one "${V}" "${C}"; done; done
  else
    for V in Pos Neg; do for C in 0A 0B 2A 2B; do
      sbatch -p "${SLURM_PART}" -n 4 --mem 40G -t 12:00:00 \
        -J "phewas_${V}_${C}" -o "${UKB_LOG}/phewas_${V}_${C}_%j.out" \
        --wrap "bash -lc 'cd ${HERE}; bash UKB_variability_all.sh phewas-one ${V} ${C}'"
    done; done
    log "submitted 8 PHESANT jobs"
  fi
}

run_phewas_one() {
  local V="$1" C="$2" pheno
  case "${C}" in
    0A) pheno="${PHESANT_PHENO}/UKB_pheno_instance_0A.csv" ;;
    0B) pheno="${PHESANT_PHENO}/UKB_pheno_instance_0B_refined.csv" ;;
    2A) pheno="${PHESANT_PHENO}/UKB_pheno_instance_2A_refined.csv" ;;
    2B) pheno="${PHESANT_PHENO}/UKB_pheno_instance_2B.csv" ;;
    *)  echo "unknown chunk ${C}"; return 1 ;;
  esac
  local out="${UKB_RES}/phewas/PhenWES_V${V}_Instance${C}"
  mkdir -p "${out}"
  log "PHESANT V${V} ${C}"
  module load R/4.2.0      # R/4.4.0 fails here (libpcre2-8.so.0 missing in batch)
  Rscript "${PHESANT_DIR}/WAS/phenomeScan.r" \
    --phenofile="${pheno}" \
    --traitofinterestfile="${PHESANT_PHENO}/UKB_V${V}.csv" \
    --traitofinterest="${V}" \
    --variablelistfile="${PHESANT_DIR}/variable-info/outcome-info.tsv" \
    --datacodingfile="${PHESANT_DIR}/variable-info/data-coding-ordinal-info.txt" \
    --confounderfile="${UKB_RES}/phewas/confounders.csv" \
    --userId="userId" --genetic=FALSE --resDir="${out}/"
}

# ------------------------------------------------------------------ SECTION 6
cmd_status() {
  echo "== running jobs"; squeue -u "${USER}" 2>/dev/null | head -30
  echo; echo "== outputs"
  for d in phenotypes gwas ldsc phewas clinical proteomics structure adni; do
    printf "%-14s " "$d"
    if [[ -d "${UKB_RES}/${d}" ]]; then
      echo "$(find "${UKB_RES}/${d}" -maxdepth 1 -type f | wc -l) files"
    else echo "-"; fi
  done
  echo; echo "== GWAS chromosomes done: $(ls "${UKB_RES}"/gwas/chr*.glm.linear 2>/dev/null | wc -l) / 44 files"
}

# ------------------------------------------------------------------ dispatch
case "${1:-help}" in
  gwas)        cmd_gwas ;;
  gwas-merge)  cmd_merge ;;
  gwas-export) cmd_export ;;
  ldsc)        cmd_ldsc ;;
  conf)        cmd_conf ;;
  phewas)      cmd_phewas "${2:-submit}" ;;
  phewas-one)  run_phewas_one "${2}" "${3}" ;;
  status)      cmd_status ;;
  all)
    cmd_conf
    jid=$(cmd_gwas | tail -1)
    log "chaining merge + export + LDSC after GWAS array ${jid}"
    sbatch -p "${SLURM_PART}" -N 1 -n 4 --mem 40G -t 04:00:00 \
      -J var_post --dependency=afterok:"${jid}" \
      -o "${UKB_LOG}/post_%j.out" -e "${UKB_LOG}/post_%j.err" \
      --export=ALL \
      --wrap "cd ${HERE} && bash UKB_variability_all.sh gwas-merge && \
              bash UKB_variability_all.sh gwas-export && \
              bash UKB_variability_all.sh ldsc"
    cmd_phewas submit
    log "all submitted: GWAS array ${jid} -> post/LDSC; PheWAS independent"
    ;;
  *) cat <<'EOF'
UKB_variability_all.sh -- GWAS -> heritability -> PheWAS

  1. GWAS
     gwas            submit a 22-chromosome array (8 threads each, 24 GB)
     gwas-merge      concatenate chr*.glm.linear, gzip, write gwas_qc.txt
     gwas-export     write fuma_V*.txt and ldsc_V*.sumstats (MATLAB S6)
  2. heritability
     ldsc            munge + h2 for Vpos/Vneg, then rg with 9 disorders
  3. PheWAS
     conf            build the PHESANT confounder file
     phewas          submit 8 PHESANT jobs (or 'phewas --local')

  convenience
     all             conf + GWAS array + dependent merge/export/LDSC + PheWAS
     status          running jobs and output inventory

MATLAB and R analyses live in UKB_variability_all.m / .R.
EOF
  ;;
esac
