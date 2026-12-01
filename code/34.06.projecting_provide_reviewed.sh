#!/bin/bash

set -eu
################################################################################
# Please fill in the below variables
################################################################################
# Metadata
STUDY_NAME="PROVIDE"
ANALYST_LAST_NAME="Butler-Laporte"
DATE="$(date +'%Y%m%d')"
OUTNAME=/path/to/bangladesh/projections_figure_data/"${STUDY_NAME}.${ANALYST_LAST_NAME}.${DATE}"
################################################################################
# Location of downloaded input files
PCA_LOADINGS="/path/to/1000G_GRCh37/1000G_harmonized/grch37_bangladesh_loading.tsv"
PCA_AF="/path/to/1000G_GRCh37/1000G_harmonized/grch37_bangladesh_freq.tsv"
################################################################################
# Location of imputed genotype files
# [Recommended]
# PLINK 2 binary format: a prefix (with directories) of .pgen/.pvar/.psam files
PFILE=""
# [Acceptable]
# PLINK 1 binary format: a prefix of .bed/.bim/.fam files
BFILE="/path/to/bangladesh/projections_figure_data/provide/provide"
################################################################################
# Location of plink2 executable
PLINK2="/path/to/plink2"
################################################################################

function error_exit() {
  echo "${1:-"Unknown Error"}" 1>&2
  exit 1
}

# Input checks
if [[ -z "${STUDY_NAME}" ]]; then
  error_exit "Please specify \$STUDY_NAME."
fi

if [[ -z "${ANALYST_LAST_NAME}" ]]; then
  error_exit "Please specify \$ANALYST_LAST_NAME."
fi

if [[ -z "${PCA_LOADINGS}" ]]; then
  error_exit "Please specify \$PCA_LOADINGS."
fi

if [[ -z "${PCA_AF}" ]]; then
  error_exit "Please specify \$PCA_AF."
fi

if [[ -n "${PFILE}" ]]; then
  input_command="--pfile ${PFILE}"
elif [[ -n "${BFILE}" ]]; then
  input_command="--bfile ${BFILE}"
else
  error_exit "Either \$PFILE or \$BFILE should be specified"
fi

# Run plink2 --score
${PLINK2} \
  ${input_command} \
  --score ${PCA_LOADINGS} \
  variance-standardize \
  cols=-scoreavgs,+scoresums \
  list-variants \
  header-read \
  --score-col-nums 3-12 \
  --read-freq ${PCA_AF} \
  --out ${OUTNAME}
