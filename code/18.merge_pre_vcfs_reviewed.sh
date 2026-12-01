# Set the paths below to the corresponding locations on your system
pathHLA=/path/to/bangladesh/final_hla_calls/

# To recap, we take 0.3 for all genes, except for DRB3-4-5 for which we take 0.6

cd ${pathHLA}

# first do the final_imputation_table
zcat final_imputation_table_r2_60.tsv.gz | cut -f15-20 > final_imputation_table_tmp_drb.tsv
zcat final_imputation_table_r2_30.tsv.gz | cut -f1-14,21- > final_imputation_table_tmp_rest.tsv

paste final_imputation_table_tmp_rest.tsv final_imputation_table_tmp_drb.tsv | \
  sed 's|:|XXXXX|g' | \
  tr [:blank:] \\t | \
  sed 's|XXXXX|:|g' | \
  gzip > final_imputation_table.tsv.gz

rm final_imputation_table_tmp_rest.tsv final_imputation_table_tmp_drb.tsv

#now do the vcf
zcat hla_imputed_r2_60_pre_vcf.tsv.gz | awk '/DRB3\*/ || /DRB4\*/ || /DRB5\*/' > hla_imputed_pre_vcf_tmp_drb.tsv
zcat hla_imputed_r2_30_pre_vcf.tsv.gz | awk '!/DRB3\*/ && !/DRB4\*/ && !/DRB5\*/' > hla_imputed_pre_vcf_tmp_rest.tsv

cat hla_imputed_pre_vcf_tmp_drb.tsv hla_imputed_pre_vcf_tmp_rest.tsv | \
  sort -k2 -n | \
  gzip > hla_imputed_pre_vcf.tsv.gz

rm hla_imputed_pre_vcf_tmp_drb.tsv hla_imputed_pre_vcf_tmp_rest.tsv
