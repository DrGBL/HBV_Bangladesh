module load BCFtools/1.9-foss-2018b

# Set the paths below to the corresponding locations on your system
pathHLA=/path/to/bangladesh/hydra_ukb_imputation/
name_impute_res=imputation_two_fields_MIS_qced_r95

tabix -p vcf ${pathHLA}${name_impute_res}.bgl.phased.vcf.gz

bcftools view --header-only ${pathHLA}${name_impute_res}.bgl.phased.vcf.gz > ${pathHLA}${name_impute_res}.txt

zcat ${pathHLA}${name_impute_res}.bgl.phased.vcf.gz | \
  awk '/HLA_[A-Z0-9]*\*/' | \
  cat ${pathHLA}${name_impute_res}.txt - | \
  bgzip > ${pathHLA}${name_impute_res}_hla_only.vcf.gz


#r2 0.3
bcftools filter -e 'DR2<0.3' ${pathHLA}${name_impute_res}_hla_only.vcf.gz -Oz > ${pathHLA}${name_impute_res}_r2_30_hla.vcf.gz
tabix -p vcf ${pathHLA}${name_impute_res}_r2_30_hla.vcf.gz

plink \
  --vcf ${pathHLA}${name_impute_res}_r2_30_hla.vcf.gz \
  --make-bed \
  --double-id \
  --recode A \
  --out ${pathHLA}${name_impute_res}_r2_30_hla

#r2 0.6
bcftools filter -e 'DR2<0.6' ${pathHLA}${name_impute_res}_hla_only.vcf.gz -Oz > ${pathHLA}${name_impute_res}_r2_60_hla.vcf.gz
tabix -p vcf ${pathHLA}${name_impute_res}_r2_60_hla.vcf.gz

plink \
  --vcf ${pathHLA}${name_impute_res}_r2_60_hla.vcf.gz \
  --make-bed \
  --double-id \
  --recode A \
  --out ${pathHLA}${name_impute_res}_r2_60_hla

#r2 0.9
bcftools filter -e 'DR2<0.9' ${pathHLA}${name_impute_res}_hla_only.vcf.gz -Oz > ${pathHLA}${name_impute_res}_r2_90_hla.vcf.gz
tabix -p vcf ${pathHLA}${name_impute_res}_r2_90_hla.vcf.gz

plink \
  --vcf ${pathHLA}${name_impute_res}_r2_90_hla.vcf.gz \
  --make-bed \
  --double-id \
  --recode A \
  --out ${pathHLA}${name_impute_res}_r2_90_hla
