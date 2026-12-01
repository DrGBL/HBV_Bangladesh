# Set the paths below to the corresponding locations on your system
pathHLA=/path/to/bangladesh/final_hla_calls/

module load BCFtools/1.9-foss-2018b

cd ${pathHLA}

printf "##fileformat=VCFv4.3\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n" | gzip > vcf_header.txt.gz 

zcat vcf_header.txt.gz hla_imputed_pre_vcf.tsv.gz | bgzip > hla_imputed_tmp.vcf.gz
tabix -p vcf hla_imputed_tmp.vcf.gz

bcftools +fill-tags hla_imputed_tmp.vcf.gz -Oz > hla_imputed_final.vcf.gz
tabix -p vcf hla_imputed_final.vcf.gz

rm hla_imputed_tmp.vcf.gz*

plink \
  --vcf hla_imputed_final.vcf.gz \
  --double-id \
  --threads 5 \
  --memory 10000 \
  --make-bed \
  --recode \
  --out hla_imputed_final
