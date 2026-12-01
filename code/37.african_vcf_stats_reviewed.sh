
module load BCFtools/1.9-foss-2018b

# Set the paths below to the corresponding locations on your system
pathOut=/path/to/bangladesh/african_drb/

printf "##fileformat=VCFv4.3\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n" | gzip > ${pathOut}vcf_header.txt.gz 

zcat ${pathOut}vcf_header.txt.gz ${pathOut}hla_alleles_pre_vcf.tsv.gz | bgzip > ${pathOut}hla_alleles_tmp.vcf.gz
tabix -p vcf ${pathOut}hla_alleles_tmp.vcf.gz

bcftools +fill-tags ${pathOut}hla_alleles_tmp.vcf.gz -Oz > ${pathOut}hla_alleles.vcf.gz
tabix -p vcf ${pathOut}hla_alleles.vcf.gz
rm ${pathOut}hla_alleles_tmp.vcf.gz* ${pathOut}vcf_header.txt.gz 

plink \
  --vcf ${pathOut}hla_alleles.vcf.gz \
  --double-id \
  --threads 15 \
  --memory 15000 \
  --make-bed \
  --out ${pathOut}hla_alleles

plink \
  --r2 gz \
  --ld-window 120000 \
  --ld-window-kb 8000000 \
  --ld-window-r2 0.0000001 \
  --bfile ${pathOut}hla_alleles \
  --out ${pathOut}ld_hla_alleles \
  --threads 15 \
  --memory 15000

plink \
  --freq gz \
  --bfile ${pathOut}hla_alleles \
  --out ${pathOut}freq_hla_alleles \
  --threads 15 \
  --memory 15000
