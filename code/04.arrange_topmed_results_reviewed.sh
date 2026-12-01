# Set the paths below to the corresponding locations on your system
pathTop_original=/path/to/bangladesh/topmed_original/
pathTop=/path/to/bangladesh/topmed_results/
path38=/path/to/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa

cd ${pathTop_original}

#first unzip topmed results
module load p7zip/16.02-GCC-6.4.0-2.28
for chr in {1..22}
do
  7z x chr_${chr}.zip
done
module unload p7zip/16.02-GCC-6.4.0-2.28


#now remove all variants with R2<0.6, normalize and left align, and rename variants
module load BCFtools/1.9-foss-2018b
for chr in {1..22}
do
  bcftools filter -e 'R2<0.6' chr${chr}.dose.vcf.gz -Ou | \
    bcftools norm -m -any --check-ref w -f ${path38} -Ou | \
    bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Oz > ${pathTop}topmed_munged_chr${chr}.vcf.gz
  tabix -p vcf ${pathTop}topmed_munged_chr${chr}.vcf.gz
done

#convert vcf to plink file
for chr in {1..22}
do
  plink \
    --vcf ${pathTop}topmed_munged_chr${chr}.vcf.gz \
    --make-bed \
    --double-id \
    --out ${pathTop}topmed_munged_chr${chr}
done
