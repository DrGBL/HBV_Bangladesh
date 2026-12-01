#this may take some time to run in its entirety

#based on this https://www.biostars.org/p/335605/
#requires plink 1.9 and bcftools >1.3


# this first part obtains and munges the 1000G reference panel.

module load BCFtools/1.9-foss-2018b


# paths

# path to folder where computations will be done and results saved
path1000G=/path/to/1000G_GRCh37/

# path to GRCh37 reference
path37=/path/to/reference/hg19.fa.gz

cd $path1000G

# download the GRCh37 1000G data, if not done already

prefix="ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr"

suffix=".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

for chr in {1..22}; do
  wget "${prefix}""${chr}""${suffix}" "${prefix}""${chr}""${suffix}".tbi
done

#now will need to download ancestry information from the 1000G
wget ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20130606_sample_info/20130606_g1k.ped

#convert 1000G vcf to bcf, changing so it has "chr" in the chromosome prefix, normalizing and left-aligning variants
#first need the renaming file  
for chr in {1..22}
do
  echo "${chr} chr${chr}" >> chr_name_conv.txt
done

for chr in {1..22}; do
    bcftools annotate --rename-chrs chr_name_conv.txt ALL.chr"${chr}"${suffix} -Ou | \
      bcftools norm -m-any --check-ref w -f ${path37} -Ou | \
      bcftools annotate -x ID -I +'%CHROM:%POS:%REF:%ALT' -Ou | \
        bcftools norm -Ob --rm-dup both \
          > ALL.chr"${chr}".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.bcf

    bcftools index ALL.chr"${chr}".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.bcf

    plink \
      --bcf ALL.chr"${chr}".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.bcf \
      --keep-allele-order \
      --vcf-idspace-to _ \
      --allow-extra-chr 0 \
      --split-x b38 no-fail \
      --make-bed \
      --out ALL.chr"${chr}".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes

    rm ${path1000G}*.bcf
    rm ${path1000G}*.bcf.csi
done

rm ${path1000G}*vcf.gz*
