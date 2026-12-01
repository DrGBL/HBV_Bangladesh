# Set the paths below to the corresponding locations on your system
pathAA=/path/to/bangladesh/final_hla_calls/aa_calls/

module load BCFtools/1.9-foss-2018b

cd ${pathAA}

#vcf header to insert
printf "##fileformat=VCFv4.3\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n" | gzip > vcf_header.txt.gz

declare -a genes_hla=("A" "B" "C" "DMA" "DMB" "DOB" "DPA1" "DPB1" "DQA1" "DQB1" "DRA" "DRB1" "DRB3" "DRB5" "E" "G")

for g in "${genes_hla[@]}"; do
  zcat vcf_header.txt.gz ${g}_amino_acids.tsv.gz | bgzip > ${g}_amino_acids.vcf.gz
  tabix --csi -p vcf ${g}_amino_acids.vcf.gz
done

ls | grep _amino_acids.vcf.gz | grep -v csi > list_aa_vcf.txt

bcftools concat --file-list list_aa_vcf.txt -Ou | \
  bcftools sort -Ou | \
  bcftools +fill-tags -Oz > full_hla_aa.vcf.gz
tabix -p vcf full_hla_aa.vcf.gz

plink --vcf full_hla_aa.vcf.gz --double-id --make-bed --out full_hla_aa
