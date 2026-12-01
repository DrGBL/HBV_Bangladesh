# Set the paths below to the corresponding locations on your system
pathOut=/path/to/bangladesh/locuszoom/
pathTopmed=/path/to/bangladesh/topmed_results/
pathData=/path/to/bangladesh/gwas_summ_stats_for_sharing/
pathLocuszoomBin=/path/to/locuszoom/bin/
pathModules=/path/to/modules/

#build new reference
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refFlat.txt.gz
mv refFlat.txt.gz ${pathOut}
gzip -d ${pathOut}refFlat.txt.gz
printf "geneName\tname\tchrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonCount\texonStarts\texonEnds\n" > ${pathOut}refFlat_header.txt
cat ${pathOut}refFlat_header.txt ${pathOut}refFlat.txt > ${pathOut}refFlat_new.txt
awk 'FNR==NR {a[$1]; next} $1 in a' ${pathOut}protein_coding_genes.tsv ${pathOut}refFlat_new.txt | cat ${pathOut}refFlat_header.txt - > ${pathOut}refFlat_protein_coding.txt

wget http://csg.sph.umich.edu/locuszoom/download/recomb-hg38.tar.gz
mv recomb-hg38.tar.gz ${pathOut}
tar -xzvf ${pathOut}recomb-hg38.tar.gz ${pathOut}
sed 's|^chr||g' ${pathOut}recomb-hg38/genetic_map_GRCh38_merged.tab | \
  sed 's|^om|chr|g' | \
  sed 's|recomb_rate|recomb|g' | \
  sed 's|pos_cm|cm_pos|g' > ${pathOut}recomb-hg38/genetic_map_GRCh38_merged.mod.tab
rm ${pathOut}recomb-hg38/genetic_map_GRCh38_merged.tab
mv ${pathOut}recomb-hg38/genetic_map_GRCh38_merged.mod.tab ${pathOut}recomb-hg38/genetic_map_GRCh38_merged.tab

module purge
module load Python/2.7.18-GCCcore-11.2.0-bare
${pathLocuszoomBin}dbmeister.py --db ${pathOut}bangladesh.db --snp_pos ${pathOut}my_snp_pos_file.txt 
${pathLocuszoomBin}dbmeister.py --db ${pathOut}bangladesh.db --trans ${pathOut}refsnp_trans.txt
${pathLocuszoomBin}dbmeister.py --db ${pathOut}bangladesh.db --refflat ${pathOut}refFlat_protein_coding.txt
${pathLocuszoomBin}dbmeister.py --db ${pathOut}bangladesh.db --recomb_rate ${pathOut}recomb-hg38/genetic_map_GRCh38_merged.tab

module purge
#now lovcus zooms
printf "6\t26510120\t35480577\tArbitrary" > ${pathOut}range_mhc.txt

module load BCFtools/1.9-foss-2018b
plink \
  --bfile ${pathTopmed}topmed_munged_chr6 \
  --maf 0.005 \
  --extract range ${pathOut}range_mhc.txt \
  --recode vcf-iid bgz \
  --threads 10 \
  --memory 15000 \
  --out ${pathOut}mhc_region_tmp
zcat ${pathOut}mhc_region_tmp.vcf.gz | sed 's|^6|chr6|g' | bgzip > ${pathOut}mhc_region.vcf.gz
tabix ${pathOut}mhc_region.vcf.gz
rm ${pathOut}mhc_region_tmp*

module purge
module use -a ${pathModules}
module load R/3.6.0-foss-2018b
module load Python/2.7.15-foss-2018b
module load BCFtools/1.9-foss-2018b
locuszoom \
  --metal ${pathData}metal_locus_zoom_summ_stats_Anti_HBs.txt.gz \
  --ld-vcf ${pathOut}mhc_region.vcf.gz \
  --prefix ${pathOut}hbsag \
  --build bangladesh \
  --chr 6 \
  --start 32250000 \
  --end 33400000 \
  --snpset NULL \
  --db ${pathOut}bangladesh.db \
  signifLine=8.20412 \
  signifLineColor="red" \
  title="A) anti-HBs" \
  showRecomb=FALSE \
  legend='right'

locuszoom \
  --metal ${pathData}metal_locus_zoom_summ_stats_Dtxd.txt.gz \
  --ld-vcf ${pathOut}mhc_region.vcf.gz \
  --prefix ${pathOut}DT \
  --build bangladesh \
  --chr 6 \
  --start 32250000 \
  --end 33400000 \
  --snpset NULL \
  --db ${pathOut}bangladesh.db \
  signifLine=8.20412 \
  signifLineColor="red" \
  title="B) anti-DT" \
  showRecomb=FALSE \
  legend='right'

locuszoom \
  --metal ${pathData}metal_locus_zoom_summ_stats_Ptx.txt.gz \
  --ld-vcf ${pathOut}mhc_region.vcf.gz \
  --prefix ${pathOut}PT \
  --build bangladesh \
  --chr 6 \
  --start 32250000 \
  --end 33400000 \
  --snpset NULL \
  --db ${pathOut}bangladesh.db \
  signifLine=8.20412 \
  signifLineColor="red" \
  title="C) anti-PT"  \
  showRecomb=FALSE \
  legend='right'

locuszoom \
  --metal ${pathData}metal_locus_zoom_summ_stats_Prn.txt.gz \
  --ld-vcf ${pathOut}mhc_region.vcf.gz \
  --prefix ${pathOut}PRN \
  --build bangladesh \
  --chr 6 \
  --start 32250000 \
  --end 33400000 \
  --snpset NULL \
  --db ${pathOut}bangladesh.db \
  signifLine=8.20412 \
  signifLineColor="red" \
  title="D) anti-PRN"  \
  showRecomb=FALSE \
  legend='right'
