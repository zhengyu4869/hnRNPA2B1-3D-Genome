
cd /home/sherry/2025.hnRNP/mcool/compartment.100kb/call.compartment/


for file in A2B1.CON.merge.ds.cispairs_eigs A2B1.CON.SH.rep1_eigs A2B1.CON.SH.rep2_eigs A2B1.KD1.rep1_eigs A2B1.KD1.rep2_eigs A2B1.KD2.rep1_eigs A2B1.KD2.rep2_eigs A2B1.KD.merge.ds.cispairs_eigs A2B1.NC.CON.merge.ds.cispairs_eigs A2B1.NC.CON.rep1_eigs A2B1.NC.CON.rep2_eigs A2B1.NC.CON.rep3_eigs A2B1.NC.IAA.merge.ds.cispairs_eigs A2B1.NC.IAA.rep1_eigs A2B1.NC.IAA.rep2_eigs A2B1.NC.IAA.rep3_eigs
do
   awk -v OFS="\t" 'NR>1 && $9 !="" {print $1, $2,$3,$9}' $file.cis.vecs.tsv | sort -k1,1 -k2,2n  > $file.bedgraph
   awk '{print "chr"$1"\t"$2"\t"$3"\t"$4}' $file.bedgraph > $file.last.bedGraph
   
done










#note：A2B1.KD2.rep1_eigs.cis.vecs.tsv 样品只用7列，其他样品各有11列，第9/5列为E1

awk -v OFS="\t" 'NR>1 && $5 !="" {print $1, $2,$3,$5}' A2B1.KD2.rep1_eigs.cis.vecs.tsv | sort -k1,1 -k2,2n  > A2B1.KD2.rep1_eigs.bedgraph
awk '{print "chr"$1"\t"$2"\t"$3"\t"$4}' A2B1.KD2.rep1_eigs.bedgraph > A2B1.KD2.rep1_eigs.last.bedGraph




cd /home/songxiaoyuan/lzhyu/split_tmp/

source activate deeptools

hg38_size=/home/songxiaoyuan/lzhyu/reference/ucsc.fasta/hg38.ucsc.size

for file in A2B1.CON.merge.ds.cispairs_eigs A2B1.CON.SH.rep1_eigs A2B1.CON.SH.rep2_eigs A2B1.KD1.rep1_eigs A2B1.KD1.rep2_eigs A2B1.KD2.rep1_eigs A2B1.KD2.rep2_eigs A2B1.KD.merge.ds.cispairs_eigs A2B1.NC.CON.merge.ds.cispairs_eigs A2B1.NC.CON.rep1_eigs A2B1.NC.CON.rep2_eigs A2B1.NC.CON.rep3_eigs A2B1.NC.IAA.merge.ds.cispairs_eigs A2B1.NC.IAA.rep1_eigs A2B1.NC.IAA.rep2_eigs A2B1.NC.IAA.rep3_eigs
do
bedGraphToBigWig $file.last.bedGraph /home/songxiaoyuan/lzhyu/reference/ucsc.fasta/hg38.ucsc.size  $file.bw

done