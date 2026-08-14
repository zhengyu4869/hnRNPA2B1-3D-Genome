##
hg38_fasta=/home/sherry/reference/ucsc.fasta/hg38.ucsc.genome.fa

##
cd /home/sherry/2025.hnRNP/mcool/


bash 2026.run.saddle.analysis.sh --genome $hg38_fasta --bin-size 250000 --outdir compartment.250kb  A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool A2B1.NC.CON.merge.ds.cispairs.mcool A2B1.NC.IAA.merge.ds.cispairs.mcool

bash 2026.run.saddle.analysis.sh --genome $hg38_fasta --bin-size 100000 --outdir compartment.100kb.new  A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool A2B1.NC.CON.merge.ds.cispairs.mcool A2B1.NC.IAA.merge.ds.cispairs.mcool

bash 2026.run.saddle.analysis.sh --genome $hg38_fasta --bin-size 50000 --outdir compartment.50kb  A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool A2B1.NC.CON.merge.ds.cispairs.mcool A2B1.NC.IAA.merge.ds.cispairs.mcool

bash 2026.run.saddle.analysis.sh --genome $hg38_fasta --bin-size 25000 --outdir compartment.25kb  A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool A2B1.NC.CON.merge.ds.cispairs.mcool A2B1.NC.IAA.merge.ds.cispairs.mcool

#bash 2026.run.saddle.analysis.sh --genome $hg38_fasta --bin-size 10000 --outdir compartment.10kb  A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool A2B1.NC.CON.merge.ds.cispairs.mcool A2B1.NC.IAA.merge.ds.cispairs.mcool

#bash 2026.run.saddle.analysis.sh --genome $hg38_fasta --bin-size 5000 --outdir compartment.5kb  A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool A2B1.NC.CON.merge.ds.cispairs.mcool A2B1.NC.IAA.merge.ds.cispairs.mcool
