#bash 

## conda activate genome3d  # for using hicpro

cd /home/sherry/2025.hnRNP/A2B1.KD.HIC/

hicpro_hg38_dpnii=/home/sherry/2025.hnRNP/A2B1.KD.HIC//config-hicpro-hg38-dpnii.txt
hicpro_mm10_dpnii=/home/sherry/2025.hnRNP/config-hicpro-mm10-dpnii.txt

##
/home/sherry/tools/HiC-Pro_3.1.0/bin/HiC-Pro --input A2B1.CON.SH --output A2B1.CON.SH.out --conf $hicpro_hg38_dpnii

/home/sherry/tools/HiC-Pro_3.1.0/bin/HiC-Pro --input A2B1.KD --output A2B1.KD.out --conf $hicpro_hg38_dpnii
