#!/bin/bash
#PBS -l nodes=1:ppn=12
#PBS -l mem=24G
#PBS -l walltime= 200:00:00 
#PBS -N hicpro
#PBS -q batch
#PBS -o hic.log
#PBS -e hic.err

##########################################################
# 2021.12.13
# NicE-C HeLaS3
# By Zhengyu
##########################################################

cd /home/songxiaoyuan/lzhyu/projects/2025.HNRNP/allvalidpairs/

source activate hicpro
###
for name in A2B1.CON.merge A2B1.KD.merge A2B1.NC.CON.merge A2B1.NC.IAA.merge
do 
   hic2cool convert --nproc 12 ${name}.ds.cispairs.hic ./${name}.ds.cispairs.mcool -r 0
done
  

