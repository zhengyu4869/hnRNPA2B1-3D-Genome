#!/bin/bash
#PBS -l nodes=1:ppn=2
#PBS -l mem=24G
#PBS -l walltime= 200:00:00 
#PBS -N hicrep
#PBS -q batch
#PBS -o o1.log
#PBS -e e1.err




source activate hicexplorer-env


cd /home/songxiaoyuan/lzhyu/projects/2025.HNRNP/mcool/

## 200
# hicPlotDistVsCounts --matrices ./A2B1.NC.CON.merge.ds.cispairs.mcool::/resolutions/1000 ./A2B1.NC.IAA.merge.ds.cispairs.mcool::/resolutions/1000 --labels A2B1.NC.CON.merge.ds A2B1.NC.IAA.merge.ds --maxdepth 2000000 --plotFile ./ps.hicexplot.1kb.A2B1.NC.svg --outFileData ./ps.hicexplot.1kb.A2B1.NC.data.bed 

#### plot
#python plot.ps.py --input ps.hicexplot.1kb.A2B1.NC.data.bed --output plot.Ps.NC.A2B1.1kb.svg --min-dist 100 --max-dist 200000000 --ymax 10 --ymin 0.001 --ylabel 'Contact density' --smooth-window 10 --max-dist-trim 2e6


## 200
# hicPlotDistVsCounts --matrices ./A2B1.CON.merge.ds.cispairs.mcool::/resolutions/10000 ./A2B1.KD.merge.ds.cispairs.mcool::/resolutions/10000 --labels A2B1.CON.merge.ds A2B1.KD.merge.ds --maxdepth 2000000 --plotFile ./ps.hicexplot.10kb.A2B1.KD.svg --outFileData ./ps.hicexplot.10kb.A2B1.KD.data.bed 

#### plot
#python plot.ps.py --input ps.hicexplot.10kb.A2B1.KD.data.bed --output plot.Ps.HIC.A2B1.10kb.svg --min-dist 100 --max-dist 200000000 --ymax 10 --ymin 0.001 --ylabel 'Contact density' --smooth-window 10 --max-dist-trim 2e6

## 200
# hicPlotDistVsCounts --matrices ./A2B1.CON.SH.rep1.mcool::/resolutions/5000 ./A2B1.CON.SH.rep2.mcool::/resolutions/5000 ./A2B1.KD1.rep1.mcool::/resolutions/5000 ./A2B1.KD1.rep2.mcool::/resolutions/5000 ./A2B1.KD2.rep1.mcool::/resolutions/5000 ./A2B1.KD2.rep2.mcool::/resolutions/5000 --labels A2B1.CON.rep1 A2B1.CON.rep2 A2B1.KD1.rep1 A2B1.KD1.rep2 A2B1.KD2.rep1 A2B1.KD2.rep2 --maxdepth 2000000 --plotFile ./ps.hicexplot.5kb.A2B1.KD.repeat.svg --outFileData ./ps.hicexplot.5kb.A2B1.KD.repeat.data.bed 

#### plot
# python plot.ps.py --input ps.hicexplot.5kb.A2B1.KD.repeat.data.bed --output plot.Ps.HIC.A2B1.5kb.repeat.svg --min-dist 100 --max-dist 200000000 --ymax 10 --ymin 0.001 --ylabel 'Contact density' --smooth-window 10 --max-dist-trim 2e6

## 200
 hicPlotDistVsCounts --matrices ./A2B1.NC.CON.rep1.mcool::/resolutions/5000 ./A2B1.NC.CON.rep2.mcool::/resolutions/5000 ./A2B1.NC.CON.rep3.mcool::/resolutions/5000 ./A2B1.NC.IAA.rep1.mcool::/resolutions/5000 ./A2B1.NC.IAA.rep2.mcool::/resolutions/5000  ./A2B1.NC.IAA.rep3.mcool::/resolutions/5000 --labels A2B1.NC.CON.rep1 A2B1.NC.CON.rep2 A2B1.NC.CON.rep3 A2B1.NC.IAA.rep1 A2B1.NC.IAA.rep2 A2B1.NC.IAA.rep3 --maxdepth 2000000 --plotFile ./ps.hicexplot.5kb.A2B1.NC.repeat.svg --outFileData ./ps.hicexplot.5kb.A2B1.NC.repeat.data.bed 

#### plot
python plot.ps.py --input ps.hicexplot.5kb.A2B1.NC.repeat.data.bed --output plot.Ps.NC.A2B1.5kb.repeat.svg --min-dist 100 --max-dist 200000000 --ymax 10 --ymin 0.001 --ylabel 'Contact density' --smooth-window 10 --max-dist-trim 2e6