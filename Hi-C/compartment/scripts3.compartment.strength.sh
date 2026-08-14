cd /home/sherry/2025.hnRNP/mcool/compartment.250kb/


for file in A2B1.CON.merge.ds.cispairs_saddle.saddledump.npz A2B1.KD.merge.ds.cispairs_saddle.saddledump.npz A2B1.NC.CON.merge.ds.cispairs_saddle.saddledump.npz A2B1.NC.IAA.merge.ds.cispairs_saddle.saddledump.npz 
do
   python ../compute_compartment_strength.py $file --out 01.result.tsv
done



#note
##bash bash scripts3.compartment.strength.sh 2>&1 > 01.log.bed

python compute_compartment_strength_batch.py *npz --out 00.compartment.strength.tsv


python  plot_compartment_strength_by_resolution.py
                   \
    -i 00.compartment.strength.tsv \
    -o compartment_plots