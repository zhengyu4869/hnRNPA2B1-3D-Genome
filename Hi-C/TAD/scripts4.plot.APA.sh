
cd /home/sherry/2025.hnRNP/mcool/TAD.25kb/





#cooltools expected-cis --nproc 8 --ignore-diags 0 --output cis.expected.CON.25kb.tsv ../A2B1.CON.merge.ds.cispairs.mcool::/resolutions/25000

###


#coolpup.py ../A2B1.CON.merge.ds.cispairs.mcool::/resolutions/25000 CON_Strong_Boundaries_125000.bed --pad 500000 --local --n_proc 12 --expected cis.expected.CON.25kb.tsv --ignore_diags 0 --output CON.25kb.boundaries.clpy
#plotpup.py --input_pups CON.25kb.boundaries.clpy --rownames S12 --scale linear  --vmin 0.5 --vmax 1.5 -o CON.25kb.boundaries.svg --height 6 


#coolpup.py ../A2B1.CON.merge.ds.cispairs.mcool::/resolutions/25000 CON_TADs.bed --rescale --local --rescale_size 99 --n_proc 12 --expected cis.expected.CON.25kb.tsv --ignore_diags 0 --output CON.25kb.TAD.clpy
#plotpup.py --input_pups CON.25kb.TAD.clpy --rownames S12 --scale linear --vmin 0.5 --vmax 2 -o CON.25kb.TAD.svg --height 6

for id in CON KD NC.CON NC.IAA
do
   cooltools expected-cis --nproc 8 --ignore-diags 0 --output cis.expected.$id.25kb.tsv ../A2B1.$id.merge.ds.cispairs.mcool::/resolutions/25000
   
   coolpup.py ../A2B1.$id.merge.ds.cispairs.mcool::/resolutions/25000 $id.Strong_Boundaries_125000.bed --pad 500000 --local --n_proc 12 --expected cis.expected.$id.25kb.tsv --ignore_diags 0 --output $id.25kb.boundaries.clpy
   
   plotpup.py --input_pups $id.25kb.boundaries.clpy --rownames S12 --scale linear  --vmin 0.5 --vmax 1.5 -o $id.25kb.boundaries.svg --height 6 


  coolpup.py ../A2B1.$id.merge.ds.cispairs.mcool::/resolutions/25000 $id.TADs.bed --rescale --local --rescale_size 99 --n_proc 12 --expected cis.expected.$id.25kb.tsv --ignore_diags 0 --output $id.25kb.TAD.clpy

  plotpup.py --input_pups $id.25kb.TAD.clpy --rownames S12 --scale linear --vmin 0.5 --vmax 2 -o $id.25kb.TAD.svg --height 6
done