set -euo pipefail
mkdir -p results/structure_modeling/colabfold_junctions
colabfold_batch \
  --num-recycle 3 \
  --model-type alphafold2_ptm \
  workflow/structure_modeling/fusion_junction_peptides.fasta \
  results/structure_modeling/colabfold_junctions
python workflow/structure_modeling/summarize_colabfold_outputs.py \
  --input results/structure_modeling/colabfold_junctions \
  --manifest results/tables/fusion_junction_modeling_input_manifest.tsv \
  --output results/tables/fusion_junction_structural_compatibility.tsv
