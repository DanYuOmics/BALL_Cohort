#!/bin/bash

echo -e "DDNPrefix\tSampleID\tChainType" > chain_type_summary.tsv

while read line; do
  ddn=$(echo "$line" | cut -f1)
  sample=$(echo "$line" | cut -f2)
  clones_file="./$ddn/${sample}_mixcr/clones.tsv"

  if [ -f "$clones_file" ]; then
    chain=$(awk -F'\t' 'NR>1 {print $6}' "$clones_file" | \
      grep -oE '^[A-Z]+' | \
      grep -m1 -E 'TR|IGH|IGK|IGL')

    case "$chain" in
      TR*) chain_type="TCR" ;;
      IGH*) chain_type="BCR-IGH" ;;
      IGK*) chain_type="BCR-IGK" ;;
      IGL*) chain_type="BCR-IGL" ;;
      *) chain_type="UNKNOWN" ;;
    esac
  else
    chain_type="MISSING"
  fi

  echo -e "$ddn\t$sample\t$chain_type" >> chain_type_summary.tsv
done < low_alignment_ddn_sample.tsv

