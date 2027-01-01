#!/bin/bash

echo -e "DDNPrefix\tSampleID" > low_alignment_ddn_sample.tsv

for file in $(find . -name "alignment_report.log"); do
  rate=$(grep -m1 "Successfully aligned reads" "$file" | awk -F'[()]' '{print $2}' | tr -d '%')
  if (( $(echo "$rate < 30" | bc -l) )); then
    ddn=$(echo "$file" | sed -n 's|.*\(DDN[0-9]*\)/.*|\1|p')
    sample=$(echo "$file" | sed -n 's|.*/\(E[0-9A-Z_+-]*\)_mixcr/.*|\1|p')
    echo -e "$ddn\t$sample" >> low_alignment_ddn_sample.tsv
  fi
done

