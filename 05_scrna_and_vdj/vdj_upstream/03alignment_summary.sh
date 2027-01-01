#!/bin/bash
echo -e "SampleID\tTotalReads\tAlignedReads\tAlignmentRate" > alignment_summary.tsv

for file in $(find . -name "alignment_report.log"); do
  sample=$(echo $file | sed 's|.*/\(E[0-9A-Z_+-]*\)_mixcr/.*|\1|')
  total=$(grep -m1 "Total sequencing reads" "$file" | awk -F': ' '{print $2}')
  aligned=$(grep -m1 "Successfully aligned reads" "$file" | awk -F': ' '{print $2}' | awk '{print $1}')
  rate=$(grep -m1 "Successfully aligned reads" "$file" | awk -F'[()]' '{print $2}')
  echo -e "$sample\t$total\t$aligned\t$rate" >> alignment_summary.tsv
done

