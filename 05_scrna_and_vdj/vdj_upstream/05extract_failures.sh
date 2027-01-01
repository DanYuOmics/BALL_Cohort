#!/bin/bash

echo -e "DDNPrefix\tSampleID\tNoHits\tNoCDR3\tLowScore" > alignment_failures_summary.tsv

while read line; do
  ddn=$(echo "$line" | cut -f1)
  sample=$(echo "$line" | cut -f2)
  log_path="./$ddn/${sample}_mixcr/alignment_report.log"

  if [ -f "$log_path" ]; then
    no_hits=$(grep "Alignment failed: no hits" "$log_path" | awk -F': ' '{print $2}' | awk '{print $1}')
    no_cdr3=$(grep "Alignment failed: no CDR3 parts" "$log_path" | awk -F': ' '{print $2}' | awk '{print $1}')
    low_score=$(grep "Alignment failed: low total score" "$log_path" | awk -F': ' '{print $2}' | awk '{print $1}')
    echo -e "$ddn\t$sample\t$no_hits\t$no_cdr3\t$low_score" >> alignment_failures_summary.tsv
  else
    echo -e "$ddn\t$sample\tMISSING\tMISSING\tMISSING" >> alignment_failures_summary.tsv
  fi
done < low_alignment_ddn_sample.tsv

