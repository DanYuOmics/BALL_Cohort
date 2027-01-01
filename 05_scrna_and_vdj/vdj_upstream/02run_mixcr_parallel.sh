#!/bin/bash
# Max-speed MiXCR alignment and assembly across all cleaned FASTQ pairs

THREADS=16
MAX_JOBS=24
LOGFILE="mixcr_parallel.log"

echo "Starting MiXCR parallel run at $(date)" > $LOGFILE

# STEP 1: Build job list from cleaned FASTQ pairs
rm -f mixcr_job_list.txt
for folder in DDN*; do
  find "$folder" -name "*_clean_1.fq.gz" | sed 's/_clean_1.fq.gz//' >> mixcr_job_list.txt
done

# STEP 2: Run MiXCR in parallel
cat mixcr_job_list.txt | parallel -j $MAX_JOBS '
  r1="{}_clean_1.fq.gz"
  r2="{}_clean_2.fq.gz"
  out="{}_mixcr"
  mkdir -p "$out"

  echo "Running MiXCR on: {}" >> '"$LOGFILE"'

  mixcr align -p rna-seq -s hsa --report "$out/alignment_report.log" \
              "$r1" "$r2" "$out/alignments.vdjca" --threads '"$THREADS"' >> '"$LOGFILE"' 2>&1

  mixcr assemble --report "$out/assembly_report.log" \
                 "$out/alignments.vdjca" "$out/clones.clns" >> '"$LOGFILE"' 2>&1

  mixcr exportClones --chains IGH,IGK,IGL,TRA,TRB,TRD,TRG \
                     "$out/clones.clns" "$out/clones.tsv" >> '"$LOGFILE"' 2>&1
'

echo "MiXCR parallel run completed at $(date)" >> $LOGFILE

