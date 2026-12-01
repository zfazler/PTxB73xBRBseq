#!/usr/bin/env bash
#BSUB -J spike[1-4]
#BSUB -cwd /rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping
#BSUB -n 2
#BSUB -R "span[hosts=1] rusage[mem=8GB]"
#BSUB -W 6:00
#BSUB -o logs/spike.%J.%I.out
#BSUB -e logs/spike.%J.%I.err
# Count SIRV/ERCC spike-in reads per barcode, straight from the pooled reads (no demux, no
# alignment). Each R2 read is checked at three 25-mer positions against all 25-mers of the 99
# spike sequences (both strands). Output per pool: barcode, feature, reads, where feature is
# "total" (all reads with that barcode) or a spike gene (ERCC-xxxxx / SIRVn).
# Then: Rscript spike_summary.R
set -euo pipefail; source /rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping/config.sh
IN=/rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq/trimmed
DATA=/rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq/data
SPIKE_FA=$DATA/external/SIRV_ERCC_multi-fasta_20250402.fasta   # EDIT if you put it elsewhere
pool=pool_${LSB_JOBINDEX:-1}
mkdir -p "$OUT/spike"

paste <(zcat "$IN/${pool}_R1.fastq.gz" | paste - - - -) \
      <(zcat "$IN/${pool}_R2.fastq.gz" | paste - - - -) |
awk -F'\t' -v K=25 -f <(cat <<'AWK'
function rc(s,   i, o) { o = ""; for (i = length(s); i > 0; i--) o = o comp[substr(s, i, 1)]; return o }
function addseq(   i, km) {
  if (seq == "") return
  for (i = 1; i <= length(seq) - K + 1; i++) {
    km = substr(seq, i, K); if (km ~ /N/) continue
    kmer[km] = name; kmer[rc(km)] = name }
  seq = "" }
BEGIN { comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"; comp["N"] = "N" }
FNR == 1 { f++ }
{ sub(/\r$/, "") }
f == 1 && /^>/ { addseq(); name = substr($1, 2); sub(/[ \t].*/, "", name); next }    # spike FASTA
f == 1 { seq = seq toupper($0); next }
f == 2 { if (FNR == 1) addseq(); if ($1 != "Name") known[$2] = 1; next }            # barcodes.txt
{ b = substr($2, 1, 14); if (!(b in known)) b = "unmatched"                          # reads
  tot[b]++
  s = $6; L = length(s); if (L < K) next
  o[1] = 1; o[2] = int((L - K) / 2) + 1; o[3] = L - K + 1; h = ""
  for (i = 1; i <= 3 && h == ""; i++) { km = substr(s, o[i], K); if (km in kmer) h = kmer[km] }
  if (h != "") hit[b SUBSEP h]++ }
END { for (b in tot) print b "\ttotal\t" tot[b]
      for (k in hit) { split(k, p, SUBSEP); print p[1] "\t" p[2] "\t" hit[k] } }
AWK
) "$SPIKE_FA" "$DATA/barcodes.txt" - > "$OUT/spike/$pool.tsv"

awk -F'\t' '$2=="total"{t+=$3} $2!="total"{s+=$3} END{printf "done: %d reads, %d spike-in (%.3f%%)\n", t, s, 100*s/t}' "$OUT/spike/$pool.tsv"
