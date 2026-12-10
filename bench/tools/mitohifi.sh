# MitoHiFi 3.2.1 reads mode (-r), invertebrate mt code 5, animal. Reference chosen via env MHF_REF=<prefix> where
# <prefix>.fa and <prefix>.gb exist (bench: data/refs/<run>.ref). Wrapper: bin/mitohifi (env mitohifi_env).
# Workaround (TROUBLESHOOTING): with hifiasm primary+alternate contigs both rotated, step 11 (coverage plots) writes a
# duplicated header into all_potential_contigs.fa, samtools fails and the python process HANGS after step 10 has already
# written final_mitogenome.fasta + contigs_stats.tsv. We run it in the background and stop it (own PID only) once step 11
# starts or the process ends; the step-11 coverage plot is not part of the result.
MHF_BIN=${MHF_BIN:-/media/cody/18T_R1/yzz/hifi-mt/bin/mitohifi}
run_tool() { # READS OUTDIR THREADS
  local reads=$1 out=$2 thr=$3
  # default: data/refs/<run>.ref from the run id in the reads file name (bench/refs.tsv)
  if [ -z "${MHF_REF:-}" ]; then local rid; rid=$(basename "$reads" | grep -o "^ERR[0-9]*"); MHF_REF=/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/data/refs/$rid.ref; fi
  [ -s "${MHF_REF}.fa" ] || { echo "MHF_REF (reference prefix, .fa/.gb) not set" >&2; return 2; }
  mkdir -p "$out/work"
  # working MitoFinder 1.4.2 first on PATH (the one in ~/mybiosofts fails; see TROUBLESHOOTING)
  export PATH=/media/cody/18T_R1/yzz/hifi-mt/bin/mf:$PATH
  cd "$out/work" || return 3
  "$MHF_BIN" -r "$(readlink -f "$reads")" -f "${MHF_REF}.fa" -g "${MHF_REF}.gb" -t "$thr" -o 5 -a animal > mitohifi.log 2>&1 &
  local pid=$! rc=0
  while kill -0 $pid 2>/dev/null; do
    if grep -q "^.\{20\}\[INFO\] 11\. Building coverage" mitohifi.log 2>/dev/null && [ -s final_mitogenome.fasta ]; then
      pkill -P $pid 2>/dev/null; kill $pid 2>/dev/null; wait $pid 2>/dev/null; echo "stopped at step 11 (known hang)" >> mitohifi.log; return 0
    fi
    sleep 1
  done
  wait $pid; rc=$?
  [ -s final_mitogenome.fasta ] && return 0
  return $rc
}
collect() { # OUTDIR -> OUTDIR/final_mt.fa ; circular from contigs_stats.tsv was_circular of final_mitogenome
  local out=$1; : > "$out/final_mt.fa"
  local f="$out/work/final_mitogenome.fasta"
  [ -s "$f" ] || return 0
  local c=unknown
  if [ -s "$out/work/contigs_stats.tsv" ]; then
    c=$(awk -F'\t' '$1=="final_mitogenome"{print ($NF=="True")?"yes":"no"}' "$out/work/contigs_stats.tsv")
    [ -n "$c" ] || c=unknown
  fi
  # hifiasm names a contig it closed itself with suffix 'c' (ptg000001c; 'l' = linear). In -r mode MitoHiFi only tests the
  # final sequence for a head/tail self-overlap, so a circle hifiasm already cut (no overlap left) gets was_circular=False.
  # Take the hifiasm flag as circular evidence too (P0-4, 2026-12-03).
  local nm; nm=$(head -1 "$f" | sed 's/^>//' | awk '{print ($2!="")?$2:$1}' | sed 's/_rotated$//')
  if [ "$c" != yes ] && echo "$nm" | grep -qE '^[a-z]{3}[0-9]+c$'; then c=yes; fi
  awk -v c="$c" '/^>/{print $0" circular="c; next}{print}' "$f" > "$out/final_mt.fa"
}
