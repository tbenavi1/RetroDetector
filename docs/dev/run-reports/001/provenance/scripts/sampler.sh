#!/bin/bash
# Samples memory of the enclosing Slurm job cgroup and disk use of the run directories.
# usage: sampler.sh OUT_PREFIX INTERVAL_SECONDS REPO TMPDIR
out=$1; interval=$2; repo=$3; tmp=$4
cg=/sys/fs/cgroup$(awk -F: '$1==0{print $3}' /proc/self/cgroup); job=${cg%%/step_*}
printf 'epoch\tiso\tcg_current_bytes\tcg_peak_bytes\tcg_anon_bytes\tcg_file_bytes\tresults_kb\ttmp_kb\trootsam_kb\n' > "$out.mem_disk.tsv"
printf 'epoch\tcomm\trss_kb\tnproc\n' > "$out.procs.tsv"
while true; do
  ts=$(date +%s); iso=$(date -Is)
  cur=$(cat "$job/memory.current" 2>/dev/null); peak=$(cat "$job/memory.peak" 2>/dev/null)
  anon=$(awk '$1=="anon"{print $2}' "$job/memory.stat" 2>/dev/null); file=$(awk '$1=="file"{print $2}' "$job/memory.stat" 2>/dev/null)
  r=$(du -sk "$repo/results" 2>/dev/null | cut -f1); t=$(du -sk "$tmp" 2>/dev/null | cut -f1)
  g=$(du -ck "$repo"/gene_*.sam 2>/dev/null | tail -1 | cut -f1)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ts" "$iso" "$cur" "$peak" "$anon" "$file" "${r:-0}" "${t:-0}" "${g:-0}" >> "$out.mem_disk.tsv"
  pids=$(find "$job" -name cgroup.procs -exec cat {} + 2>/dev/null | sort -u | paste -sd, -)
  [ -n "$pids" ] && ps -o rss=,comm= -p "$pids" 2>/dev/null | awk -v ts="$ts" '{r[$2]+=$1; n[$2]++} END{for(c in r) printf "%s\t%s\t%d\t%d\n", ts, c, r[c], n[c]}' >> "$out.procs.tsv"
  sleep "$interval"
done
