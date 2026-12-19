#!/bin/bash
# Progress of the pool-completion batch, with the decision the plan gives for each framework.
# Usage (on Grace):  cd /scratch/user/$USER/pool_completion && bash progress.sh
#
# Rule of docs/POOL_COMPLETION_PLAN.md: a relaxation gets at most two walltime periods.
# A framework whose relaxation has used two periods is NOT resubmitted; it is reported to
# the analysis (stopped by hand only if the largest force is at most 0.25 eV/A and the gap is
# stable, otherwise no label). Static calculations are not limited by the rule.
# Nothing is submitted by this script: it prints the command to run.
cd "$(dirname "$0")"
U=${USER:-$(whoami)}
queue=$(squeue -u "$U" -h -o "%j|%T|%L" 2>/dev/null)
acct=$(sacct -u "$U" -S 2026-12-16 -X -n -P -o JobID,JobName%60,ElapsedRaw,NCPUS,State 2>/dev/null)

fmax_last() {   # largest force (eV/A) of the last ionic step in an OUTCAR
  awk '/TOTAL-FORCE/ {getline; blk=1; m=0; next}
       blk && /^ -+/ {blk=0; last=m; next}
       blk {f=sqrt($4*$4+$5*$5+$6*$6); if (f>m) m=f}
       END {if (last!="") printf "%.3f", last}' "$1" 2>/dev/null
}

printf "%-28s %-9s %-4s %-5s %-7s %-22s %s\n" NAME STAGE JOBS STEPS FMAX QUEUE DECISION
resub=()
for d in */; do
  n=${d%/}; [ -d "$n/relax" ] || continue
  jobs=$(ls "$n"/slurm_*.out 2>/dev/null | wc -l)
  relax_jobs=$(grep -l "relax round" "$n"/slurm_*.out 2>/dev/null | wc -l)
  steps=$(grep -c "F=" "$n/relax/OSZICAR" 2>/dev/null); steps=${steps:-0}
  fm=$(fmax_last "$n/relax/OUTCAR")
  q=$(echo "$queue" | awk -F'|' -v j="${n:0:60}" '$1==j {print $2" (left "$3")"}' | head -1)
  if   [ -f "$n/EXCLUDED" ]; then st=excluded
  elif [ -f "$n/static/STATIC_DONE" ] && { [ ! -d "$n/static_bs" ] || [ -f "$n/static_bs/STATIC_DONE" ]; }; then st=done
  elif [ -f "$n/static/STATIC_DONE" ]; then st=static_bs
  elif [ -f "$n/relax/RELAX_DONE" ]; then st=static
  elif [ -f "$n/relax/OUTCAR" ]; then st=relaxing
  else st=pending; fi
  if   [ "$st" = done ] || [ "$st" = excluded ]; then dec="-"
  elif [ -n "$q" ]; then dec="wait"
  elif [ "$st" = relaxing ] && [ "$relax_jobs" -ge 2 ]; then dec="STOP: two relaxation periods used (report it)"
  else dec="RESUBMIT"; resub+=("$n"); fi
  printf "%-28s %-9s %-4s %-5s %-7s %-22s %s\n" "${n#cds__}" "$st" "$jobs" "$steps" "${fm:--}" "${q:--}" "$dec"
done

echo
names=$(for d in */; do [ -d "$d/relax" ] && echo "${d%/}"; done)
echo "$acct" | awk -F'|' -v names="$names" 'BEGIN {n=split(names, a, "\n"); for (i=1;i<=n;i++) ok[substr(a[i],1,60)]=1}
  ok[$2] {s+=$3*$4/3600; j++; st[$5]++}
  END {printf "Jobs of this batch: %d (", j; for (k in st) printf " %s %d", k, st[k]; printf " )\n";
       printf "Core-hours used so far: %.0f (budget of the plan: 12,000)\n", s}'
echo
if [ ${#resub[@]} -gt 0 ]; then
  echo "To resubmit (second period; the jobs resume where they stopped):"
  echo "  ACCOUNT=\${ACCOUNT:-<account>} bash submit_all.sh ${resub[*]}"
else
  echo "Nothing to resubmit."
fi
