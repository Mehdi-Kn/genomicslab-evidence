#!/usr/bin/env bash
set -euo pipefail
awk -F '\t' '
NR == 1 { if ($2 != "Time" || $3 != "Chick" || $4 != "Diet") exit 1; next }
{
  if (seen[$2,$3]++ || ($3 in diet && diet[$3] != $4)) exit 1
  diet[$3]=$4
  if ($2==0) start[$4]++
  if ($2==21) finish[$4]++
}
END {
  print "diet\tbaseline\tday21\tpercent"
  for(i=1;i<=4;i++) printf "%d\t%d\t%d\t%.1f\n",i,start[i],finish[i],100*finish[i]/start[i]
}'
