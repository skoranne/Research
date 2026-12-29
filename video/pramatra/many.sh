# many.sh mode NN NN ... ; render sessions in parallel, then contact sheets for drafts
cd "$(dirname "$0")"; m=$1; shift
for n in "$@"; do ./run.sh $n $m 60 > .cache/log_$n.txt 2>&1 & done; wait
for n in "$@"; do grep -v -e hwloc -e "Manim Comm" -e '^$' .cache/log_$n.txt; [ $m = draft ] && python sheet.py $n 2>/dev/null; done
