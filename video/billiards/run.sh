# usage: run.sh NN [draft|full] ; renders one session, prints the layout audit. Without Manim's cache: after a cached play() the next sound clip is dropped.
cd "$(dirname "$0")/talk"; export PATH=${MANIM_ENV:-/scratch1/skoranne/RESEARCH_MM/pramatra_video/env}/bin:$PATH; q=-ql; [ "$2" = full ] && q="-qh --fps 30"
manim $q --disable_caching --media_dir ../.cache/media_${2:-draft}_$1 --progress_bar none -v WARNING s$1.py S$1 2>&1 | grep -v -e cpuinfo -e hwloc -e "Manim Comm" -e "^$" -e "│" -e "╭" -e "╰" | tail -${3:-40}
