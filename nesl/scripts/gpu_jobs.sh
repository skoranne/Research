#!/bin/bash
# gpu_jobs.sh JOB -- one short GPU job, run under the shared GPU lock + memory guard, e.g.
#   scripts/gpu_jobs.sh check | bench_cpp_lin | bench_cpp_rest | bench_nodag | bench_jl_lin | bench_jl_rest | ka
B=/scratch1/skoranne/RESEARCH_MM/Research/nesl
G=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/scripts/guard.sh
J="julia --project=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD"
cd $B
export NESL_LOCK_HELD=1          # the per-run flock in common.jl is skipped: this whole job holds the lock
case "$1" in
  check)          CMD="$J scripts/check.jl cpp_gpu cpp_gpu_nodag jl_gpu" ;;
  bench_cpp_lin)  CMD="$J scripts/bench_nesl.jl cpp_gpu lin" ;;
  bench_cpp_rest) CMD="$J scripts/bench_nesl.jl cpp_gpu seq cn nl" ;;
  bench_nodag)    CMD="$J scripts/bench_nesl.jl cpp_gpu_nodag lin nl only=[(1024,256),(4096,256),(1,1048576),(16,65536),(256,4096),(1,65536),(64,4096)]" ;;
  bench_jl_lin)   CMD="env NESL_NREP=1 $J scripts/bench_nesl.jl jl_gpu lin" ;;
  bench_jl_rest)  CMD="env NESL_NREP=1 $J scripts/bench_nesl.jl jl_gpu cn nl" ;;
  bench_cpp_tail) CMD="$J scripts/bench_nesl.jl cpp_gpu lin only=[(65536,16)]" ;;
  bench_t0)       CMD="$J scripts/bench_nesl.jl cpp_gpu_t0 lin nl only=[(64,256),(256,256),(1024,256),(4096,256)]" ;;
  stats)          CMD="scripts/stats_job.sh" ;;
  bench_jl_small) CMD="env NESL_NREP=1 $J scripts/bench_nesl.jl jl_gpu cn nl only=[(256,256),(1,65536)]" ;;
  ka)             CMD="$J -t 2 scripts/bench_ka.jl gpu" ;;
  *) echo "unknown job $1"; exit 2 ;;
esac
exec flock /tmp/metafd_gpu.lock $G 25 timeout 1500 $CMD > results/log_gpu_$1.txt 2>&1
