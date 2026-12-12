#!/bin/bash
# stats_job.sh -- vx-cpp --emit-stats for one step-loop of each kernel family (kernel launches,
# fused kernels, host<->device traffic), lines 1024 x 256.  Runs under the GPU lock via gpu_jobs-like wrapper.
B=/scratch1/skoranne/RESEARCH_MM/Research/nesl; V=$HOME/nesl-mtp/build/aarch64/vx-cpp; cd $B
echo '( 0.02 0.045454545454545456 1.0909090909090908 0.0 0.005 )' > data/stats/bench_lin_f.txt
for mode in 0 1 2; do for R in 1 9; do
  echo "( 1024 256 $R $mode 0 )" > data/stats/bench_lin_i.txt
  echo "== lin mode=$mode R=$R"; $V --backend=gpu --emit-stats vc/bench_lin/prog_stats.vc 2>&1 | tail -2
done; done
cp data/cpp_gpu/bench_nl_f.txt data/stats/bench_nl_f.txt
for R in 1 9; do echo "( 1024 256 $R 0 )" > data/stats/bench_nl_i.txt
  echo "== nl R=$R"; $V --backend=gpu --emit-stats vc/bench_nl/prog_stats.vc 2>&1 | tail -2; done
