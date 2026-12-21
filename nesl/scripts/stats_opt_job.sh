#!/bin/bash
# stats_opt_job.sh -- vx-cpp --emit-stats for the constant-depth kernels (cfd.nesl k: bench_lin_r,
# bench_nl_r), lines 1024 x 256, R = 1 and 9 steps; per-step counts = (R9 - R1) / 8.  Compare with
# results/log_gpu_stats.txt (stats_job.sh, original kernels).  Run under the GPU lock.
B=/scratch1/skoranne/RESEARCH_MM/Research/nesl; V=$HOME/nesl-mtp/build/aarch64/vx-cpp; cd $B
D=$B/data/stats_opt; mkdir -p $D
for d in bench_lin_r bench_nl_r; do sed "s#$B/data/${d}_#$D/${d}_#" vc/$d/prog_00001.vc > $D/$d.vc; done
echo '( 0.02 0.045454545454545456 1.0909090909090908 0.0 0.005 )' > $D/bench_lin_r_f.txt
cp data/cpp_gpu/bench_nl_f.txt $D/bench_nl_r_f.txt
for R in 1 9; do echo "( 1024 256 $R 3 0 )" > $D/bench_lin_r_i.txt
  echo "== lin_r R=$R"; $V --backend=gpu --emit-stats $D/bench_lin_r.vc 2>&1 | tail -2; done
for R in 1 9; do echo "( 1024 256 $R 0 )" > $D/bench_nl_r_i.txt
  echo "== nl_r R=$R"; $V --backend=gpu --emit-stats $D/bench_nl_r.vc 2>&1 | tail -2; done
