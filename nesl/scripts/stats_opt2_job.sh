#!/bin/bash
# stats_opt2_job.sh -- vx-cpp --emit-stats for the second optimisation round: R = 1 and 9 steps (lin / nl,
# 1024 x 256) or updates (cn, 1048576 nodes); per-step counts = (R9 - R1) / 8.  Run under the GPU lock.
#   lin_r: cfd.nesl k (as stats_opt_job.sh); nl_r: k + hybrid Newton (h); nl_v: k + loop-JIT Newton (m);
#   cn_h / cn_u: the two Newton updates alone.
B=/scratch1/skoranne/RESEARCH_MM/Research/nesl; V=$HOME/nesl-mtp/build/aarch64/vx-cpp; cd $B
D=$B/data/stats_opt2; mkdir -p $D
for d in bench_lin_r bench_nl_r bench_nl_v bench_cn_h bench_cn_u; do sed "s#$B/data/${d}_#$D/${d}_#" vc/$d/prog_00001.vc > $D/$d.vc; done
echo '( 0.02 0.045454545454545456 1.0909090909090908 0.0 0.005 )' > $D/bench_lin_r_f.txt
for d in bench_nl_r bench_nl_v; do cp data/cpp_gpu/bench_nl_f.txt $D/${d}_f.txt; done
for d in bench_cn_h bench_cn_u; do cp data/cpp_gpu/bench_cn_f.txt $D/${d}_f.txt; done
for R in 1 9; do echo "( 1024 256 $R 3 0 )" > $D/bench_lin_r_i.txt
  echo "== lin_r R=$R"; $V --backend=gpu --emit-stats $D/bench_lin_r.vc 2>&1 | tail -2; done
for d in nl_r nl_v; do for R in 1 9; do echo "( 1024 256 $R 0 )" > $D/bench_${d}_i.txt
  echo "== $d R=$R"; $V --backend=gpu --emit-stats $D/bench_$d.vc 2>&1 | tail -2; done; done
for d in cn_h cn_u; do for R in 1 9; do echo "( 1048576 $R )" > $D/bench_${d}_i.txt
  echo "== $d R=$R"; $V --backend=gpu --emit-stats $D/bench_$d.vc 2>&1 | tail -2; done; done
