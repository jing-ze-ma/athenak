#!/bin/bash
#SBATCH -A carnegie_poc -p gpu --exclude=hpc-sm-01-09
#SBATCH -N 1 --ntasks-per-node=1 -c 32 --gres=gpu:nvidia_h200:1 --mem=120G
#SBATCH -t 01:15:00 -J r32_bld -o /resnick/groups/carnegie_poc/jingze/benchx_1205/%x.%j.out
# orion NOTE 12-05a BENCHX: build vet-clean-release (next32) @ 3fa10f44a star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) + tiny_bsg_rel6 gate (pass 1 expected 3.722e-11)
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; export GDECK=$J/b1_1124/gate_rel6.athinput
echo "node $(hostname -s) start $(date)"; mkdir -p $J/orion_runs_1121/h200chk
WT=r32 $J/n23_1201/bx.sh r32 3fa10f44a $SLURM_JOB_ID $(hostname -s) 32
echo "END $(date)"
