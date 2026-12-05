#!/bin/bash
#SBATCH -A carnegie_poc -p gpu --exclude=hpc-sm-01-09
#SBATCH -N 1 --ntasks-per-node=4 --gres=gpu:nvidia_h200:4 --cpus-per-task=8 --mem=480G
#SBATCH -t 02:00:00 -J bsg_benchx -o /resnick/groups/carnegie_poc/jingze/benchx_1205/%x.%j.out
# orion NOTE 12-05a BENCHX on next32 3fa10f44a: arm P then arm A, 4 H200, nlim 110, fresh from IC, outputs off except hst
J=/resnick/groups/carnegie_poc/jingze; B=$J/benchx_1205
grep -q "GATE PASS r32" $B/r32_bld.*.out || { echo no gate; exit 1; }
echo "inputs md5:"; for f in linhao_profile_full.txt ic_ma2026_f0.txt rosseland_mesakap_gs98_x0.70_z0.008.txt planck_ext2_gs98_x0.70_z0.008.txt; do md5sum $J/fresh_prod_1120/bsg/$f; done; md5sum $J/wt_bsgnote1101/docs/handover/benchx-1205/deckL_benchx.athinput $B/deckL_benchx.athinput
. $B/keys.txt
bash $B/arm_bx.sh P $OFF $KC $KGPU time/nlim=110
bash $B/arm_bx.sh A $OFF $KAC time/nlim=110
echo "END $(date)"
