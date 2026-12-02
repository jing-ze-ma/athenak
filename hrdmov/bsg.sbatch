#!/bin/bash
#SBATCH -A carnegie_poc -p expansion --exclude=hpc-sm-01-09
#SBATCH -N 1 -n 1 -c 16 --mem=96G -t 08:00:00 -J hrdmov_bsg -o /resnick/groups/carnegie_poc/jingze/hrdmov_1202/%x.%j.out
# orion 02g HRDMOV frames, CPU only
bash /resnick/groups/carnegie_poc/jingze/hrdmov_1202/run_mov.sh bsg 8
