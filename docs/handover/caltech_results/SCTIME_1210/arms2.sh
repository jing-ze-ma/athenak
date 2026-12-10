#!/bin/bash
W=/resnick/scratch/jingze/scf_1209; C=/resnick/scratch/jingze/cand4_1209; cd $W
./run.sh 9650876 hpc-sm-02-11 $C/bin/athena_fv_cy_2cac57dad $C/bld_cy.out c_trunk:1: c_t1:1:SCF_TABLE=1 c_t2:1:SCF_TABLE=2 t_a:30: t_1:30:SCF_TABLE=1 t_2:30:SCF_TABLE=2 t_b:30: t_ns:30:SCF_NOSPLIT=1 chk:2:SCF_TABLE=2,SCF_CHECK=1
