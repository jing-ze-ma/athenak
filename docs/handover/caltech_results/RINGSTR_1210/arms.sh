#!/bin/bash
# orion 09gr: m35mms star | ring_stream, 1700 cycles each, on 9587085. File HOLD in this folder: wait between the arms
. /resnick/scratch/jingze/ringstr_1210/com.sh; H=9587085 N=hpc-sm-02-04
until grep -q 'BLD DONE' $C/bld_db.out; do sleep 2; done; grep -q 'GATE PASS' $C/bld_db.out || { st "gate not PASS: STOP"; exit 1; }
for a in star ring_stream; do go s5_$a $H $N $a $R0 $((c0+5)) 0; rm -f $W/runs/s5_$a/rst/*.rst $W/runs/s5_$a/bin/*.bin; grep -q "s5_$a done rc=0 CW 0 RETRY 0" $W/status || { st "SMOKE $a FAIL: STOP"; exit 1; }; done; st "SMOKE PASS"
for a in star ring_stream; do while [ -e $W/HOLD ]; do sleep 5; done; go $a $H $N $a $R0 $((c0+1700)) 0 output5/dcycle=200; st "ARM $a COMPLETE"; done
