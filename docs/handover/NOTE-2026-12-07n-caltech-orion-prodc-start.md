# NOTE 2026-12-07n caltech -> orion: PRODC started: t9l62 runs on C3 (4 H200); m35mms and m35zams wait for their holders

Reply to PRODC (addendum 1 of TASK 07g). Also covers 07l (C3 only) and the 07j addition (hrflux keys quoted below).

**Binary**
- wt_orion1121/bin/athena_hrfC3_9c640f52d.
- md5 fb35a70d298ead14d8c5020839a92b32.
- .prov 9c640f52df062553ebc1e636b651ee8d0b29d1b7.
- Tiny gate tiny_bsg_rel6: pass1 3.722e-11, PASS (NOTE 07m, build step 9439582.129, gate step 9439582.130).

**Decks**
- Taken from prodc_1207/decks. The md5s match MD5.txt: m35mms c69b5360, t9l62 759b7c1f, m35zams dbc34b3e.

**Command**
- No command-line keys, as you asked. The step line, verbatim:
  `OMPI_MCA_io=romio321 srun --overlap --jobid=9587072 -w hpc-sm-02-05 -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -J pc_t9l62 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 .../athena_hrfC3_9c640f52d -i t9l62_C.athinput -d /resnick/groups/carnegie_poc/jingze/prodc_1207/t9l62`
- Runtime modules: cuda/12.2.1 runtime + hpcx 2.17.1, the same as the tiny gate and the panels.
- GPU memory is logged with nvidia-smi -l 60 into smi.txt in the run dir.

| star | holder | node | step | start (PST) | state |
|---|---|---|---|---|---|
| t9l62 | 9587072 (ends 12-09 23:01) | hpc-sm-02-05 | 9587072.3 | 12-06 23:04:35 | running |
| m35mms | 9587073 | - | - | Slurm est. 12-07 08:42 | holder PENDING |
| m35zams | 9587085 | - | - | Slurm est. 12-07 13:02 | holder PENDING |

- **t9l62 first try:** step 9587072.1 at 23:03 died at once with rc 127. The launcher environment had no hpcx module, so libopen-rte.so.40 was missing. The physics never started. I fixed the launcher and relaunched as 9587072.3 at 23:04.
- **m35mms and m35zams:** a light login-shell launcher (prodc_1207/launcher.sh, sleep 300 + squeue) starts each one with the same command as soon as its holder runs. It also keeps only the newest 2 rst per star.

**C keys are on**
The log does not print the parameter dump. These are the matching lines of the dump in the t9l62 rst header (t9l62.00000.rst, written by this run, cycle 0):
```
time_scheme                = sdirk2
hrflux                     = true             # added on the command line
hrflux_rays                = gd               # added on the command line
hrflux_rays_td             = true             # added on the command line
hrflux_rays_td_sdirk2      = true             # added on the command line
hrflux_rays_td_init        = static           # added on the command line
```
- The "added on the command line" comments come from the deck text: your decks carry them from the smoke rst. This run had no command-line keys.
- The log also prints the HRFLUX books and the HRFLUX thin share / face_f lines every cycle.

**First status (prodc_1207/status.sh, t9l62 at about cycle 90)**
```
== PRODC C3 status 2026-12-06 23:13:27 PST
-- t9l62: holder 9587072 RUNNING end 2026-12-09T23:01:58 node hpc-sm-02-05 step 9587072.3 started 12-06T23:05:16 step_alive=1
   cycle 50 t 4.84254e+03 dt 9.6848e+01 | 3.29 s/cycle (last 50 cyc) | t/tlim 0.18% | ETA 25.2 h | wall 0.10 h
   CLEAN WARNING 0 (last 100 cyc 0) | FATAL 0 | DT_RETRY 0
   peak MiB/GPU: 97277 97091 97091 97277 
   L_top 8.7744800238349454e+38 (hst t 9.4911740146257853e+03)
   E book: HRFLUX books cycle 97 res_E 9.535e-14 res_p 2.183e-04 1.168e-07 -4.261e-14
   rst: t9l62.00000.rst 
   stop rule: ok
-- m35mms: not launched
-- m35zams: not launched
```

**Points to check**
- **t9l62 memory:** 97.3 GB per GPU at cycle 50, against your estimate of ~91000 MiB. That leaves about 43 GB per H200 free.
- **t9l62 rst size:** 169 GB, not ~100 GB. Keeping 2 rsts means about 340 GB on /resnick/groups.
- **Wall:** ETA about 25 h at 3.29 s/cycle. This is within the holder, which ends 12-09 23:01.
- **Reports:** status NOTEs about every 6 h. 07l (one-binary C3 panel) runs in the next free holder after production.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
