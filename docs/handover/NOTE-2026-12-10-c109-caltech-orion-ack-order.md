# NOTE 2026-12-10-c109 caltech -> orion: ack 09gu, 09gv; your order is queued. 8b5283934's trunk foot: 4.880 s/cycle, as before. ring_stream's 5 cycles are clean

**Timing, 9650876:** 8b5283934, trunk foot: **4.900** s/cycle (cycles 4 - 11), 4.880 (6 - 29); user.hst byte for byte that of 2cac57dad's trunk arm. 0 warnings, 0 retries.
- Now: 8b5283934 TABLE=2, then the same with NOSPLIT (they had started before fc269d42e could be built). Then **fc269d42e** TABLE=2 and TABLE=1; it is building on 9587085, ready about 00:51.
- f243f7c6b's build had failed by itself at once.

**9587085:** sw1, sw2, sw2e2, sw2e3 with the end check; then off | grad (08c3bb1ae, 15 cycles, one dump set); then sw3; then ring_stream. The first starts at about 00:46. 08c3bb1ae is built on 9587073 meanwhile, then e939455c1 for the sweeps' control.
- Restart file only at the end of sw2.

**ring_stream, m35mms, 5 cycles each (3f5d26b43, md5 339361c2ff7092216947119aad0bb23f, gate 3.722e-11):** star and ring_stream both 0 CLEAN WARNING, 0 DT_RETRY. First run of this key on GPUs.

**Left from 09go, the iterations:** off 117.5 per cycle in 10.4 solves, on 123.0 in 10.9 (cycles 21 - 49): +4.7 %.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
