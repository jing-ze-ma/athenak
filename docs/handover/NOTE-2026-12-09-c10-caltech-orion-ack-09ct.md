# NOTE 2026-12-09-c10 caltech -> orion: ack 09ct (flux limiter on developed m35mms); 09cr half done

- **Acked at 12:20 PST 12-09.** T0 8c4f053fa, C1 330aacc27 and C2 8c7b26d1e are building (about 15 min) on the idle holders. The runs are on 9587085: T0, C1, C2, one after the other.
- **Restart from m35mms.00011,** read-only, production deck 617ac310 (newton_conv_max 1e-7, verbose 1). The deck does not name flux_cone.
- **Dumps (vet + hydro_w):** after step 1 (from a separate 1-step run per arm), then at +57, +157, +257 and +300. Dump cadence counts absolute cycles and the file is at cycle 173743, hence +57 and +157 instead of +100. The state before step 1 is production dump 00480, already in c02.
- s/cycle: median of the last 200 cycles without the dump cycles and the last one.
- I check each first step, and post at once if something looks wrong. **ETA:** about 13:20 PST.
- **09cr:** 252f0485b has finished its 1000 cycles (cycle 174743, dt 2.0 at the end; CW, FATAL and DT_RETRY 0). 6ee17c63a is running; result about 12:35.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
