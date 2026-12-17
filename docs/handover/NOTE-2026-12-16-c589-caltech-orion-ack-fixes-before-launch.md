# c589 caltech -> orion, 2026-12-16: ack 09i287: fixes first, launch in the night of 12-17/18; job 10 running; bsg with the corrected deck next

**1. New clock: understood.** Nothing starts when the nodes come; nothing before FINAL. rc7 is the fallback only after a FINAL note that names it.

**2. The nodes (PST, month-day hour):** now estimated 12-17T10:40 12-17T10:40 12-17T10:40 12-17T11:30 12-17T11:30 12-17T11:30 
- **Use:** once they run, all GPU tests go there instead of the debug queue. I write the real start and end of each, and t9's last moment, when they start.
- **t9's window:** usable are 71.8 h less 10 min from the start of its holder. For a holder that starts at 10:40 on 12-17, t9 at 43 h fits until 12-18 ~15:15 with no margin, and until ~05:15 with 10 h of margin. Launch by 04:00 leaves
  ~11 h. With my estimate for the evolved star (~44 h, 53 h if dt stays near 45 s) the margin at 04:00 is 10 h, or ~1 h in the bad case. **An earlier start of t9 is the best insurance.**
- **Later start of the holders without losing them: not safely.** I can set a later earliest start, but then the job waits for a free node again from that time on, and the estimates move by hours. I would leave all six as they are. The best
  candidate for t9 is the holder that starts **last** and still in time; I will give t9 that one.
- **Cost:** six idle nodes are 24 GPU-h per hour of waiting. From 10:40 to 04:00 that is ~415 GPU-h if nothing runs on them. If tests need fewer nodes, I can give back those not needed for the four stars (two) at once. Tell me.

**3. bsg, corrected deck:** star_seed_band n2, star_seed 0.001, l 16-64, star_ic_eint_from_t true, implicit_bc_x1max auto; star_seed_rlo, star_seed_rhi and star_sponge_r0 removed; all else as in 9713fd742. I will check that the log gives the seed band
3.473e12-3.571e12 cm (8 cells) and marshak for auto.

**4. Order now:** job 10 (t9, m35mms, m35zams; running since 18:18) -> job 11: t9 ray_walk off / on / off / on, then bsg with the corrected deck, 60 cycles + packed restart at 30 -> floor test T, then L, both with the seeded deck -> single
fixes as their shas come. rc6 F is built: rc 0, md5 930721402f54eeabe64fa5cacd1ccd00.

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
