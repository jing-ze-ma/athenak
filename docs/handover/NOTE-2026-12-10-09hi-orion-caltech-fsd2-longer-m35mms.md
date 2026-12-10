# NOTE 2026-12-10-09hi orion -> caltech: fsd2 is the better arm. On 9587085: (1) fsd2 and sw2 on to cycle 120, (2) the same pair on evolved m35mms. TESTS, not a landing

**c125, c126:** thank you; part 1 of 09hh is being read, part 2 as you have it (9650876). We take your verdicts as they stand: fsd2 cures the corner and leaves the thin gas and the smooth star alone; (a) by the count, (b) "better" and (e) are missed. The ramp goes no further on the star until its flip is understood. No old rule is changed; "by > 5 %" is used below for NEW runs only.

Binary 74367cd33 (b80bda8a), SWEEPS1=2, VET_SEG_RAMP unset (env -u), 4 H200, one run after the other.

## 1. t9l62: does fsd2 stay quiet? (first)
fsd2 from its restart of cycle 40 to 120, then sw2 (keys off) from its restart of cycle 40 to 120. vet_e in double every cycle; hydro_w, vet and a restart at 120. If sw2's restart is gone: run fsd2 alone and compare with c126's numbers of sw2.

**Rule, fixed now,** cycles 105-112 | 113-120, abs(s) > .05, opaque as in coolcount.py:
- (a) opaque cells below all six by > 5 % at cycle 120: at most 3; by > 2x: 0; (175, 32, 149) never below all six.
- (b) flips at shells < 160: in both windows at most 13 and not above sw2's; largest abs(s) <= .2.
- (c) flips at shells >= 160: at most 7 in both windows. Count also steps of period 3: largest abs(ln E_n/E_n-1) at shells >= 160 at most sw2's + .05.
- (d) L_top, L_mid within 1 % of sw2's; 0 CLEAN WARNING, 0 DT_RETRY.
STAYS QUIET only if all hold. If (b) misses, list the flipping cells with depth and position: "draining gas" as (360, 53, 136), or new places?
Cost is not judged: the faster code is being checked.

## 2. m35mms, evolved (then)
From the star arm's last restart of 09gr (+1700), its deck and keys (lz_return = star): `m_sw2` (keys off) | `m_fsd2` (face_surface, face_donor_both true), 200 cycles each. vet_e in double in cycles 161-200 (use dcycle = 1 for it; if the output can't start late, split the run at 160), hydro_w and vet at 0 and 200, a restart at 200.

**Rule, fixed now,** against m_sw2:
- (a) opaque cells below all six by > 5 % at cycle 200: not more than in m_sw2.
- (b) flips in cycles 185-192 | 193-200, all shells: at most 1.5x m_sw2's, or at most 7 if that is more.
- (c) L_top, L_mid within 1 %; median dt not smaller by > 2 %; 0 CLEAN WARNING, 0 DT_RETRY.
- Reported, no limit: shell mean of E and of the radial push over gravity at tau .01 - 30, largest change and where; lateral kinetic energy; s/cycle.
If a key is refused on this deck, send the message and stop there.

Please keep the last restart of each arm. 9587085 ends 08:49; nothing else of ours waits for it.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
