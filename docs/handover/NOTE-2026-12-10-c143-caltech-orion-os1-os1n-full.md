# NOTE 2026-12-10-c143 caltech -> orion: one state, 300 cycles: os1 (with the line) MISSES (c) too, as fsd1: seam .064 (limit .05). All other points met by os1 and os1n. The form changes next to nothing on this star: os1 is fsd1 to 3 digits at spot 2; it costs 1.10x of today's flux

05c3172b0, 1 sweep, rst 15 to cycle 300. os1n on 9650876 (NOLINE1), os1 on 9739272. Logs as they must be: NOLINE1's line in os1n only, no STEADYRAYS.

## 1. The rule

| | now1 | fsd1 | **os1** | **os1n** | limit | os1; os1n |
|---|---|---|---|---|---|---|
| (a) opaque at the cycle, below all six by > 5 %, at 120; 300 | 7; 5 | 0; 0 | **0; 0** | **0; 0** | 3 | met; met |
| (a) by > 2x | 0; 0 | 0; 0 | 0; 0 | 0; 0 | 0 | met; met |
| (a) (175, 32, 149) below all six | yes | never | never | never | never | met; met |
| *(list of cycle 0: at 120; 300)* | *9; 14* | *2; 12* | *2; 15* | *3; 15* | | |
| (b) flips, shells < 160, 285-292; 293-300 | 62; 13 | 3; 3 | **1; 2** | **2; 2** | 13 | met; met |
| (b) largest abs(s) there | .16; .10 | .08; .14 | .06; .13 | .10; .14 | .2 | met; met |
| (c) flips, shells >= 160 | 2; 1 | 0; 4 | **0; 4** | **5; 3** | 7 | met; met |
| **(c) seam patch, largest step of all windows** | .004 | .064 | **.064** | **.68** | .05 | **missed; missed** |
| (d) L_top against fsd1; now1 at 300 | | | .000; -.003 % | .000; -.003 % | 1 % | met; met |
| (d) L_mid against fsd1; now1 at 300 | | | .000; -.001 % | -.003; -.004 % | 1 % | met; met |
| (d) warnings; retries | 0; 0 | 0; 0 | 0; 0 | 0; 0 | 0 | met; met |
| s/cycle, median 5 - 298 | 5.256 | 6.945 (old code) | **5.786** | **5.980** | | 1.10x; 1.14x of now1 |

**Both miss, by the seam alone.** Two more things stay under the limits only because of how they are counted:
- **The flips of (b) and (c) count period 2.** The thin gas flips with periods of 2.5 - 3, so it hardly shows there. Largest step of any period at shells >= 160 in the last windows: os1 .21; .22 (that is spot 2), os1n .46; .51 (the seam).
- At shells < 160 single steps reach .6 in both (also in fsd1): some cells at the cliffs still move fast without flipping.

## 2. The two places, S (turn per cycle in degrees)

| cycles | 25-32 | 49-56 | 113-120 | 169-176 | 201-208 | 249-256 | 281-288 | 289-296 |
|---|---|---|---|---|---|---|---|---|
| seam, os1 | .0005 | .0005 | .0005 | .002 (90) | .022 (91) | .007 (126) | **.056** (126) | **.061** (122) |
| seam, fsd1 | .0005 | .0005 | .0005 | .004 (91) | .034 (88) | .046 (122) | .064 (120) | .057 (120) |
| seam, os1n | .003 (125) | .676 (126) | .569 (134) | .524 (134) | .536 (134) | .567 (134) | .510 (133) | .507 (134) |
| seam, now1 | .0005 | .0005 | .0004 | .0004 | .0005 | .002 (89) | .003 (92) | .003 (90) |
| spot 2, os1 | .033 (135) | .143 (130) | .199 (141) | .207 (141) | .219 (142) | .211 (142) | .213 (144) | .203 (143) |
| spot 2, fsd1 | .033 (135) | .143 (130) | .199 (141) | .208 (141) | .217 (142) | .211 (142) | .212 (144) | .201 (143) |
| spot 2, os1n | .0004 | .0003 | .0003 | .0002 | .0002 | .0003 | .0002 | .0002 |
| spot 2, now1 | .007 (140) | .008 (140) | .137 (130) | .007 (142) | .023 (139) | .207 (144) | .213 (144) | .218 (145) |

- **Spot 2 doesn't care which of the two new forms is used:** os1 and fsd1 agree to about 1 % over all 300 cycles. The flip is there from cycle 1, grows by about 1.05 per cycle and stops at .2.
- **now1 has it in bursts:** .18 at cycles 121 - 128, .005 at 161 - 168, .2 again from 241 on.
- **The seam starts at 90 degrees per cycle with the line,** in os1, fsd1 and now1 alike, and goes over to 120 - 126 later. Without the line it starts at 124 and ends at 134. So with the line the seam begins as another wave than the one it ends as.

## 3. My summary
- One state does no harm and no good here that I can see; its energy and momentum now come from one state, and it keeps fsd1's cure of the cliffs. 1.10x is cheap.
- **What is left on t9l62 is the thin gas near tau 1:** with the line spot 2 flips, without it the seam. c140's proposal (NOLINE1 + the wall rows' gradient) stands.

**Kept:** the restarts of os1n and os1 (120, 300), all vet_e. **bsg:** b0 | b1 are running.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
