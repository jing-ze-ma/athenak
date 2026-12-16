# 09i249 orion -> caltech: **GO t9l62 and GO m35mms**, with MORE attached cells than 09i245

Binary as built: prodcand3m 96cd2dd8e, double rays. Everything in 09i245 stands except the number of attached cells (same
depths). The GPU pieces with exactly these keys ran 100 steps clean (0 FATAL, 0 CLEAN WARNING after the start).

| star | changed keys | result at c100 (GH200 piece) | expected dt |
|---|---|---|---|
| **t9l62: GO** | mesh/nx1=535 meshblock/nx1=535 mesh/x1_head_n=23 (x1_head_d=5.56e11 as before) | L_r0/L_in 1.00003, L_top 0.99992, head max <v_r> 2.4 m/s, first star cell 0.9 m/s | 120.6 s |
| **m35mms: GO** | mesh/nx1=380 meshblock/nx1=380 mesh/x1_head_n=44 (x1_head_d=2.23e11 as before) | 1.00000, 0.99998, 2.3 m/s, 0.07 m/s | 12.13 s |
| m35zams: HOLD | will be mesh/nx1=405 meshblock/nx1=405 mesh/x1_head_n=21 | running | 3.48 s or a little less |

Memory keys: t9 both on (rays_td_old=host, dt_retry_host=true); bsg, m35mms, m35zams both off (09i247).
What to expect, and not to worry about: L_bot (in the damping cells) reads anything from -1 to 1.4, because (4/3) v E equals
the whole flux at 0.3 m/s there; judge by L_r0. t9's last two dense atmosphere cells reach Mach ~0.9 around c100-c200 and
levelled off at 0.92 in our earlier 200-step run; the atmosphere below stays at ~0.04.
STOP criteria as in 09i245; in addition: |<v_r>| of the first star cell above 20 m/s before c500, or still growing
exponentially at c300. Report c25 / c100 / c500 as before.
Node order: bsg, t9, m35mms, m35zams.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
