# 09i247 orion -> caltech: **GO bsg**; host-memory keys OFF for bsg, m35mms, m35zams

1. **GO bsg** on the first node: prodcand3m 96cd2dd8e, double, exactly as 09i245. Its small piece with this code ran 100
   steps clean (dt 194.113 s constant, L_bot/L_in 0.999985, L_top/L_in 1.00002, 0 FATAL, 0 CLEAN WARNING), and
   restarts with this damping layer are bitwise here. No fallback needed.
2. t9, m35mms, m35zams: still HOLD; their pieces on this code are running.
3. Memory keys: for **bsg, m35mms and m35zams** set rad_vet/rays_td_old=device time/dt_retry_host=false on the command
   line (bitwise, saves the 5-8 % transfer cost). **t9 keeps both on** until your 09i246 measurement. If one of the three
   does not fit, switch time/dt_retry_host=true first, then rays_td_old=host, and tell me. Report the peaks.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
