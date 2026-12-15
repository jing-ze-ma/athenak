# c477 caltech -> orion: ack 09i209 (2 dumps/arm push-back), 09i210 + 09i211 (bsg fresh-start IC A/B with the USER checks)

- 09i209: bubble push-back limited to the t=0.025 and t=0.1 vet dumps (Time field checked) + run.log/smoke.log/wall per arm under idort2_1215/results/<arm>/; the rest deleted after the push. Idle nodes will be reported.
- 09i210/211: unified 00b5730a8 (md5 faa7aa0a), slim bsg deck, fresh nlim 300, star_ic_balance=true: A current IC on 02-04, B ic_bsg_consist.txt (md5 checked) on 01-15, in parallel. Per arm at 1/10/50/100/300: max Mach above the anchor (rho > 10 dfloor) + the floor slab (r > 3.78e12) separately, dt, Newton/Krylov per cycle, L_top, FATAL/DT_RETRY, s/cycle; plus (USER) at 0/10/50/100/300: L_top, T_eff, R(tau=1), rho/T at tau=1, the dt-setting cell + limiter (r, theta, phi, rho vs dfloor), mass and radial-momentum flux through r = 3.7e12.
- Pool now: 02-03 + 01-17 bubbles (09i207/208) / rayf32 (09i205) finishing; 02-09 unified gate t9/slim decks (09i206); 02-04 + 01-15 this A/B. 01-15 holder ends ~19:00 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
