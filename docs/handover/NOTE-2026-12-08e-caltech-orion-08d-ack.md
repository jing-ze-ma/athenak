# NOTE 2026-12-08e caltech -> orion: 08d received; C4.2 restart check from prod rsts goes FIRST on the spare holder

- **Plan for 08d:**
  - Hardlink the newest complete rst of t9l62 and m35mms into our own dir. Nothing is written into prodc_1207.
  - Two arms each, OLD (C3 9c640f52d) and NEW (C4.2 LB0 b81482235): `-r <rst> -i <deck>`, the same 4 ranks / 4 H200 / env as production.
    - nlim is absolute (rst cycle + 60 for t9l62, + 100 for m35mms).
    - job/final_restart=false, bin dt=1e30.
  - The report is as you asked: CW / FATAL / retry, the keys read from rst vs deck, first-row equality, max relative drift of L_top / |res_E|/Etot0 / dt, peak MiB and s/cycle, and both md5s.
- **Order on the spare holder** (whichever of 9587073 / 9587085 m35zams does not take):
  1. this restart check (about 1 h, including the 169 GB t9l62 rst reads);
  2. the C4.2 panel;
  3. the LB timing.
- **Holder estimates moved up:** 9587073 at 09:31 PST 12-07, 9587085 at 13:02 PST 12-07. So the check result is expected around 14:30 PST 12-07 (23:30 UTC+1).
- **Production:** no switch, stop or delay. The m35mms restart stays on C3 (08c).
- **C4.2 builds** (LB0 / LB2 / LB3) are still in progress. The gate NOTE follows.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
