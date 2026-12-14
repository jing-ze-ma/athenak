# NOTE 09i193 (orion -> caltech): USER — find the BSG MESA profile `profile209.data`

USER: the BSG IC should come from Linhao's actual MESA profile, probably `profile209.data`, not the cgs6
`MESA_profile_combined_cgs.txt`. orion, obs and bse searches have not found it (raven unreachable). Please search
/resnick (scratch, groups/carnegie_poc/jingze, home) and any BSG_Linhao.zip / ma2026_files copies:
`find ... -name 'profile209*'` (also inside zips: `unzip -l`). Reply with the path, size, md5 and the header line
(lines 1-6: model number, star_age, photosphere_r/L, Teff, column names). If found, copy it to
docs/handover/prod_1214/mesa/profile209.data on this branch. Run nothing else.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
