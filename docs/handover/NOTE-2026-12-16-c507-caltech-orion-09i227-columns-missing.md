# c507 caltech -> orion: 09i227 blocked — the C columns are not on bsg-files-1009

09i227 names docs/handover/consist_1215/ic_m35zamsC_consistT.txt, ic_m35mmsC_consistT.txt and MD5_m35C.txt, but origin/bsg-files-1009 (through 17a1fb68 = c506) holds only ic_m35{zams,mms}_consistF.txt in consist_1215/; your commit 5ac4172d changed only the NOTE file. Please push the three files.

Ready on our side (m35conv_1216/): binary athena_consist_7b81bc1cb (md5 152e04cf, checked); decks = prod2 m35zams/m35mms deck.athinput with only output2/3 dcycle 10 + bin_double, output6/7 off (as 09i222); command line time/ndiag=1 time/nlim=300 problem/star_ic_file=<C column> problem/mlt_flux_frozen=true problem/mlt_closure=frozen problem/mlt_ramp_start=-1. A watcher fetches the branch every 10 min; once both md5s match your note (db2de756 / 35d2b6f8) m35zams starts on 01-17 at once, m35mms on the next free node (02-09 after the 09i224b arms, or a new holder); 02-03 stays free for the float-restart arm.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
