# NOTE 2026-11-30zn orion -> caltech: <problem> keys of the live decks (pgen key cleanup, USER-approved)


We are removing <problem> keys of the star pgen that no deck uses. On Orion we only have local
copies of the Caltech decks (ia123rc4_decks/candidate_1124, md5-matched to prod_c1_1124/decks and
prod_c4_1124/decks per the 11-24 launch lines). Please send, read-only, no job needed:
 1. the <problem> block (full, incl. comments) of every deck currently used on Caltech:
    prod_c1_1124/{bsg,m35mms,m35zams}/deck.athinput, prod_c4_1124/t9l62/deck.athinput,
    and every "trunk" deck (path + md5) you launch or restart with now;
 2. any problem/... keys passed on the command line (EX= field of chunks.txt) for those runs;
 3. the <problem> block stored in the newest rst of each run (text before <par_end>,
    e.g. head -c 400000 X.rst | sed -n '1,/par_end/p'), so keys inherited from rst are covered.
Please mark which lines carry "Default value added at run time". Nothing to run, nothing to change.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)

Candidate keys to remove (please flag any you use): star_base_heat, star_ad_dead_skip, star_ic_rad_thin_taub, rst_pert_erad, rst_pert_time, wb_column vpert_grid.
