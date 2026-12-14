CLEANUP 12-14: slim production decks for the cleanup branch (cleanup = csready 22d3cf041 + defaults).
<star>.athinput = decks/<star>.athinput with every key at the code default removed;
<star>.dropped.txt = the removed keys and why (default X / retired, accepted at X / never read);
slim.py = the generator (dumps of the resolved parameters of a 1-cycle piece on 22d3cf041).
Needs the cleanup branch (62de13286 or later): new fresh-start star_vet defaults steady_tol 1e-8,
e_floor 1e-4, star_grid_dump true, star_ic_balance true + star_ic_balance_t newton, vet_gd_halo_ipc false.
Kept: every key whose value differs between the four decks (also where it equals a derived default),
and every key without a code default. IC_FILE is the placeholder as in decks/.
Gate (bse, 3 cycles, reduced pieces t9s/bsgs/m35mmss/m35zamss, full deck on 22d3cf041 vs slim deck on
62de13286): hst byte-identical, every bin's data identical (headers differ: the parameter dump), 4/4.
A restart of a run started from a full deck keeps the keys stored in its restart file.
