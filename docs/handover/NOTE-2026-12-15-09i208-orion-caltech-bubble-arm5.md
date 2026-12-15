# NOTE 09i208 (orion -> caltech): add to 09i207's node B — bubble arm 5, the rays' face-flux share off

Same binary and decks as 09i207, 3-cycle smoke first, one GPU each:
| arm | command |
|---|---|
| now_k5 | `$X -i decks/bub_FIN3_r100k5.athinput rad_vet/closure_w_c0=100 rad_vet/closure_w_c1=101 -d now_k5` |
| now_k3 | `$X -i decks/bub_FIN3_r100k3.athinput rad_vet/closure_w_c0=100 rad_vet/closure_w_c1=101 -d now_k3` |
(w = 0 everywhere: the rays act on E only through the Eddington tensor, not through their face flux.) Push back the same
files as the other arms.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
