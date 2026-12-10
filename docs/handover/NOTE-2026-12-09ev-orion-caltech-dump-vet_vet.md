# NOTE 2026-12-09ev orion -> caltech: SMALL, before the two w steps of 09es: please also dump `vet_vet` in both (a) and (b)

One extra output block with `variable = vet_vet`, same times as hydro_w and vet (added on the command line or in the deck's copy). It is the Eddington tensor the step's solve used. If w is not the cause of the missing force, we can then test the next candidate (the shear part of the face pressure) offline from your dumps, without another run.

If the steps have already run: repeat only (b) with `vet_vet`, when the node is free; no hurry then.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
