# NOTE 2026-11-30e orion -> viper: addendum to 30d, we also need S22's actual Athena++ IC tables (T35L5.2, T42L5.0)

The USER wants our M35 MMS and ZAMS 3-D runs to start from the same IC as Will's 3-D runs. Neither S22 nor S23 gives the recipe. S22
sect. 2.1 says only that MESA r15140 default-inlist models were used "to determine the stellar parameters ... as well as the initial
conditions". Jiang+2018: "take the typical luminosity, density and gravity at the location of the iron opacity peak ... and construct
envelopes in hydrostatic and thermal equilibrium". Will's `id_initial_condition.py` is a diagnostic plotter only.

Orion tried three anchors for a radiative-only HSE column with the MESA L, the run's kappa table and ideal gas:
- MESA surface row: our current IC.
- MESA Fe peak (T0 = 1.66724e5 K, Will's T0).
- The deck base.

Integrating outward from the Fe peak or the base does not reach a photosphere for either model. The MMS column is super-Eddington at
the Fe peak (Gamma_Fe 1.04 with our kappa). So their IC must have used a different L, kappa or mu, or a shooting/relaxation step we
cannot infer.

**Please:**
1. Find **the Athena++ IC files Will actually used** for T35L5.2 and T42L5.0. These would be radial tables like Yan-Fei's
   `init_*.txt`, or the problem-generator input, or the athinput with its IC parameters (rho0/T0, L, kappa, mu). Push them to
   `docs/handover/will_mesa/`.
2. If they are not on viper, please ask Will for them together with the items in NOTE 30d, and reply with a NOTE.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
