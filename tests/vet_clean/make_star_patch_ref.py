"""ref/star_patch.npz from a run of star_patch's star (star_small, star_ic_profile_amp .3, 20
cycles) on many lines: python3 make_star_patch_ref.py RUNDIR.  The file in ref/ was made
with 48 strata x 72 azimuths of lines
from the base and 72 strata of tangents (rad_vet/ray_lc_nc, _npsi, _nt = 48, 72, 72).  The key
ray_lc_nt is gone from the code: the file is from an early build of the lines (22 Dec 2026),
which gives the file of the former star bit for bit; today's lines with 48 strata x 72
azimuths and ray_lc_ang = .05 are within 8e-4 of its flux and 8e-3 of its E"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vett  # noqa: E402

v = vett.read_bin([f for f in vett.bins(sys.argv[1]) if '.vet.' in f][-1])
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'star_patch.npz'),
         cycle=v['cycle'], **{q: v[q].mean((0, 1)) for q in ('vet_e', 'vet_f1')})
