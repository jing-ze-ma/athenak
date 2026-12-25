"""ref/star_patch.npz from a run of star_patch's star (star_small, star_ic_profile_amp .3, 20
cycles) on many lines: python3 make_star_patch_ref.py RUNDIR.  The file in ref/ was made on
2026-12-22 (added by commit b3407ea8d, its test by 4fdef58e5) with 48 strata x 72 azimuths of lines
from the base and 72 strata of tangents (rad_vet/ray_trk_nc, _npsi, _nt = 48, 72, 72).  The key
ray_trk_nt is gone from the code; which binary made the file was not recorded"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vett  # noqa: E402

v = vett.read_bin([f for f in vett.bins(sys.argv[1]) if '.vet.' in f][-1])
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'star_patch.npz'),
         cycle=v['cycle'], **{q: v[q].mean((0, 1)) for q in ('vet_e', 'vet_f1')})
