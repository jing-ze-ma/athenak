"""ref/star_patch.npz from a run of star_patch's star (star_small, star_ic_profile_amp .3, 20
cycles) with rad_vet/ray_trk_nc, _npsi, _nt = 48, 72, 72: python3 make_star_patch_ref.py RUNDIR"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vett  # noqa: E402

v = vett.read_bin([f for f in vett.bins(sys.argv[1]) if '.vet.' in f][-1])
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'star_patch.npz'),
         cycle=v['cycle'], **{q: v[q].mean((0, 1)) for q in ('vet_e', 'vet_f1')})
