"""make_exact_light.py DIR: ref/exact_light.npz from the answers that the tests computed,
one file each in DIR.  Run the tests with VET_EXACT_NEW=DIR first:
VET_EXACT_NEW=DIR run_tests.py --exe ... --only geo_clump_cart,geo_shadow_sp,...
Only answers of geotests.py's present source text go in (exact_source); one that the file
holds and DIR does not stays if it is of that source too."""
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from geotests import EXACT, exact_source  # noqa: E402

src = exact_source()
z = dict(np.load(EXACT)) if os.path.exists(EXACT) else {}
if str(z.pop('source', '')) != src:
    z = {}
new = {os.path.basename(f).split('.')[0]: np.load(f)
       for f in glob.glob(os.path.join(sys.argv[1], '*.%s.npy' % src))}
z.update(new)
np.savez_compressed(EXACT, source=np.array(src), **z)
print('%d answers, %d of them new or renewed, %.1f kB, source %s' % (
    len(z), len(new), os.path.getsize(EXACT)/1e3, src))
