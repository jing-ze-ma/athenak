"""F11 score: python3 score.py VETT_DIR FIX ROT S24   (VETT_DIR = tests/vet_clean of the source tree)
rms sideways velocity / gas sound speed per depth at the last common time, the t = 0 pattern of E along phi."""
import sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import vett  # noqa: E402

res = {}
for d in sys.argv[2:5]:
    H, E = [], []
    for f, g in zip(vett.bins(d, 'hydro_w'), vett.bins(d, 'vet')):
        h = vett.read_bin(f)
        if not H or h['time'] > H[-1]['time']:
            H.append(h)
            E.append(vett.read_bin(g))
    r = H[0]['_x1v']
    rho = H[0]['dens'].mean((0, 1))
    tau = np.cumsum((.34*rho*np.gradient(r))[::-1])[::-1]
    cs = np.sqrt(10/9*H[0]['eint'].mean((0, 1))/rho)
    thin, deep = tau < .01, (tau > 10) & (tau <= 100)
    rows = [(h['time'], np.sqrt(((h['velz']/cs)[..., thin]**2).mean()),
             np.sqrt((((h['vely']**2 + h['velz']**2)/cs**2)[..., deep]).mean())) for h in H]
    e = E[0]['vet_e'][..., tau < 1e-5]
    p = (np.abs(np.fft.fft((e/e.mean((0, 1)) - 1).mean(1), axis=0))**2).sum(-1)
    res[d] = rows
    print(d, 'dumps', len(H))
    for q in rows:
        print('   t %.4e  v_phi/c_i (tau < 0.01) %.3e  v_lat/c_i (tau 10-100) %.3e' % q)
    print('   t = 0, thin gas: E theta mean, share of phi waves per 20 deg, m = 1..8:',
          np.round(p[1:9]/p[1:17].sum(), 3))
fix, rot = res[sys.argv[2]], res[sys.argv[3]]
t = min(fix[-1][0], rot[-1][0])
a, b = [[np.interp(t, [q[0] for q in x], [q[n] for q in x]) for n in (1, 2)] for x in (fix, rot)]
print('RULE at t %.4e: FIX / ROT thin %.2f, deep %.2f (both >= 5: the rays)' % (t, a[0]/b[0], a[1]/b[1]))
