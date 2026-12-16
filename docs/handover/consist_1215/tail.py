# CONSIST: replace a star_vet column's constant-rho floor rows by an isothermal HSE tail
# (T of the last atmosphere row, g = GM/r^2) down to DFLOOR, then DFLOOR rows; eint scaled
# with rho at fixed T; F_r and E log-interpolated from the original rows; F_MLT = 0
# python tail.py IN OUT GM MU DFLOOR
import sys, numpy as np
fi, fo, gm, mu, dfl = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), \
    float(sys.argv[5])
kb, mu_ = 1.380649e-16, 1.66053906660e-24
hdr = [l for l in open(fi) if l.startswith('#')]
c = np.loadtxt(fi, comments='#')
rfl = c[:, 1].min()
fl = c[:, 1] <= rfl*(1.0 + 1.0e-6)
j = int(np.argmax(fl)) - 1   # the last atmosphere row
assert fl[j+1:].all() and not fl[:j+1].any()
rj, dj, ej, tj = c[j, 0], c[j, 1], c[j, 2], c[j, 5]
cs2 = kb*tj/(mu*mu_)
rho = lambda r: dj*np.exp(gm/cs2*(1.0/r - 1.0/rj))
rows = []
r = rj
while True:
    h = cs2*r*r/gm
    r += 0.25*h
    d = rho(r)
    if d <= dfl:
        break
    rows.append(r)
rr = np.array(rows)
rout = np.concatenate([rr, c[j+1:, 0][c[j+1:, 0] > (rr[-1] if len(rr) else rj)]])
lg = lambda col: np.exp(np.interp(rout, c[:, 0], np.log(c[:, col])))
d = np.maximum(rho(rout), dfl)
new = np.column_stack([rout, d, ej*d/dj, lg(3), lg(4), np.full_like(rout, tj),
                       np.zeros_like(rout)])
out = np.vstack([c[:j+1], new])
with open(fo, 'w') as f:
    f.writelines(hdr)
    f.write('# CONSIST tail.py: floor rows (rho %.3e) of %s replaced by an isothermal HSE '
            'tail (T %.6e K, GM %.10e, mu %.4f) to dfloor %.1e from r %.10e; %d tail rows\n'
            % (rfl, fi.split('/')[-1], tj, gm, mu, dfl, rj, len(rr)))
    for row in out:
        f.write(' '.join('%.10e' % v for v in row) + '\n')
print(fo, 'last atm row r %.4e rho %.3e T %.0f; H %.3e; %d tail rows to r %.4e; rows %d -> %d'
      % (rj, dj, tj, cs2*rj*rj/gm, len(rr), rr[-1] if len(rr) else rj, len(c), len(out)))
