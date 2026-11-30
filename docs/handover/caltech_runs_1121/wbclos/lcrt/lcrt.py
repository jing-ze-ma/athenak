"""lcrt.py: long-characteristics (radial-column) LTE formal solution on hydro_w dumps -> emergent L_LC(t) (read only).
Usage:  python lcrt.py --grey                         (static Eddington grey-atmosphere check, no Caltech modules)
        python lcrt.py STAR [N_LAST] [--workers W]     (Caltech: the last N_LAST complete hydro_w dumps of STAR, default 100)
Method (per (theta, phi) column of the native spherical wedge, all columns vectorised in numpy):
  chi = kappa_R(rho, T) rho (the run's Rosseland table incl. electron scattering, w3d/render3d bilinear+clamp = the code),
  T = (gamma-1) mu m_u eint/(k_B rho) (ideal gas, the deck's gamma and mu), S = B = sigma T^4/pi (LTE: scattering treated
  as absorption), straight rays along the column at direction cosine mu to the radial (plane-parallel per column, no lateral
  crossing), S linear in tau between cell centroids (exact integral), I = B(innermost cell) at the bottom (tau_bottom checked),
  outermost half cell with constant S.  mu = 1 plus 3-point Gauss-Legendre on [0,1] (exact for the Eddington test).
  F = 2 pi sum w mu I;  L_LC = (4 pi/Omega) sum_col F r_eff^2 dOmega_col, r_eff^2 = contribution-weighted r^2 of the emergent
  intensity (dilution to the emitting radius); L_LCtop uses r_top^2 instead.  L_top (user.hst row nearest each dump) x 4pi/Omega."""
import os, sys, glob, re, numpy as np
SIG = 5.670374419e-5
X, W = np.polynomial.legendre.leggauss(3); MUS = np.concatenate([[1.0], (X + 1)/2]); WTS = np.concatenate([[0.0], W/2])

def formal(chi, S, dr, r):
    """chi, S (ncol, nr) inner->outer; dr, r (nr,). Returns I (nmu, ncol), F (ncol), r_eff^2 (ncol), tau_bottom (ncol)."""
    chi, S = chi[:, ::-1], S[:, ::-1]; dr, r = dr[::-1], r[::-1]                       # top -> down
    dt = chi*dr; tc = np.cumsum(dt, 1) - 0.5*dt                                         # tau at cell centroids from the outer face
    rm = (0.5*(r[1:] + r[:-1]))**2; I = []; F = 0; R = 0; Rw = 0
    for mu, w in zip(MUS, WTS):
        t = tc/mu; D = np.diff(t, axis=1); e = np.exp(-D); ta = np.exp(-t[:, :-1])
        g = np.where(D > 1e-4, (1 - e*(1 + D))/np.maximum(D, 1e-300), D/2 - D*D/3)
        c = ta*(S[:, :-1]*(1 - e) + (S[:, 1:] - S[:, :-1])*g)                           # interval contributions
        c0 = S[:, 0]*(1 - np.exp(-t[:, 0])); cb = S[:, -1]*np.exp(-t[:, -1])
        Ii = c0 + c.sum(1) + cb; I.append(Ii)
        if w > 0:
            F = F + 2*np.pi*w*mu*Ii; Rw = Rw + w*mu*Ii
            R = R + w*mu*(c0*r[0]**2 + (c*rm).sum(1) + cb*r[-1]**2)
    return np.array(I), F, R/Rw, tc[:, -1] + 0.5*dt[:, -1]

def grey():
    Te = 2.0e4; out = []
    for n in (50, 100, 400):
        tf = np.concatenate([[0], np.logspace(-4, np.log10(40), n)])[::-1]               # tau at faces, inner -> outer
        dtau = -np.diff(tf); tcen = 0.5*(tf[1:] + tf[:-1]); T = (0.75*Te**4*(tcen + 2/3.))**0.25
        r = np.full(n, 1.0); I, F, r2, tb = formal(np.ones((1, n)), (SIG*T**4/np.pi)[None], dtau, r)
        Iex = 3*SIG*Te**4/(4*np.pi)*(MUS + 2/3.)
        out.append('n %4d (tau 1e-4..40 log): F/(sigma Te^4) - 1 = %+.2e; I(mu)/I_exact - 1 = %s; tau_bottom %.1f'
                   % (n, F[0]/(SIG*Te**4) - 1, ' '.join('%+.1e' % x for x in I[:, 0]/Iex - 1), tb[0]))
    print('\n'.join(out))

def one(arg):
    s, n = arg; import w3d; r3 = w3d.r3; c = w3d.RUNS[s]; d = os.path.dirname(c['grid']) + '/'
    deck = lambda k: re.search(r'^\s*%s\s*=\s*([^\s#]+)' % k, open(d + 'deck.athinput').read(), re.M)[1]
    mu, gam = float(deck('mu')), float(deck('gamma')); tab = r3.read_ross(deck('he_opac_table'))
    a = w3d.bc.read_binary(c['hydro'] % n); t = float(a['time']); A, rf, thf, phf = w3d.assemble(a, ['dens', 'eint']); del a
    gr = np.array([x.split()[:4] for x in open(c['grid']) if not x.startswith('#') and len(x.split()) == 4], float)
    nph, nth, nr = A['dens'].shape; rff = gr[3:3+nr+1, 1]; rf = rff if len(rff) == nr + 1 else rf
    rho = A['dens'].reshape(-1, nr); T = (gam-1)*mu*r3.MU_K*A['eint'].reshape(-1, nr)/rho; del A
    chi = r3.kappa(tab, rho, T)*rho; rc = r3.centroid(rf[:-1], rf[1:])
    I, F, r2, tb = formal(chi, SIG*T**4/np.pi, np.diff(rf), rc)
    dOm = ((np.cos(thf[:-1]) - np.cos(thf[1:]))[None, :]*np.diff(phf)[:, None]).ravel(); Om = dOm.sum(); fs = 4*np.pi/Om
    np.save(OUT + 'I1_%s_%05d.npy' % (s, n), I[0].reshape(nph, nth).astype(np.float32))
    return t, fs*(F*r2*dOm).sum(), fs*(F*dOm).sum()*rf[-1]**2, np.sqrt((F*r2*dOm).sum()/(F*dOm).sum()), tb.min(), (tb < 20).sum(), fs

def ltop(s, ts):
    import w3d; d = os.path.dirname(w3d.RUNS[s]['grid']) + '/'; lab = None; f = sorted(glob.glob(d + '*.user.hst'))[0]
    for line in open(f):
        if line.startswith('#') and '[1]=' in line: lab = re.findall(r'\[\d+\]=(\S+)', line)
    a = np.loadtxt(f, comments='#'); o = []
    for i in range(len(a)):                                 # restarts: a later row with time <= an earlier one supersedes
        while o and a[o[-1], 0] >= a[i, 0]: o.pop()
        o.append(i)
    a = a[o]; t, L = a[:, 0], a[:, lab.index('L_top')]; j = [int(np.argmin(abs(t - x))) for x in ts]
    return t, L, np.array(j), f

if __name__ == '__main__':
    if '--grey' in sys.argv: grey(); sys.exit()
    sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/mov3d_1125'); import w3d
    from multiprocessing import Pool
    s = sys.argv[1]; NL = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 100
    nw = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 8
    OUT = os.path.dirname(os.path.abspath(__file__)) + '/out_%s/' % s; os.makedirs(OUT, exist_ok=True)
    fl = sorted(glob.glob(w3d.RUNS[s]['hydro'].replace('%05d', '*'))); ns = [int(f.split('.')[-2]) for f in fl][-NL-1:-1]  # skip the newest (may be writing)
    with Pool(nw) as p: R = p.map(one, [(s, n) for n in ns])
    R = np.array(R); th, Lh, j, hf = ltop(s, R[:, 0]); fs = R[0, 6]; Lt = Lh[j]*fs
    np.savetxt(OUT + 'lcrt_%s.txt' % s, np.column_stack([ns, R[:, 0], R[:, 1], R[:, 2], Lt, th[j], R[:, 3], R[:, 4], R[:, 5]]), fmt='%.8e',
               header='%s: lcrt.py, hst %s, 4pi/Omega %.6f\ncolumns: dump t L_LC L_LCtop L_top(hst row nearest) t_hstrow r_eff_mean tau_bottom_min ncol_tau_bottom<20' % (s, hf, fs))
    sel = (th >= R[0, 0]) & (th <= R[-1, 0]); np.savetxt(OUT + 'ltop_hst_%s.txt' % s, np.column_stack([th[sel], Lh[sel]*fs]), fmt='%.8e', header='t L_top x4pi/Omega (all hst rows in the dump window)')
    q = lambda x: np.std(x)/np.mean(x)
    print('%s: %d dumps %d..%d t %.4e..%.4e | rms dL/L: L_LC %.3e L_LCtop %.3e L_top@dumps %.3e L_top(all hst rows) %.3e | mean L_LC/L_top %.4f | tau_bottom_min %.1f'
          % (s, len(ns), ns[0], ns[-1], R[0, 0], R[-1, 0], q(R[:, 1]), q(R[:, 2]), q(Lt), q(Lh[sel]), R[:, 1].mean()/Lt.mean(), R[:, 4].min()), flush=True)
