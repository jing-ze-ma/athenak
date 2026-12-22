# dif.py prep | score SET : thick limit of the tracks. Exact for S harmonic in uniform chi: J = S, F = -grad S/(3 chi) at every tau (all higher terms
# hold laplacian S), so slab-like shell S = a + b/r and wedge S = a + g.x; exponential chi: S linear in tau (near-plane shell, curvature 1e-4)
# scored as geotests.diffusion_cart / diffusion_exp: |F/F_exact - 1| <= 3 exp(-tau_b) + 1e-4, rms(E/J - 1) <= 1e-5
import sys, numpy as np
sys.argv0 = 0
from acc import write, read, T
PI = np.pi
def cases():
    R0 = 1.0e4                                         # near-plane: cubic cells of size 1
    for tau in (0.1, 1.0, 10.0, 100.0, 1000.0):
        n = 256 if tau < 1 else 32
        yield 'slab_%g' % tau, dict(kind='slab', tau=tau, rf=R0 + np.arange(n+1.0), n2=8, n3=8, ta=PI/2 - 4/R0, dt=1/R0, dp=1/R0, chi=np.full(n, tau))
    for hH, n, ttop in ((0.3, 32, 0.01), (1.0, 10, 0.1)):
        r = np.exp(-hH); yield 'exp_%g' % hH, dict(kind='exp', rf=R0 + np.arange(n+1.0), n2=8, n3=8, ta=PI/2 - 4/R0, dt=1/R0, dp=1/R0, chi=ttop/r**(n-1)*r**np.arange(n))
    for tau in (1.0, 10.0, 100.0):
        for d, g in (('r', (1, 1, 0)), ('t', (0, 0, 1)), ('p', (-1, 1, 0))):
            yield 'wedge%s_%g' % (d, tau), dict(kind='wedge', tau=tau, rf=0.5 + 0.5*np.arange(33)/32, n2=32, n3=32, ta=PI/4, dt=PI/64, dp=PI/64, chi=np.full(32, tau*64), g=np.array(g, float)/np.linalg.norm(g))
def geom(c):
    f = c['rf']; t = c['ta'] + c['dt']*np.arange(c['n2']+1); p = c['dp']*np.arange(c['n3']+1); return f, t, p
def state(c):
    f, t, p = geom(c); n = len(f) - 1; sh = (c['n3'], c['n2'], n)
    if c['kind'] == 'wedge':
        rv = 0.75*(f[1:]**4 - f[:-1]**4)/(f[1:]**3 - f[:-1]**3); mu = np.cos(t[:-1]) - np.cos(t[1:]); dp = c['dp']
        s2 = 0.5*(np.diff(t) - 0.5*np.diff(np.sin(2*t)))/mu; c1 = 0.5*np.diff(np.sin(t)**2)/mu          # means of sin, cos theta over solid angle
        nx, ny = np.diff(np.sin(p))/dp, -np.diff(np.cos(p))/dp; g = c['g']
        S = 3 + (g[0]*nx[:, None, None]*s2[None, :, None] + g[1]*ny[:, None, None]*s2[None, :, None] + g[2]*c1[None, :, None])*rv
    elif c['kind'] == 'slab':
        a, b = f[0], f[-1]; k = 1/(1/a - 1/b); rm = 1.5*(f[1:]**2 - f[:-1]**2)/(f[1:]**3 - f[:-1]**3)   # mean of 1/r
        S = np.broadcast_to(1 + k*(1/a - rm), sh)                                                       # 1 to 2
    else:
        tf = np.append(0, np.cumsum(c['chi'])); S = np.broadcast_to(1 + 99*(0.5*(tf[1:] + tf[:-1]))/tf[-1], sh)
    return S, np.broadcast_to(c['chi'], sh)
if __name__ == '__main__' and sys.argv[1] == 'prep':
    for nm, c in cases():
        S, chi = state(c); f = c['rf']; bc = np.zeros((4,) + S.shape[:2]); top = 0.0
        if c['kind'] == 'slab': bc[0] = 1; top = 2.0
        if c['kind'] == 'exp': bc[0] = 1; top = 100.0
        if c['kind'] == 'wedge': bc[0] = S[..., 0]; top = 3.0
        write('%s/in/dif_%s' % (T, nm), f, c['ta'], c['dt'], c['dp'], top, chi, S, None, bc)
elif __name__ == '__main__':
    st = sys.argv[2]
    for nm, c in cases():
        U, L = read('%s/out/%s_dif_%s' % (T, st, nm)); S, chi = state(c); f, t, p = geom(c); n = len(f) - 1; J = U[0]
        A1 = f**2*((np.cos(t[:-1]) - np.cos(t[1:]))*c['dp'])[None, :, None]; F = L/A1
        if c['kind'] == 'slab':
            q = slice(n//4, 3*n//4 + 1); a, b = f[0], f[-1]; k = 1/(1/a - 1/b); r = F[..., q]/(-k/f[q]**2/(3*c['tau'])); tb = 0.25*n*c['tau']; tol = 3*np.exp(-tb) + 1e-4
            e = J[..., q][..., :-1]/S[..., q][..., :-1] - 1
            print('%-9s %-10s F/F_ex mean %.5f rms %.1e worst face %.1e | tol %.1e %s | rms J/S-1 %.1e (1e-5)' % (st, nm, r.mean(), r.std(), abs(r-1).max(), tol, 'PASS' if abs(r.mean()-1) <= tol else 'FAIL', np.sqrt((e**2).mean())))
        elif c['kind'] == 'exp':
            tf = np.append(0, np.cumsum(c['chi'])); ok = (tf >= 13) & (tf[-1] - tf >= 13); ok[0] = False; r = F[..., ok]/(-99/tf[-1]/3); bs = 99/tf[-1]
            tol = 2.0**-23*100/(bs*min(c['chi'][i] for i in range(1, n) if ok[i])) + 1.5*2.0**-24*100/bs + 1.4e-5
            print('%-9s %-10s F/F_ex mean %.5f rms %.1e worst face %.1e | tol %.1e %s | by face %s' % (st, nm, r.mean(), r.std(), abs(r-1).max(), tol, 'PASS' if abs(r-1).max() <= tol else 'FAIL', np.array2string(r.mean((0, 1)), precision=3, max_line_width=250)))
        else:
            m = 9; g = c['g']; x = 3*c['chi'][0]; s1 = np.sin(p[1:]) - np.sin(p[:-1]); c1 = np.cos(p[:-1]) - np.cos(p[1:]); I2 = 0.5*(np.diff(t) - 0.5*np.diff(np.sin(2*t))); Ic = 0.5*np.diff(np.sin(t)**2); ar = 0.5*(f[1:]**2 - f[:-1]**2)
            X1 = -f**2*(g[0]*s1[:, None, None]*I2[None, :, None] + g[1]*c1[:, None, None]*I2[None, :, None] + g[2]*c['dp']*Ic[None, :, None])/x
            tl = t[:-1]; X2 = -ar*np.sin(tl)[None, :, None]*(np.cos(tl)[None, :, None]*(g[0]*s1 + g[1]*c1)[:, None, None] - np.sin(tl)[None, :, None]*g[2]*c['dp'])/x
            pl = p[:-1]; X3 = -ar*c['dt']*(-np.sin(pl)*g[0] + np.cos(pl)*g[1])[:, None, None]*np.ones((1, 32, 1))/x
            N2 = U[9] ; F2 = np.roll(U[9], 1, 1) - U[8]; F3 = np.roll(U[11], 1, 0) - U[10]; w = (slice(m, -m),)*3; o = []
            Ar = [A1[..., 1:-1], ar*np.sin(tl)[None, :, None]*c['dp'], ar*c['dt']]; G0 = 1/x
            for q, (y, z, a) in enumerate(((L[..., 1:-1], X1[..., 1:-1], Ar[0]), (F2, X2, Ar[1]), (F3, X3, Ar[2]))):
                y, z = np.broadcast_to(y/a, y.shape)[w], np.broadcast_to(z/a, y.shape)[w]; fit = (y*z).sum()/(z*z).sum() if (z*z).sum() > 1e-6*G0**2*z.size else float('nan')
                o.append('F%d slope %.4f rms err/|F| %.1e' % (q+1, fit, np.sqrt(((y-z)**2).mean())/G0))
            print('%-9s %-10s %s | rms (J-S)/(dS a cell) %.1e' % (st, nm, ' ; '.join(o), np.sqrt(((J-S)[w]**2).mean())*64))
