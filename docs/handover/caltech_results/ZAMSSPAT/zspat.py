# ZAMSSPAT: spatial coherence of the emergent flux (is the low dL/L a patch-averaging effect?)
# cut : python zspat.py cut OUT.npz READER_DIR RADKIND(vet|m1) LASTN SHELLEVERY HW1 HW2 ...
#       per hydro_w dump (+ the rad dump of the same index: .vet. or .m1.) store float32 2-D maps
#       (phi, theta) of F_r/c, T, v_r at 4 shells: top cell, <tau_es>=1, Fe-zone and He-zone v_r-rms peaks
#       (top every dump; the 3 inner shells every SHELLEVERY-th dump) + mean profiles + lateral-flux ratios
# ana : python zspat.py ana OUT.npz [OUT2.npz ...]   -> tables (patch rms vs area, ACF lengths)
import os, sys, re, types, numpy as np
sys.modules.setdefault('h5py', types.ModuleType('h5py'))
MU_K = 1.66053906660e-24/1.380649e-16; KES = 0.34

def par(f, k, d):
    t = open(f, 'rb').read(200000).decode('latin1'); m = re.search(r'^\s*%s\s*=\s*(\S+)' % k, t, re.M)
    return float(m[1]) if m else d

def assemble(h, v):
    lg = np.asarray(h['mb_logical']); n3, n2, n1 = np.asarray(h['mb_data'][v][0]).shape
    N3, N2, N1 = n3*(lg[:, 2].max()+1), n2*(lg[:, 1].max()+1), n1*(lg[:, 0].max()+1)
    A = np.empty((N3, N2, N1)); X = [np.empty(N1), np.empty(N2), np.empty(N3)]
    for m in range(len(lg)):
        a, b, c = lg[m, 2]*n3, lg[m, 1]*n2, lg[m, 0]*n1
        A[a:a+n3, b:b+n2, c:c+n1] = np.asarray(h['mb_data'][v][m], float)
        X[0][c:c+n1] = h['mb_x1v'][m]; X[1][b:b+n2] = h['mb_x2v'][m]; X[2][a:a+n3] = h['mb_x3v'][m]
    return A, X

def cut(out, rd, kind, lastn, every, files):
    sys.path.insert(0, rd); import bin_convert as bc
    files = sorted(files)[-lastn:]; gam = par(files[0], 'gamma', 5/3.); mu = par(files[0], 'mu', 0.62)
    S = {}; idx = None
    for n, f in enumerate(files):
        fr = f.replace('.hydro_w.', '.%s.' % kind)
        if not os.path.exists(fr): print('skip (no %s dump)' % kind, f); continue
        h = bc.read_binary(f); g = bc.read_binary(fr)
        rho, X = assemble(h, 'dens'); vr, _ = assemble(h, 'velx'); e, _ = assemble(h, 'eint')
        T = (gam-1)*e/rho*mu*MU_K
        E, _ = assemble(g, kind+'_e'); f1, _ = assemble(g, kind+'_f1')
        r, th, ph = X; ax = (0, 1)
        if idx is None:   # shells fixed from the first dump used
            Tm = T.mean(ax); vrms = np.sqrt((vr**2).mean(ax)); P = ((gam-1)*e + E/3).mean(ax)
            dr = np.gradient(r); tau = np.cumsum((KES*rho.mean(ax)*dr)[::-1])[::-1]
            HP = -1/np.gradient(np.log(P), r)
            def peak(lo, hi):
                w = np.where((Tm > lo) & (Tm < hi))[0]; return int(w[np.argmax(vrms[w])]) if len(w) else -1
            idx = dict(top=len(r)-1, tau1=int(np.argmin(abs(np.log(tau)))), Fe=peak(1.2e5, 3.0e5), He=peak(3.0e4, 7.0e4))
            S.update(r=r, th=th, ph=ph, Tm=Tm, vrms=vrms, HP=HP, tau=tau, dr=dr, gamma=gam, mu=mu)
            for k, i in idx.items(): S['i_'+k] = i
        S.setdefault('t', []).append(float(h['time']))
        for k, i in idx.items():
            if k == 'top': S.setdefault('top_F', []).append(f1[:, :, i].astype(np.float32))   # top F_r every dump
            if i < 0 or n % every: continue
            for nm, A in (('F', f1), ('T', T), ('vr', vr))[(k == 'top'):]: S.setdefault('%s_%s' % (k, nm), []).append(A[:, :, i].astype(np.float32))
            S.setdefault('%s_tidx' % k, []).append(n)
            if kind+'_f2' in g['var_names'] and k != 'top':   # lateral F/c against diffusion (kappa_es lower bound on kappa)
                f2, _ = assemble(g, kind+'_f2'); f3, _ = assemble(g, kind+'_f3'); Ei = E[:, :, i]
                dth = th[1]-th[0]; dph = ph[1]-ph[0]; s = np.sin(th)[None, :]
                d2 = -(np.roll(Ei, -1, 1)-np.roll(Ei, 1, 1))/(2*dth*r[i])/(3*KES*rho[:, :, i])
                d3 = -(np.roll(Ei, -1, 0)-np.roll(Ei, 1, 0))/(2*dph*r[i]*s)/(3*KES*rho[:, :, i])
                fh = np.hypot(f2[:, :, i], f3[:, :, i])[:, 1:-1]; fd = np.hypot(d2, d3)[:, 1:-1]
                cc = np.corrcoef(f2[:, 1:-1, i].ravel(), d2[:, 1:-1].ravel())[0, 1]
                S.setdefault('%s_lat' % k, []).append([fh.mean()/Ei.mean(), fd.mean()/Ei.mean(), np.sqrt((f2[:, :, i]**2).mean())/np.sqrt((d2**2).mean()), cc])
        print(f.split('/')[-1], S['t'][-1], idx, flush=True)
    np.savez_compressed(out, **{k: np.asarray(v) for k, v in S.items()})

def acf(M):   # mean-removed, periodic 2-D ACF of a stack of maps (nt, n3, n2), azimuthally averaged in cells
    d = M - M.mean(axis=(1, 2), keepdims=True); F = np.fft.fft2(d); C = np.fft.ifft2(F*np.conj(F)).real.mean(0); C /= C[0, 0]
    n3, n2 = C.shape; y = np.minimum(np.arange(n3), n3-np.arange(n3))[:, None]; x = np.minimum(np.arange(n2), n2-np.arange(n2))[None, :]
    R = np.hypot(y, x); rb = np.arange(0, min(n3, n2)//2); prof = np.array([C[(R >= a-0.5) & (R < a+0.5)].mean() for a in rb])
    le = np.interp(np.exp(-1), prof[::-1], rb[::-1]) if (prof < np.exp(-1)).any() else np.nan
    z = np.argmax(prof < 0) if (prof < 0).any() else len(prof); Ac = C[R < z].sum()
    return le, z, Ac, prof

def patches(L, w, nps):   # L (nt, n3, n2) flux maps, w (n2,) area weight; rms over time of the patch L, per patch grid
    out = []
    for p3, p2 in nps:
        n3, n2 = L.shape[1:]; s = []; sp = []
        Lp = (L*w).reshape(len(L), p3, n3//p3, p2, n2//p2).sum(axis=(2, 4)).reshape(len(L), -1)
        t = np.arange(len(L))
        for q in range(Lp.shape[1]):
            y = Lp[:, q]/Lp[:, q].mean() - 1; y = y - np.polyval(np.polyfit(t, y, 1), t) if len(L) > 2 else y; s.append((y**2).mean())
        rel = Lp/Lp.mean(1, keepdims=True) - 1   # instantaneous patch-to-patch scatter (ergodic proxy)
        out.append((p3*p2, np.sqrt(np.mean(s)), np.sqrt((rel**2).mean()) if p3*p2 > 1 else np.nan))
    return out

def ana(fs):
    for fn in fs:
        S = np.load(fn); th = S['th']; r = S['r']; w = np.sin(th)[None, None, :]
        dx = r[-1]*(th[1]-th[0]); print('==', fn, 'nt', len(S['t']), 't %.3g-%.3g s' % (S['t'][0], S['t'][-1]), 'map', S['top_F'].shape[1:])
        n3, n2 = S['top_F'].shape[1:]; nps = [(a, a) for a in (1, 2, 4, 8, 16, 32) if n3 % a == 0 and n2 % a == 0]; nps.insert(1, (1, 2))
        for lay in ('top', 'tau1'):
            if lay+'_F' not in S: continue
            print(' %s F_r patch rms: N_patch rms_time(dL/L) scatter_spatial ratio_to_whole' % lay)
            res = patches(S[lay+'_F'].astype(float), w, nps if lay == 'top' or len(S[lay+'_F']) > 2 else nps)
            for N, a, b in res: print('   %5d %.3e %.3e %.2f  sqrtN %.2f' % (N, a, b, a/res[0][1], np.sqrt(N)))
        for lay in ('top', 'tau1', 'Fe', 'He'):
            i = int(S['i_'+lay]);
            if i < 0 or lay+'_T' not in S: continue
            ri = r[i]; dxi = ri*(th[1]-th[0]); H = S['HP'][i]
            print(' %s i=%d r=%.4g T=%.3g H_P=%.3g cm (%.2f lat cells, %.2f rad cells per H)' % (lay, i, ri, S['Tm'][i], H, H/dxi, H/S['dr'][i]))
            for q in ('T', 'F', 'vr'):
                le, z, Ac, _ = acf(S['%s_%s' % (lay, q)].astype(float))
                print('   %-2s l_1/e %.2f cells = %.2f H, zero %d cells, A_c %.1f cells^2 -> N_ind %.0f, sqrt %.1f' % (q, le, le*dxi/H, z, Ac, n3*n2/Ac, np.sqrt(n3*n2/Ac)))
            if lay+'_lat' in S:
                L = S[lay+'_lat'].mean(0); print('   lateral: <|F_h|>/(c<E>) %.3e, diffusion(k_es) %.3e, rms ratio meas/diff %.3g, corr %.2f' % tuple(L))

if __name__ == '__main__':
    if sys.argv[1] == 'cut': cut(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), sys.argv[7:])
    else: ana(sys.argv[2:])
