from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = {}
# ---------- Malus: laser + polarizador A (sessão 2) ----------
fs = sorted(procura('malus_s2_laser_polA_*deg.png'))
Y, X = np.mgrid[:1024, :1280]
rows = []
for f in fs:
    th = int(re.search(r'_(\d+)deg', f).group(1)); a = img(os.path.basename(f))
    xc, yc = ((652, 550) if th >= 135 else (732, 550))
    r = np.hypot(X-xc, Y-yc); ap = r <= 30; an = (r > 40) & (r < 60)
    b = a[an]; n = ap.sum()
    S = (a[ap] - b.mean()).sum(); eS = np.sqrt(n*b.var()*(1 + n/an.sum()))
    rows.append((th, S, eS))
M = np.array(rows); M = M[np.argsort(M[:, 0])]
ok = M[:, 0] != 120
f = lambda t, A, t0, C: A*np.cos(np.radians(t - t0))**2 + C
sth = 1.0   # incerteza de leitura do ângulo (graus)
p, sp, chi, ngl = ajuste(f, M[ok, 0], M[ok, 1], M[ok, 2], [11000, 166, 0])
for _ in range(5):   # variância efetiva: inclui a incerteza do ângulo
    dIdt = -p[0]*np.sin(np.radians(2*(M[ok, 0]-p[1])))*np.radians(1)
    sy = np.hypot(M[ok, 2], dIdt*sth)
    p, sp, chi, ngl = ajuste(f, M[ok, 0], M[ok, 1], sy, p)
R['malus'] = dict(A=p[0], sA=sp[0], theta0=p[1] % 180, stheta0=sp[1], C=p[2], sC=sp[2], chi2r=chi, ngl=ngl,
                  Cmin_rel=(p[2])/(p[0]+p[2]), sCmin_rel=sp[2]/(p[0]+p[2]),
                  pontos=[dict(theta=int(t), S=float(s), sS=float(e)) for t, s, e in M])
fig, ax = plt.subplots(2, 1, figsize=(6.4, 5), sharex=True, gridspec_kw={'height_ratios': [3, 1]})
ax[0].errorbar(M[ok, 0], M[ok, 1], sy, fmt='o', ms=4, label='dados')
ax[0].plot(M[~ok, 0], M[~ok, 1], 'x', c='gray', ms=8, label='120° (excluído: rótulo errado)')
t = np.linspace(0, 180, 400); ax[0].plot(t, f(t, *p), label=r'$A\cos^2(\theta-\theta_0)+C$')
ax[0].set_ylabel('fluxo (u.a.)'); ax[0].legend(fontsize=8)
ax[0].set_title(rf'Malus, laser + polarizador A: $\theta_0$ = {p[1]%180:.1f} ± {sp[1]:.1f}°, $\chi^2_\nu$ = {chi:.1f}', fontsize=10)
ax[1].errorbar(M[ok, 0], M[ok, 1]-f(M[ok, 0], *p), sy, fmt='o', ms=4); ax[1].axhline(0, c='k', lw=.5)
ax[1].set_xlabel(r'$\theta$ (°, escala do polarizador A)'); ax[1].set_ylabel('resíduos')
plt.tight_layout(); plt.savefig('figuras/fig_malus.png', dpi=140); plt.close()
# ---------- Folha: extinção ----------
def fluxo_banda(nome, y0, x1=330, x2=780, h=3):
    a = img(nome); band = a[y0-h:y0+h+1]
    lat = np.r_[band[:, 20:150].ravel(), band[:, 1130:1260].ravel()]
    n = band[:, x1:x2].size
    return (band[:, x1:x2] - lat.mean()).sum(), np.sqrt(n*lat.var() + n**2*lat.var()/lat.size)
Smax, eM = fluxo_banda('folha_s3_max_exp10000.png', 566)
Smin1, e1 = fluxo_banda('folha_s3_min_exp100.png', 566); Smin2, e2 = fluxo_banda('folha_s3_min_exp200.png', 566)
eps1 = (Smin1*1/100**-1) if False else (Smin1/(1/100))/(Smax/(1/10000)); se1 = eps1*np.hypot(e1/Smin1, eM/Smax)
eps2 = (Smin2/(1/200))/(Smax/(1/10000)); se2 = eps2*np.hypot(e2/Smin2, eM/Smax)
w = np.array([1/se1**2, 1/se2**2]); eps = (eps1*w[0]+eps2*w[1])/w.sum(); seps_st = 1/np.sqrt(w.sum())
seps_sis = abs(eps1-eps2)/2 + 0.10*eps     # discrepância entre exposições + linearidade/fundo de dia (~10 %)
seps = np.hypot(seps_st, seps_sis)
Vres = 2*np.sqrt(eps)/(1+eps); sVres = Vres*0.5*seps/eps
R['folha'] = dict(eps_100=eps1, s_eps_100=se1, eps_200=eps2, s_eps_200=se2, eps=eps, s_eps=seps, s_eps_estat=seps_st,
                  Vres=Vres, sVres=sVres)
json.dump(R, open('resultados/res_p2.json', 'w'), indent=1, default=float)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != 'pontos'} for k, v in R.items()}, indent=1, default=lambda v: round(float(v), 6)))
