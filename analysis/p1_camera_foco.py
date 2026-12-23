from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = {}
# ---------- darks ----------
for tag, fs in [('s2_6000', [f'dark_s2_exp6000_0{i}.png' for i in range(1,6)]),
                ('s3_6000', [f'dark_s3_exp6000_0{i}.png' for i in range(1,4)]),
                ('s3_100', [f'dark_s3_exp100_0{i}.png' for i in range(1,3)])]:
    S = np.array([mascara(img(f))[:960] for f in fs])
    m = np.nanmean(S, 0)
    R['dark_'+tag] = dict(n=len(fs), media=float(np.nanmean(m)), sigma_espacial=float(np.nanstd(m)),
                          sigma_temporal=float(np.nanmean(np.nanstd(S, 0, ddof=1))),
                          medias_por_foto=[float(np.nanmean(s)) for s in S])
# ---------- modelo de ruído com 3 fotos repetidas (fenda dupla C) ----------
S = np.array([img(f'fendas_s3_semPol_C_exp6949_0{i}.png') for i in (1,2,3)])[:, 480:650, 300:850]
mu = S.mean(0).ravel(); var = S.var(0, ddof=1).ravel()
bins = np.linspace(5, 200, 40); idx = np.digitize(mu, bins)
bm = np.array([mu[idx==k].mean() for k in range(1,len(bins)) if (idx==k).sum()>30])
bv = np.array([var[idx==k].mean() for k in range(1,len(bins)) if (idx==k).sum()>30])
bn = np.array([(idx==k).sum() for k in range(1,len(bins)) if (idx==k).sum()>30])
sbv = bv*np.sqrt(2/2)/np.sqrt(bn)   # var com 2 g.l. por píxel
A0 = 0.5**2   # piso: ruído temporal do dark (0,3 à noite, 0,7 de dia)
# a variância entre fotos repetidas é dominada pelo tremor das franjas (não é ruído de Poisson):
# modelo empírico linear, ajuste sem pesos (cada classe de intensidade conta igual)
f = lambda I, g, c: A0 + g*I + c*I**2
sbv = np.ones_like(bv)*np.std(bv - (A0 + 0.5*bm))
p, sp, chi, ngl = ajuste(lambda I, g: A0 + g*I, bm, bv, sbv, [0.5])
p = np.r_[A0, p[0], 0.0]; sp = np.r_[0, sp[0], 0.0]
json.dump(dict(a=float(p[0]), g=float(p[1]), c=float(p[2])), open('resultados/ruido.json','w'))
R['ruido'] = dict(a=p[0], sa=sp[0], g=p[1], sg=sp[1], c=p[2], sc=sp[2], chi2r=chi, ngl=ngl)
fig, ax = plt.subplots(figsize=(6,3.6))
ax.errorbar(bm, bv, sbv, fmt='o', ms=3, label='temporal variance (3 frames), mean per intensity class')
t = np.linspace(0, 200, 200); ax.plot(t, A0 + p[1]*t, label=r'$\sigma^2=\sigma_0^2+gI$ ($\sigma_0^2$ = dark noise)')
ax.set_xlabel('I (counts)'); ax.set_ylabel(r'$\sigma^2$ (counts$^2$)'); ax.legend(fontsize=8)
ax.set_title(rf'Pixel noise between repeated frames: $\sigma_0^2$ = 0.25, $g$ = {p[1]:.2f} ± {sp[1]:.2f}', fontsize=9)
plt.tight_layout(); plt.savefig('figuras/fig_ruido.png', dpi=140); plt.close()
# ---------- linearidade: pares de fotos iguais com tempos diferentes ----------
def fluxo(nome, y0=None, x1=250, x2=1150, h=3):
    a = img(nome); I, sI, y0, B = perfil(a, y0, h)
    lat = np.r_[a[y0-h:y0+h+1, 20:150].ravel(), a[y0-h:y0+h+1, 1130:1260].ravel()]
    n = (x2-x1)*(2*h+1)
    s = I[x1:x2].sum()*(2*h+1); es = np.sqrt(n*lat.var() + n**2*lat.var()/lat.size)
    return s, es, y0
pares = [('folha_s3_min_exp100.png', 1/100, 'folha_s3_min_exp200.png', 1/200, 330, 780, 566),
         ('fendas_s4_90g_exp1000_6.png', 1/1000, 'fendas_s4_90g_exp3000_6.png', 1/3000, 250, 1150, None)]
lin = []
for a1, t1, a2, t2, x1, x2, y in pares:
    s1, e1, y0 = fluxo(a1, y, x1, x2); s2, e2, _ = fluxo(a2, y0, x1, x2)
    r = s1/s2; er = r*np.hypot(e1/s1, e2/s2)
    lin.append(dict(f1=a1, f2=a2, razao_t=t1/t2, razao_sinal=r, s_razao=er, desvio_pct=100*(r/(t1/t2)-1)))
R['linearidade'] = lin
# ---------- foco: gaussiana 2D ----------
def gauss2d(nome):
    a = img(nome); b = np.nan_to_num(mascara(a)); y, x = np.unravel_index(np.argmax(b[:960]), b[:960].shape)
    w = 16; sub = a[y-w:y+w+1, x-w:x+w+1]; B = np.median(a[:960])
    Y, X = np.mgrid[-w:w+1, -w:w+1]
    sig = ruido_pixel(sub - B)
    g = lambda XY, A, x0, y0, sx, sy, b: (A*np.exp(-((XY[0]-x0)**2/(2*sx**2) + (XY[1]-y0)**2/(2*sy**2))) + b)
    p, sp, chi, ngl = ajuste(g, (X.ravel(), Y.ravel()), (sub - B).ravel(), sig.ravel(), [sub.max()-B, 0, 0, 3.5, 3.5, 0])
    k = 2*np.sqrt(2*np.log(2))
    return dict(x=x+p[1], y=y+p[2], FWHMx_px=k*abs(p[3]), sFWHMx_px=k*sp[3], FWHMy_px=k*abs(p[4]), sFWHMy_px=k*sp[4], chi2r=chi,
                pico=float(a[y, x]))
R['foco_s2'] = gauss2d('foco_2xnd3.0_noite.png'); R['foco_s3'] = gauss2d('foco_s3_ref_01.png')
for k in ('foco_s2', 'foco_s3'):
    d = R[k]; fw = 0.5*(d['FWHMx_px']+d['FWHMy_px'])*PX; sfw = 0.5*np.hypot(d['sFWHMx_px'], d['sFWHMy_px'])*PX
    w0 = fw/np.sqrt(2*np.log(2)); sw0 = sfw/np.sqrt(2*np.log(2))
    d.update(FWHM_um=fw*1e6, sFWHM_um=sfw*1e6, w0_um=w0*1e6, sw0_um=sw0*1e6,
             w_in_mm=LAM*F3/(np.pi*w0)*1e3, sw_in_mm=LAM*F3/(np.pi*w0)*1e3*np.hypot(sw0/w0, SF3/F3))
json.dump(R, open('resultados/res_p1.json','w'), indent=1, default=float)
print(json.dumps(R, indent=1, default=lambda v: round(float(v), 5)))
