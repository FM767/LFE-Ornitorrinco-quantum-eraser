"""Sessão 5 (10/12/2026): referência, marcação v8–v10, borracha v8/v9/v10, soma franjas + anti-franjas, extinção A+analisador."""
from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = {}
ang = lambda f: int(re.search(r'_(-?\d+)deg', f).group(1))
# ---------- darks ----------
S = np.array([mascara(img(f'dark_s5_exp500_0{i}.png'))[:960] for i in (1, 2)])
R['dark_s5_500'] = dict(media=float(np.nanmean(S)), sigma_temporal=float(np.nanmean(np.nanstd(S, 0, ddof=1))))
# ---------- referência e marcação ----------
ref = img('fendas_s5_exp1000_9.png'); Ir, sIr, yr, _ = perfil(ref); V0, f0r, cr, *_ = visibilidade(Ir)
R['referencia'] = dict(V0=V0, sV0=mc_visibilidade(Ir, ruido_pixel(Ir)/np.sqrt(7), f0=f0r, centro=cr), periodo_px=1/f0r,
                       d_mm=LAM*F3*f0r/PX*1e3, sd_mm=LAM*F3*f0r/PX*1e3*SF3/F3)
for v, f in (('v8', 'fendas_s5_90g_exp1000_8.png'), ('v9_v10', 'fendas_s5_90g_exp1000_9.png')):
    I, _, _, _ = perfil(img(f)); V, _, c, *_ = visibilidade(I, f0r)
    R['marcacao_'+v] = dict(V=V, sV=mc_visibilidade(I, ruido_pixel(I)/np.sqrt(7), f0=f0r, centro=c))
# ---------- borracha ----------
def serie(tag):
    fs = sorted(procura(f'fendas_s5_borracha_*deg_{tag}.png'), key=ang)
    pre = []
    for f in fs:
        a = np.asarray(Image.open(f)).astype(float); I, _, y0, _ = perfil(a)
        pre.append((ang(f), I, int((a[y0-3:y0+4, 250:1150] >= 250).sum()), y0))
    cc = int(np.argmax(np.mean([takeda(I, f0r)[1] for _, I, _, _ in pre], 0)))
    rows = []
    for th, I, sat, y0 in pre:
        V, _, _, _, _, ph, _ = visibilidade(I, f0r, centro=cc)
        rows.append([th, V, mc_visibilidade(I, ruido_pixel(I)/np.sqrt(7), n=150, f0=f0r, centro=cc), ph, I[250:1150].sum(), sat, y0])
    B = np.array(rows); k = np.argmax(B[:, 1])
    fase = np.degrees(np.angle(np.exp(1j*(B[:, 3] - B[k, 3]))))
    return B, fase
def modelo(p, t):   # dois eixos livres (peças), intensidades A1, A2, coerência g
    A1, A2, p1, p2, g = p
    c1 = np.cos(np.radians(t-p1)); c2 = np.cos(np.radians(t-p2)); F = A1*c1**2 + A2*c2**2
    return F, g*2*np.sqrt(A1*A2)*np.abs(c1*c2)/F
def ajusta(B):
    th, V, sV, F = B[:, 0], B[:, 1], B[:, 2], B[:, 4]
    p = None; best = None
    for it in range(4):
        if p is None: dF = dV = 0
        else:
            Fa, Va = modelo(p, th+0.2); Fb, Vb = modelo(p, th-0.2); dF, dV = (Fa-Fb)/0.4, (Va-Vb)/0.4
        eF = np.sqrt((0.03*F)**2 + 50**2 + (dF*1.0)**2); eV = np.sqrt(sV**2 + 0.01**2 + (dV*1.0)**2)
        res = lambda q: np.r_[(F-modelo(q, th)[0])/eF, (V-modelo(q, th)[1])/eV]
        best = None
        starts = [(p1, p1+d) for p1 in range(-90, 90, 15) for d in (80, 90, 100)] if p is None else [(p[2], p[3])]
        for a1, a2 in starts:
            q = optimize.least_squares(res, [F.max(), F.max()/2, a1, a2, 0.95], bounds=([0, 0, -270, -270, 0], [1e7, 1e7, 270, 270, 1.5]))
            if best is None or q.cost < best.cost: best = q
        p = best.x
    ngl = 2*len(th) - 5; chi = 2*best.cost/ngl
    cov = np.linalg.inv(best.jac.T@best.jac)*max(chi, 1); e = np.sqrt(np.diag(cov))
    A1, A2 = p[0], p[1]; r = min(A1, A2)/max(A1, A2)
    # incertezas de r e do ângulo entre peças com a covariância completa (os parâmetros estão correlacionados)
    gr = np.array([1/A2, -A1/A2**2]) if A1 < A2 else np.array([-A2/A1**2, 1/A1])
    sr = float(np.sqrt(gr@cov[:2, :2]@gr)); s_ang = float(np.sqrt(cov[2, 2] + cov[3, 3] - 2*cov[2, 3]))
    return dict(eixo1=p[2] % 180, s_eixo1=e[2], eixo2=p[3] % 180, s_eixo2=e[3], angulo_entre=(p[3]-p[2]) % 180, s_angulo=s_ang,
                r=r, sr=sr, beta_deg=np.degrees(np.arctan(np.sqrt(r))), gamma=p[4], sgamma=e[4], chi2r=chi, ngl=ngl), p
series = {}
for tag in ('8', '9', '10'):
    B, fase = serie(tag); res, p = ajusta(B)
    res['fluxo_max_min'] = float(B[:, 4].max()/B[:, 4].min()); res['V_max_medido'] = float(B[:, 1].max())
    res['pontos'] = [dict(theta=int(a), V=float(b), sV=float(c), fase=float(d), fluxo=float(e), sat=int(s), linha=int(y))
                     for (a, b, c, _, e, s, y), d in zip(B, fase)]
    R['borracha_v'+tag] = res; series[tag] = (B, fase, p)
# ---------- soma franjas + anti-franjas ----------
def V_de(I, cc): return visibilidade(I, f0r, centro=cc)
def par(a, b):
    cc = int(np.argmax(takeda(a+b, f0r)[1]))
    Va, _, _, _, _, pa, _ = V_de(a, cc); Vb, _, _, _, _, pb, _ = V_de(b, cc); Vs = V_de(a+b, cc)[0]
    return dict(Va=Va, Vb=Vb, dfase=float(np.degrees(np.angle(np.exp(1j*(pa-pb))))), V_soma=Vs)
P10 = {ang(f): perfil(img(os.path.basename(f)))[0] for f in procura('fendas_s5_borracha_*deg_10.png')}
soma = {f'serie_v10_{t}+{t-90}': par(P10[t], P10[t-90]) for t in range(0, 91, 15)}
alt = {n: perfil(img(n))[0] for n in ['fendas_s5_alt_035deg_A.png', 'fendas_s5_alt_-055deg_A.png', 'fendas_s5_alt_055deg_A.png', 'fendas_s5_alt_-035deg_A.png']}
soma['alternadas_35+-55'] = par(alt['fendas_s5_alt_035deg_A.png'], alt['fendas_s5_alt_-055deg_A.png'])
soma['alternadas_55+-35'] = par(alt['fendas_s5_alt_055deg_A.png'], alt['fendas_s5_alt_-035deg_A.png'])
rep = {k: perfil(img(f'fendas_s5_soma2_{k}.png'))[0] for k in ['A1_35', 'B1_-55', 'A2', 'B2', 'A3', 'B3']}
for i, (a, b) in enumerate((('A1_35', 'B1_-55'), ('A2', 'B2'), ('A3', 'B3')), 1): soma[f'repeticao_par{i}'] = par(rep[a], rep[b])
R['soma'] = soma
I_sem = perfil(img('fendas_s5_90g_exp1000_9.png'))[0]; R['soma_referencia_sem_analisador_V'] = visibilidade(I_sem, f0r)[0]
# ---------- extinção do conjunto A + vidro + analisador ----------
def fl(n, y0=570):
    a = img(n); band = a[y0-3:y0+4]; lat = np.r_[band[:, 20:150].ravel(), band[:, 1130:1260].ravel()]
    nn = band[:, 250:1150].size; t = 1/float(re.search(r'exp(\d+)', n).group(1))
    return (band[:, 250:1150]-np.median(lat)).sum()/t, np.sqrt(nn*lat.var() + nn**2*lat.var()/lat.size)/t
c, sc = fl('fendas_s5_biref_perpendicular40_exp100.png'); pp, sp_ = fl('fendas_s5_biref_paralelo50_exp3000.png')
e = c/pp; R['extincao_conjunto'] = dict(eps=e, s_eps_estat=e*np.hypot(sc/c, sp_/pp), s_eps=np.hypot(e*np.hypot(sc/c, sp_/pp), 0.10*e))
# ---------- figuras ----------
cores = {'8': 'C1', '9': 'C2', '10': 'C0'}
fig, ax = plt.subplots(3, 1, figsize=(7.2, 9), sharex=True, gridspec_kw={'height_ratios': [3, 1.6, 2]})
t = np.linspace(-90, 90, 721)
for tag, (B, fase, p) in series.items():
    r = R['borracha_v'+tag]
    ax[0].errorbar(B[:, 0], B[:, 1], B[:, 2], fmt='o', ms=4, color=cores[tag], label=f"Series {int(tag)-7}: r = {r['r']:.2f}, β = {r['beta_deg']:.0f}°, γ = {r['gamma']:.2f}")
    ax[0].plot(t, modelo(p, t)[1], color=cores[tag], lw=1)
    ax[2].plot(B[:, 0], B[:, 4], 'o', ms=4, color=cores[tag]); ax[2].plot(t, modelo(p, t)[0], color=cores[tag], lw=1)
B, fase, _ = series['10']
ax[1].plot(B[:, 0], fase, 'o-', color=cores['10'], ms=4, lw=.6, label='Series 3')
ax[0].axhline(R['marcacao_v9_v10']['V'], ls=':', c='gray', label='no analyzer (Series 2, 3)')
ax[0].set_ylabel('visibility V'); ax[0].set_ylim(0, 1.05); ax[0].legend(fontsize=7, loc='lower left')
ax[0].set_title('Erasure: three series with different balance', fontsize=10)
for y in (0, 180, -180): ax[1].axhline(y, c='gray', lw=.4, ls=':')
ax[1].set_ylabel('fringe phase (°)'); ax[1].set_ylim(-200, 200); ax[1].legend(fontsize=7)
ax[2].set_ylabel('flux (a.u.)'); ax[2].set_xlabel('analyzer angle (°)')
plt.tight_layout(); plt.savefig('figuras/fig_borracha_s5.png', dpi=140); plt.close()
a, b = rep['A2'], rep['B2']; cc = int(np.argmax(takeda(a+b, f0r)[1])); x = np.arange(1280); rr = (x > cc-160) & (x < cc+160)
fig, ax = plt.subplots(figsize=(8, 3.6))
ax.plot(x[rr], a[rr], lw=1, label=f"analyzer ≈ 35° (V = {soma['repeticao_par2']['Va']:.2f})")
ax.plot(x[rr], b[rr], lw=1, label=f"analyzer ≈ −55° (V = {soma['repeticao_par2']['Vb']:.2f})")
ax.plot(x[rr], (a+b)[rr], 'k', lw=1.4, label=f"sum (V = {soma['repeticao_par2']['V_soma']:.2f})")
ax.set_xlabel('x (px)'); ax.set_ylabel('I (counts − background)'); ax.legend(fontsize=8)
ax.set_title(f"Fringes + anti-fringes (Series 3 setting): {abs(soma['repeticao_par2']['dfase']):.0f}° out of phase instead of 180°", fontsize=10)
plt.tight_layout(); plt.savefig('figuras/fig_soma_s5.png', dpi=140); plt.close()
json.dump(R, open('resultados/res_p5.json', 'w'), indent=1, default=float)
out = {k: ({kk: vv for kk, vv in v.items() if kk != 'pontos'} if isinstance(v, dict) else v) for k, v in R.items()}
print(json.dumps(out, indent=1, default=lambda v: round(float(v), 4)))
