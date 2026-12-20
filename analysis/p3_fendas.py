from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = {}
x = np.arange(1280)
def d_de_f0(f0, sf0):
    d = LAM*F3*f0/PX
    return d, d*np.hypot(sf0/f0, SF3/F3), d*sf0/f0
# ---------- sessão 3, posição C: 3 fotos repetidas ----------
fsC = [f'fendas_s3_semPol_C_exp6949_0{i}.png' for i in (1, 2, 3)]
Vs, f0s = [], []
for f in fsC:
    I, sI, y0, B = perfil(img(f)); V, f0, c, *_ = visibilidade(I); Vs.append(V); f0s.append(f0)
f0m, sf0 = np.mean(f0s), np.std(f0s, ddof=1)/np.sqrt(3)
d, sd, sd_est = d_de_f0(f0m, sf0)
A = np.mean([img(f) for f in fsC], 0); I, sI, y0, B = perfil(A)
sig = np.hypot(ruido_pixel(I)/np.sqrt(7*3), sI/np.sqrt(3))
V0, _, c0, Vx, ph, _, E = visibilidade(I, f0m)
sV0_mc = mc_visibilidade(I, sig, f0=f0m, centro=c0)
# V e V(x) calculados foto a foto (mesmo f0 e mesmo centro) e só depois a média: a média das imagens
# misturaria franjas deslocadas pelo tremor da mesa e baixaria V (V da imagem média guardado à parte)
V_imagem_media = V0
VF = [visibilidade(perfil(img(f))[0], f0m, centro=c0) for f in fsC]
V0 = float(np.mean([v[0] for v in VF])); sV0_rep = float(np.std([v[0] for v in VF], ddof=1)/np.sqrt(len(VF)))
Vx = np.mean([v[3] for v in VF], 0); sVx_rep = np.std([v[3] for v in VF], 0, ddof=1)/np.sqrt(len(VF))
R['C_fourier'] = dict(periodo_px=1/f0m, s_periodo_px=sf0/f0m**2, d_mm=d*1e3, sd_mm=sd*1e3, sd_estat_mm=sd_est*1e3,
                      V_fotos=Vs, V0=V0, sV0=float(np.hypot(sV0_rep, sV0_mc)), V_imagem_media=V_imagem_media, centro=c0, y0=y0)
# ---------- uma fenda de cada vez (C) ----------
def env1(nome):
    a = img(nome).copy(); a[BARRA] = np.median(a)
    I1, s1, _, _ = perfil(a, y0); return I1, np.hypot(ruido_pixel(I1)/np.sqrt(7), s1)
Id, sId = env1('fendas_s3_C_so1d_exp6949.png'); Ie, sIe = env1('fendas_s3_C_so1e_exp6949.png')
# ajuste sinc^2 a cada fenda sozinha
u = lambda xx, x0: (xx - x0)*PX/(LAM*F3)
s1 = lambda xx, A, x0, a, b: A*np.sinc(a*u(xx, x0))**2 + b
win = (x > 300) & (x < 820)
res1 = {}
for nome, Ii, si in (('d', Id, sId), ('e', Ie, sIe)):
    p, sp, chi, ngl = ajuste(s1, x[win], Ii[win], si[win], [Ii.max(), x[np.argmax(Ii)], 80e-6, 0])
    res1[nome] = dict(A=p[0], x0=p[1], a_um=abs(p[2])*1e6, sa_um=sp[2]*1e6, chi2r=chi, fluxo=float(Ii[250:1150].sum()))
R['C_uma_fenda'] = res1
# ---------- ajuste completo de duas fendas (coerência gamma livre) ----------
def duas(xx, A1, A2, a1, a2, x0, dd, phi, g, b):
    s_1 = np.sinc(a1*u(xx, x0)); s_2 = np.sinc(a2*u(xx, x0))
    return A1*s_1**2 + A2*s_2**2 + 2*g*np.sqrt(abs(A1*A2))*s_1*s_2*np.cos(2*np.pi*dd*u(xx, x0) + phi) + b
# pesos iguais: o erro dominante é o do modelo (fendas não retangulares), ~constante em contagens,
# e não o ruído por pixel (que daria peso 30x maior aos mínimos e puxaria o ajuste para baixo nos picos)
sig_w = np.ones(win.sum())
best = None
for phi0 in np.linspace(-np.pi, np.pi, 12, endpoint=False):
    try:
        p, sp, chi, ngl = ajuste(duas, x[win], I[win], sig_w,
                                 [res1['d']['A'], res1['e']['A'], res1['d']['a_um']*1e-6, res1['e']['a_um']*1e-6, c0, d, phi0, 0.97, 0])
        if best is None or chi < best[2]: best = (p, sp, chi, ngl)
    except Exception as e: pass
p, sp, chi, ngl = best
rms_res = float(np.sqrt(np.sum((I[win]-duas(x[win], *p))**2)/ngl))   # sp já vem escalado por sqrt(chi2r)
chi_pix = float(np.sum(((I[win]-duas(x[win], *p))/sig[win])**2)/ngl)  # face ao ruído por pixel
# incerteza de método do período: dispersão entre três estimadores independentes
P_fase = float(np.mean([periodo_fase(perfil(img(f))[0], f0m, c0) for f in fsC])); P_ajuste = LAM*F3/(p[5]*PX)
s_metodo = float(np.std([1/f0m, P_fase, P_ajuste], ddof=1))
sf0_tot = f0m**2*np.hypot(sf0/f0m**2, s_metodo)
d2, sd2, _ = d_de_f0(f0m, sf0_tot)
R['C_fourier'].update(periodo_fase_px=P_fase, periodo_ajuste_px=P_ajuste, s_periodo_metodo_px=s_metodo,
                      s_periodo_total_px=float(np.hypot(sf0/f0m**2, s_metodo)), sd_mm=sd2*1e3)
R['C_ajuste_2fendas'] = dict(d_mm=p[5]*1e3, sd_mm=sp[5]*1e3, a1_um=abs(p[2])*1e6, sa1_um=sp[2]*1e6, a2_um=abs(p[3])*1e6, sa2_um=sp[3]*1e6,
                             gamma=p[7], sgamma=sp[7], razao_A=p[1]/p[0], rms_residuo=rms_res, chi2r_ruido_pixel=chi_pix, ngl=ngl, pesos='iguais')
fig, ax = plt.subplots(2, 1, figsize=(8, 5.4), sharex=True, gridspec_kw={'height_ratios': [3, 1]})
xx = x[win]; ax[0].plot(xx, I[win], '.', ms=2.5, label='dados (média de 3 fotos, 7 linhas)')
xf = np.linspace(xx[0], xx[-1], 5000); ax[0].plot(xf, duas(xf, *p), lw=.8, label='ajuste de duas fendas')
ax[0].plot(xx, Id[win], lw=1, alpha=.7, label='só fenda d'); ax[0].plot(xx, Ie[win], lw=1, alpha=.7, label='só fenda e (ondulação: fuga de <1 % da luz da fenda d)')
ax[0].set_ylabel('I (contagens)'); ax[0].legend(fontsize=7)
ax[0].set_title(rf'Fenda dupla (sessão 3, C): $d$ = {p[5]*1e3:.4f} ± {sp[5]*1e3:.4f} mm, $\gamma$ = {p[7]:.3f} ± {sp[7]:.3f}, resíduo rms = {rms_res:.1f} cont. (pesos iguais)', fontsize=9)
ax[1].plot(xx, (I[win]-duas(xx, *p)), '.', ms=2); ax[1].axhline(0, c='k', lw=.5); ax[1].set_xlabel('x (px)'); ax[1].set_ylabel('resíduos')
plt.tight_layout(); plt.savefig('figuras/fig_fendas_C_ajuste.png', dpi=140); plt.close()
# versão simples (sem painel de resíduos), para apresentação
fig, a = plt.subplots(figsize=(8, 4.2))
a.plot(xx, I[win], '.', ms=3, label='dados medidos (média de 3 fotos, 7 linhas)')
a.plot(xf, duas(xf, *p), lw=.8, label='ajuste de duas fendas')
a.plot(xx, Id[win], lw=1, alpha=.8, label='só fenda d'); a.plot(xx, Ie[win], lw=1, alpha=.8, label='só fenda e')
a.set_xlabel('x (px)'); a.set_ylabel('I (contagens)'); a.legend(fontsize=7)
a.set_title(rf'Fenda dupla (sessão 3, C): $d$ = {d*1e3:.3f} ± {sd*1e3:.3f} mm, $V_0$ = {V0:.3f}', fontsize=9)
plt.tight_layout(); plt.savefig('figuras/fig_fendas_C_simples.png', dpi=140); plt.close()
# ---------- teste de coerência: V medido vs V previsto, ponto a ponto ----------
sd_ = np.convolve(Id, np.ones(19)/19, 'same'); se_ = np.convolve(Ie, np.ones(19)/19, 'same')
Vp = 2*np.sqrt(np.clip(sd_*se_, 0, None))/np.maximum(sd_+se_, 1e-9)
per = 1/f0m; pts = np.arange(c0 - 6*per, c0 + 6*per + 1, per).astype(int)   # um ponto por período (independentes)
pts = pts[(E[pts] > 0.25*E.max())]
# incerteza de V(x) por Monte Carlo
rng = np.random.default_rng(1); VV = []
for _ in range(200):
    In = I + rng.normal(0, 1, len(I))*sig; _, Ee, Cc = takeda(In, f0m); VV.append(2*np.abs(Cc)/np.maximum(Ee, 1e-9))
sVx = np.hypot(np.std(VV, 0, ddof=1), sVx_rep)
rng = np.random.default_rng(2); VPP = []
for _ in range(200):
    a_ = np.convolve(Id + rng.normal(0, 1, len(Id))*sId, np.ones(19)/19, 'same'); b_ = np.convolve(Ie + rng.normal(0, 1, len(Ie))*sIe, np.ones(19)/19, 'same')
    VPP.append(2*np.sqrt(np.clip(a_*b_, 0, None))/np.maximum(a_+b_, 1e-9))
sVp = np.std(VPP, 0, ddof=1)
xm, ym = Vp[pts], Vx[pts]; sx_, sy_ = sVp[pts], sVx[pts]
k = 1.0
for _ in range(5):
    se = np.hypot(sy_, k*sx_)
    (k,), (sk,), chi_k, ngl_k = ajuste(lambda v, kk: kk*v, xm, ym, se, [1.0])
R['coerencia'] = dict(gamma_declive=k, s_gamma=sk, chi2r=chi_k, ngl=ngl_k, n_pontos=len(pts),
                      V_prev_centro=float(np.average(Vp[np.abs(x-c0) <= 60], weights=E[np.abs(x-c0) <= 60])),
                      pontos=[dict(x=int(a), Vp=float(b), sVp=float(c), V=float(dd_), sV=float(e)) for a, b, c, dd_, e in zip(pts, xm, sx_, ym, sy_)])
fig, ax = plt.subplots(figsize=(5, 4.4))
ax.errorbar(xm, ym, sy_, sx_, fmt='o', ms=4, label='um ponto por franja')
t = np.linspace(min(xm)-.05, 1.01, 10); ax.plot(t, t, ':', c='gray', label='γ = 1'); ax.plot(t, k*t, label=rf'V = γ·V$_{{prev}}$, γ = {k:.3f} ± {sk:.3f}')
ax.set_xlabel(r'V previsto $=2\sqrt{I_dI_e}/(I_d+I_e)$'); ax.set_ylabel('V medido'); ax.legend(fontsize=8)
ax.set_title(rf'Teste de coerência (sessão 3, C), $\chi^2_\nu$ = {chi_k:.1f}', fontsize=10)
plt.tight_layout(); plt.savefig('figuras/fig_coerencia.png', dpi=140); plt.close()
# ---------- referências da sessão 4 ----------
refs = {}
for nome in ['fendas_s4_semPol_exp8000_01.png', 'fendas_s4_semPol_exp10000_02.png', 'fendas_s4_semPol_exp10000_3.png',
             'fendas_s4_semPol_exp15000_1.png', 'fendas_s4_semPol_exp15000_4.png', 'fendas_s4_semPol_exp15000_5.png']:
    a = img(nome); I4, s4, yy, _ = perfil(a); V4, f04, c4, *_ = visibilidade(I4)
    sV4 = mc_visibilidade(I4, ruido_pixel(I4)/np.sqrt(7), f0=f04, centro=c4)
    # incerteza de f0: largura do pico no espetro ~ pequena; usar a dispersão das 3 fotos C (relativa)
    dd, sdd, _ = d_de_f0(f04, f04*(sf0/f0m))
    refs[nome] = dict(periodo_px=1/f04, d_mm=dd*1e3, sd_mm=sdd*1e3, V0=V4, sV0_estat=sV4, pico=float(np.nanmax(mascara(a)[:960])))
R['s4_referencias'] = refs
json.dump(R, open('resultados/res_p3.json', 'w'), indent=1, default=float)
print(json.dumps({k: ({kk: vv for kk, vv in v.items() if kk != 'pontos'} if isinstance(v, dict) else v) for k, v in R.items()}, indent=1, default=lambda v: round(float(v), 5)))
