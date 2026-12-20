# Sessão 6 (17 dez): fenda dupla sem pedaços/analisador, com e sem polarizador A;
# 3 fotos das duas fendas + uma fenda de cada vez (cartão), teste de coerência.
from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
x = np.arange(1280); k19 = np.ones(19)/19
def L(nome):
    a = img(nome).copy(); a[BARRA] = np.median(a); return a
def analisa(duplas, so_d, so_e):
    Vs, f0s = [], []
    for f in duplas:
        I1, _, _, _ = perfil(L(f)); V, f0, *_ = visibilidade(I1); Vs.append(V); f0s.append(f0)
    f0m, sf0 = np.mean(f0s), np.std(f0s, ddof=1)/np.sqrt(len(f0s))
    d = LAM*F3*f0m/PX; sd = d*np.hypot(sf0/f0m, SF3/F3)
    A = np.mean([L(f) for f in duplas], 0); I, sI, y0, _ = perfil(A)
    V0, _, c0, Vx, ph, _, E = visibilidade(I, f0m)
    V_img_media = V0   # V foto a foto e só depois a média (ver p3)
    VF = [visibilidade(perfil(L(f))[0], f0m, centro=c0) for f in duplas]
    V0 = float(np.mean([v[0] for v in VF])); sV0 = float(np.std([v[0] for v in VF], ddof=1)/np.sqrt(len(VF)))
    Vx = np.mean([v[3] for v in VF], 0); sVx_rep = np.std([v[3] for v in VF], 0, ddof=1)/np.sqrt(len(VF))
    Id, sId, yd, _ = perfil(L(so_d)); Ie, sIe, ye, _ = perfil(L(so_e))
    Vd = visibilidade(Id, f0m)[0]; Ve = visibilidade(Ie, f0m)[0]
    sig = np.hypot(ruido_pixel(I)/np.sqrt(7*len(duplas)), sI/np.sqrt(len(duplas)))
    sd_, se_ = np.convolve(Id, k19, 'same'), np.convolve(Ie, k19, 'same')
    Vp = 2*np.sqrt(np.clip(sd_*se_, 0, None))/np.maximum(sd_+se_, 1e-9)
    per = 1/f0m; pts = np.arange(c0-6*per, c0+6*per+1, per).astype(int); pts = pts[E[pts] > 0.25*E.max()]
    rng = np.random.default_rng(1); VV = []
    for _ in range(200):
        _, Ee, Cc = takeda(I + rng.normal(0, 1, len(I))*sig, f0m); VV.append(2*np.abs(Cc)/np.maximum(Ee, 1e-9))
    sVx = np.hypot(np.std(VV, 0, ddof=1), sVx_rep)
    sdn = np.hypot(ruido_pixel(Id)/np.sqrt(7), sId); sen = np.hypot(ruido_pixel(Ie)/np.sqrt(7), sIe); VP = []
    for _ in range(200):
        a_ = np.convolve(Id + rng.normal(0, 1, len(Id))*sdn, k19, 'same'); b_ = np.convolve(Ie + rng.normal(0, 1, len(Ie))*sen, k19, 'same')
        VP.append(2*np.sqrt(np.clip(a_*b_, 0, None))/np.maximum(a_+b_, 1e-9))
    sVp = np.std(VP, 0, ddof=1)
    xm, ym, sx_, sy_ = Vp[pts], Vx[pts], sVp[pts], sVx[pts]
    k = 1.0
    for _ in range(5):
        se = np.hypot(sy_, k*sx_); (k,), (sk,), chi_k, ngl_k = ajuste(lambda v, kk: kk*v, xm, ym, se, [1.0])
    fl = lambda v: float(v[250:1150].sum())
    pk = lambda v: int(np.argmax(np.convolve(v, np.ones(31)/31, 'same')))
    R = dict(periodo_px=1/f0m, d_mm=d*1e3, sd_mm=sd*1e3, V_fotos=Vs, V0=V0, sV0=sV0, V_imagem_media=V_img_media, y0_dupla=y0, y0_d=yd, y0_e=ye,
             pico_env_d_px=pk(Id), pico_env_e_px=pk(Ie), V_so_d=Vd, V_so_e=Ve,
             fluxo_soma_sobre_dupla=(fl(Id)+fl(Ie))/fl(I), gamma=k, s_gamma=sk, chi2r=chi_k, ngl=ngl_k)
    return R, dict(I=I, Id=Id, Ie=Ie, xm=xm, ym=ym, sx=sx_, sy=sy_)
casos = {'com A (1/3041 s)': ([f'fendas_s6_semPol_exp3041_0{i}.bmp' for i in (1, 2, 3)], 'fendas_s6_so1d_exp3041.bmp', 'fendas_s6_so1e_exp3041.bmp'),
         'sem A (1/12000 s)': ([f'fendas_s6_semA_exp12000_0{i}.bmp' for i in (1, 2, 3)], 'fendas_s6_semA_so1d_exp12000.bmp', 'fendas_s6_semA_so1e_exp12000.bmp')}
RES, fig = {}, plt.figure(figsize=(11, 7.6)); DADOS = {}
gs = fig.add_gridspec(2, 2, width_ratios=[1.8, 1])
w = (x > 450) & (x < 1100)
for i, (nome, (du, dd, ee)) in enumerate(casos.items()):
    R, D = analisa(du, dd, ee); RES[nome] = R; DADOS[nome] = D
    a0 = fig.add_subplot(gs[i, 0]); a1 = fig.add_subplot(gs[i, 1]); nome_en = nome.replace('com A', 'with A').replace('sem A', 'without A')
    a0.plot(x[w], D['I'][w], '-', lw=0.8, c='C0', alpha=0.85, label='two slits (mean of 3 frames, 7 rows)')
    a0.plot(x[w], D['Id'][w], lw=1.4, c='C2', label=f"slit d only (V = {R['V_so_d']:.3f})"); a0.plot(x[w], D['Ie'][w], lw=1.4, c='C3', label=f"slit e only (V = {R['V_so_e']:.3f})")
    a0.plot(x[w], (D['Id']+D['Ie'])[w], 'k--', lw=1.4, label='d only + e only (what one would get without interference)')
    a0.set_ylabel('I (counts − background)'); a0.legend(fontsize=7)
    a0.set_title(f"{nome_en}: d = {R['d_mm']:.3f} ± {R['sd_mm']:.3f} mm, V$_0$ = {R['V0']:.3f}", fontsize=9)
    a1.errorbar(D['xm'], D['ym'], D['sy'], D['sx'], fmt='o', ms=4, label='one point per fringe')
    t = np.linspace(min(D['xm'])-.03, 1.01, 10); a1.plot(t, t, ':', c='gray', label='γ = 1')
    a1.plot(t, R['gamma']*t, label=f"γ = {R['gamma']:.3f} ± {R['s_gamma']:.3f}")
    a1.set_ylabel('measured V'); a1.legend(fontsize=8); a1.set_title(rf"Coherence test, {nome_en}, $\chi^2_\nu$ = {R['chi2r']:.1f}", fontsize=9)
    if i == 1:
        a0.set_xlabel('x (px)'); a1.set_xlabel(r'predicted V $=2\sqrt{I_dI_e}/(I_d+I_e)$')
plt.tight_layout(); plt.savefig('figuras/fig_fendas_s6.png', dpi=140); plt.close()
# versão simples para apresentação: só os perfis, com os pontos medidos
fig2, axs = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
for a0, (nome, D) in zip(axs, DADOS.items()):
    R = RES[nome]; nome_en = nome.replace('com A', 'with A').replace('sem A', 'without A')
    a0.plot(x[w], D['I'][w], '-', lw=0.5, c='C0', alpha=0.5)
    a0.plot(x[w], D['I'][w], '.', ms=3, c='C0', label='two slits: measured points (mean of 3 frames, 7 rows)')
    a0.plot(x[w], D['Id'][w], '.', ms=1.8, c='C2', label='slit d only (measured)'); a0.plot(x[w], D['Ie'][w], '.', ms=1.8, c='C3', label='slit e only (measured)')
    a0.plot(x[w], (D['Id']+D['Ie'])[w], 'k--', lw=1.3, label='d only + e only (what one would get without interference)')
    a0.set_ylabel('I (counts − background)'); a0.legend(fontsize=7)
    a0.set_title(f"{nome_en}: d = {R['d_mm']:.3f} ± {R['sd_mm']:.3f} mm, V$_0$ = {R['V0']:.3f}", fontsize=9)
axs[1].set_xlabel('x (px)')
plt.tight_layout(); plt.savefig('figuras/fig_fendas_s6_simples.png', dpi=140); plt.close()
json.dump(RES, open('resultados/res_p6.json', 'w'), indent=1, default=float)
print(json.dumps(RES, indent=1, default=lambda v: round(float(v), 4)))
