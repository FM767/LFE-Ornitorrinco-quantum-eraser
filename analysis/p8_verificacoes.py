"""Verificações independentes dos resultados principais (correr depois de p1–p6).
1. Período: quatro estimadores e uma simulação com período conhecido (porque não se usa a parábola no máximo da FFT).
2. Coerência: viés do método e efeitos sistemáticos em gamma e V0.
3. Marcação: limite de deteção do método (fotos sem franjas).
4. Fluxo: dispersão entre fotos repetidas (justifica a incerteza de fluxo) e linearidade.
5. Ajuste completo às duas fendas: porque dá gamma < 1 (padrão sintético com gamma = 1, foto a foto) e desvio da fase.
6. Marcação: razão r, V_bal e alfa com a luz de cada fenda na mesma janela de V (±60 px).
7. Variância entre fotos repetidas: parte que vem do movimento das franjas.
8. Fase das franjas ao repor o analisador no mesmo ângulo.
"""
from comum import *
R = {}
x = np.arange(1280)
P3 = json.load(open('resultados/res_p3.json')); c0 = P3['C_fourier']['centro']; y0 = P3['C_fourier']['y0']
f0m = 1/P3['C_fourier']['periodo_px']
fsC = [f'fendas_s3_semPol_C_exp6949_0{i}.png' for i in (1, 2, 3)]
perfis = [perfil(img(f))[0] for f in fsC]

# ---------- 1. período ----------
def f_parabola(I):
    n = len(I); A = np.abs(np.fft.fft(I)[:n//2]); k = np.argmax(A[20:300]) + 20
    y1, y2, y3 = A[k-1:k+2]; return (k + 0.5*(y1-y3)/(y1-2*y2+y3))/n
def periodo_maximos(I, f0, c, K=5):
    """regressão linear das posições dos 2K+1 máximos centrais (parábola em 3 px), só no lobo central"""
    P = 1/f0; xs = []
    for k in range(-K, K+1):
        x0 = int(round(c + k*P)); j = x0 - 5 + int(np.argmax(I[x0-5:x0+6])); a, b, cc = I[j-1], I[j], I[j+1]
        xs.append(j + 0.5*(a-cc)/(a-2*b+cc))
    p, C = np.polyfit(np.arange(len(xs)), xs, 1, cov=True); return p[0], np.sqrt(C[0, 0])
R['periodo'] = dict(
    parabola_px=float(np.mean([1/f_parabola(I) for I in perfis])),
    centroide_px=float(np.mean([1/takeda(I)[0] for I in perfis])),
    fase_px=float(np.mean([periodo_fase(I, f0m, c0) for I in perfis])),
    maximos_px=float(np.mean([periodo_maximos(I, f0m, c0)[0] for I in perfis])),
    ajuste_completo_px=P3['C_fourier']['periodo_ajuste_px'])
# simulação: fendas retangulares de larguras diferentes, período conhecido
u = (x - 540)*PX/(LAM*F3); d_sim = 0.7136e-3
def sim(a1, a2, A2=0.75):
    s1 = np.sinc(a1*u); s2 = A2*np.sinc(a2*u); return 70*(s1**2 + s2**2 + 2*0.97*s1*s2*np.cos(2*np.pi*d_sim*u))
R['periodo_simulacao'] = {}
for a1, a2 in ((64e-6, 104.5e-6), (80e-6, 80e-6)):
    I = sim(a1, a2)
    R['periodo_simulacao'][f'a1={a1*1e6:.0f}um_a2={a2*1e6:.0f}um'] = dict(
        verdadeiro_px=LAM*F3/(d_sim*PX), parabola_px=1/f_parabola(I), centroide_px=1/takeda(I)[0])

# ---------- 2. coerência ----------
def L(n):
    a = img(n).copy(); a[BARRA] = np.median(a); return a
Id = perfil(L('fendas_s3_C_so1d_exp6949.png'), y0)[0]; Ie = perfil(L('fendas_s3_C_so1e_exp6949.png'), y0)[0]
sm = lambda v: np.convolve(v, np.ones(19)/19, 'same')
pts = np.array([p['x'] for p in P3['coerencia']['pontos']])
sy = np.array([p['sV'] for p in P3['coerencia']['pontos']]); sx = np.array([p['sVp'] for p in P3['coerencia']['pontos']])
def declive(Vm, Idd, Iee):
    Vp = 2*np.sqrt(np.clip(sm(Idd)*sm(Iee), 0, None))/np.maximum(sm(Idd)+sm(Iee), 1e-9); k = 1.0
    for _ in range(5):
        (k,), _, _, _ = ajuste(lambda v, kk: kk*v, Vp[pts], Vm[pts], np.hypot(sy, k*sx), [1.0])
    return float(k)
Vx = np.mean([visibilidade(I, f0m, centro=c0)[3] for I in perfis], 0); g0 = declive(Vx, Id, Ie)
# viés do método: padrão sintético com gamma = 1 feito a partir dos perfis de uma fenda
Ids, Ies = sm(Id), sm(Ie)
Isyn = Ids + Ies + 2*np.sqrt(np.clip(Ids*Ies, 0, None))*np.cos(2*np.pi*f0m*(x - c0))
# asas da difração dentro das regiões laterais usadas para o fundo (modelo sinc^2 ajustado a cada fenda)
lado = np.r_[np.arange(20, 150), np.arange(1130, 1260)]; asas = {}
for k in 'de':
    q = P3['C_uma_fenda'][k]; asas[k] = float(np.median((q['A']*np.sinc(q['a_um']*1e-6*(x-q['x0'])*PX/(LAM*F3))**2)[lado]))
b2 = asas['d'] + asas['e']
Vxc = np.mean([visibilidade(I + b2, f0m, centro=c0)[3] for I in perfis], 0)
V0 = P3['C_fourier']['V0']; V0c = float(np.mean([visibilidade(I + b2, f0m, centro=c0)[0] for I in perfis]))
s_fluxo = abs(declive(Vx, Id, Ie*1.016) - g0)          # razão de fluxos entre as duas fotos: 1,6 % (= 1,1 % x raiz 2)
s_fuga = abs(declive(Vx, Id, Ie - 0.005*Id) - g0)      # fuga de 0,5 % da fenda d na foto «só e»
s_fundo = abs(declive(Vxc, Id + asas['d'], Ie + asas['e']) - g0)
R['coerencia'] = dict(gamma=g0, s_gamma_estat=P3['coerencia']['s_gamma'], gamma_sintetico_verdadeiro_1=declive(visibilidade(Isyn, f0m, centro=c0)[3], Ids, Ies),
                      asas_fundo_contagens=b2, s_gamma_fluxo=s_fluxo, s_gamma_fuga=s_fuga, s_gamma_fundo=s_fundo,
                      s_gamma_sist=float(np.sqrt(s_fluxo**2 + s_fuga**2 + s_fundo**2)),
                      V0=V0, V0_com_asas=V0c, s_V0_sist=abs(V0 - V0c),
                      V_x_menos100=float(Vx[c0-100]), V_x_mais100=float(Vx[c0+100]))
c = R['coerencia']; c['s_gamma_total'] = float(np.hypot(c['s_gamma_estat'], c['s_gamma_sist']))
c['s_V0_total'] = float(np.hypot(P3['C_fourier']['sV0'], c['s_V0_sist']))
c['fuga_so_e_pct'] = float(100*(visibilidade(Ie, f0m, centro=c0)[0]/2)**2*sm(Ie)[c0]/sm(Id)[c0])

# ---------- 3. limite de deteção (fotos sem franjas) ----------
pares = [('fendas_s3_C_so1d_exp6949.png', 'fendas_s3_semPol_C_exp6949_01.png'), ('fendas_s4_soDir_exp2500_1.png', 'fendas_s4_semPol_exp15000_1.png'),
         ('fendas_s4_soEsq_exp2500_1.png', 'fendas_s4_semPol_exp15000_1.png'), ('fendas_s4_soDir_exp1000_6.png', 'fendas_s4_semPol_exp15000_5.png'),
         ('fendas_s4_soEsq_exp1000_6.png', 'fendas_s4_semPol_exp15000_5.png'), ('fendas_s4_soDir_exp1000_7.png', 'fendas_s4_semPol_exp15000_5.png'),
         ('fendas_s4_soEsq_exp1000_7.png', 'fendas_s4_semPol_exp15000_5.png'), ('fendas_s4_soEsq_exp3000_5b.png', 'fendas_s4_semPol_exp15000_5.png'),
         ('fendas_s6_semA_so1d_exp12000.bmp', 'fendas_s6_semA_exp12000_01.bmp'), ('fendas_s6_semA_so1e_exp12000.bmp', 'fendas_s6_semA_exp12000_01.bmp')]
Vsem = []
for s, r in pares:
    f0 = visibilidade(perfil(img(r))[0])[1]; a = img(s).copy(); a[BARRA] = np.median(a); Vsem.append(visibilidade(perfil(a)[0], f0)[0])
Ir = perfil(img('fendas_s4_semPol_exp15000_1.png'))[0]; f0r = visibilidade(Ir)[1]
I1 = perfil(img('fendas_s4_90g_exp2500_1.png'))[0]; E1 = np.convolve(I1, np.ones(41)/41, 'same'); rng = np.random.default_rng(3)
Vr = [visibilidade(E1 + rng.normal(0, 1, len(E1))*ruido_pixel(E1)/np.sqrt(7), f0r)[0] for _ in range(300)]
R['limite_detecao'] = dict(V_fotos_sem_franjas_min=float(min(Vsem)), V_fotos_sem_franjas_max=float(max(Vsem)),
                           V_so_ruido_v1=float(np.mean(Vr)), s_V_so_ruido_v1=float(np.std(Vr)),
                           V_v1=float(visibilidade(I1, f0r)[0]), alfa_min_deg=float(np.degrees(np.arccos(0.03))))

# ---------- 4. fluxo entre fotos repetidas ----------
grupos = {'s3': fsC, 's6_semA': [f'fendas_s6_semA_exp12000_0{i}.bmp' for i in (1, 2, 3)],
          's6_comA': [f'fendas_s6_semPol_exp3041_0{i}.bmp' for i in (1, 2, 3)]}
R['fluxo_repetidas_pct'] = {g: float(100*np.std(F, ddof=1)/np.mean(F)) for g, F in
                            ((g, [perfil(img(f))[0][250:1150].sum() for f in fs]) for g, fs in grupos.items())}
lin = json.load(open('resultados/res_p1.json'))['linearidade'][1]
R['linearidade'] = dict(razao_t=lin['razao_t'], razao_sinal=lin['razao_sinal'],
                        s_razao_com_deriva_3pct=lin['razao_sinal']*0.03*np.sqrt(2))

# ---------- 5. ajuste completo às duas fendas (mesmo modelo e janela que a p3) ----------
win = (x > 300) & (x < 820); q0 = P3['C_ajuste_2fendas']
def duas(xx, A1, A2, a1, a2, x0, dd, phi, g, b):
    w = (xx - x0)*PX/(LAM*F3); s1 = np.sinc(a1*w); s2 = np.sinc(a2*w)
    return A1*s1**2 + A2*s2**2 + 2*g*np.sqrt(abs(A1*A2))*s1*s2*np.cos(2*np.pi*dd*w + phi) + b
def gamma_ajuste(I):
    melhor = None; k = P3['C_uma_fenda']
    for phi0 in np.linspace(-np.pi, np.pi, 12, endpoint=False):
        try:
            p, sp, chi, _ = ajuste(duas, x[win], I[win], np.ones(win.sum()), [k['d']['A'], k['e']['A'], k['d']['a_um']*1e-6,
                                   k['e']['a_um']*1e-6, c0, q0['d_mm']*1e-3, phi0, 0.97, 0])
            if melhor is None or chi < melhor[1]: melhor = (p, chi)
        except Exception: pass
    return float(abs(melhor[0][7]))
Im = np.mean(perfis, 0); _, Em, Cm = takeda(Im, f0m); fase = np.unwrap(np.angle(Cm))
Idp, Iep = np.clip(Ids, 0, None), np.clip(Ies, 0, None)
sint = lambda ph: Idp + Iep + 2*np.sqrt(Idp*Iep)*np.cos(2*np.pi*f0m*(x - c0) + ph)
j = np.abs(x - c0) <= 60; reta = np.polyfit(x[j], fase[j], 1, w=Em[j]); desv = np.degrees(fase[j] - np.polyval(reta, x[j]))
R['ajuste_2fendas'] = dict(gamma_media=q0['gamma'], gamma_foto_a_foto=[gamma_ajuste(I) for I in perfis],
                           gamma_sintetico_1_fase_constante=gamma_ajuste(sint(0)), gamma_sintetico_1_fase_medida=gamma_ajuste(sint(np.angle(Cm))),
                           desvio_fase_60px_deg=[float(desv.min()), float(desv.max())])

# ---------- 6. r, V_bal e alfa na janela de V ----------
P4 = {m['versao']: m for m in json.load(open('resultados/res_p4.json'))['marcacao']}; R['marcacao_janela_V'] = {}
for v, f90, fref, fd, fe in (('v1', '90g_exp2500_1', 'semPol_exp15000_1', 'soDir_exp2500_1', 'soEsq_exp2500_1'),
                             ('v5b', '90g_exp3000_5b', 'semPol_exp15000_5', 'soDir_exp250_5b', 'soEsq_exp3000_5b'),
                             ('v6', '90g_exp1000_6', 'semPol_exp15000_5', 'soDir_exp1000_6', 'soEsq_exp1000_6'),
                             ('v7', '90g_exp1000_7', 'semPol_exp15000_5', 'soDir_exp1000_7', 'soEsq_exp1000_7')):
    n = lambda t: f'fendas_s4_{t}.png'; t = lambda nome: 1/float(re.search(r'exp(\d+)', nome).group(1))
    f0 = visibilidade(perfil(img(n(fref)))[0])[1]; I, _, yy, _ = perfil(img(n(f90))); V, _, c, *_ = visibilidade(I, f0)
    S, sS = [], []
    for g in (fd, fe):
        J = perfil(L(n(g)), yy)[0][np.abs(x - c) <= 60]; S.append(J.sum()/t(g)); sS.append(np.sqrt(np.sum(ruido_pixel(J)**2/7))/t(g))
    r = S[0]/S[1]; sr = r*np.hypot(sS[0]/S[0], sS[1]/S[1]); vb = 2*np.sqrt(r)/(1 + r); svb = abs(2*np.sqrt(r+sr)/(1+r+sr) - vb)
    e = V/vb; se = e*np.hypot(P4[v]['sV']/V, svb/vb)
    R['marcacao_janela_V'][v] = dict(r=r, s_r=sr, V_bal=vb, alfa_deg=np.degrees(np.arccos(e)), s_alfa_deg=np.degrees(se/np.sqrt(1 - e**2)))

# ---------- 7. variância entre fotos repetidas ----------
sub_ = np.array([img(f) for f in fsC])[:, 480:650, 300:850]; mu = sub_.mean(0); var = sub_.var(0, ddof=1); gy, gx = np.gradient(mu)
m = mu > 5; M = np.c_[np.ones(m.sum()), mu[m], gx[m]**2, gy[m]**2]; coef = np.linalg.lstsq(M, var[m], rcond=None)[0]
k = (mu > 80) & (mu < 120); q = np.quantile(np.abs(gx[k]), [.25, .75])
R['variancia'] = dict(declive_em_I_sem_movimento=coef[1], var_plano_80_120=var[k][np.abs(gx[k]) < q[0]].mean(),
                      var_inclinado_80_120=var[k][np.abs(gx[k]) > q[1]].mean())

# ---------- 8. fase das franjas ao repor o analisador no mesmo ângulo (pares da sessão 5) ----------
f5 = 1/json.load(open('resultados/res_p5.json'))['referencia']['periodo_px']; R['fase_mesmo_angulo'] = {}
for g, fs in (('35', ['alt_035deg_A', 'soma2_A1_35', 'soma2_A2', 'soma2_A3']), ('-55', ['alt_-055deg_A', 'soma2_B1_-55', 'soma2_B2', 'soma2_B3'])):
    h = [visibilidade(perfil(img(f'fendas_s5_{f}.png'))[0], f5, centro=720) for f in fs]; ph = np.degrees(np.unwrap([w_[5] for w_ in h]))
    R['fase_mesmo_angulo'][g] = dict(fase_deg=[float(v) for v in ph - ph[0]], amplitude_deg=float(np.ptp(ph)), V=[float(w_[0]) for w_ in h])
json.dump(R, open('resultados/res_p8.json', 'w'), indent=1, default=float)
print(json.dumps(R, indent=1, default=lambda v: round(float(v), 4)))
