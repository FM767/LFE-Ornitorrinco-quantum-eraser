"""Números do relatório que não saem de p1–p9 (correr depois de p1–p9).
1. d nas várias alturas das fendas.  2. Marcação M1–M8: r, V_bal e alfa em ±60 px (Tabela da marcação).
3. Borracha: razão de fluxos, picos, saturação, movimento vertical da faixa, V/V_modelo perto dos máximos.
4. Repetição do mesmo ângulo do analisador (35° e -55°).  5. Foco: gaussianas 2D com janelas e pesos diferentes.
6. Coerência: escolha do fundo, darks, fase das franjas; ajuste completo num padrão sintético com gamma = 1.
7. Malus só com a 1.ª metade dos ângulos.  8. Darks foto a foto.  9. Dispersão do fluxo entre fotos repetidas.
"""
from comum import *
R = {}; x = np.arange(1280)
P1, P2, P3, P5 = (json.load(open(f'resultados/res_p{i}.json')) for i in (1, 2, 3, 5))
def L(n):
    a = img(n).copy(); a[BARRA] = np.median(a); return a
texp = lambda n: 1/float(re.search(r'exp(\d+)', n).group(1))
d_mm = lambda I: LAM*F3*visibilidade(I)[1]/PX*1e3
dang = lambda a, b: float(np.degrees(np.angle(np.exp(1j*(a-b)))))

# ---------- 1. d nas várias alturas ----------
g = {'s3_posicao_inicial': [f'fendas_s3_semPol_exp6949_0{i}.png' for i in (1, 2, 3)],
     's3_posicao_C': [f'fendas_s3_semPol_C_exp6949_0{i}.png' for i in (1, 2, 3)],
     's5': ['fendas_s5_exp1000_9.png']}
g.update({k[:-4]: [k] for k in P3['s4_referencias']})
R['d_mm'] = {k: float(np.mean([d_mm(perfil(img(f))[0]) for f in v])) for k, v in g.items()}
R['d_mm_min_max'] = [min(R['d_mm'].values()), max(R['d_mm'].values())]

# ---------- 2. marcação ----------
M = {'M2': ('fendas_s4_90g_exp2500_1.png', 'fendas_s4_semPol_exp15000_1.png', 'fendas_s4_soDir_exp2500_1.png', 'fendas_s4_soEsq_exp2500_1.png'),
     'M4': ('fendas_s4_90g_exp3000_5b.png', 'fendas_s4_semPol_exp15000_5.png', 'fendas_s4_soDir_exp250_5b.png', 'fendas_s4_soEsq_exp3000_5b.png'),
     'M5': ('fendas_s4_90g_exp1000_6.png', 'fendas_s4_semPol_exp15000_5.png', 'fendas_s4_soDir_exp1000_6.png', 'fendas_s4_soEsq_exp1000_6.png'),
     'M6': ('fendas_s4_90g_exp1000_7.png', 'fendas_s4_semPol_exp15000_5.png', 'fendas_s4_soDir_exp1000_7.png', 'fendas_s4_soEsq_exp1000_7.png')}
R['marcacao'] = {}
for m, (mk, ref, fd, fe) in M.items():
    f0 = visibilidade(perfil(img(ref))[0])[1]; Im, _, ym, _ = perfil(img(mk)); V, _, c, *_ = visibilidade(Im, f0)
    s = slice(c-60, c+61); Id, Ie = perfil(L(fd), ym)[0], perfil(L(fe), ym)[0]   # mesmas linhas e mesmo centro da foto marcada
    Sd, Se = Id[s].sum(), Ie[s].sum(); r = (Sd/texp(fd))/(Se/texp(fe))
    sr = r*np.hypot(np.sqrt((ruido_pixel(Id[s])**2).sum()/7)/Sd, np.sqrt((ruido_pixel(Ie[s])**2).sum()/7)/Se)
    Vb = 2*np.sqrt(r)/(1+r); sVb = abs((1-r)/(np.sqrt(r)*(1+r)**2))*sr; q = V/Vb
    sV = mc_visibilidade(Im, ruido_pixel(Im)/np.sqrt(7), f0=f0, centro=c); sq = q*np.hypot(sV/V, sVb/Vb)
    R['marcacao'][m] = dict(V=V, r=r, s_r=sr, V_bal=Vb, alfa_deg=float(np.degrees(np.arccos(q))), s_alfa_deg=float(np.degrees(sq/np.sqrt(1-q**2))),
                            V_so_direita=visibilidade(perfil(L(fd))[0], f0)[0], V_so_esquerda=visibilidade(perfil(L(fe))[0], f0)[0])
Vb2 = R['marcacao']['M2']['V_bal']; R['marcacao']['M2']['alfa_min_se_V_menor_0.03'] = float(np.degrees(np.arccos(0.03/Vb2)))

# ---------- 3. borracha ----------
R['borracha'] = {}; picos_todas = []; nsat = 0
for tag, nome in (('8', 'Series 1'), ('9', 'Series 2'), ('10', 'Series 3')):
    b = P5['borracha_v'+tag]; pts = b['pontos']; y = [p['linha'] for p in pts]
    pic = [float(img(os.path.basename(f))[int(l)-3:int(l)+4, 250:1150].max()) for f, l in
           zip(sorted(procura(f'fendas_s5_borracha_*deg_{tag}.png'), key=lambda f: int(re.search(r'_(-?\d+)deg', f).group(1))), y)]
    picos_todas += pic; nsat += sum(p['sat'] > 0 for p in pts); best = None
    for A1, A2 in ((b['r'], 1), (1, b['r'])):      # o JSON guarda r = fraca/forte: escolhe-se a atribuição que ajusta melhor
        th = np.array([p['theta'] for p in pts]); c1, c2 = np.cos(np.radians(th-b['eixo1'])), np.cos(np.radians(th-b['eixo2']))
        Vm = 2*np.sqrt(A1*A2)*np.abs(c1*c2)/(A1*c1**2+A2*c2**2); V = np.array([p['V'] for p in pts])
        e = np.sum((V-b['gamma']*Vm)**2)
        if best is None or e < best[0]: best = (e, V, Vm)
    _, V, Vm = best; q = (V/Vm)[Vm > 0.8]
    R['borracha'][nome] = dict(fluxo_max_min=b['fluxo_max_min'], s_fluxo_max_min=b['fluxo_max_min']*0.03*np.sqrt(2),
                               movimento_vertical_px=max(y)-min(y), V_sobre_modelo_gamma1=[float(q.min()), float(q.max())],
                               fase_90_menos_fase_m90=abs(dang(np.radians(pts[-1]['fase']), np.radians(pts[0]['fase']))))
R['borracha'].update(pico_min=min(picos_todas), pico_max=max(picos_todas), fotos_com_saturacao=int(nsat))

# ---------- 4. mesmo ângulo do analisador, várias vezes ----------
f0r = visibilidade(perfil(img('fendas_s5_exp1000_9.png'))[0])[1]
rep = {'35': ['fendas_s5_alt_035deg_A.png', 'fendas_s5_soma2_A1_35.png', 'fendas_s5_soma2_A2.png', 'fendas_s5_soma2_A3.png'],
       '-55': ['fendas_s5_alt_-055deg_A.png', 'fendas_s5_soma2_B1_-55.png', 'fendas_s5_soma2_B2.png', 'fendas_s5_soma2_B3.png']}
cc = int(np.argmax(np.mean([takeda(perfil(img(f))[0], f0r)[1] for v in rep.values() for f in v], 0)))
R['repeticao'] = {}
for k, v in rep.items():
    z = [visibilidade(perfil(img(f))[0], f0r, centro=cc) for f in v]; ph = [q[5] for q in z]
    dm = max(abs(dang(a, b)) for a in ph for b in ph)
    R['repeticao'][k] = dict(V=[q[0] for q in z], dfase_max_deg=dm, desvio_px=dm/360/f0r,
                             saturados=[int((img(f)[(l := perfil(img(f))[2])-3:l+4, 250:1150] >= 250).sum()) for f in v])
R['repeticao']['55_saturados'] = int((lambda a, l: (a[l-3:l+4, 250:1150] >= 250).sum())(img('fendas_s5_alt_055deg_A.png'), perfil(img('fendas_s5_alt_055deg_A.png'))[2]))

# ---------- 5. foco ----------
fw = {}
for nome in ('foco_2xnd3.0_noite.png', 'foco_s3_ref_01.png'):
    a = img(nome); b = np.nan_to_num(mascara(a))[:960]; y0, x0 = np.unravel_index(np.argmax(b), b.shape); out = []
    for w in (8, 10, 12, 16, 20):
        for pesos in ('iguais', 'ruido'):
            sub = a[y0-w:y0+w+1, x0-w:x0+w+1] - np.median(a[:960]); Y, X = np.mgrid[-w:w+1, -w:w+1]
            sg = np.ones_like(sub) if pesos == 'iguais' else ruido_pixel(sub)
            G = lambda XY, A, u, v, sx, sy, b: A*np.exp(-((XY[0]-u)**2/(2*sx**2)+(XY[1]-v)**2/(2*sy**2)))+b
            p, *_ = ajuste(G, (X.ravel(), Y.ravel()), sub.ravel(), sg.ravel(), [sub.max(), 0, 0, 3.5, 3.5, 0])
            out.append(2.35482*0.5*(abs(p[3])+abs(p[4]))*PX*1e6)
    fw[nome] = dict(media_um=float(np.mean(out)), dp_um=float(np.std(out, ddof=1)), min_um=min(out), max_um=max(out))
R['foco_FWHM'] = fw

# ---------- 6. coerência ----------
c0, y0 = P3['C_fourier']['centro'], P3['C_fourier']['y0']; f0m = 1/P3['C_fourier']['periodo_px']
fsC = g['s3_posicao_C']; side = np.r_[np.arange(20, 150), np.arange(1130, 1260)]
Ip = [perfil(img(f))[0] for f in fsC]; Id, Ie = perfil(L('fendas_s3_C_so1d_exp6949.png'), y0)[0], perfil(L('fendas_s3_C_so1e_exp6949.png'), y0)[0]
sm = lambda v: np.convolve(v, np.ones(19)/19, 'same')
pt = P3['coerencia']['pontos']; xi = np.array([p['x'] for p in pt]); sy = np.array([p['sV'] for p in pt]); sx = np.array([p['sVp'] for p in pt])
def gamma(Is, A, B):
    Vx = np.mean([visibilidade(I, f0m, centro=c0)[3] for I in Is], 0)
    Vp = 2*np.sqrt(np.clip(sm(A)*sm(B), 0, None))/np.maximum(sm(A)+sm(B), 1e-9); k = 1.0
    for _ in range(5): (k,), *_ = ajuste(lambda v, kk: kk*v, Vp[xi], Vx[xi], np.hypot(sy, k*sx), [1.0])
    return float(k)
def bruto(a, y):   # perfil sem subtrair fundo + média e mediana dos lados
    band = a[y-3:y+4]; lat = band[:, side]; return band.mean(0), lat.mean(), np.median(lat)
B3 = [bruto(img(f), perfil(img(f))[2]) for f in fsC]; Bd, Be = bruto(L('fendas_s3_C_so1d_exp6949.png'), y0), bruto(L('fendas_s3_C_so1e_exp6949.png'), y0)
g_med = gamma([b[0]-b[2] for b in B3], Bd[0]-Bd[2], Be[0]-Be[2]); g_mean = gamma([b[0]-b[1] for b in B3], Bd[0]-Bd[1], Be[0]-Be[1])
Dk = np.mean([img(f'dark_s3_exp6000_0{i}.png') for i in (1, 2, 3)], 0)[y0-20:y0+21]
exc = float(Dk[:, c0-100:c0+101].mean() - Dk[:, side].mean())
R['coerencia'] = dict(gamma_fundo_mediana=g_med, gamma_fundo_media=g_mean, excesso_centro_dark=exc,
                      gamma_media_e_dark=gamma([b[0]-b[1]-exc for b in B3], Bd[0]-Bd[1]-exc, Be[0]-Be[1]-exc))
asas = {k: float(np.median((lambda q: q['A']*np.sinc(q['a_um']*1e-6*(x-q['x0'])*PX/(LAM*F3))**2)(P3['C_uma_fenda'][k])[side])) for k in 'de'}
R['coerencia']['asas_sinc2_contagens'] = asas['d'] + asas['e']
R['coerencia']['mediana_menos_media_lados'] = float(np.mean([b[2]-b[1] for b in B3]))
# fase das franjas (C(x) com portadora no período do ajuste completo) face ao centro
f_fit = 1/P3['C_fourier']['periodo_ajuste_px']; I3 = np.mean(Ip, 0); _, E3, C3 = takeda(I3, f0m)
ph = np.degrees(np.unwrap(np.angle(C3*np.exp(2j*np.pi*(f0m - f_fit)*x)))); ph -= np.average(ph[c0-60:c0+61], weights=E3[c0-60:c0+61])
R['coerencia'].update(fase_max_60px=float(np.abs(ph[c0-60:c0+61]).max()), fase_max_100px=float(np.abs(ph[c0-100:c0+101]).max()))
u = lambda xx, xc: (xx-xc)*PX/(LAM*F3)
def duas(xx, A1, A2, a1, a2, xc, dd, phi, gg, b):
    s1, s2 = np.sinc(a1*u(xx, xc)), np.sinc(a2*u(xx, xc))
    return A1*s1**2 + A2*s2**2 + 2*gg*np.sqrt(abs(A1*A2))*s1*s2*np.cos(2*np.pi*dd*u(xx, xc)+phi) + b
w = (x > 300) & (x < 820); q = P3['C_ajuste_2fendas']; ud, ue = P3['C_uma_fenda']['d'], P3['C_uma_fenda']['e']
def completo(I):
    best = None
    for ph0 in np.linspace(-np.pi, np.pi, 8, endpoint=False):
        try: p, _, chi, _ = ajuste(duas, x[w], I[w], np.ones(w.sum()), [ud['A'], ue['A'], ud['a_um']*1e-6, ue['a_um']*1e-6, c0, q['d_mm']*1e-3, ph0, .97, 0])
        except Exception: continue
        if best is None or chi < best[1]: best = (p, chi)
    return abs(float(best[0][7]))   # o sinal de gamma é degenerado com phi -> phi + 180°
Ids, Ies = np.clip(sm(Id), 0, None), np.clip(sm(Ie), 0, None)
sint = lambda fase: Ids + Ies + 2*np.sqrt(Ids*Ies)*np.cos(2*np.pi*f_fit*(x-c0) + np.radians(fase))
R['ajuste_completo'] = dict(gamma_por_foto=[completo(I) for I in Ip], gamma_imagem_media=completo(I3),
                            gamma_sintetico_fase_constante=completo(sint(0*x)), gamma_sintetico_fase_medida=completo(sint(np.where(np.abs(x-c0) < 200, ph, 0))))

# luz difratada nos lados: linhas da faixa menos linhas afastadas (mesmas colunas, mesma foto), corrigido com os darks
def lados(a, y):
    fora = np.r_[np.arange(y-160, y-100), np.arange(y+101, y+161)]
    return a[y-3:y+4][:, side].mean() - a[fora][:, side].mean()
dk = [img(f'dark_s3_exp6000_0{i}.png') for i in (1, 2, 3)]; ys = [perfil(img(f))[2] for f in fsC]
v = [lados(img(f), y) - np.mean([lados(k, y) for k in dk]) for f, y in zip(fsC, ys)]
R['coerencia'].update(luz_difratada_lados=float(np.mean(v)), s_luz_difratada_lados=float(np.std(v, ddof=1)/np.sqrt(3)))
# enviesamento da parábola no máximo da FFT (duas fendas retangulares com as larguras do ajuste), para vários períodos
def f_par(I):
    A = np.abs(np.fft.fft(I)[:640]); k = np.argmax(A[20:300]) + 20; y1, y2, y3 = A[k-1:k+2]; return (k + 0.5*(y1-y3)/(y1-2*y2+y3))/1280
ep, ec = [], []
for Lp in np.arange(17.8, 19.2, 0.02):
    I = duas(x, 1, q['razao_A'], q['a1_um']*1e-6, q['a2_um']*1e-6, c0, LAM*F3/(Lp*PX), 0, 0.97, 0); ep.append(100*(1/f_par(I)/Lp-1)); ec.append(100*(1/takeda(I)[0]/Lp-1))
R['parabola_erro_pct'] = [min(ep), max(ep)]; R['centroide_erro_pct'] = [min(ec), max(ec)]
R['parabola_erro_dados_pct'] = float(100*(np.mean([1/f_par(I) for I in Ip])*f0m - 1))

# ---------- 7. Malus, 1.ª metade ----------
m = P2['malus']['pontos']; T = np.array([[p['theta'], p['S'], p['sS']] for p in m]); T = T[T[:, 0] <= 105]
f = lambda t, A, t0, C: A*np.cos(np.radians(t-t0))**2 + C; p = np.array([P2['malus']['A'], P2['malus']['theta0'], P2['malus']['C']])
for _ in range(6): p, _, chi, ngl = ajuste(f, T[:, 0], T[:, 1], np.hypot(T[:, 2], p[0]*np.sin(np.radians(2*(T[:, 0]-p[1])))*np.radians(1)), p)
R['malus_primeira_metade'] = dict(theta0=float(p[1] % 180), chi2r=float(chi), ngl=int(ngl))

# ---------- 8 e 9. darks e fluxo ----------
R['darks'] = {k: [float(np.nanmean(mascara(img(f))[:960])) for f in v] for k, v in
              (('noite_6000', [f'dark_s2_exp6000_0{i}.png' for i in range(1, 6)]), ('dia_6000', [f'dark_s3_exp6000_0{i}.png' for i in (1, 2, 3)]),
               ('dia_500', [f'dark_s5_exp500_0{i}.png' for i in (1, 2)]), ('dia_100', [f'dark_s3_exp100_0{i}.png' for i in (1, 2)]))}
R['fluxo_repetidas_pct'] = {k: float(100*np.std(F, ddof=1)/np.mean(F)) for k, F in
                            ((k, [perfil(img(f))[0][250:1150].sum() for f in g[k]]) for k in ('s3_posicao_inicial', 's3_posicao_C'))}
json.dump(R, open('resultados/res_p10.json', 'w'), indent=1, default=float)
print(json.dumps(R, indent=1, default=float))
