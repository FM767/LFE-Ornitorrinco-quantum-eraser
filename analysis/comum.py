"""Funções comuns da análise (borracha quântica clássica, LFE)."""
import numpy as np, json, re, glob, os
from PIL import Image
from scipy import optimize
LAM = 632.8e-9          # m, He-Ne (exato para efeitos práticos)
F3, SF3 = 0.100, 0.001  # m, lente de Fourier: nominal e incerteza assumida (1 %)
PX = 4.8e-6             # m, píxel DMK 33UP1300 (ficha técnica)
AQUI = os.path.dirname(os.path.abspath(__file__))
FOT = os.path.normpath(os.path.join(AQUI, '..', 'data'))   # pasta com as fotos

def procura(padrao):
    """Procura fotos por nome (com * ) em todas as subpastas, exceto _descartadas e 7_analise."""
    hits = [h for h in glob.glob(os.path.join(FOT, '**', padrao), recursive=True)
            if '_descartadas' not in h and '7_analise' not in h]
    return sorted(hits)
BARRA = (slice(965, 1024), slice(0, 235))   # barra "200 px" gravada nas imagens

def img(nome):
    h = procura(os.path.basename(nome))
    if len(h) != 1: raise FileNotFoundError(f'{nome}: {len(h)} ficheiros encontrados')
    return np.asarray(Image.open(h[0])).astype(float)

def mascara(a):
    b = a.copy(); b[BARRA] = np.nan; return b

def linha_principal(a):
    return int(np.argmax(np.nan_to_num(mascara(a))[:950, 250:1100].sum(1)))

def perfil(a, y0=None, h=3):
    """Perfil I(x): média de 2h+1 linhas centradas na faixa, menos o fundo local
    (mediana das zonas laterais x<150 e x>1130 nas mesmas linhas). Devolve I, sigma_I, y0, fundo."""
    if y0 is None: y0 = linha_principal(a)
    band = a[y0-h:y0+h+1]
    lat = np.r_[band[:, 20:150].ravel(), band[:, 1130:1260].ravel()]
    B = np.median(lat)
    I = band.mean(0) - B
    sI = band.std(0, ddof=1) / np.sqrt(band.shape[0])
    return I, sI, y0, B

def takeda(I, f0=None):
    """Método de Fourier: separa envelope E(x) (DC) e termo de franjas C(x) (banda à volta de f0)."""
    n = len(I); x = np.arange(n); F = np.fft.fft(I); fr = np.fft.fftfreq(n)
    if f0 is None:
        # frequência das franjas = centróide de |F|^2 na banda lateral (k/2 a 3k/2).
        # A banda lateral é a correlação cruzada das duas fendas: com larguras diferentes tem topo plano
        # (trapézio) e a interpolação parabólica do máximo enviesava o período em +1,3 %; o centróide não.
        A = np.abs(F[:n//2]); k = np.argmax(A[20:300]) + 20
        b = np.arange(int(round(k/2)), int(round(1.5*k)) + 1); P = A[b]**2; f0 = np.sum(b*P)/np.sum(P)/n
    w = 0.5*f0
    E = np.real(np.fft.ifft(F*(np.abs(fr) < w)))
    C = np.fft.ifft(F*((fr > f0-w) & (fr < f0+w))) * np.exp(-2j*np.pi*f0*x)
    return f0, E, C

def periodo_fase(I, f0, centro, meia=60):
    """Verificação independente do período: declive da fase de C(x) (com a portadora) em ±meia px, pesado pelo envelope."""
    _, E, C = takeda(I, f0); x = np.arange(len(I)); sel = np.abs(x - centro) <= meia
    p = np.polyfit(x[sel], np.unwrap(np.angle(C))[sel], 1, w=E[sel]); return 1/(f0 + p[0]/(2*np.pi))

def visibilidade(I, f0=None, meia=60, centro=None):
    """V média ponderada pelo envelope numa janela ±meia px à volta do pico do envelope; devolve V, f0, centro, V(x), fase(x)."""
    f0, E, C = takeda(I, f0)
    x = np.arange(len(I)); c = int(np.argmax(E)) if centro is None else centro
    sel = np.abs(x - c) <= meia
    Vx = 2*np.abs(C)/np.maximum(E, 1e-9)
    V = np.sum(Vx[sel]*E[sel]) / np.sum(E[sel])          # média de V(x) pesada pelo envelope
    Cw = np.sum(C[sel]*E[sel]) / np.sum(E[sel])           # fase média das franjas na janela
    return V, f0, c, Vx, np.angle(C), np.angle(Cw), E

def mc_visibilidade(I, sig, n=200, f0=None, centro=None, seed=0):
    """Incerteza de V por Monte Carlo: soma ruído gaussiano sigma(x) ao perfil e recalcula."""
    rng = np.random.default_rng(seed); vs = []
    for _ in range(n):
        vs.append(visibilidade(I + rng.normal(0, 1, len(I))*sig, f0=f0, centro=centro)[0])
    return np.std(vs, ddof=1)

def ajuste(f, x, y, sy, p0, **kw):
    """Mínimos quadrados ponderados; devolve p, sp (escalado por sqrt(chi2_red) se chi2_red>1), chi2_red, ngl."""
    p, cov = optimize.curve_fit(f, x, y, p0=p0, sigma=sy, absolute_sigma=True, maxfev=50000, **kw)
    r = (y - f(x, *p))/sy; ngl = len(x) - len(p); chi = np.sum(r**2)/max(ngl, 1)
    sp = np.sqrt(np.diag(cov)) * (np.sqrt(chi) if chi > 1 else 1)
    return p, sp, chi, ngl

def ruido_pixel(I):
    """Modelo de ruído por píxel (calibrado com 3 fotos repetidas): sigma^2 = a + g*I + c*I^2."""
    P = json.load(open(os.path.join(AQUI, 'resultados', 'ruido.json')))
    return np.sqrt(np.clip(P['a'] + P['g']*np.clip(I, 0, None) + P['c']*np.clip(I, 0, None)**2, 1e-6, None))
