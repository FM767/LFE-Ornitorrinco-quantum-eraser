"""Leitura «à mão» de uma foto (Fig. do apêndice): máximos e mínimos, 10 períodos, V pela definição, e FWHM do foco.
Tudo calculado a partir das fotos, para ser reproduzível."""
from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = {}
# ---------- (a) perfil da fenda dupla, sessão 3, posição C (média de 3 fotos) ----------
fsC = [f'fendas_s3_semPol_C_exp6949_0{i}.png' for i in (1, 2, 3)]
I = perfil(np.mean([img(f) for f in fsC], 0))[0]
P0 = 1/visibilidade(I)[1]                       # período aproximado, só para procurar os extremos
c = int(np.argmax(I))                           # máximo central = píxel mais brilhante
def extremo(x0, fun):                           # píxel mais brilhante (ou mais escuro) a menos de 1/3 de período de x0
    j0 = int(round(x0)); h = int(P0/3); w = I[j0-h:j0+h+1]; return j0 - h + int(fun(w))
maxs = {k: extremo(c + k*P0, np.argmax) for k in range(-7, 9)}
mins = {k: extremo(c + (k+0.5)*P0, np.argmin) for k in range(-7, 8)}
x1, x2 = maxs[-5], maxs[5]
vao = x2 - x1; s_vao = 1.0                      # cada máximo lido ao píxel (±0,5 px): ±1 px no vão (pior caso)
L = vao/10; sL = s_vao/10
Imax = I[c]; Imin = 0.5*(I[mins[-1]] + I[mins[0]])   # mínimos dos dois lados da franja central
V = (Imax - Imin)/(Imax + Imin)
R['a'] = dict(maximo_central_px=c, max_menos5_px=x1, max_mais5_px=x2, dez_periodos_px=int(vao), s_dez_periodos_px=s_vao,
              periodo_px=L, s_periodo_px=sL, d_mm=LAM*F3/(L*PX)*1e3, sd_mm=LAM*F3/(L*PX)*1e3*np.hypot(sL/L, SF3/F3),
              Imax=float(Imax), Imin=float(Imin), V_mao=float(V))
# ---------- (b) uma linha de píxeis através do foco (sessão 3) ----------
a = img('foco_s3_ref_01.png'); b = np.nan_to_num(mascara(a))[:960]; y, xm = np.unravel_index(np.argmax(b), b.shape)
row = a[y, xm-15:xm+16] - np.median(a[:960]); xr = np.arange(-15, 16); hm = row.max()/2
def cruza(lado):                                # interpolação linear do ponto onde a linha passa por metade do pico
    k = 15
    while 0 < k < 30 and row[k + lado] >= hm: k += lado
    j = k + lado; return xr[k] + (xr[j]-xr[k])*(row[k]-hm)/(row[k]-row[j])
fw = cruza(1) - cruza(-1)
R['b'] = dict(pico=float(row.max()), metade=float(hm), FWHM_px=float(fw), FWHM_um=float(fw*PX*1e6))
# ---------- figura ----------
fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.2, 4.6), gridspec_kw={'width_ratios': [2.25, 1]})
x = np.arange(len(I)); s = (x >= c-142) & (x <= c+163)
ax.plot(x[s], I[s], '.-', c='0.3', ms=2.5, lw=1)
km = [k for k in maxs if s[maxs[k]]]; kn = [k for k in mins if s[mins[k]]]
ax.plot([maxs[k] for k in km], [I[maxs[k]] for k in km], 'v', c='C0', ms=7, label='maxima')
ax.plot([mins[k] for k in kn], [I[mins[k]] for k in kn], '^', c='C3', ms=7, label='minima')
ax.annotate('', (x1, -14), (x2, -14), arrowprops=dict(arrowstyle='<->', color='C2', lw=1.3))
ax.text((x1+x2)/2, -24, f'10 periods: {vao} px  →  Λ = {L:.1f} ± {sL:.1f} px', color='C2', ha='center', va='top', fontsize=9)
ax.annotate('', (maxs[0], 180), (maxs[1], 180), arrowprops=dict(arrowstyle='<->', color='C0'))
ax.text(maxs[1]+5, 180, f'Λ = 1 period ≈ {P0:.0f} px', color='C0', va='center', fontsize=9)
ax.plot([c-80, c], [Imax, Imax], '--', c='C0', lw=0.8); ax.text(c-82, Imax, f'I_max = {Imax:.0f}', color='C0', ha='right', va='center', fontsize=9)
ax.annotate(f'I_min ≈ {Imin:.0f}', (mins[0], I[mins[0]]), (mins[0]+50, 40), color='C3', fontsize=9, arrowprops=dict(arrowstyle='->', color='C3', lw=0.8))
ax.text(0.015, 0.95, f'V = (I_max − I_min)/(I_max + I_min) = ({Imax:.0f} − {Imin:.0f})/({Imax:.0f} + {Imin:.0f}) = {V:.2f}',
        transform=ax.transAxes, fontsize=9, va='top')
ax.set_ylim(-40, 230); ax.legend(fontsize=9, loc='center right')
ax.set_xlabel('position x (pixels; 1 px = 4.8 µm)'); ax.set_ylabel('brightness (counts − background)')
ax.set_title('(a) Fringe profile (session 3, position C; mean of 3 frames)', fontsize=10)
bx.bar(xr, row, width=0.9, color='0.75', edgecolor='0.4', lw=0.4)
bx.axhline(hm, ls='--', c='C1', lw=1); bx.annotate('', (cruza(-1), hm), (cruza(1), hm), arrowprops=dict(arrowstyle='<->', color='C1', lw=1.3))
bx.text(-14.5, hm+4, f'half the peak = {hm:.0f}', color='C1', fontsize=9)
bx.text(6.5, hm*0.55, f'FWHM ≈ {fw:.1f} px\n= {fw*PX*1e6:.0f} µm', color='C1', fontsize=9)
bx.set_xlabel('pixel (relative to the peak)'); bx.set_ylabel('brightness (counts − background)')
bx.set_title('(b) Focus: one row of pixels', fontsize=10)
plt.tight_layout(); plt.savefig('figuras/fig_como_ler.png', dpi=150); plt.close()
json.dump(R, open('resultados/res_p9.json', 'w'), indent=1, default=float)
print(json.dumps(R, indent=1, default=lambda v: round(float(v), 4)))
