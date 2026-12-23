from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = {}
def tempo(nome):
    m = re.search(r'exp(\d+)', nome); return 1/float(m.group(1))
def flux_t(nome, y0):
    a = img(nome).copy(); a[BARRA] = np.median(a); I, sI, _, _ = perfil(a, y0)
    s = I[250:1150].sum(); es = np.sqrt(np.sum((ruido_pixel(I[250:1150])/np.sqrt(7))**2))
    return s/tempo(nome), es/tempo(nome)
def Vbal(r): return 2*np.sqrt(r)/(1+r)
versoes = [  # nome, ficheiro cruzado, referência, (só dir, só esq) ou None
    ('s4 «90g_3»', 'fendas_s4_exp1200_90g_3.png', 'fendas_s4_semPol_exp10000_3.png', None),
    ('v1', 'fendas_s4_90g_exp2500_1.png', 'fendas_s4_semPol_exp15000_1.png', ('fendas_s4_soDir_exp2500_1.png', 'fendas_s4_soEsq_exp2500_1.png')),
    ('v4', 'fendas_s4_90g_exp3000_4.png', 'fendas_s4_semPol_exp15000_4.png', None),
    ('v5b', 'fendas_s4_90g_exp3000_5b.png', 'fendas_s4_semPol_exp15000_5.png', ('fendas_s4_soDir_exp250_5b.png', 'fendas_s4_soEsq_exp3000_5b.png')),
    ('v6', 'fendas_s4_90g_exp1000_6.png', 'fendas_s4_semPol_exp15000_5.png', ('fendas_s4_soDir_exp1000_6.png', 'fendas_s4_soEsq_exp1000_6.png')),
    ('v7', 'fendas_s4_90g_exp1000_7.png', 'fendas_s4_semPol_exp15000_5.png', ('fendas_s4_soDir_exp1000_7.png', 'fendas_s4_soEsq_exp1000_7.png')),
]
tab = []
for nome, f90, fref, so in versoes:
    a = img(f90); I, sI, y0, _ = perfil(a)
    Ir, _, yr, _ = perfil(img(fref)); V0, f0r, cr, *_ = visibilidade(Ir)
    V, _, c, *_ = visibilidade(I, f0r)
    sV = mc_visibilidade(I, ruido_pixel(I)/np.sqrt(7), f0=f0r, centro=c)
    sV0 = mc_visibilidade(Ir, ruido_pixel(Ir)/np.sqrt(7), f0=f0r, centro=cr)
    d = dict(versao=nome, V=V, sV=sV, V0=V0, sV0=sV0, reducao=V/V0, sreducao=V/V0*np.hypot(sV/V, sV0/V0))
    if so:
        Fd, eFd = flux_t(so[0], y0); Fe, eFe = flux_t(so[1], y0)
        r = Fd/Fe; sr = r*np.hypot(eFd/Fd, eFe/Fe); r_ = min(r, 1/r)
        vb = Vbal(r_); svb = abs(Vbal(r_*(1+sr/r)) - vb)
        e12 = V/vb; se12 = e12*np.hypot(sV/V, svb/vb)
        alfa = np.degrees(np.arccos(min(e12, 1))); salfa = np.degrees(se12/np.sqrt(max(1-e12**2, 1e-9)))
        d.update(razao_dir_esq=r, s_razao=sr, Vmax_recuperavel=vb, s_Vmax=svb, prod_escalar=e12, s_prod_escalar=se12, alfa_deg=alfa, s_alfa_deg=salfa)
    tab.append(d)
R['marcacao'] = tab
# ---------- figura da marcação ----------
fig, ax = plt.subplots(figsize=(6.4, 3.6))
lab = [f'M{i+1}' for i in range(len(tab))]; xx = np.arange(len(tab))   # M1 = primeira montagem da s4, M2 = v1, M3 = v4, M4 = v5b, M5 = v6, M6 = v7
ax.bar(xx-0.18, [d['V0'] for d in tab], 0.36, yerr=[d['sV0'] for d in tab], color='0.75', label='V₀ without the pieces')
ax.bar(xx+0.18, [d['V'] for d in tab], 0.36, yerr=[d['sV'] for d in tab], color='C0', label='V with crossed pieces')
ax.axhline(R_folha := json.load(open('resultados/res_p2.json'))['folha']['Vres'], ls=':', c='k', lw=.8, label='upper bound from the sheet leakage (2√ε)')
ax.set_xticks(xx); ax.set_xticklabels(lab); ax.set_ylabel('visibility'); ax.set_ylim(0, 1.3); ax.set_yticks([0,0.2,0.4,0.6,0.8,1.0]); ax.legend(fontsize=6.5, loc='upper center', ncol=3)
ax.set_title('Path marking: visibility without and with crossed polarizers', fontsize=10)
plt.tight_layout(); plt.savefig('figuras/fig_marcacao.png', dpi=140); plt.close()
json.dump(R, open('resultados/res_p4.json', 'w'), indent=1, default=float)
print(json.dumps({'marcacao': tab}, indent=1, default=lambda v: round(float(v), 4)))
