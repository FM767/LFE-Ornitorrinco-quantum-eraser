# Figura com recortes da faixa de franjas: (a) sem polarizadores, (b) pedaços cruzados,
# (c) analisador a -45 graus (franjas), (d) analisador a 30 graus (anti-franjas).
from comum import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fs = [('fendas_s3_semPol_C_exp6949_01.png', '(a) no polarizers: fringes, $V=0.97$'),
      ('fendas_s4_90g_exp2500_1.png', '(b) crossed pieces: path marked, $V=0.017$'),
      ('fendas_s5_borracha_-045deg_10.png', r'(c) analyzer at $-45^\circ$: fringes back, $V=0.94$'),
      ('fendas_s5_borracha_030deg_10.png', r'(d) analyzer at $30^\circ$: anti-fringes, $V=0.92$')]
H, W = 13, 230
crops = []
for f, _ in fs:
    a = img(f).copy(); a[BARRA] = np.median(a)
    b = a[:950]; r = int(b[:, 250:1150].mean(1).argmax())
    prof = b[r-3:r+4].mean(0)
    env = np.convolve(prof - np.median(b[:, :120]), np.ones(41)/41, 'same'); c = int(np.argmax(env[200:1100]) + 200)
    crops.append((a, r, c))
# posições dos máximos de (c), para marcar também em (d)
a, r, c = crops[2]; I = a[r-3:r+4, c-W:c+W].mean(0); I = I - I.min()
F = np.fft.rfft(I - I.mean()); f = np.fft.rfftfreq(len(I)); k = np.argmax(np.abs(F[5:])) + 5; f0 = f[k]; ph = np.angle(F[k])
xs = np.arange(len(I)); cs = lambda x: np.cos(2*np.pi*f0*x + ph)
xm = xs[(cs(xs) > cs(xs-1)) & (cs(xs) >= cs(xs+1))]
fig, axs = plt.subplots(4, 1, figsize=(3.4, 1.95), gridspec_kw={'hspace': 0.08})
for i, (ax, (f, lab)) in enumerate(zip(axs, fs)):
    a, r, cc = crops[i]
    if i >= 2: cc = crops[2][2]
    im = a[r-H:r+H+1, cc-W:cc+W] - np.median(a[:, :120]); im = np.clip(im/np.percentile(im, 99.7), 0, 1)**0.8
    ax.imshow(im, cmap='gray', aspect='auto', vmin=0, vmax=1, interpolation='nearest')
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.text(3, 1.5, lab, color='#ffd54a', fontsize=5.6, va='top', ha='left')
    if i >= 2:
        for x in xm: ax.plot([x, x], [2*H, 2*H-5], color='#ff4040', lw=0.6)
plt.savefig('figuras/fig_fotos.png', dpi=400, bbox_inches='tight', pad_inches=0.01, facecolor='black')
print('fig_fotos.png:', len(xm), 'máximos marcados; período', round(1/f0, 2), 'px')
