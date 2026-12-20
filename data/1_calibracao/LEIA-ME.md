# Calibração da câmara e do foco

- **Montagem:** Darks: laser tapado, mesmas definições das medidas (1/6000 s, gama 1, ganho mínimo); `darks/dark_s2_*` à noite (sessão 2), `darks/dark_s3_*` de dia (sessão 3). Foco: sem fendas nem polarizadores, laser → expansor → 2 ND → lente de 100 mm → câmara no foco, 1/6000 s.
- **O que mede:** Fundo médio e ruído de cada píxel; FWHM do foco (gaussiana 2D).
- **Conclusões:** Fundo 6,09 (noite) / 9,34 (dia) contagens a 1/6000 s; ruído temporal 0,31 / 0,68. Foco FWHM = 45 ± 3 µm (9,4 ± 1,0 px), igual nas duas sessões, ~3× o limite de difração (desfoco residual), sem efeito nas franjas.
- **Figuras:** `analysis/figuras/fig_ruido.png` (descritas em `analysis/figuras/LEIA-ME.md`)
- **Sessão 5:** `darks/dark_s5_exp500_01…02` (dia, 1/500 s): fundo 15.8, ruído temporal 1.1.

Mais detalhe (horas, picos, versões): `../LEIA-ME.md`.
