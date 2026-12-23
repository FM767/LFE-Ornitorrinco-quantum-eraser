> Registo do laboratório (em português), tal como foi escrito durante as sessões. Neste repositório estão só as fotos usadas na análise: as fotos descartadas, a posição inicial da sessão 3 e a série v7 da borracha não estão incluídas.

# Borracha quântica clássica (fenda dupla + polarizadores) — registo de fotos

LFE, Módulo de óptica. Este ficheiro descreve cada foto desta pasta: definições, condições e resultados.
**Atualiza-o sempre que juntares fotos.** Fotos novas: põe-nas na subpasta certa (secção 0).

---

## 0. Estrutura da pasta

Organizada a 09/12/2026. As tabelas da secção 3 usam os nomes dos ficheiros; cada ficheiro está na subpasta indicada aqui. **Cada subpasta tem o seu `LEIA-ME.md`** (montagem, o que mede, conclusões), e `analysis/figuras/LEIA-ME.md` explica cada figura.

| Pasta | Conteúdo | Usado em |
|---|---|---|
| `1_calibracao/darks/` | `dark_s2_exp6000_01…05` (noite), `dark_s3_exp6000_01…03` e `dark_s5_exp500_01…02` (dia) + médias `.npy` | fundo e ruído da câmara |
| `1_calibracao/foco/` | `foco_2xnd3.0_noite.png` (s2), `foco_s3_ref_01.png` (s3) | FWHM do foco |
| `2_malus_laser/` | `malus_s2_laser_polA_000…180deg.png` (12 ângulos válidos) | lei de Malus, eixo do laser θ₀ |
| `3_fenda_dupla/s3_posicao_inicial/` | `fendas_s3_semPol_exp6949_01…03` | primeira medida de d e V₀ |
| `3_fenda_dupla/s3_posicao_C/` | `fendas_s3_semPol_C_exp6949_01…03`, `fendas_s3_C_so1d/so1e` | **d, a, V₀ e teste de coerência** |
| `3_fenda_dupla/s5_referencia/` | `fendas_s5_exp1000_9.png` (referência sem pedaços da sessão 5) | V₀ das séries v8–v10 |
| `3_fenda_dupla/s4_referencias/` | referências sem pedaços da sessão 4 (`semPol_exp8000_01`, `10000_02`, `10000_3`, `15000_1`, `15000_4`, `15000_5`) | V₀ de cada versão da marcação |
| `4_folha_extincao/` | `folha_s3_max/min`, `dark_s3_exp100_01…02`; `s5_conjunto_A_analisador/` (A + vidro + analisador, paralelo/cruzado) | extinção ε da folha e do conjunto |
| `5_marcacao/inicial_90g_3/`, `v1/`, `v4/`, `v5/`, `v6/`, `v7/`, `v8/`, `v9_v10/` | pedaços cruzados sem analisador (`90g`) + uma fenda de cada vez (`soDir`/`soEsq`) por versão | visibilidade residual, equilíbrio r, ângulo α entre pedaços |
| `6_borracha/v7/`, `v8/`, `v9/`, `v10/` | séries da borracha (analisador −90…90°, 13 fotos cada) | borracha com β ≈ 10°, 31°, 37°, 39° |
| `6_borracha/soma_franjas_antifranjas/` | `alternadas_v10/`, `repeticao_v10/` | teste franjas + anti-franjas = sem franjas |
| `../analysis/` | scripts (`comum.py`, `p1…p6`, `correr_tudo.sh`), `figuras/`, `resultados/` (JSON + saídas de texto) | toda a análise |
| `_descartadas/fotos_mas/` | fotos que não entram na análise (ver abaixo) | — |
| `_descartadas/procura_do_foco_sessao2/` | BMP da procura do foco (Foco, foco_bom, foco_sessao2, foco_sess2_2, «foco sess2_3») | histórico |
| `_descartadas/analises_rapidas_antigas/` | gráficos/CSV feitos durante as sessões (substituídos pela `analysis/`) | — |

**Porque cada foto foi descartada** (`_descartadas/fotos_mas/`):
| Ficheiro | Motivo |
|---|---|
| `foco.bmp` | tirada antes de fixar gama/exposição |
| `malus_s2_laser_polA_0120deg.png` | rótulo errado (tirada antes da de 105°, intensidade de ~95°) |
| `fendas_s3_semPol_B_exp6949_01…03` | fenda mexida: zona má (V₀ = 0,55) |
| `fendas_s4_semPol_exp1200_90g.png` | pedaços sobrepostos |
| `fendas_s4_exp1200_90g_2.png`, `…_2b.png` | saturada / faixa dupla (fita ou ruga no feixe) |
| `fendas_s4_semPol_6000_3.png`, `fendas_s4_semPol_exp10000_1.png` | saturadas |
| `fendas_s4_semPol_exp12000_5.png` | fenda mexida: zona má (V₀ = 0,82) |
| `fendas_s4_90g_exp3000_5.png` | pedaços mexidos (V = 0,12, faixa secundária); a boa das 18:50 foi sobrescrita |
| `fendas_s4_soEsq_exp3000_5.png` | tirada antes de os pedaços serem remontados (não corresponde à v5b) |
| `fendas_s5_soma_035deg_10_01…03`, `fendas_s5_soma_-055deg_10_01…03` | a −55° o fluxo ficou 35 % abaixo da série v10 (algo mexeu); substituídas por `alternadas_v10` e `repeticao_v10` |
| `fendas_s5_biref_paralelo_exp2000.png`, `fendas_s5_biref_cruzado_exp250.png` | analisador fora do mínimo (davam uma falsa extinção de 10 %) |

**Guia rápido de como se leram as fotos (distâncias, brilhos, incertezas, regressões):** `GUIA_como_se_leram_as_fotos.pdf` (fonte LaTeX em `7_analise/guia/`).

**Para refazer a análise:** `7_analise/correr_tudo.sh` (os scripts encontram as fotos sozinhos em qualquer subpasta, exceto `_descartadas`).

---

**Nomes no relatório:** M1 = `90g_3`, M2 = v1, M3 = v4, M4 = v5b, M5 = v6, M6 = v7, M7 = v8, M8 = v9/v10; Series 1, 2, 3 = v8, v9, v10; slit 1 = direita (`soDir`, `so1d`), slit 2 = esquerda (`soEsq`, `so1e`).

## 1. Montagem (da esquerda para a direita, no banco)

| # | Componente | Notas |
|---|---|---|
| 1 | Laser HeNe Melles Griot | λ = 632,8 nm |
| 2 | Lente f = 50 mm | expansor de feixe (Kepler) com a lente 4 → ampliação 5× |
| 3 | Filtros ND, 2 × ND 3.0 (OD 6 total) | inclinados para afastar os fantasmas (reflexões múltiplas nas faces paralelas) |
| 4 | Lente f = 250 mm | distância 2 → 4 deve ser f₁ + f₂ = 300 mm (feixe colimado) |
| 5 | Posição das fendas | (vazio por agora) |
| 6 | Lente f = 100 mm | lente de Fourier: a câmara fica no plano focal traseiro → padrão de Fraunhofer |
| 7 | Câmara The Imaging Source **DMK 33UP1300** (mono, sensor onsemi PYTHON 1300, 1280 × 1024, **píxel 4,8 µm**, ADC 10 bits, obturador global, sem objetiva) | montada no estágio com micrómetro (só em z; sem micrómetro lateral) |

Posições no banco: marcadas com fita azul. **Não mexer nos suportes sem anotar.**

- Leitura do micrómetro (posição da câmara, ponto de foco): **107,3 mm**
  ⚠️ Confirmar: um micrómetro normal só lê 0–25 mm. 107,3 mm pode ser a régua do banco/carril. Anotar as duas leituras, se existirem.
- Distância lente 6 → sensor: ______ mm (medir até ao sensor, não até à frente da câmara)
- Distância lente 2 → lente 4: ______ mm
- Tamanho do píxel da câmara: **4,8 µm** (ficha técnica DMK 33UP1300). Área do sensor ≈ 6,1 × 4,9 mm.

---

## 2. Definições da câmara (série de referência, sessão 2 — 02/12/2026)

| Parâmetro | Valor |
|---|---|
| Exposição | 1/6000 s, manual |
| Ganho | manual, valor: ______ |
| Gama | 1 (linear) |
| Formato | PNG 8 bits (mono) — o sensor tem 10 bits: considerar gravar em 16 bits (Y16) para as franjas |
| Luz da sala | apagada (noite) |
| Filtros ND | 2 × ND 3.0 |

**Regras**
- As definições ficam fixas **dentro de cada série**. Se mudares a exposição, anota-a e tira novo dark com essa exposição.
- Para compensar luz fraca (ex.: franjas), **aumenta o tempo de exposição em vez de tirar um ND**: o tempo é conhecido com rigor, o OD real de um ND "3.0" não. Com gama = 1, intensidades entre séries convertem-se pela razão dos tempos.
- Pico sempre < 255 (sem saturação). Alvo: ~180–200.
- Fundo: subtrair dark frame com a mesma exposição **e** fundo local da própria imagem (faixa longe do padrão), porque a luz ambiente varia entre sessões.

---

## 3. Registo das fotos (por sessão)

| Ficheiro | Data/hora | Conteúdo | Definições | Resultado |
|---|---|---|---|---|
| `foco.bmp` | 02/12, 19:11 | Foco sem fendas (configuração final do foco) | **anteriores à fixação da câmara** (gama/exposição não registados); luz ambiente | FWHM ≈ 9,1 × 9,1 px; fundo ≈ 31; pico 173; sem fantasmas visíveis |
| `foco_2xnd3.0_noite.png` | 02/12, 19:22 | Foco sem fendas — **referência da sessão 2** | as da secção 2 | FWHM = 9,1 × 9,1 px ≈ 44 µm (σ ≈ 3,9 px ≈ 19 µm); pico 176/255; fundo 6, ruído ≈ 0,4; SNR ≈ 390; fluxo ≈ 1,6 × 10⁴ (u.a.) |

| `dark_s2_exp6000_01…05.png` | 02/12, 19:31–19:33 | Dark frames (laser tapado) | as da secção 2 | Fundo médio 6,1 ± 0,3 (variação espacial, gradiente suave 5,7–6,4); ruído temporal ≈ 0,28 por píxel; offset varia ±0,1 entre fotos; **sem píxeis quentes** |
| `dark_s2_exp6000_media.npy` | 02/12 | Média dos 5 darks (NumPy, float) | — | Subtrair às imagens com exposição 1/6000 s |

| `malus_s2_laser_polA_000…105deg.png` + `…_0120deg.png` | 02/12, 19:46–19:48 | Malus: laser + polarizador A, passos de 15° (1.ª metade) | as da secção 2 | Mancha em (732, 550). `…_0120deg.png` foi tirada **antes** da de 105° e a intensidade corresponde a ~95° → rótulo errado, **excluída** do ajuste |
| `malus_s2_laser_polA_135…180deg.png` | 02/12, 19:56 | Malus, 2.ª metade **refeita** (substitui a primeira tentativa, inconsistente) | as da secção 2 | ⚠️ Mancha deslocou-se ~80 px para a esquerda, para (652, 550): algo mexeu entre 19:49 e 19:56 (FWHM igual, ~9–10 px → foco OK) |
| `malus_s2_laser_polA_ajuste.png`, `…_resultados.csv` | 02/12 | Ajuste A cos²(θ − θ₀) + C | — | **Laser linearmente polarizado**; θ₀ (eixo do laser na escala de A) ≈ **166°**, mínimo ≈ 76°. Resíduos ±5 % (105°: −7,5 %). 0° vs 180° diferem ~9 % (as duas metades foram tiradas em condições diferentes) → incerteza dominada por sistemáticos (leitura do ângulo, deslocamento do feixe), não pelo ruído. No mínimo (75°): fluxo −38 ± 30 → **I_min/I_max ≲ 0,5 %** (limite com 1/6000 s e 8 bits) |

Fluxos: soma num círculo de raio 30 px centrado na mancha, menos o fundo médio de um anel de 40–60 px.

FWHM obtida por ajuste gaussiano 2D com o fundo (mediana) subtraído.

⚠️ **Barra de escala "200 px" gravada nas imagens**: o software sobrepõe-na aos dados, nas linhas 973–1010 e colunas 13–223 (canto inferior esquerdo). Desligar a sobreposição no software se possível; caso contrário, **mascarar essa região** em todas as análises (e garantir que o padrão de franjas nunca cai lá).

### Fotos de sessões anteriores (não estão nesta pasta)
- `foco_bom` (configuração anterior, perdida): FWHM ≈ 4,2 × 5,0 px, fundo 55.
- `foco_sessao2`, `foco_sess2_2`, `foco_sess2_3`: FWHM 8–9 px durante a tentativa de recuperar o foco; fantasmas do ND a 58–563 px.

### Sessão 3 — 03/12/2026 (de dia)
Condições: luz do dia; definições da câmara iguais às da sessão 2 (1/6000 s, gama 1, 2 × ND 3.0, PNG 8 bits). Câmara protegida da luz ambiente.

| Ficheiro | Hora | Conteúdo | Resultado |
|---|---|---|---|
| `foco_s3_ref_01.png` | 12:21 | Foco de referência, sem fendas | FWHM 9,0 × 9,0 px (= ontem → foco intacto); posição (789, 553), perto da referência de ontem (777, 549); pico 179; fluxo 16 500 (+3 % face a ontem → laser estável) |
| `dark_s3_exp6000_01…03.png` | 12:21–12:22 | Darks, laser tapado | Fundo 9,3 (vs 6,1 à noite: luz ambiente ≈ +3 contagens a 1/6000 s); varia 8,9–10,0 entre fotos (nuvens/pessoas); gradiente 8,7–10,1. Média em `dark_s3_exp6000_media.npy` |
| `fendas_s3_semPol_exp6949_01…03.png` | 13:41–13:44 | Fenda dupla, **sem polarizadores**, 1 ND, exposição 1/6949 s | Pico 205–215 (sem saturação); linha principal y = 563; fundo 7. Análise de Fourier (Takeda): período **18,44 px** → **d = 0,715 mm** (±0,0006 estat. entre fotos; ±~1 % sistemático de f₃ e do píxel); **V₀ = 0,97 ± 0,003** na zona central (≈ 1,00 no pico do envelope); envelope ≈ sinc² com **a ≈ 75 µm**. V(x) cai para ~0,4–0,5 a ±100–120 px do centro, com deriva de fase → as duas fendas provavelmente têm larguras/perfis diferentes (testar com uma fenda tapada de cada vez) |
| `fendas_s3_semPol_B_exp6949_01…03.png` | 13:59 | Padrão completo depois de a fenda ter sido mexida (posição B) | ⚠️ **Descartar**: V₀ = 0,55 (uma fenda com ~10× menos luz), período 18,78 px (d aparente 0,702 mm) → riscas provavelmente não paralelas; zona má |
| `fendas_s3_semPol_C_exp6949_01…03.png` | 14:01 | Padrão completo, **posição C (definitiva)** | Pico 197; período **18,73 px → d = 0,704 mm**; **V₀ = 0,972 ± 0,002**; a ≈ 78 µm; V(±100 px) = 0,85 / 0,74. **Referência para tudo o que se segue** |
| `fendas_s3_C_so1d_exp6949.png`, `fendas_s3_C_so1e_exp6949.png` | 14:04 | Posição C, **uma fenda de cada vez** ("d"/"e" = direita/esquerda, confirmar se aberta ou tapada) | Sem franjas (fenda "d": V residual 0,01; "e": pequena fuga). Intensidades no centro I_d ≈ 47, I_e ≈ 31 (razão ≈ 1,5). **V previsto = 2√(I₁I₂)/(I₁+I₂) = 0,965 vs medido 0,966** (zona ±60 px), e coincide ponto a ponto em x → **coerência ≈ 1; toda a perda de V vem do desequilíbrio de intensidades**. I₁+I₂ ≈ 94 % do envelope de C. Gráfico: `fendas_s3_C_uma_fenda.png` |
| `folha_s3_max_exp10000.png`, `folha_s3_min_exp100.png`, `folha_s3_min_exp200.png`, `dark_s3_exp100_01…02.png` | 14:35–14:41 | **Folha polarizadora** (suporte rotativo, entre a lente de 250 mm e as fendas), sem analisador. Máx. a φ = 5°, mín. a φ = −85° (escala do suporte da folha) | **ε = (0,28 ± 0,01) %** (estat.; ±~10 % sist.) — inclui a pureza de polarização do laser → limite superior para a folha. Visibilidade residual prevista com as fendas cruzadas: **V_res ≈ 0,10–0,11**. Linearidade em tempo: S(1/100)/S(1/200) = 2,16 (esperado 2). ⚠️ A 1/100 s a luz do dia dá fundo ≈ 185/255 → valor fino a repetir de noite. A fenda foi mexida antes destas fotos (intensidade ≠ posição C) |
| `fendas_s3_semPol_ajuste.png`, `fendas_s3_semPol_perfil.csv` | — | Perfil (média de 3 fotos, 7 linhas), envelope, V(x) e fase | — |

Notas da sessão 3:
- **d medido com craveira (ferramenta: lâminas + espaçador) = 1,28 ± 0,02 mm; a ≈ 0,20 mm (espessura da lâmina)** → valores nominais da ferramenta, não das riscas. As franjas dão d ≈ 0,70–0,72 mm (varia com a zona da placa: riscas não perfeitamente paralelas) e a ≈ 75 µm. Validar a escala: distância lente 100 mm → sensor ≈ 100 mm? e/ou imagem ampliada das fendas.
- Script de análise rápida: `7_analise/analise_rapida_fourier.py` (perfil + método de Fourier/Takeda → período, d, V₀, a, V(x), fase).
- **Fendas com só 1 ND** (o outro fica inclinado para afastar fantasmas). Intensidades absolutas com 1 e 2 ND **não são comparáveis** (OD real desconhecido); V e fase são rácios, não são afetados. Dark novo para cada exposição.
- **Folhas polarizadoras pouco fiáveis**: usar o polarizador A (extinção < 0,5 %) como analisador; folhas só nas fendas. Medir eixo e extinção ε de cada pedaço contra A (2–3 pontos da folha); visibilidade residual com as fendas a 90°: V_res ≈ 2√ε (ε = 1 % → 0,2). Rejeitar pedaços com ε ≳ 5 %.
- Com luz do dia o fundo flutua ~±0,5 entre fotos → subtrair sempre **fundo local** de cada imagem, além do dark.

### Sessão 4 — 09/12/2026
| Ficheiro | Hora | Conteúdo | Resultado |
|---|---|---|---|
| `fendas_s4_semPol_exp8000_01.png` | 15:49 | Referência, **par de fendas 1**, sem polarizadores, 1 ND, 1/8000 s | Pico 189; período 19,38 px → d = 0,680 mm; V₀ = 0,93 |
| `fendas_s4_semPol_exp10000_02.png` | 16:41 | Referência, **par 2**, 1/10000 s | Pico 216; período 19,11 px → d = 0,689 mm; V₀ = 0,92 |
| `fendas_s4_semPol_exp10000_3.png` | 16:56 | Referência, par 2, câmara na posição "b" (evita zona suja do sensor) | Pico 194; período 19,12 px; **V₀ = 0,86** (iluminação das fendas mudou ligeiramente desde as 16:41) → **referência atual** |
| `fendas_s4_exp1200_90g_3.png` | 16:55 | Pedaços de folha cruzados (90°) num cartão à frente das fendas, sem analisador, 1/1200 s | Pico 178; uma só faixa; **V = 0,052** → marcação do caminho apaga as franjas. (A parte dos pedaços vai ser repetida) |
| `fendas_s4_semPol_exp10000_1.png` | 17:33 | **Versão 1** dos pedaços — referência sem pedaços, 1/10000 s | ⚠️ saturada (27 px ≥ 250) — usar a de 1/15000 |
| `fendas_s4_semPol_exp15000_1.png` | 17:34 | V1 — referência sem pedaços, 1/15000 s | Pico 196; período 18,83 px; **V₀ = 0,976** |
| `fendas_s4_90g_exp2500_1.png` | 17:36 | V1 — pedaços cruzados, sem analisador, 1/2500 s | Pico 207; uma faixa; **V = 0,049** |
| `fendas_s4_soDir_exp2500_1.png`, `fendas_s4_soEsq_exp2500_1.png` | 17:40–17:41 | V1 — uma fenda de cada vez, com pedaços | Fluxos 86 400 / 96 600 → razão 1,12 → V_max recuperável = 2√(I₁I₂)/(I₁+I₂) ≈ 0,998 |
| `fendas_s4_semPol_exp15000_4.png` (renomeado de `semPol_exp15000_4.png`) | 18:23 | **Versão 4** — referência sem pedaços, 1/15000 s | Pico 200; período 18,92 px; **V₀ = 0,961** |
| `fendas_s4_90g_exp3000_4.png` | 18:30 | V4 — pedaços cruzados, sem analisador, 1/3000 s | Pico 228; uma faixa; **V = 0,081** |
| `fendas_s4_semPol_exp12000_5.png` | 18:44 | V5 — referência sem pedaços (fenda mexida) | V₀ = 0,82 (zona má, desequilíbrio) — não usar |
| `fendas_s4_semPol_exp15000_5.png` | 18:46 | V5 — referência sem pedaços, realinhada | Pico 155; período 19,14 px; **V₀ = 0,989** — **referência final**. Franjas inclinadas −9° mas faixa horizontal (−0,2°) → fendas não rodaram; riscas não paralelas nesta zona; efeito em V desprezável |
| `fendas_s4_90g_exp3000_5.png` | 19:00 | V5 — pedaços cruzados (repetição; a de 18:50, V = 0,064, foi sobrescrita) | V = 0,12, fluxo −42 %, faixa secundária → não usar |
| `fendas_s4_90g_exp3000_5b.png` | 19:01 | V5 — pedaços cruzados, cartão recentrado | V = 0,047 — **mas** fenda direita quase sem luz (ver abaixo) → V baixo em parte por desequilíbrio |
| `fendas_s4_soEsq_exp3000_5.png`, `…_soDir_exp250_5b.png`, `…_soEsq_exp3000_5b.png` | 18:53–19:05 | V5 — uma fenda de cada vez | Direita ~23× mais fraca: pedaço da direita quase cruzado com a polarização do laser (β ≈ 12°) |
| `fendas_s4_90g_exp3000_6.png`, `fendas_s4_90g_exp1000_6.png` | 19:17–19:18 | **V6** — suporte rotativo com a folha antes do cartão, a 32,5°, para rodar a polarização | (1/3000 subexposta) 1/1000: pico 170, V = 0,101 |
| `fendas_s4_soDir_exp1000_6.png`, `fendas_s4_soEsq_exp1000_6.png` | 19:19–19:20 | V6 — uma fenda de cada vez | I_dir/I_esq ≈ 3 no centro → V_max ≈ 0,81 → rodar mais |
| `fendas_s4_90g_exp1000_7.png` | 19:23 | **V7** — suporte rotativo a **47,5°** | Pico 225; uma faixa; **V = 0,149** (marcação com fendas equilibradas) |
| `fendas_s4_soDir_exp1000_7.png`, `fendas_s4_soEsq_exp1000_7.png` | 19:24–19:25 | V7 — uma fenda de cada vez | Fluxos 14 100 / 16 800 (razão 1,19; soma = 97 % do padrão completo ✓); **V_max recuperável previsto ≈ 0,94–0,97** → **configuração final para a borracha** |
| `fendas_s4_borracha_-090…090deg_7.png` (13 fotos; `-075` renomeado de `-074`) | 19:41–19:44 | **Borracha (v7)**: analisador (suporte com a folha) depois das fendas, de −90° a 90° em passos de 15° | V vai de **0,05–0,07** (analisador a ±90°) a **0,92** (0°) e volta a 0,04 (75°); o sinal da franja inverte entre 15° e 30° (franjas ↔ anti-franjas). **Mas** o fluxo total varia ~20× com o ângulo (mín. ≈ 10°, máx. ≈ −80°) → no analisador uma fenda domina: r = I_fraca/I_forte = 0,028 ± 0,005 (β ≈ 9,5°), coerência γ = 0,93 ± 0,05. Contradiz o equilíbrio medido às 19:25 (razão 1,19): o envelope em quase todos os ângulos é o da fenda "esquerda" sozinha → **a outra fenda ficou tapada** ao pôr o analisador (confirmado visualmente às 19:49; A estava bem). Série válida como caso desequilibrado (fórmula geral, β ≈ 9,5°). Ajuste: `borracha_s4_v7_ajuste.png`, dados: `borracha_s4_v7_resultados.csv` |

Descartadas (pasta `_descartadas/`): `…_90g.png` (pedaços sobrepostos), `…_90g_2.png` (saturada + faixa dupla), `…_90g_2b.png` (faixa dupla: desvio vertical de ~0,7 mrad por fita/ruga no feixe), `…_semPol_6000_3.png` (saturada).

### Plano para a próxima sessão (~2 h + margem)
1. Rotina de início: montagem nas marcas, 1 ND, câmara tapada, definições (10 min)
2. Referência sem pedaços (pico ~200) (5 min)
3. Pedaços + polarizador A antes do cartão (~47,5°); papel branco depois das fendas → as duas riscas com o mesmo brilho; fotos 90g, soDir, soEsq (30 min)
4. Analisador **longe das fendas** (junto à lente de 100 mm); teste: ao rodá-lo o brilho total quase não muda (5 min)
5. **Borracha v8**: −90° a 90° de 15° em 15°, exposição fixa (20 min)
6. Franjas/anti-franjas: 3 fotos em cada um dos dois ângulos de V máximo (±45° dos eixos) + 1 sem analisador → fase π e soma (15 min)
7. Dark com a exposição da série (5 min)
8. Opcional: 2.º β (rodar A para desequilibrar de propósito) — a v7 já serve de caso β ≈ 9,5°; ε da folha de noite

### Sessão 5 — 10/12/2026 (de dia)
Fendas de **vidro**. Referência: `fendas_s5_exp1000_9.png` (V₀ = 0.969 ± 0.003). Análise: `7_analise/p5_sessao5.py` → `resultados/res_p5.json`.

| Ficheiros | Hora | Conteúdo | Resultado |
|---|---|---|---|
| `fendas_s5_90g_exp1000_8.png` | 12:55 | Pedaços cruzados, A a 40°, sem analisador | V = 0.022 ± 0.003; uma faixa |
| `fendas_s5_borracha_*deg_8.png` | 12:59–13:00 | Borracha v8 (1/600 s) | r = 0.37 (β = 31°), γ = 0.90, V máx. 0,89; saturação ≤ 31 px a 0–30°; faixa sobe/desce até 9 px com o analisador |
| `fendas_s5_exp1000_9.png`, `fendas_s5_90g_exp1000_9.png` | 13:15–13:19 | Referência sem pedaços; pedaços cruzados depois de tocar no cartão (A a 27°) | V₀ = 0.969; V = 0.048 |
| `fendas_s5_borracha_*deg_9.png` | 13:22–13:23 | Borracha v9 (A 27°, 1/500 s) | r = 0.58 (β = 37°), γ = 0.93, V máx. 0,95 |
| `fendas_s5_borracha_*deg_10.png` | 13:33–13:35 | Borracha v10 (A 30°, 1/500 s) | r = 0.66 (β = 39°), γ = 0.93, V máx. 0,94; pedaços a 90.6 ± 1.6° |
| `fendas_s5_alt_*`, `fendas_s5_soma2_*` | 13:40–13:57 | Franjas + anti-franjas (~35° e ~−55°) | desfasamento 106–150° em vez de 180°; V da soma 0,24–0,57 (sem analisador: 0,048). Sistemático: o analisador desloca o padrão |
| `fendas_s5_biref_paralelo50_exp3000.png`, `…_perpendicular40_exp100.png` | 13:47 | Sem pedaços: A + vidro + analisador, paralelo/cruzado | ε = (0.46 ± 0.05) % → sem birrefringência relevante |
| `dark_s5_exp500_01…02` | 13:58 | Darks a 1/500 s | fundo 15.8 |

**Para uma próxima vez:** analisador encostado à câmara (depois da lente), para o padrão não se deslocar ao rodá-lo; equilibrar até o fluxo variar < 15 % ao rodar o analisador.

### Sessão 6 — 17/12/2026 (repetição; última)
Fendas de vidro, sem pedaços nem analisador, 1 ND. Objetivo: repetir as fotos de uma fenda de cada vez (na sessão 3 a foto "só e" tinha ~0,7 % de luz da outra fenda). Ficheiros em `3_fenda_dupla/s6_coerencia_com_sem_A/` (gravados em **BMP**, 8 bits, sem compressão). Análise: `7_analise/p6_fendas_s6.py` → `resultados/res_p6.json`, figura `fig_fendas_s6.png`.

| Ficheiros | Hora | Conteúdo | Resultado |
|---|---|---|---|
| `fendas_s6_semPol_exp3041_01…03.bmp` | 12:44 | Duas fendas, **com polarizador A** no feixe, 1/3041 s | V₀ = 0,882; d = 0,690 ± 0,007 mm |
| `fendas_s6_so1d_exp3041.bmp`, `…so1e…` | 12:48–12:49 | Uma fenda de cada vez (cartão), com A | V = 0,012 / 0,029 (sem fuga); γ = 0,966 ± 0,013, χ²_ν = 27; (d+e)/dupla = 0,92 |
| `fendas_s6_semPol_exp12000_04.bmp` | 12:52 | Duas fendas, **A retirado**, 1/12000 s | V = 0,951 (≈3,5× mais luz) |
| `fendas_s6_semA_exp12000_01…03.bmp` | 12:57–12:58 | Duas fendas, sem A, 1/12000 s | V₀ = 0,946; d = 0,690 ± 0,007 mm |
| `fendas_s6_semA_so1d_exp12000.bmp`, `…so1e…` | 12:59–13:01 | Uma fenda de cada vez, sem A | V = 0,012 / 0,021; **γ = 0,993 ± 0,004, χ²_ν = 2,0**; (d+e)/dupla = 1,01 |

**Conclusões:** (1) as fotos de uma fenda ficaram limpas; (2) a folha do polarizador A baixa a visibilidade ~6 % e estraga o teste de coerência (provavelmente não uniforme / espalha luz) — explica boa parte do γ = 0,90–0,93 nos ajustes da borracha, onde o A esteve sempre; (3) os envelopes das duas fendas estão desviados ~65 px (picos a ~718 e ~783 px), com e sem A: perfil assimétrico das riscas nesta zona da placa → V₀ ≈ 0,95 em vez de ~1.

---

## 4. Notas sobre o foco

- Sem fendas, a imagem na câmara é a transformada de Fourier do feixe expandido: mancha mínima ⇔ câmara no plano focal da lente de 100 mm.
- Profundidade de foco estimada: z_R ≈ 0,9 mm (para w_in ≈ 1,5 mm). O foco é sensível a ±1 mm.
- Decidido ficar com o foco atual (FWHM ≈ 9 px). Efeito na visibilidade das franjas, para período P (px):
  η = exp(−2π²σ²/P²) → P = 50 px: η ≈ 0,91; P = 100 px: η ≈ 0,98.
  Corrigir/normalizar pela visibilidade sem polarizadores, V_max.

---

## 5. Convenção de nomes

`<tipo>_s<sessão>_<parâmetro>_<nº>.png`, por exemplo:
- `dark_s2_exp6000_01.png` — dark frame, sessão 2, exposição 1/6000 s
- `foco_s2_ref_01.png` — referência de intensidade da sessão
- `escala_s2_x0.25mm_01.png` — calibração µm/px
- `malus_s3_polA_030deg_01.png` — Malus, polarizador A a 30°
- `fendas_s3_semPol_01.png`, `borracha_s4_analisador_045deg_02.png`

---

## 6. Plano

**Uma vez só:** Malus de cada polarizador (eixo θ₀, razão de extinção); polarização do laser; escala µm/px.

**Início de cada sessão:** montagem nas marcas + leitura do micrómetro; definições da câmara; foto do foco (FWHM ≈ 9 px?); verificação dos 45° (analisador a 0° e 90° dão a mesma intensidade).

**Estado (sessão 2):**
- [x] Passo 1 — fixar definições da câmara + foto de referência
- [x] Passo 2 — dark frames (5×, laser tapado, mesmas definições)
- [x] Passo 3 — escala: sem micrómetro lateral → píxel = 4,8 µm (ficha técnica). Validar com as franjas: d = λ f₃ / (P · 4,8 µm), comparar com d nominal
- [x] Passo 4a — Malus laser + polarizador A (θ₀ ≈ 166°)
- [ ] Passo 4b — (opcional) extinção com exposição longa; Malus dos outros polarizadores
- [x] Polarização de entrada a 45°: dispensável (laser já polarizado, eixo θ₀ ≈ 166° na escala de A) → orientar as folhas das fendas a θ₀ ± 45°
- [x] Sessão 3, passo 0 — rotina de início (foco ok, darks de dia)
- [ ] Passo 5 — fenda dupla sem polarizadores (I, I₁, I₂) → d, a, V₀ + linearidade (t, 2t, 4t)
- [x] Folha polarizadora (zona no suporte rotativo): ε ≈ 0,3 % → serve
- [ ] Cortar os 2 pedaços dessa zona e confirmar ε de cada um; birrefringência do acrílico
- [ ] Polarizadores nas fendas: V(φ)
- [ ] Borracha: analisador θ = 0–180° → V(θ), fase φ(θ)
