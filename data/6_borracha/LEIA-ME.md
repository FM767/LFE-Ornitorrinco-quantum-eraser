# Borracha quântica (analisador depois das fendas)

Montagem comum: laser → expansor → 1 ND → polarizador A → cartão com dois pedaços de folha cruzados (um à frente de cada fenda) → fendas → **analisador** (folha no suporte rotativo, encostado à lente de 100 mm) → lente de 100 mm → câmara. O analisador roda de −90° a 90° em passos de 15° (ângulo no nome do ficheiro).

**O que mede:** visibilidade V, fase das franjas e fluxo total em função do ângulo do analisador. O equilíbrio entre as duas fendas é r = I_fraca/I_forte (β = arctan √r; r = 1 ↔ β = 45°).

| Pasta | Sessão | A | Exposição | r | β | γ | ângulo entre pedaços | V máx. | χ²_ν |
|---|---|---|---|---|---|---|---|---|---|
| `v7/` | 4 (09/12) | 47,5° | fixa | 0,033 ± 0,007 | 10° | 0,96 ± 0,08 | (assumido 90°) | 0,94 | 16 |
| `v8/` | 5 (10/12) | 40° | 1/600 s | 0.37 ± 0.01 | 31° | 0.90 ± 0.01 | 88.6 ± 1.1° | 0.89 | 3.0 |
| `v9/` | 5 (10/12) | 27° | 1/500 s | 0.58 ± 0.03 | 37° | 0.93 ± 0.02 | 88.6 ± 1.7° | 0.95 | 7.8 |
| `v10/` | 5 (10/12) | 30° | 1/500 s | 0.66 ± 0.03 | 39° | 0.93 ± 0.02 | 90.6 ± 1.6° | 0.94 | 7.1 |

**Conclusões:**
- Sem analisador a marcação apaga as franjas (V = 0,02–0,05 na sessão 5). Com o analisador as franjas voltam até V ≈ 0,94, com γ ≈ 0,90–0,95: apagar a informação de caminho devolve quase toda a interferência.
- Os pedaços estão cruzados a 90° (±1,5°); eixos a ~79° e ~169° na escala do analisador.
- Nenhuma série ficou perfeitamente equilibrada (r ≤ 0,66): por isso os dois máximos de V estão a ~76° um do outro e não a 90°, e a curva não é exatamente |sin 2θ|. As 4 séries (β = 10°, 31°, 37°, 39°) testam o modelo geral.
- A fase das franjas passa de ~0° (franjas) a ~±160° (anti-franjas), mas desliza aos poucos com o ângulo em vez de saltar 180°.
- A 0°–45° há alguns píxeis saturados (≤ 47 por foto) nas séries 8 e 10.
- **O analisador desloca o padrão ao rodar** (a faixa sobe/desce até 5 px; o mesmo na horizontal muda a fase das franjas). É a causa provável de a fase deslizar e de a soma não cancelar. Melhoria: pôr o analisador encostado à câmara (depois da lente).

## `soma_franjas_antifranjas/` — franjas + anti-franjas = sem franjas?
Teste: I(θ) + I(θ − 90°) deve dar o padrão sem analisador (V = 0,048).
- `alternadas_v10/`: 35°, −55°, 55°, −35° (uma foto cada).
- `repeticao_v10/`: 35° e −55° alternados, 3 vezes (A1/B1, A2/B2, A3/B3).

| Par | desfasamento | V da soma |
|---|---|---|
| serie v10 0+-90 | 170° | 0.035 |
| serie v10 15+-75 | 125° | 0.304 |
| serie v10 30+-60 | 110° | 0.515 |
| serie v10 45+-45 | 162° | 0.149 |
| serie v10 60+-30 | 140° | 0.157 |
| serie v10 75+-15 | 178° | 0.086 |
| serie v10 90+0 | 140° | 0.139 |
| alternadas 35+-55 | 150° | 0.236 |
| alternadas 55+-35 | 131° | 0.278 |
| repeticao par1 | 140° | 0.331 |
| repeticao par2 | 108° | 0.559 |
| repeticao par3 | 106° | 0.570 |

**Conclusão:** só cancela quando as franjas ficam desfasadas ~180° (0° + −90°: V = 0,035; 75° + −15°: V = 0,086). Nos outros pares o desfasamento fica em 105–160° e a soma mantém franjas (V até 0,57). A fase a ~35° varia 34° entre repetições do mesmo ângulo → o padrão desloca-se com a posição exata do analisador. Efeito sistemático, reprodutível; não foi um toque na montagem.

**Figuras:** `analysis/figuras/fig_borracha_s5.png`, `fig_soma_s5.png` (descritas em `analysis/figuras/LEIA-ME.md`). A série v7 não está incluída neste repositório.

Mais detalhe: `../LEIA-ME.md` (registo por sessão).
