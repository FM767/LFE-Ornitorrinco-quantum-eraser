# Figuras da análise
Cada figura é gerada pelos scripts em `analysis/` (`correr_tudo.sh`). Para cada uma: montagem, o que mostra e conclusão. Os números e incertezas completos estão em `../resultados/`.

## Ruído por píxel entre fotos repetidas — `fig_ruido.png`

- **Montagem:** Fenda dupla sem polarizadores (sessão 3, posição C): laser → expansor 5× → 1 ND → fendas → lente de 100 mm → câmara no plano focal, 1/6949 s. 3 fotos iguais seguidas (`3_fenda_dupla/s3_posicao_C/`).
- **O que mostra:** Variância de cada píxel entre as 3 fotos contra a intensidade média, por classes de intensidade (um ponto por classe). Reta: σ² = 0,25 + g·I (0,25 = ruído do dark).
- **Conclusão:** O ruído cresce com a intensidade: g = 0,47 ± 0,02 contagens. Vem sobretudo do tremor das franjas entre fotos, não do ruído de fotões. É o erro por píxel usado em todas as regressões.

## Lei de Malus: laser + polarizador A — `fig_malus.png`

- **Montagem:** Sessão 2, à noite, sem fendas: laser → expansor → 2 ND → polarizador A (entre a lente de 250 mm e o sítio das fendas) → lente de 100 mm → câmara no foco, 1/6000 s. A rodado de 0° a 180° em passos de 15° (`2_malus_laser/`).
- **O que mostra:** Em cima: fluxo do foco (círculo de 30 px menos o fundo de um anel) contra o ângulo do A, com o ajuste A cos²(θ − θ₀) + C. Em baixo: resíduos. Cruz cinzenta: foto de "120°", excluída (rótulo errado).
- **Conclusão:** Laser linearmente polarizado: eixo θ₀ = 166,2 ± 1,4° na escala do A, extinção < 1 %. Resíduos com estrutura (χ²_ν = 20) porque a 2.ª metade foi refeita com o feixe deslocado.

## Perfil da fenda dupla e ajuste de duas fendas — `fig_fendas_C_ajuste.png`

- **Montagem:** Sessão 3, posição C: laser → expansor → 1 ND → fenda dupla, sem polarizadores → lente de 100 mm → câmara no plano focal (plano de Fourier), 1/6949 s (`3_fenda_dupla/s3_posicao_C/`).
- **O que mostra:** Intensidade I(x) em contagens ao longo da faixa (1 px = 4,8 µm = 48 µrad). Azul: duas fendas (média de 3 fotos × 7 linhas − fundo). Laranja: ajuste de duas fendas. Verde/vermelho: cada fenda sozinha. Em baixo: resíduos.
- **Conclusão:** Período 18,73 px → d = 0,704 ± 0,007 mm. Envelopes diferentes → larguras diferentes (64 e 105 µm). Ajuste com pesos iguais (o erro dominante é o do modelo, não o ruído por píxel; com pesos 1/σ² os mínimos pesavam ~30× mais e o ajuste ficava ~14 contagens abaixo dos picos): d = 0,7136 ± 0,0003 mm (estat.), γ = 0,969 ± 0,009, resíduo rms 3,7 contagens. Os resíduos que sobram são ondulações: a fase das franjas oscila ±35° ao longo do padrão, porque as riscas feitas à mão não são retangulares e o envelope não é exatamente sinc². O perfil vermelho (só fenda e) tem franjas fracas (V = 0,17, período 19 px ≈ o das franjas) porque o cartão deixava passar ~0,7 % (em intensidade) de luz da fenda d; o perfil verde (só d) não tem (V = 0,009). No teste de coerência os perfis de uma fenda são suavizados em 19 px (um período), o que elimina essa ondulação.

## Teste de coerência: V medido contra V previsto — `fig_coerencia.png`

- **Montagem:** A mesma da fig_fendas_C_ajuste: 3 fotos com as duas fendas + 2 fotos com uma fenda de cada vez, 1/6949 s.
- **O que mostra:** Cada ponto é uma franja (11 à volta do centro). x: visibilidade prevista pelas fotos de uma fenda, 2√(I_d I_e)/(I_d + I_e). y: visibilidade medida com as duas fendas (método de Fourier). Laranja: regressão V = γ·V_prev; pontilhado: γ = 1.
- **Conclusão:** γ = 1,004 ± 0,003 (χ²_ν = 1,05): luz das duas fendas totalmente coerente; a visibilidade só baixa onde as fendas dão intensidades diferentes. Confirma que a câmara é linear.

## Marcação do caminho: V sem e com polarizadores cruzados — `fig_marcacao.png`

- **Montagem:** Sessão 4: laser → expansor → 1 ND → (v6, v7: polarizador A a 32,5° / 47,5° para equilibrar) → cartão com dois pedaços de folha polarizadora cruzados, um à frente de cada fenda → fendas → lente de 100 mm → câmara. Sem analisador (`5_marcacao/`, referências em `3_fenda_dupla/s4_referencias/`).
- **O que mostra:** Para cada versão: visibilidade no centro (±60 px) sem o cartão (cinzento, V₀) e com o cartão (azul). Pontilhado: máximo que a fuga da folha pode deixar com os pedaços exatamente a 90° (2√ε = 0,106).
- **Conclusão:** Marcar o caminho apaga as franjas: V cai para 2–15 % de V₀. Melhor: v1 (V = 0,017, pedaços a ~89°). A v5b é enganadora (uma fenda com 23× menos luz). Nas v6–v7, com fendas equilibradas, os pedaços estão a ~81–83°.


## Borracha, sessão 5 (v8, v9, v10) — `fig_borracha_s5.png`

- **Montagem:** laser → expansor → 1 ND → polarizador A (40° na v8; 27–30° nas v9/v10) → cartão com os pedaços cruzados → fendas → analisador (encostado à lente de 100 mm) → lente de 100 mm → câmara, 1/500–1/600 s. Analisador de −90° a 90° em passos de 15° (`6_borracha/v8`, `v9`, `v10`).
- **O que mostra:** em cima, V contra o ângulo do analisador para as três séries, com o modelo de dois eixos livres (linhas); pontilhado = V sem analisador. Ao meio, a fase das franjas da v10 (0° = franjas, ±180° = anti-franjas). Em baixo, o fluxo total com Malus para as duas componentes.
- **Conclusão:** as franjas voltam até V ≈ 0,94; pedaços cruzados a 90° (±1,5°); γ ≈ 0,90–0,93. Quanto mais equilibradas as fendas (r = 0.37 → 0.58 → 0.66), menos o fluxo varia e mais os dois máximos se aproximam dos 90° de separação. A fase das franjas desliza com o ângulo em vez de saltar 180°.

## Franjas + anti-franjas, sessão 5 — `fig_soma_s5.png`

- **Montagem:** a da v10. Analisador a ~35° e ~−55°, alternado, 3 pares (`6_borracha/soma_franjas_antifranjas/repeticao_v10/`).
- **O que mostra:** os perfis a ~35° e a ~−55° (o par 2) e a sua soma.
- **Conclusão:** cada foto tem franjas fortes (V ≈ 0,94), mas estão desfasadas só ~108° em vez de 180°, por isso a soma não cancela (V = 0,56 contra 0,048 sem analisador). O padrão desloca-se com a posição exata do analisador; é um sistemático, não ruído.

## Uma fenda de cada vez, com e sem o polarizador A (sessão 6) — `fig_fendas_s6.png`

- **Montagem:** Laser → expansor → 1 ND → (polarizador A, só na linha de cima) → fenda dupla de vidro → lente de 100 mm → câmara no plano focal. Sem pedaços nem analisador. Com A a 1/3041 s, sem A a 1/12000 s (`3_fenda_dupla/s6_coerencia_com_sem_A/`).
- **O que mostra:** Esquerda: perfil das duas fendas (média de 3 fotos, 7 linhas), de cada fenda sozinha (cartão a tapar a outra) e a soma das duas. Direita: teste de coerência, um ponto por franja, V medido contra V previsto = 2√(I_d I_e)/(I_d + I_e) (perfis de uma fenda suavizados em 19 px = 1 período).
- **Conclusão:** As fotos de uma fenda já não têm franjas (V = 0,01–0,03). Sem A: γ = 0,993 ± 0,004 (χ²_ν = 2,0) e a soma das duas fendas sozinhas dá o fluxo das duas juntas (1,01). Com A: γ = 0,966 ± 0,013 com χ²_ν = 27, V₀ cai de 0,946 para 0,882 e a soma dá 0,92 → a folha do A estraga as franjas. Os envelopes das duas fendas estão desviados ~65 px: as riscas desta zona têm perfil assimétrico.

