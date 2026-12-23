#!/bin/bash
# Corre a análise toda, por ordem (a p4 usa resultados da p2; todas usam o modelo de ruído da p1).
cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1
for s in p1_camera_foco.py p2_malus_folha.py p3_fendas.py p4_marcacao_borracha.py p5_sessao5.py p6_fendas_s6.py p7_fig_fotos.py p8_verificacoes.py p9_fig_como_ler.py p10_numeros_relatorio.py; do echo "== $s"; python3 "$s" > "resultados/saida_${s%.py}.txt" 2>&1 || echo "ERRO em $s"; done
echo feito
