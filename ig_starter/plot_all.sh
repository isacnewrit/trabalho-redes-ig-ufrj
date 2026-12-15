#!/bin/bash
# Regenera TODOS os graficos a partir dos dados brutos (sem rodar o Mininet de novo).
# Uso: ./plot_all.sh
cd "$(dirname "$0")"
mkdir -p graficos
# Parte 2
[ -d dados/p2/q100 ] && python3 plot_cwnd.py dados/p2/q100 -o graficos/p2-q100.png
[ -d dados/p2/q20 ]  && python3 plot_cwnd.py dados/p2/q20  -o graficos/p2-q20.png
# Parte 4 (4.1-4.4): p4-cwnd-*, p4-decomp-* e p4-resumo-*.json
for d in dados/p4/*/; do
  [ -d "${d}rep1" ] && python3 analyze_p4.py "${d%/}" --plot-dir graficos > "graficos/log-$(basename "$d").txt"
done
# Parte 5
[ -f analyze_p5.py ] && [ -d dados/p5 ] && python3 analyze_p5.py dados/p5 --plot-dir graficos
echo "graficos em $(pwd)/graficos"
