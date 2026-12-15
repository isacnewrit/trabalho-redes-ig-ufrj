#!/bin/bash
# Parte 4: varredura com repeticoes. Uso: sudo ./run_p4.sh
# Por padrao roda a configuracao obrigatoria (Reno, n=2, B=100, 5 repeticoes, ~2,5 min cada).
# Para a varredura completa do enunciado (bonus): CCS="reno cubic" NS="2 3 4" BS="20 100" sudo -E ./run_p4.sh
set -e
cd "$(dirname "$0")"
REPS=${REPS:-5}
CCS=${CCS:-reno}
NS=${NS:-2}
BS=${BS:-100}
RTT=40        # ms, igual para todos os fluxos
BW=10         # Mb/s
STAGGER=15    # s entre os inicios dos fluxos
DUR=120       # s apos o inicio do ultimo fluxo

for cc in $CCS; do
  for n in $NS; do
    for B in $BS; do
      for rep in $(seq 1 "$REPS"); do
        out="dados/p4/${cc}-n${n}-B${B}/rep${rep}"
        [ -f "$out/metadata.json" ] && continue   # retoma de onde parou
        python3 dumbbell.py --n "$n" --cc "$cc" --rtt-ms "$RTT" --bw "$BW" \
                --buffer "$B" --stagger "$STAGGER" --duration "$DUR" --qmon --out "$out"
        mn -c >/dev/null 2>&1 || true
      done
    done
  done
done
# graficos e resumo (nao precisa de root nem do Mininet): ./plot_all.sh
./plot_all.sh
