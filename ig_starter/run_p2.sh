#!/bin/bash
# Parte 2: Bufferbloat e dente de serra do Reno (q = 100 e q = 20).
# Uso: sudo ./run_p2.sh
set -e
cd "$(dirname "$0")"

for q in 100 20; do
  out="dados/p2/q${q}"
  if [ ! -f "$out/metadata.json" ]; then
    python3 dumbbell.py --n 1 --cc reno --rtt-ms 20 --bw 1.5 --buffer "$q" \
            --duration 200 --qmon --ping --out "$out"
    mn -c >/dev/null 2>&1 || true
  fi
done

mkdir -p graficos
python3 plot_cwnd.py dados/p2/q100 -o graficos/p2-q100.png
python3 plot_cwnd.py dados/p2/q20  -o graficos/p2-q20.png
