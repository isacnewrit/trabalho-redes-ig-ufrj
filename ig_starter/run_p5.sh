#!/bin/bash
# Parte 5: lei de escala janela x perda. Um fluxo Reno, 4 valores de p, 3 repeticoes.
# Uso (em ig_starter/): sudo ./run_p5.sh      (~45 min; retoma de onde parou)
#   REPS=5 sudo -E ./run_p5.sh    para mais repeticoes
# Depois: python3 dados/p5/parte5.py
set -e
cd "$(dirname "$0")"
REPS=${REPS:-3}
CC=${CC:-reno}
modprobe sch_netem 2>/dev/null || true
sysctl -qw net.ipv4.tcp_no_metrics_save=1

# p (nome do diretorio) e --loss em PORCENTO, como no netem
for par in "2e-4 0.02" "1e-3 0.1" "5e-3 0.5" "2e-2 2"; do
  set -- $par
  for rep in $(seq 1 "$REPS"); do
    out="dados/p5/${CC}-p$1/rep${rep}"
    [ -f "$out/metadata.json" ] && continue
    mn -c >/dev/null 2>&1 || true
    python3 dumbbell.py --n 1 --cc "$CC" --rtt-ms 100 --bw 50 --buffer 2000 \
            --loss "$2" --duration 200 --out "$out"
  done
done
mn -c >/dev/null 2>&1 || true
python3 dados/p5/parte5.py --cc "$CC"
