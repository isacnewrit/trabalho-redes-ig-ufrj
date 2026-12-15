import glob, json, os, re
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent

for q in (20, 100):
    for ping in sorted(glob.glob(f"{BASE}/q{q}/**/ping.txt", recursive=True)):
        p = os.path.dirname(ping)
        print(f"\n===== q = {q} ({p}) =====")

        r = np.array(re.findall(r"time=([\d.]+)", open(ping).read()), float)
        f = pd.read_csv(f"{p}/queue.csv")
        fila = f.backlog_pkts
        print(f"[2.2] RTT media {r.mean():.1f} | desvio {r.std(ddof=1):.1f} | max {r.max():.1f} ms")
        print(f"[2.2] fila media {fila.mean():.1f} | max {fila.max()} | RTT estimado {20 + 8 * fila.mean():.1f} ms")

        d = pd.read_csv(f"{p}/flow1.csv")
        picos, vales, subindo, pico, vale = [], [], True, 0, 0
        for ti, wi in zip(d.t_s - d.t_s.iloc[0], d.cwnd_pkts):
            if subindo:
                if wi >= pico:
                    pico, tp = wi, ti
                elif wi <= 0.75 * pico:
                    subindo, vale = False, wi
            else:
                vale = min(vale, wi)
                if wi >= vale + 2:
                    if tp >= 30:
                        picos.append(pico)
                        vales.append(vale)
                    subindo, pico, tp = True, wi, ti
        if picos:
            razao = np.mean(np.array(vales) / np.array(picos))
            print(f"[2.3] pico {np.mean(picos):.1f} | vale {np.mean(vales):.1f} | BDP+q {2.5 + q:.1f} | vale/pico {razao:.2f}")
        else:
            print("[2.3] nenhum ciclo completo apos 30 s")

        try:
            j = json.load(open(f"{p}/iperf_flow1.json"))
            print(f"[2.4] vazao {j['end']['sum_received']['bits_per_second'] / 1e6:.2f} Mb/s")
        except (OSError, ValueError, KeyError):
            print("[2.4] iperf_flow1.json ausente ou incompleto")
        vazia = 100 * (f[f.t_s >= 30].backlog_pkts == 0).mean()
        print(f"[2.4] fila vazia em {vazia:.2f}% das amostras | buffer minimo RTT*C = 2.5 pacotes")
