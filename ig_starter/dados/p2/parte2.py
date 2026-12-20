import glob, json, math, os, re
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
T95 = {2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571}  # gl = n - 1 (t de Student 95% bilateral)

for q in (20, 100):
    reps = {k: [] for k in ("rtt", "fila", "pico", "vale", "razao", "vazao", "vazia")}
    for ping in sorted(glob.glob(f"{BASE}/q{q}/**/ping.txt", recursive=True)):
        p = os.path.dirname(ping)
        print(f"\n===== q = {q} ({p}) =====")

        with open(ping, encoding="utf-8", errors="ignore") as fp:
            r = np.array(re.findall(r"time=([\d.]+)", fp.read()), float)
        f = pd.read_csv(f"{p}/queue.csv")
        fila = f.backlog_pkts
        rtt_m = float(r.mean()) if len(r) else math.nan
        print(f"[2.2] RTT media {rtt_m:.1f} | desvio {r.std(ddof=1):.1f} | max {r.max():.1f} ms")
        print(f"[2.2] fila media {fila.mean():.1f} | max {fila.max()} | RTT estimado {20 + 8 * fila.mean():.1f} ms")
        reps["rtt"].append(rtt_m)
        reps["fila"].append(float(fila.mean()))

        d = pd.read_csv(f"{p}/flow1.csv")
        picos, vales, subindo, pico, vale, tp = [], [], True, 0, 0, 0.0
        t0 = d.t_s.iloc[0]
        for ti, wi in zip(d.t_s - t0, d.cwnd_pkts):
            if subindo:
                if wi >= pico:
                    pico, tp = wi, ti
                elif pico > 0 and wi <= 0.75 * pico:
                    subindo, vale = False, wi
            else:
                vale = min(vale, wi)
                if wi >= vale + 2:
                    if tp >= 30 and pico > 0:
                        picos.append(pico)
                        vales.append(vale)
                    subindo, pico, tp = True, wi, ti
        if picos:
            razao = float(np.mean(np.array(vales) / np.array(picos)))
            pico_m, vale_m = float(np.mean(picos)), float(np.mean(vales))
            print(f"[2.3] pico {pico_m:.1f} | vale {vale_m:.1f} | BDP+q {2.5 + q:.1f} | vale/pico {razao:.2f}")
            reps["pico"].append(pico_m)
            reps["vale"].append(vale_m)
            reps["razao"].append(razao)
        else:
            print("[2.3] nenhum ciclo completo apos 30 s")

        try:
            with open(f"{p}/iperf_flow1.json", encoding="utf-8") as fj:
                j = json.load(fj)
            vazao = float(j["end"]["sum_received"]["bits_per_second"] / 1e6)
            print(f"[2.4] vazao {vazao:.2f} Mb/s")
            reps["vazao"].append(vazao)
        except (OSError, ValueError, KeyError, TypeError):
            print("[2.4] iperf_flow1.json ausente ou incompleto")

        f_pos = f[f.t_s - t0 >= 30]
        vazia = float(100 * (f_pos.backlog_pkts == 0).mean()) if len(f_pos) else math.nan
        print(f"[2.4] fila vazia em {vazia:.2f}% das amostras | buffer minimo RTT*C = 2.5 pacotes")
        reps["vazia"].append(vazia)

    print(f"\n--- IC95% entre rodadas (q={q}) ---")
    for k, vals in reps.items():
        a = np.array([v for v in vals if not math.isnan(v)], float)
        n = len(a)
        if n < 2:
            print(f"  {k}: n={n} (sem IC95%)")
            continue
        m = float(a.mean())
        t_crit = T95.get(n, 1.96)
        h = t_crit * float(a.std(ddof=1)) / math.sqrt(n)
        print(f"  {k}: {m:.2f} +/- {h:.2f} [{m - h:.2f}, {m + h:.2f}] (n={n})")