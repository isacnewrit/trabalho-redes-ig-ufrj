#!/usr/bin/env python3
"""Analise da Parte 4 (decomposicao pitagorica) a partir dos CSVs do dumbbell.py.

    python3 analyze_p4.py dados/p4/reno-n2-B100 --out-prefix p4 --tag reno-n2-B100

Le todas as rodadas dados/p4/reno-n2-B100/rep*/ e produz:
    p4-cwnd-<tag>.png     (4.1) cwnd de todos os fluxos, com os eventos de perda (rep1)
    p4-decomp-<tag>.png   (4.2) U(t), I(t), D_IS(x(t)||x*) em escala log (rep1)
    p4-resumo-<tag>.json  numeros usados no relatorio (4.2, 4.3, 4.4)
Nenhum numero e ajustado: tudo vem dos CSVs brutos.

Definicoes (todas documentadas aqui para o relatorio):
  * x_r = cwnd_r (pacotes), mu = 1 (RTTs iguais), c = BDP + B, BDP = C * RTT / (8*1500).
  * Evento de perda: reducoes de janela de fluxos diferentes a menos de DELTA s uma da outra.
  * Estado "antes" = amostra em t_evento - PRE s (a cwnd ainda nao caiu, o PRR age depois);
    estado "depois" = amostra em t_evento + POS s (recuperacao ja terminou).
  * Razao por ciclo U_{m+1}/U_m: entre estados "antes" de eventos consecutivos, so com
    ambos os fluxos fora do slow start e U_m acima de PISO * (2 w)^-2 (ruido da cwnd inteira).
"""

from __future__ import annotations

import argparse
import glob
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

import ig_metrics as ig  # noqa: E402

DELTA = 0.3   # s: janela de agrupamento de reducoes em um evento (~2 RTT com fila cheia)
PRE = 0.02    # s antes do evento
POS = 0.40    # s depois do evento (RTT com fila cheia ~ 160 ms; PRR dura ~1 RTT)
PISO = 3.0    # razoes so valem se U_m > PISO * (2 w)^-2
DT = 0.01


def sample(t, X, ts):
    k = np.clip(np.searchsorted(t, ts, side="right") - 1, 0, t.size - 1)
    return X[k]


def analyse_run(run_dir: str, bw=None, buf=None, rtt_ms=None):
    flows, meta = ig.load_run(run_dir)
    a = meta["args"]
    C = float(a["bw"]) if bw is None else bw
    B = int(a["buffer"]) if buf is None else buf
    rtt = float(meta["rtt_prop_ms_por_fluxo"][0]) if rtt_ms is None else rtt_ms
    bdp = C * 1e6 * rtt / 1e3 / (1500 * 8)
    c = bdp + B
    t, X, names = ig.aligned(flows, "cwnd_pkts", DT)
    n = len(names)
    mu = np.ones(n)
    dec = ig.decompose_series(X, mu, c)

    # reducoes por fluxo
    backs, touts = {}, {}
    for name, df in flows.items():
        d = df.dropna(subset=["cwnd_pkts"])
        backs[name], touts[name] = ig.detect_backoffs(
            d["t_s"].to_numpy(), d["cwnd_pkts"].to_numpy(),
            d["ssthresh_pkts"].to_numpy() if "ssthresh_pkts" in d else None)
    # eventos
    allb = sorted((tb, nm) for nm, arr in backs.items() for tb in arr)
    events = []
    for tb, nm in allb:
        if events and tb - events[-1]["t"] <= DELTA:
            events[-1]["flows"].add(nm)
        else:
            events.append({"t": tb, "flows": {nm}})
    # fim do slow start de todos os fluxos = max do 1o backoff de cada fluxo
    t_ss = max((arr[0] for arr in backs.values() if len(arr)), default=np.inf)
    if any(len(arr) == 0 for arr in backs.values()):
        t_ss = np.inf

    U, I, D = dec["U"], dec["I"], dec["D"]
    rows = []
    for e in events:
        te = e["t"]
        ub = float(sample(t, U, te - PRE))
        ua = float(sample(t, U, te + POS))
        wbar = float(np.nanmean(sample(t, X, te - PRE)))
        rows.append({"t": te, "m": len(e["flows"]), "U_antes": ub, "U_depois": ua,
                     "w_antes": wbar, "x_antes": sample(t, X, te - PRE).tolist()})

    # 4.2: identidade D = U + I
    ok = np.isfinite(D)
    err = np.abs(D[ok] - (U[ok] + I[ok]))
    ident = {"max_abs_erro": float(err.max()), "n_amostras": int(ok.sum()),
             "max_rel_erro": float((err / np.maximum(D[ok], 1e-12)).max())}

    # 4.3: MD nao muda U?
    pos = [r for r in rows if r["t"] > t_ss and np.isfinite(r["U_antes"]) and np.isfinite(r["U_depois"])]
    for r in pos:
        r["dU_rel"] = (r["U_depois"] - r["U_antes"]) / max(r["U_antes"], 1e-12)
    todos = [r for r in pos if r["m"] == n]
    parc = [r for r in pos if r["m"] < n]
    acima = [r for r in pos if r["U_antes"] > PISO * (2 * r["w_antes"]) ** -2]
    ac_t = [r for r in acima if r["m"] == n]
    ac_p = [r for r in acima if r["m"] < n]
    med = lambda L, f: float(np.median([f(r) for r in L])) if L else None  # noqa: E731
    sync = {
        "n_eventos": len(pos), "n_todos_fluxos": len(todos), "n_parciais": len(parc),
        "frac_sincronizados": (len(todos) / len(pos)) if pos else None,
        "mediana_|dU/U|_todos": med(todos, lambda r: abs(r["dU_rel"])),
        "mediana_|dU/U|_parciais": med(parc, lambda r: abs(r["dU_rel"])),
        "mediana_dU/U_parciais(sinal)": med(parc, lambda r: r["dU_rel"]),
        # so eventos com U acima do piso de ruido da cwnd inteira
        "acima_piso": {"n_todos": len(ac_t), "n_parciais": len(ac_p),
                       "mediana_dU/U_todos": med(ac_t, lambda r: r["dU_rel"]),
                       "mediana_|dU/U|_todos": med(ac_t, lambda r: abs(r["dU_rel"])),
                       "mediana_dU/U_parciais": med(ac_p, lambda r: r["dU_rel"])},
    }

    # 4.4: razoes por ciclo
    ratios, ratios_sync = [], []
    for r0, r1 in zip(pos[:-1], pos[1:]):
        piso = PISO * (2 * r0["w_antes"]) ** -2
        if r0["U_antes"] > piso and r1["U_antes"] > 0:
            q = r1["U_antes"] / r0["U_antes"]
            ratios.append(q)
            if r0["m"] == n and r1["m"] == n:
                ratios_sync.append(q)
    # sanidade: vazao total no regime
    t_start_last = (n - 1) * float(a["stagger"])
    tp = sum(ig.throughput_mbps(df, t_start_last + 20, None) for df in flows.values())
    return {"dir": run_dir, "n": n, "C": C, "B": B, "rtt_ms": rtt, "BDP_pkts": bdp, "c_pkts": c,
            "t": t, "X": X, "names": names, "dec": dec, "backs": backs, "touts": touts,
            "events": events, "rows": rows, "identidade": ident, "sync": sync,
            "ratios": ratios, "ratios_sync": ratios_sync, "t_ss": float(t_ss),
            "vazao_total_Mbps": tp, "loadavg_fim": meta.get("loadavg_fim"),
            "kernel": meta.get("kernel"), "n_timeouts": int(sum(len(v) for v in touts.values())),
            "antes_perda_soma_cwnd_media": float(np.nanmean([sum(r["x_antes"]) for r in pos])) if pos else None}


def plot_cwnd(res, path):
    fig, ax = plt.subplots(figsize=(10, 4.2))
    for j, nm in enumerate(res["names"]):
        ax.plot(res["t"], res["X"][:, j], lw=0.9, label=f"fluxo {j + 1}")
        for tb in res["backs"][nm]:
            ax.plot([tb], [np.interp(tb - PRE, res["t"], np.nan_to_num(res["X"][:, j]))],
                    "v", ms=4, color=f"C{j}", alpha=0.7)
    for e in res["events"]:
        ax.axvline(e["t"], color="0.6", lw=0.4, ls=":")
    ax.axhline(res["c_pkts"], color="k", ls="--", lw=0.8, label=f"c = BDP + B = {res['c_pkts']:.1f}")
    ax.set_xlabel("tempo (s)"); ax.set_ylabel("cwnd (pacotes)")
    ax.set_title(f"Reno, n={res['n']}, C={res['C']:g} Mb/s, B={res['B']}, RTT={res['rtt_ms']:g} ms "
                 "(triangulos = reducoes detectadas por detect_backoffs)", fontsize=9)
    ax.legend(loc="upper right", fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def plot_decomp(res, path):
    t, d = res["t"], res["dec"]
    fig, ax = plt.subplots(figsize=(10, 4.2))
    floor = 1e-8
    ax.semilogy(t, np.where(d["U"] > floor, d["U"], np.nan), lw=0.8, label=r"$\mathcal{U}(t)$ injustica")
    ax.semilogy(t, np.where(d["I"] > floor, d["I"], np.nan), lw=0.8, label=r"$\mathcal{I}(t)$ ineficiencia")
    ax.semilogy(t, np.where(d["D"] > floor, d["D"], np.nan), lw=1.4, ls="--", color="k", alpha=0.6,
                label=r"$D_{IS}(x\|x^\star)=\mathcal{U}+\mathcal{I}$")
    for e in res["events"]:
        ax.axvline(e["t"], color="0.6", lw=0.4, ls=":")
    ax.axvline(res["t_ss"], color="C3", lw=0.8, ls="-.", label="fim do slow start (ambos)") if np.isfinite(res["t_ss"]) else None
    ax.set_xlabel("tempo (s)"); ax.set_ylabel("escala log")
    ax.set_title(f"Decomposicao pitagorica: max|D-(U+I)| = {res['identidade']['max_abs_erro']:.1e}", fontsize=9)
    ax.legend(loc="upper right", fontsize=8); ax.grid(alpha=0.3, which="both")
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def ci95(v):
    v = np.asarray(v, float)
    if v.size < 2:
        return float(v.mean()) if v.size else float("nan"), float("nan"), float("nan")
    m, se = v.mean(), v.std(ddof=1) / np.sqrt(v.size)
    h = stats.t.ppf(0.975, v.size - 1) * se
    return float(m), float(m - h), float(m + h)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config_dir", help="ex.: dados/p4/reno-n2-B100 (contem rep1, rep2, ...)")
    ap.add_argument("--out-prefix", default="p4")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--plot-dir", default=".")
    args = ap.parse_args()
    tag = args.tag or os.path.basename(os.path.normpath(args.config_dir))
    reps = sorted(glob.glob(os.path.join(args.config_dir, "rep*")),
                  key=lambda p: int("".join(ch for ch in os.path.basename(p) if ch.isdigit())))
    results = [analyse_run(r) for r in reps]
    plot_cwnd(results[0], os.path.join(args.plot_dir, f"{args.out_prefix}-cwnd-{tag}.png"))
    plot_decomp(results[0], os.path.join(args.plot_dir, f"{args.out_prefix}-decomp-{tag}.png"))

    per_rep = []
    for r in results:
        rm = float(np.mean(r["ratios"])) if r["ratios"] else float("nan")
        rs = float(np.mean(r["ratios_sync"])) if r["ratios_sync"] else float("nan")
        per_rep.append({"rep": os.path.basename(r["dir"]), "n_eventos": r["sync"]["n_eventos"],
                        "frac_sincronizados": r["sync"]["frac_sincronizados"],
                        "n_razoes": len(r["ratios"]), "razao_media": rm,
                        "n_razoes_sync": len(r["ratios_sync"]), "razao_media_sync": rs,
                        "identidade_max_abs": r["identidade"]["max_abs_erro"],
                        "vazao_total_Mbps": r["vazao_total_Mbps"], "timeouts": r["n_timeouts"],
                        "loadavg_fim": r["loadavg_fim"], "soma_cwnd_antes_perda": r["antes_perda_soma_cwnd_media"],
                        "c_pkts": r["c_pkts"], "sync": r["sync"]})
    vals = [p["razao_media"] for p in per_rep if np.isfinite(p["razao_media"])]
    vals_s = [p["razao_media_sync"] for p in per_rep if np.isfinite(p["razao_media_sync"])]
    pooled = [q for r in results for q in r["ratios"]]
    m, lo, hi = ci95(vals)
    ms, los, his = ci95(vals_s)
    resumo = {"config": tag, "n_reps": len(results), "razao_media_por_rep": vals,
              "razao_media": m, "IC95": [lo, hi], "razao_media_sync": ms, "IC95_sync": [los, his],
              "razao_mediana_agregada": float(np.median(pooled)) if pooled else None,
              "n_razoes_total": len(pooled), "beta2": 0.25, "por_rep": per_rep,
              "params": {"DELTA": DELTA, "PRE": PRE, "POS": POS, "PISO": PISO, "DT": DT}}
    out = os.path.join(args.plot_dir, f"{args.out_prefix}-resumo-{tag}.json")
    with open(out, "w") as fh:
        json.dump(resumo, fh, indent=2, default=float)
    print(json.dumps(resumo, indent=2, default=float))
    print(f"gravado {out}")


if __name__ == "__main__":
    main()
