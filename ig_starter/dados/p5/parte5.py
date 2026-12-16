"""Parte 5: lei de escala janela x perda (Reno).

Le as rodadas dados/p5/reno-p*/rep*/ (uma por valor de p e repeticao), calcula a janela
media de cada rodada descartando os primeiros DESCARTE_S segundos, ajusta a reta
log(w) x log(p) e estima alpha = -1/inclinacao com IC 95%. Gera dados/p5/p5-scaling.png.

    python3 dados/p5/parte5.py                 # a partir de ig_starter/
    python3 dados/p5/parte5.py --cc cubic      # mesma analise para outro algoritmo (bonus B12)
"""
import argparse
import glob
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

AQUI = Path(__file__).resolve().parent            # dados/p5/
RAIZ = AQUI.parents[1]                            # ig_starter/
sys.path.insert(0, str(RAIZ))
from ig_metrics import detect_backoffs  # noqa: E402

DESCARTE_S = 20.0      # descarta o slow start inicial (enunciado, 5.1)
MATHIS = 1.22          # w ~ 1,22 / sqrt(p)

# t de Student bilateral 95% por graus de liberdade (evita depender do scipy)
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306,
       9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145, 15: 2.131,
       16: 2.120, 18: 2.101, 20: 2.086, 25: 2.060, 30: 2.042}


def t95(gl: int) -> float:
    if gl <= 0:
        return float("nan")
    chaves = [k for k in T95 if k <= gl]
    return T95[max(chaves)] if gl <= 30 else 1.96


def ic95(v) -> tuple[float, float]:
    """Media e meia-largura do IC 95% (t de Student)."""
    v = np.asarray(v, float)
    if v.size < 2:
        return float(v.mean()), float("nan")
    return float(v.mean()), t95(v.size - 1) * v.std(ddof=1) / np.sqrt(v.size)


def ler_rodada(run: str) -> dict | None:
    meta = json.load(open(os.path.join(run, "metadata.json")))
    args = meta["args"]
    df = pd.read_csv(os.path.join(run, "flow1.csv"))
    t = df.t_s.to_numpy() - df.t_s.iloc[0]
    regime = t >= DESCARTE_S
    if regime.sum() < 10:
        print(f"  !! {run}: menos de {DESCARTE_S:.0f} s de dados, rodada descartada")
        return None
    w = df.cwnd_pkts.to_numpy(float)
    srtt = df.srtt_ms.to_numpy(float) / 1000.0
    red, to = detect_backoffs(t, w, df.ssthresh_pkts.to_numpy(float),
                              min_gap=0.5 * float(np.nanmedian(srtt)))
    dur = t[regime][-1] - t[regime][0]
    # vazao no regime, para conferir que o gargalo nao limitou (deve ficar abaixo de bw)
    b = df.bytes_acked.to_numpy(float)
    vazao = 8e-6 * (b[regime][-1] - b[regime][0]) / dur if dur > 0 else float("nan")
    return {
        "run": run,
        "cc": args["cc"],
        "p": args["loss"] / 100.0,          # --loss e em porcento
        "rtt_prop_ms": float(str(args["rtt_ms"]).split(",")[0]),
        "bw": args["bw"],
        "w_media": float(np.mean(w[regime])),
        "srtt_ms": float(np.nanmean(srtt[regime]) * 1000),
        "reducoes": int(np.sum(red >= DESCARTE_S)),
        "timeouts": int(np.sum(to >= DESCARTE_S)),
        "duracao_s": float(dur),
        "vazao_mbps": float(vazao),
    }


def ajuste_loglog(p, w):
    """Minimos quadrados de log w = a + b log p. Devolve b, IC 95% de b, a e R^2."""
    x, y = np.log(p), np.log(w)
    n = x.size
    b, a = np.polyfit(x, y, 1)
    res = y - (a + b * x)
    r2 = 1 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum()
    se_b = np.sqrt((res ** 2).sum() / (n - 2) / ((x - x.mean()) ** 2).sum()) if n > 2 else np.nan
    return b, t95(n - 2) * se_b, a, r2


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cc", default="reno")
    ap.add_argument("-o", "--output", default=str(AQUI / "p5-scaling.png"))
    a = ap.parse_args()

    runs = sorted(glob.glob(str(AQUI / f"{a.cc}-p*" / "rep*")))
    if not runs:
        sys.exit(f"Nenhuma rodada em {AQUI}/{a.cc}-p*/rep*. Rode antes: sudo ./run_p5.sh")

    linhas = [r for r in (ler_rodada(r) for r in runs) if r]
    d = pd.DataFrame(linhas).sort_values(["p", "run"])
    d.to_csv(AQUI / f"resumo-{a.cc}.csv", index=False)

    print(f"===== Parte 5: {a.cc}, {len(d)} rodadas =====")
    print(d[["run", "p", "w_media", "srtt_ms", "reducoes", "timeouts", "vazao_mbps"]]
          .assign(run=lambda x: x.run.str.replace(str(AQUI) + "/", ""))
          .to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    if (d.vazao_mbps > 0.9 * d.bw).any():
        print("  !! alguma rodada passou de 90% da capacidade: o gargalo pode ter limitado a janela")

    # ---- 5.1: media por p (IC 95% entre repeticoes) e ajuste log-log
    g = []
    for p, grupo in d.groupby("p"):
        m, h = ic95(grupo.w_media)
        g.append({"p": p, "reps": len(grupo), "w": m, "ic": h,
                  "mathis": MATHIS / np.sqrt(p), "reducoes": grupo.reducoes.mean(),
                  "timeouts": grupo.timeouts.mean(), "srtt_ms": grupo.srtt_ms.mean(),
                  "duracao_s": grupo.duracao_s.mean()})
    g = pd.DataFrame(g)

    print("\n[5.1] janela media por p (IC 95% entre repeticoes) e lei de Mathis")
    for _, r in g.iterrows():
        print(f"  p = {r.p:.0e} | reps {int(r.reps)} | w = {r.w:7.2f} +- {r.ic:6.2f} pacotes"
              f" | Mathis 1,22/sqrt(p) = {r.mathis:7.2f} | razao medido/Mathis = {r.w / r.mathis:.2f}")

    if len(g) < 2:
        sys.exit("[5.1] preciso de pelo menos dois valores de p para ajustar a reta")

    # ajuste com todas as rodadas (cada repeticao e um ponto)
    b, hb, a0, r2 = ajuste_loglog(d.p.to_numpy(), d.w_media.to_numpy())
    alfa = -1 / b
    # IC de alpha = -1/b: transforma os extremos do IC da inclinacao
    lo, hi = sorted((-1 / (b - hb), -1 / (b + hb))) if np.isfinite(hb) and abs(b) > hb else (np.nan, np.nan)
    print(f"[5.1] inclinacao log w x log p = {b:.3f} +- {hb:.3f} (IC 95%, {len(d)} rodadas), R^2 = {r2:.4f}")
    print(f"[5.1] alpha_hat = -1/inclinacao = {alfa:.2f}  (IC 95%: {lo:.2f} a {hi:.2f}); teoria Reno: alpha = 2 (inclinacao -0,5)")
    print(f"[5.1] constante ajustada: w = {np.exp(a0):.3f} * p^({b:.3f}); Mathis: w = 1,22 * p^(-0,5)")

    # ajuste so com as medias (conferencia)
    bm, hbm, _, r2m = ajuste_loglog(g.p.to_numpy(), g.w.to_numpy())
    print(f"[5.1] (conferencia) ajuste so das medias: inclinacao {bm:.3f} +- {hbm:.3f}, alpha {-1 / bm:.2f}, R^2 {r2m:.4f}")

    # ---- 5.2: eventos de perda por ponto e duracao equivalente ao simula_aimd.py
    print("\n[5.2] eventos de perda por rodada (depois dos primeiros 20 s)")
    for _, r in g.iterrows():
        rtt_s = r.srtt_ms / 1000
        rtts = r.duracao_s / rtt_s
        print(f"  p = {r.p:.0e} | {r.reducoes:6.1f} reducoes + {r.timeouts:4.1f} timeouts por rodada"
              f" | ~{rtts:6.0f} RTTs (srtt medio {r.srtt_ms:.0f} ms)"
              f" | erro relativo esperado da media ~ 1/sqrt(eventos) = {1 / np.sqrt(max(r.reducoes, 1)):.1%}"
              f" | 2e5 RTTs = {2e5 * rtt_s / 3600:.1f} h de experimento")

    # ---- grafico obrigatorio
    fig, ax = plt.subplots(figsize=(7, 5))
    for _, r in g.iterrows():
        ax.scatter(np.full(int(r.reps), r.p), d[d.p == r.p].w_media, s=14, color="0.6", zorder=2)
    ax.errorbar(g.p, g.w, yerr=g.ic, fmt="o", color="#1f5fa8", capsize=4, ms=7, zorder=3,
                label=f"{a.cc} medido (média ± IC 95%)")
    pp = np.logspace(np.log10(g.p.min()) - 0.2, np.log10(g.p.max()) + 0.2, 50)
    ax.plot(pp, np.exp(a0) * pp ** b, "-", color="#1f5fa8", lw=1.5,
            label=f"ajuste: inclinação {b:.3f} ± {hb:.3f}  →  α̂ = {alfa:.2f}")
    ax.plot(pp, MATHIS / np.sqrt(pp), "--", color="#d2551e", lw=1.5,
            label="teoria (Mathis): 1,22/√p, inclinação −1/2")
    ax.set(xscale="log", yscale="log", xlabel="probabilidade de perda p",
           ylabel="janela média w̄ (pacotes)",
           title=f"Parte 5: janela × perda ({a.cc}, RTT {d.rtt_prop_ms.iloc[0]:.0f} ms, {d.bw.iloc[0]:g} Mb/s)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(a.output, dpi=150)
    print(f"\ngrafico salvo em {a.output}")


if __name__ == "__main__":
    main()
