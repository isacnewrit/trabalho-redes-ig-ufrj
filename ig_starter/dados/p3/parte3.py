import sys
from pathlib import Path
 
import numpy as np
import matplotlib.pyplot as plt
 
AQUI = Path(__file__).resolve().parent            # dados/p3/
RAIZ = AQUI.parents[1]                            # ig_starter/
sys.path.insert(0, str(RAIZ))
try:
    from ig_metrics import unfairness, inefficiency, optimum
except ImportError:
    sys.exit(f"Não encontrei ig_metrics.py em {RAIZ}. "
             "Rode o script dentro do repositório, na estrutura original.")
 
# Parte 3 - [3.1] Calculando valores de AIMD 
C, BETA = 10.0, 0.5          # Mb/s ; fração retida na perda
AI = 1.0                     # Mb/s somados a CADA fluxo por passo (RTT)
TOL = 0.05                   # para quando |x1-x2| < TOL
mu = np.ones(2)
xs = optimum(mu, C)          # (5, 5)

def aimd(x0, max_ciclos=60):
    x = np.array(x0, float)
    pts = [(0, x.copy(), "início")]
    passo = 0
    for _ in range(max_ciclos):
        x = BETA * x; passo += 1; pts.append((passo, x.copy(), "MD"))
        while True:
            # passo AI inteiro cabe ou limita exatamente na reta eficiente
            if (x + AI).sum() >= C:
                x = x + (C - x.sum()) / 2
                passo += 1; pts.append((passo, x.copy(), "pico"))
                break
            x = x + AI; passo += 1; pts.append((passo, x.copy(), "AI"))
        if abs(x[0] - x[1]) < TOL:
            break
    return pts

pts = aimd((8, 2))
P = np.array([p[1] for p in pts])
print(f"{len(pts)} pontos; ponto final {P[-1].round(4)}; ótimo {xs}")
for i, (k, x, tipo) in enumerate(pts):
    print(f"{i:3d} {tipo:6s} ({x[0]:.3f}, {x[1]:.3f})  "
          f"U={unfairness(x, mu):.4f}  I={inefficiency(x, mu, C):.4f}")

L = np.array([0, C]); lim = 1.1 * C
fig, ax = plt.subplots(figsize=(9, 9))
ax.plot(L, C - L, color="#d2551e", lw=2, label="eficiente: x1+x2=c")
ax.plot(L, L, "--", color="#2b6cb0", lw=2, label="justa: x1=x2")
ax.plot(P[:, 0], P[:, 1], "k-", lw=0.9)
ax.plot(P[:, 0], P[:, 1], "ko", ms=3)
ax.plot(*xs, "*", color="#2b6cb0", ms=16, label="x⋆ = (5, 5)")
for i, (k, x, tipo) in enumerate(pts):
    ax.annotate(f"({x[0]:.2f}, {x[1]:.2f})", x, xytext=(4, 4 if i % 2 else -9),
                textcoords="offset points", fontsize=6.5)
ax.set(xlim=(0, lim), ylim=(0, lim), aspect="equal",
       xlabel="x1 (Mb/s)", ylabel="x2 (Mb/s)",
       title=f"AIMD ideal, c = {C:g} Mb/s, início (8, 2)")
ax.legend(loc="upper right")
plt.tight_layout(); plt.savefig(Path(__file__).resolve().parent / "reno-n2-q100/aimd_ideal.png", dpi=150); plt.show()




# Parte 3 - [3.2] U para x = (1+u, 1-u) comparado com u^2
print("\n[3.2] n = 2, x = (1+u, 1-u)")
print(f"{'u':>6s} {'u^2':>10s} {'U (ig_metrics)':>15s} {'-ln(1-u^2)':>12s} {'U/u^2':>8s}")
for u in (0.2, 0.1, 0.05):
    x = np.array([1 + u, 1 - u])
    U = unfairness(x, mu)
    U_formula = -np.log(1 - u**2)
    print(f"{u:6.2f} {u**2:10.6f} {U:15.6f} {U_formula:12.6f} {U / u**2:8.4f}")