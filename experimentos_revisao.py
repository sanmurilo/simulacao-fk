# Experimentos pedidos na revisão (dez. 2026):
# (1) sensibilidade ao corte regional λ2 (antes fixo em 6 km);
# (2) disposição das manchas sorteada a cada realização (antes fixa).
# Uso: python experimentos_revisao.py   -> imprime as tabelas e grava experimentos_revisao.csv
import csv
import numpy as np
from simulacao_fk_crime import (X, Y, mask, tendencia, corredor, HOT,
                                espectro, filtra, G, acerto, simula)

LC = 0.6
T975 = {19: 2.093, 49: 2.010}          # t de Student bicaudal 95%

def resumo(a):
    """média, desvio e IC 95% da média de um vetor de réplicas."""
    n = len(a); m, s = a.mean(), a.std(ddof=1)
    h = T975[n - 1] * s / np.sqrt(n)
    return m, s, m - h, m + h

def metodos(Z, v, lreg):
    F, _ = espectro(Z)
    return (acerto(Z, v)[0], acerto(filtra(F, G(LC)), v)[0],
            acerto(filtra(F, G(LC) - G(lreg)), v)[0])

linhas = []
def guarda(exp, x, r):
    r = np.array(r)                     # (rep, 3): bruta, KDE, passa-banda
    b, k, p = (resumo(r[:, i]) for i in range(3))
    d = resumo(r[:, 2] - r[:, 1])       # diferença pareada passa-banda − KDE
    linhas.append([exp, x, *b[:2], *k[:2], *p[:2], *d])
    print(f'{exp:10s} {x:>6}  bruta {b[0]:6.1%}  KDE {k[0]:6.1%}±{k[1]:4.1%}  PB {p[0]:6.1%}±{p[1]:4.1%}'
          f'  PB−KDE {d[0]:+6.1%} [IC95 {d[2]:+.1%}; {d[3]:+.1%}]')

# ---------- (1) varredura de λ2, caso base e tendência dobrada ----------
for ft in (1.0, 2.0):
    for lreg in (2, 3, 4, 6, 9, 12, 18):
        guarda(f'lambda2_ft{ft:g}', lreg, [metodos(*simula(seed=s, ft=ft)[1:], lreg) for s in range(20)])

# ---------- (2) disposição sorteada das manchas ----------
pts = np.c_[X[mask], Y[mask]]
def layout(rng, n=6, dmin=1.0):
    """n centros sorteados dentro do CPC I, a pelo menos dmin km entre si; σ e amplitude
    sorteados nas mesmas faixas do caso base (150–250 m; 3–5 ocorrências/célula)."""
    c = []
    while len(c) < n:
        p = pts[rng.integers(len(pts))]
        if all(np.hypot(*(p - q)) >= dmin for q in c):
            c.append(p)
    return [(p, rng.uniform(0.15, 0.25), rng.uniform(3, 5)) for p in c]

def simula_layout(seed, ft):
    rng = np.random.default_rng(1000 + seed)
    hot = layout(rng)
    manchas = sum(a * np.exp(-((X - p[0])**2 + (Y - p[1])**2) / (2 * s**2)) for p, s, a in hot)
    lam = (ft * tendencia + manchas + corredor) * mask
    return rng.poisson(lam).astype(float), (manchas > 0.5) & mask

for ft in (0, 0.5, 1, 2, 4):
    guarda('layout', ft, [metodos(*simula_layout(s, ft), 6.0) for s in range(50)])
    guarda('layout_fixo', ft, [metodos(*simula(seed=s, ft=ft)[1:], 6.0) for s in range(20)])

with open('experimentos_revisao.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f, delimiter=';')
    w.writerow(['experimento', 'x', 'bruta_media', 'bruta_dp', 'kde_media', 'kde_dp', 'pb_media', 'pb_dp',
                'dif_pb_kde', 'dif_dp', 'dif_ic95_inf', 'dif_ic95_sup'])
    w.writerows([[e, x] + [f'{v:.4f}' for v in r] for e, x, *r in linhas])
