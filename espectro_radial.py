# Espectro de potência médio por anel, normalizado pelo patamar do ruído de Poisson (N = total de ocorrências).
# (a) caso base: média e desvio-padrão de 20 simulações; (b) corte em que o espectro cai a 2x o patamar, por nível de ruído.
# Uso: python espectro_radial.py   -> grava Figura3_Espectro_Radial.png e imprime os números citados no texto
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from simulacao_fk_crime import simula, espectro, filtra, G, acerto, K

REP, LREG = 20, 6.0
BORDAS = np.arange(0.1, 10.0001, 0.05)                    # anéis de |k| (ciclos/km); abaixo de 0,1 domina a borda/média removida
KC = 0.5 * (BORDAS[1:] + BORDAS[:-1])
IDX = np.digitize(K.ravel(), BORDAS)
CONT = np.bincount(IDX, minlength=len(BORDAS) + 1)[1:len(BORDAS)]

def radial(Z):
    """Espectro de potência médio por anel, dividido por N: o patamar do ruído vale 1."""
    F, _ = espectro(Z)
    P = np.bincount(IDX, (np.abs(F) ** 2).ravel(), len(BORDAS) + 1)[1:len(BORDAS)]
    return P / CONT / Z.sum()

def corte(pr, fator=2.0):
    """Comprimento de onda (km) em que o espectro cai, pela primeira vez, a `fator` vezes o patamar."""
    return 1 / KC[np.argmax(pr < fator)]

# verificação: ruído de Poisson puro (intensidade constante) tem espectro plano em 1
lam0, _, _ = simula(seed=0)
Zr = np.random.default_rng(0).poisson(np.where(lam0 > 0, lam0.sum() / (lam0 > 0).sum(), 0.0)).astype(float)
pr0 = radial(Zr)
assert abs(pr0[KC > 2].mean() - 1) < 0.02, pr0[KC > 2].mean()

base = np.array([radial(simula(seed=s)[1]) for s in range(REP)])
lc = np.array([corte(p) for p in base])
alto = base[:, KC > 5].mean(1)
print(f'patamar (5-10 c/km): {alto.mean():.3f} ± {alto.std():.3f}')
print(f'corte 2x patamar, caso base: {lc.mean():.2f} ± {lc.std():.2f} km')

# acerto do passa-banda com o corte do espectro, em cada simulação
ac = []
for s, l1 in zip(range(REP), lc):
    lam, Z, v = simula(seed=s)
    F, _ = espectro(Z)
    ac.append(acerto(filtra(F, G(l1) - G(LREG)), v)[0])
print(f'acerto do passa-banda com o corte do espectro: {np.mean(ac):.1%} ± {np.std(ac):.1%}')

ESCALAS = [0.1, 0.2, 0.5, 1, 2, 5]
ruido = []
for e in ESCALAS:
    cs = [corte(radial(simula(escala=e, seed=s)[1])) for s in range(REP)]
    ruido.append((simula(escala=e, seed=0)[0].sum(), np.mean(cs), np.std(cs)))
    print(f'escala {e}: N~{ruido[-1][0]:.0f}  corte {np.mean(cs):.2f} ± {np.std(cs):.2f} km')

# ---------------- figura ----------------
plt.rcParams['font.family'] = 'Times New Roman'
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.3, 2.9), dpi=300, constrained_layout=True)
mu, dp = base.mean(0), base.std(0)
a1.fill_between(KC, mu - dp, mu + dp, color='#257de0', alpha=0.2, lw=0)
a1.plot(KC, mu, color='#257de0', lw=1.5, label='Simulações\n(média ± dp)')
a1.axhline(1, color='#191919', lw=1, ls='--', label='Patamar do\nruído (N)')
a1.axhline(2, color='#999999', lw=0.8, ls=':', label='2 × patamar')
for l, txt in [(LREG, '6 km'), (0.6, '0,6 km')]:
    a1.axvline(1 / l, color='#f47230', lw=0.8)
    a1.text(1 / l * 1.08, 20, txt, fontsize=7.5, color='#f47230')
a1.set_xscale('log'); a1.set_yscale('log'); a1.set_xlim(0.1, 10)
a1.set_xlabel('|k| (ciclos/km)', fontsize=8.5); a1.set_ylabel('Potência média por anel / N', fontsize=8.5)
a1.set_title('(a)', fontsize=9, loc='left'); a1.legend(fontsize=7.5, frameon=False, loc='upper right', bbox_to_anchor=(1.03, 1.0), handlelength=1.4, labelspacing=0.6)
ns, ms, ss = map(np.array, zip(*ruido))
a2.errorbar(ns, ms, ss, color='#00b894', marker='o', ms=4, lw=1.5, capsize=2)
a2.axhline(0.6, color='#f47230', lw=0.8); a2.text(ns[-1], 0.615, 'corte fixo de 0,6 km', fontsize=7.5, color='#f47230', ha='right', va='bottom')
a2.set_xscale('log')
a2.set_xlabel('Total esperado de ocorrências', fontsize=8.5); a2.set_ylabel('Corte pelo espectro, λ₁ (km)', fontsize=8.5)
a2.set_title('(b)', fontsize=9, loc='left')
a2.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{v:.1f}'.replace('.', ',')))
for ax in (a1, a2):
    ax.grid(color='#e5e5e5', lw=0.5); ax.tick_params(labelsize=7.5, colors='#666666')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
fig.savefig('Figura3_Espectro_Radial.png'); fig.savefig('Figura3_Espectro_Radial.svg')
print('ok: Figura3_Espectro_Radial.png')
