# Varredura de sensibilidade do experimento sintético (Figura 4 + tabela).
# (a) nível de ruído (total de ocorrências), (b) tamanho das manchas, (c) largura de banda do filtro,
# (d) intensidade da tendência regional (0 = sem tendência).
# Uso: python varredura_fk.py   -> grava Figura4_Varredura_FK.png e varredura_fk.csv
import csv
import numpy as np
import matplotlib.pyplot as plt
from simulacao_fk_crime import simula, espectro, filtra, G, acerto, SIGMA_MEDIO

REP = 20                     # simulações (sementes) por ponto
LC, LREG = 0.6, 6.0          # cortes padrão (km): KDE sigma ~95 m; tendência regional sigma ~0.95 km
METODOS = ['Contagem bruta', 'KDE', 'Passa-banda']
COR = {'Contagem bruta': '#257de0', 'KDE': '#f47230', 'Passa-banda': '#00b894'}
MARCA = {'Contagem bruta': 's', 'KDE': '^', 'Passa-banda': 'o'}

def roda(escala=1.0, fs=1.0, lc=LC, ft=1.0):
    """Acerto e PAI de cada método em REP simulações -> {metodo: array (REP, 2)}."""
    Hk, Hb = G(lc), G(lc) - G(LREG)
    out = {m: [] for m in METODOS}
    for seed in range(REP):
        lam, Z, v = simula(escala, fs, seed, ft)
        F, _ = espectro(Z)
        out['Contagem bruta'].append(acerto(Z, v))
        out['KDE'].append(acerto(filtra(F, Hk), v))
        out['Passa-banda'].append(acerto(filtra(F, Hb), v))
    return {m: np.array(r) for m, r in out.items()}, lam.sum()

ESCALAS = [0.1, 0.2, 0.5, 1, 2, 5]
FS = [0.5, 0.75, 1, 1.5, 2]
LCS = [0.3, 0.45, 0.6, 0.9, 1.2, 1.8, 2.4]
FT = [0, 0.5, 1, 2, 4]       # 0 = sem tendência regional (teste de viés da definição de hotspot)

exps = []  # (rótulo do eixo x, valores de x, resultados, nome do experimento)
res = [roda(escala=e) for e in ESCALAS]
exps.append(('Total esperado de ocorrências', [n for _, n in res], [r for r, _ in res], 'ruido'))
exps.append(('Sigma médio das manchas (m)', [1000 * SIGMA_MEDIO * f for f in FS], [roda(fs=f)[0] for f in FS], 'tamanho'))
exps.append(('Largura de banda equivalente do KDE, σ (m)', [1000 * l / (2 * np.pi) for l in LCS],
             [roda(lc=l)[0] for l in LCS], 'banda'))
exps.append(('Pico da tendência regional (ocorrências/célula)', [1.5 * f for f in FT],
             [roda(ft=f)[0] for f in FT], 'tendencia'))

with open('varredura_fk.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f, delimiter=';')
    w.writerow(['experimento', 'x', 'metodo', 'acerto_media', 'acerto_dp', 'pai_media', 'pai_dp'])
    for _, xs, rs, nome in exps:
        for xv, r in zip(xs, rs):
            for m in METODOS:
                mu, dp = r[m].mean(0), r[m].std(0)
                w.writerow([nome, f'{xv:.1f}', m, f'{mu[0]:.4f}', f'{dp[0]:.4f}', f'{mu[1]:.2f}', f'{dp[1]:.2f}'])

plt.rcParams['font.family'] = 'Times New Roman'
fig, axs = plt.subplots(2, 2, figsize=(7.5, 5.4), dpi=300, constrained_layout=True, sharey=True)
axs = axs.ravel()
for ax, (rot, xs, rs, nome), let in zip(axs, exps, 'abcd'):
    for m in METODOS:
        mu = np.array([r[m][:, 0].mean() for r in rs]); dp = np.array([r[m][:, 0].std() for r in rs])
        ax.fill_between(xs, mu - dp, mu + dp, color=COR[m], alpha=0.18, lw=0)
        ax.plot(xs, mu, color=COR[m], marker=MARCA[m], ms=4, lw=1.5, label=m)
    if nome == 'ruido':
        ax.set_xscale('log')
    ax.set_xlabel(rot, fontsize=7, color='#191919')
    ax.set_title(f'({let})', fontsize=8, loc='left', color='#191919')
    ax.grid(color='#e5e5e5', lw=0.5); ax.tick_params(labelsize=6, colors='#666666')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color('#999999')
for ax in axs[::2]:
    ax.set_ylabel('Taxa de acerto (área igual à verdade)', fontsize=7, color='#191919')
axs[0].yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{v:.0%}'))
axs[0].legend(fontsize=6, frameon=False, loc='lower right')
fig.savefig('Figura4_Varredura_FK.png'); fig.savefig('Figura4_Varredura_FK.svg')
print('ok: Figura4_Varredura_FK.png, varredura_fk.csv')
