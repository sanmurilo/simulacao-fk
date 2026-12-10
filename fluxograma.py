# Fluxograma do método (Figura 1 do artigo).
# Uso: python fluxograma.py   -> grava Figura_Fluxograma.png
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'
TINTA, CINZA, AZUL, LARANJA, VERDE = '#191919', '#999999', '#257de0', '#f47230', '#00b894'

fig = plt.figure(figsize=(6.3, 6.4), dpi=300)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')

# faixas dos dois domínios
for y0, y1, cor, rot in [(64, 99, '#f2f2f2', 'Domínio espacial (x, y)'),
                         (30, 63, '#e9f2fc', r'Domínio dos números de onda ($k_x$, $k_y$)'),
                         (1, 29, '#f2f2f2', 'Domínio espacial (x, y)')]:
    ax.add_patch(Rectangle((0.5, y0), 99, y1 - y0, color=cor, lw=0, zorder=0))
    ax.text(2.2, (y0 + y1) / 2, rot, rotation=90, ha='center', va='center', fontsize=6.5, style='italic', color='#666666')

def caixa(x0, x1, yc, h, titulo, texto, borda=TINTA):
    ax.add_patch(FancyBboxPatch((x0, yc - h / 2), x1 - x0, h, boxstyle='round,pad=0,rounding_size=1.2',
                                fc='white', ec=borda, lw=1.0, zorder=2))
    ax.text((x0 + x1) / 2, yc + h / 2 - 1.6, titulo, ha='center', va='top', fontsize=7.5, weight='bold', color=TINTA, zorder=3)
    ax.text((x0 + x1) / 2, yc - h / 2 + 1.4, texto, ha='center', va='bottom', fontsize=6.6, color=TINTA, zorder=3, linespacing=1.25)

def seta(x0, y0, x1, y1, tracejada=False, cor=TINTA):
    ax.annotate('', (x1, y1), (x0, y0), zorder=1,
                arrowprops=dict(arrowstyle='-|>', color=cor, lw=0.9, shrinkA=0, shrinkB=0, ls='--' if tracejada else '-'))

X0, X1, XC = 8, 70, 39
caixa(X0, X1, 92, 9, '1. Ocorrências', 'pontos simulados por um processo de Poisson no CPC I:\ntendência regional + 6 manchas + corredor (verdade conhecida)')
caixa(X0, X1, 80.5, 8, '2. Grade de contagens', 'células de 50 m e máscara do polígono do CPC I')
caixa(X0, X1, 69.5, 8, '3. Pré-processamento', 'remoção da média e preenchimento com zeros (1.024 × 1.024)')
caixa(X0, X1, 56, 9, '4. Transformada de Fourier 2D (FFT)', r'espectro $Z(k_x, k_y)$: cada ponto é uma escala e uma direção')
caixa(74, 98.5, 56, 13, 'Espectro de potência', 'patamar do ruído = N\n→ limite inferior do\ncorte λ₁ (Seção 2.5)', borda=CINZA)

# filtros (multiplicação no domínio espectral)
FILTROS = [('Passa-baixa', r'$G_{6}$' + '\ntendência regional', CINZA),
           ('KDE (referência)', r'$G_{0{,}6}$' + '\npassa-baixa', LARANJA),
           ('Passa-banda', r'$G_{0{,}6}-G_{6}$' + '\nhotspots locais', VERDE),
           ('Leque', r'$L(\theta)\,(G_{0{,}3}-G_{6})$' + '\ncorredor', CINZA)]
L, G0 = 21.0, 2.17                                         # 4 caixas de 8 a 98,5
xs = [8 + i * (L + G0) for i in range(4)]
for i, ((t, s, c), x) in enumerate(zip(FILTROS, xs)):
    caixa(x, x + L, 38.5, 11, t, s, borda=c)
    xo = XC + (i - 1.5) * 9                               # pontos de saída/chegada espaçados
    seta(xo, 51.5, x + L / 2, 44)                         # espectro -> filtro
    seta(x + L / 2, 33, xo, 25.5)                         # filtro -> inversa
ax.text(XC + 1.2, 48.3, r'× $H(\mathbf{k})$', fontsize=6.6, color=TINTA, ha='left')
seta(86.2, 49.5, xs[2] + L / 2 + 3, 44, tracejada=True, cor=CINZA)
ax.text(87, 46.3, 'orienta λ₁', fontsize=6.2, color='#666666', ha='left', style='italic')

caixa(X0, X1, 21.5, 8, '5. Transformada inversa', 'mapas filtrados de volta ao espaço, recortados pela máscara')
caixa(X0, X1, 8.5, 11, '6. Avaliação', 'células de maior valor comparadas com a verdade conhecida:\ntaxa de acerto e PAI; 20 simulações e análise de sensibilidade')

for y0, y1 in [(87.5, 84.5), (76.5, 73.5), (65.5, 60.5), (17.5, 14)]:
    seta(XC, y0, XC, y1)
seta(X1, 56, 74, 56)                                      # espectro -> espectro de potência

fig.savefig('Figura_Fluxograma.png'); fig.savefig('Figura_Fluxograma.svg')
print('ok: Figura_Fluxograma.png')
