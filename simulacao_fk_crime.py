# Simulação de manchas criminais no CPC I e filtragem espectral 2D (domínio kx-ky).
# Análogo espacial do Filtro_corte_FK.m: lá (t, x) -> (f, k); aqui (x, y) -> (kx, ky).
# Uso: python simulacao_fk_crime.py   -> grava Figura2_Simulacao_FK.png
# As funções (simula, espectro, filtra, G, acerto) são reaproveitadas por varredura_fk.py.
import os, math
import numpy as np
import shapefile
from shapely.geometry import shape
from shapely.ops import unary_union
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path

os.chdir(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

# ---------------- geometria: CPC I em km (projeção equiretangular local) ----------------
polys = [shape(s.__geo_interface__) for s in shapefile.Reader(shp=open('dados/cpc1/CPC1.shp', 'rb')).shapes()]
u = unary_union([g.buffer(1e-4) for g in polys]).buffer(-1e-4)
cpc = max(getattr(u, 'geoms', [u]), key=lambda p: p.area)
r = shapefile.Reader('dados/bairros/PA_bairros_CD2022.shp', encoding='utf-8')
bairros = {s.record['NM_BAIRRO']: shape(s.shape.__geo_interface__) for s in r.iterShapeRecords() if s.record['NM_MUN'] == 'Belém'}

LON0, LAT0 = cpc.centroid.x, cpc.centroid.y
def km(lon, lat):
    return (np.asarray(lon) - LON0) * 111.32 * math.cos(math.radians(LAT0)), (np.asarray(lat) - LAT0) * 110.57

def ponto(nome):  # ponto interno do bairro (dentro do CPC I), em km
    p = bairros[nome].intersection(cpc).representative_point()
    return np.array(km(p.x, p.y))

ring = np.array(cpc.exterior.coords)
rx, ry = km(ring[:, 0], ring[:, 1])

DX = 0.05  # célula de 50 m
x = np.arange(rx.min() - 0.2, rx.max() + 0.2, DX)
y = np.arange(ry.min() - 0.2, ry.max() + 0.2, DX)
X, Y = np.meshgrid(x, y)
mask = Path(np.c_[rx, ry]).contains_points(np.c_[X.ravel(), Y.ravel()]).reshape(X.shape)
ORDEM = np.random.default_rng(0).permutation(int(mask.sum()))                # ordem fixa para desempate na métrica

# ---------------- componentes da intensidade "verdadeira" ----------------
# Locais FICTÍCIOS, só para o experimento sintético.
c = ponto('Campina')
tendencia = 1.5 * np.exp(-np.hypot(X - c[0], Y - c[1]) / 2.5)          # escala regional (km)
HOT = [(ponto(n), s, a) for n, s, a in
       [('Guamá', 0.20, 4), ('Montese (Terra Firme)', 0.15, 5), ('Jurunas', 0.18, 4),
        ('Pedreira', 0.25, 3), ('Marambaia', 0.22, 3), ('Curió-Utinga', 0.20, 3)]]  # (centro, sigma km, amplitude)
SIGMA_MEDIO = np.mean([s for _, s, _ in HOT])
a, b = ponto('São Brás'), ponto('Castanheira')                        # corredor tipo Av. Almirante Barroso
ab = b - a
t = np.clip(((X - a[0]) * ab[0] + (Y - a[1]) * ab[1]) / (ab @ ab), 0, 1)
corredor = 1.5 * np.exp(-np.hypot(X - a[0] - t * ab[0], Y - a[1] - t * ab[1])**2 / (2 * 0.06**2))

def simula(escala=1.0, fs=1.0, seed=42, ft=1.0):
    """escala: multiplica a intensidade (menos ocorrências = mais ruído relativo).
    fs: multiplica o sigma das manchas. ft: multiplica a tendência regional (0 = sem tendência).
    Devolve intensidade, contagens e máscara da verdade."""
    manchas = sum(amp * np.exp(-((X - p[0])**2 + (Y - p[1])**2) / (2 * (s * fs)**2)) for p, s, amp in HOT)
    lam = escala * (ft * tendencia + manchas + corredor) * mask
    Z = np.random.default_rng(seed).poisson(lam).astype(float)        # ruído de Poisson
    return lam, Z, (manchas > 0.5) & mask

# ---------------- transformada 2D e filtros ----------------
ny, nx = X.shape
N = 2 ** math.ceil(math.log2(2 * max(ny, nx)))                         # zero-padding contra aliasing circular
k = np.fft.fftfreq(N, DX)                                              # ciclos/km
KX, KY = np.meshgrid(k, k)
K = np.hypot(KX, KY)

def espectro(Z):
    media = Z[mask].mean()                                             # remove média: evita degrau na borda
    return np.fft.fft2(np.where(mask, Z - media, 0.0), s=(N, N)), media

def filtra(F, H):
    return np.where(mask, np.real(np.fft.ifft2(F * H))[:ny, :nx], np.nan)

def G(lam_c):
    # Passa-baixa gaussiano com comprimento de onda de corte lam_c (km).
    # Equivale a um KDE gaussiano de largura sigma = lam_c / (2*pi).
    return np.exp(-0.5 * (K * lam_c)**2)

u_dir = ab / np.linalg.norm(ab)                                        # direção do corredor
cos_dir = np.abs(KX * u_dir[0] + KY * u_dir[1]) / np.where(K == 0, 1, K)
s1, s2 = math.sin(math.radians(8)), math.sin(math.radians(20))
leque = np.clip((s2 - cos_dir) / (s2 - s1), 0, 1)                      # filtro em leque (como no FK sísmico)

def acerto(M, verdade):
    """Seleciona a mesma área da verdade (células mais altas) e mede a fração dos hotspots
    verdadeiros capturada. Devolve (taxa de acerto, PAI = acerto / fração de área)."""
    v, t = M[mask], verdade[mask]
    n = int(t.sum())                                                   # exatamente n células (empates não inflam a área)
    idx = ORDEM[np.argsort(v[ORDEM], kind='stable')[-n:]]              # empates: ordem aleatória fixa, sem viés espacial
    hit = t[idx].sum() / n
    return hit, hit * t.size / n

if __name__ == '__main__':
    lam, Z, verdade = simula()
    F, media = espectro(Z)
    H = {'regional': G(6.0),                    # sigma ~ 0.95 km
         'kde':      G(0.6),                    # KDE clássico, sigma ~ 95 m (baseline da criminologia)
         'banda':    G(0.6) - G(6.0),           # passa-banda: remove ruído E tendência -> hotspots locais
         'leque':    leque * (G(0.3) - G(6.0))} # direcional: realça feições alinhadas ao corredor
    R = {n: filtra(F, h) for n, h in H.items()}
    R['regional'] += media; R['kde'] += media

    # verificação: filtro passa-tudo devolve o dado original
    assert np.allclose(filtra(F, np.ones_like(K))[mask], Z[mask] - media)

    print(f'área de hotspot verdadeira: {verdade.sum() / mask.sum():.1%} do CPC I')
    for nome, M in [('contagem bruta', Z), ('KDE (sigma 95 m)', R['kde']), ('passa-banda', R['banda'])]:
        h, pai = acerto(M, verdade)
        print(f'{nome:18s} acerto={h:5.1%}  PAI={pai:5.1f}')

    # ---------------- figura ----------------
    ext = [x[0], x[-1], y[0], y[-1]]
    fig, axs = plt.subplots(2, 3, figsize=(7.5, 5.6), dpi=300, constrained_layout=True)
    def mapa(ax, M, titulo, cmap='inferno'):
        im = ax.imshow(np.where(mask, M, np.nan), origin='lower', extent=ext, cmap=cmap)
        ax.plot(rx, ry, 'k', lw=0.6); ax.set_title(titulo, fontsize=8)
        ax.set_aspect('equal'); ax.tick_params(labelsize=6)
        fig.colorbar(im, ax=ax, shrink=0.75).ax.tick_params(labelsize=6)
    mapa(axs[0, 0], lam, '(a) Intensidade verdadeira')
    mapa(axs[0, 1], Z, '(b) Ocorrências simuladas (Poisson)')
    sp = np.fft.fftshift(np.log10(np.abs(F) + 1)); ks = np.fft.fftshift(k)
    ax = axs[0, 2]
    im = ax.imshow(sp, origin='lower', extent=[ks[0], ks[-1], ks[0], ks[-1]], cmap='viridis')
    for lc, st in [(6.0, '--'), (0.6, '-')]:
        ax.add_patch(plt.Circle((0, 0), 1 / lc, fill=False, color='w', ls=st, lw=0.7))
    nrm = np.array([-u_dir[1], u_dir[0]])  # o corredor concentra energia na direção normal a ele
    ax.plot([-3 * nrm[0], 3 * nrm[0]], [-3 * nrm[1], 3 * nrm[1]], 'r:', lw=0.8)
    ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_aspect('equal')
    ax.set_title(r'(c) Espectro de amplitude $|Z(k_x,k_y)|$', fontsize=8)
    ax.set_xlabel(r'$k_x$ (ciclos/km)', fontsize=7); ax.set_ylabel(r'$k_y$ (ciclos/km)', fontsize=7); ax.tick_params(labelsize=6)
    fig.colorbar(im, ax=ax, shrink=0.75).ax.tick_params(labelsize=6)
    mapa(axs[1, 0], R['regional'], '(d) Passa-baixa: tendência regional')
    mapa(axs[1, 1], R['banda'], '(e) Passa-banda: hotspots locais', 'RdBu_r')
    mapa(axs[1, 2], R['leque'], '(f) Filtro em leque: corredor', 'RdBu_r')
    for ax in axs[1]:
        ax.set_xlabel('x (km)', fontsize=7)
    for ax in axs[:, 0]:
        ax.set_ylabel('y (km)', fontsize=7)
    virgula = plt.FuncFormatter(lambda v, _: f'{v:g}'.replace('.', ','))  # decimal com vírgula
    for a in fig.axes:
        a.xaxis.set_major_formatter(virgula); a.yaxis.set_major_formatter(virgula)
    fig.savefig('Figura2_Simulacao_FK.png'); fig.savefig('Figura2_Simulacao_FK.svg')
    print('ok: Figura2_Simulacao_FK.png')
