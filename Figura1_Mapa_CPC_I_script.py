# Figura 1: localização da área do CPC I em Belém-PA (layout cartográfico estilo QGIS).
# Uso: python Figura1_Mapa_CPC_I_script.py [CPC1.shp] [saida.png|saida.svg]
# Sem argumentos, usa dados/cpc1/CPC1.shp e grava Figura1_Mapa_CPC_I.png e .svg nesta pasta.
import sys, math, os
import shapefile
from shapely.geometry import shape, box, Point
from shapely.ops import unary_union
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle, Polygon as MPoly
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)  # caminhos relativos (dados/, terra_agua.pkl) passam a valer de qualquer lugar
D = 'dados/'
CPC_SHP = sys.argv[1] if len(sys.argv) > 1 else 'dados/cpc1/CPC1.shp'
OUTS = sys.argv[2:] or ['Figura1_Mapa_CPC_I.png', 'Figura1_Mapa_CPC_I.svg']
plt.rcParams['font.family'] = 'Times New Roman'

C_CPC, C_CPC_EDGE = '#E2C98A', '#6B4E16'   # palha, borda marrom-palha
C_BEL, C_OTHER, C_WATER = '#E3E3E3', '#F4F1EA', '#D6E6F2'
C_EDGE = '#9A9A9A'

def read(path, enc=None):
    r = shapefile.Reader(path, encoding=enc) if enc else shapefile.Reader(shp=open(path, 'rb'))
    if enc:
        return [(rec.record.as_dict(), shape(rec.shape.__geo_interface__)) for rec in r.iterShapeRecords()]
    return [({}, shape(s.__geo_interface__)) for s in r.shapes()]

def patch(geom, **kw):
    polys = [geom] if geom.geom_type == 'Polygon' else list(getattr(geom, 'geoms', []))
    verts, codes = [], []
    for p in polys:
        if p.geom_type != 'Polygon' or p.is_empty:
            continue
        for ring in [p.exterior, *p.interiors]:
            xy = list(ring.coords)
            verts += xy; codes += [Path.MOVETO] + [Path.LINETO] * (len(xy) - 2) + [Path.CLOSEPOLY]
    return PathPatch(Path(verts, codes), **kw) if verts else None

def draw(ax, geom, **kw):
    p = patch(geom, **kw)
    if p is not None:
        ax.add_patch(p)

def dms(v, lat):
    h = ('S' if v < 0 else 'N') if lat else ('W' if v < 0 else 'E')
    v = abs(v); d = int(v); m = round((v - d) * 60)
    if m == 60: d, m = d + 1, 0
    return f"{d}°{m:02d}'{h}"

# ---- dados ----
cpc = [g for _, g in read(CPC_SHP)]
bairros = [(r['NM_BAIRRO'], g) for r, g in read(D + 'bairros/PA_bairros_CD2022.shp', 'utf-8') if r['NM_MUN'] == 'Belém']
muns = read(D + 'mun/PA_Municipios_2024.shp', 'cp1252')
ufs = read(D + 'uf/BR_UF_2024.shp', 'utf-8')

# nome de cada polígono do CPC I = bairro do IBGE com maior sobreposição
cpc_named = []
for g in cpc:
    nm, bg = max(bairros, key=lambda b: b[1].intersection(g).area)
    assert bg.intersection(g).area / g.area > 0.9, nm
    cpc_named.append((nm, g))
from shapely.geometry import Polygon as SPoly
_u = unary_union([g.buffer(0.0001) for g in cpc]).buffer(-0.0001)
_u = max(getattr(_u, 'geoms', [_u]), key=lambda p: p.area)
cpc_union = SPoly(_u.exterior)  # contorno externo, sem frestas internas entre bairros

X0, X1, Y0, Y1 = -48.535, -48.365, -1.495, -1.345
view = box(X0, Y0, X1, Y1)

# ---- figura ----
W_IN = 6.3  # 16 cm
fig = plt.figure(figsize=(W_IN, W_IN * 0.665), dpi=300)
import pickle
TA = pickle.load(open('terra_agua.pkl', 'rb'))
asp = 1 / math.cos(math.radians((Y0 + Y1) / 2))
ax = fig.add_axes([0.07, 0.06, 0.63, 0.88])
ax.set_facecolor(C_WATER)
vb = view.buffer(0.05)
for nm, g in TA['land'].items():
    if nm != 'Belém':
        draw(ax, g.intersection(vb), facecolor=C_OTHER, edgecolor=C_EDGE, lw=0.4, zorder=1)
bel_land = TA['land']['Belém']
draw(ax, bel_land.intersection(vb), facecolor=C_BEL, edgecolor='#8A8A8A', lw=0.4, zorder=2)
bel_mun = [g for r, g in muns if r['NM_MUN'] == 'Belém'][0]
for nm, g in bairros:
    if g.intersects(view):
        draw(ax, g.intersection(bel_land), facecolor=C_BEL, edgecolor='#B5B5B5', lw=0.3, zorder=3)
for nm, g in cpc_named:
    draw(ax, g, facecolor=C_CPC, edgecolor='white', lw=0.45, zorder=4)
draw(ax, cpc_union, facecolor='none', edgecolor=C_CPC_EDGE, lw=1.3, zorder=5)
draw(ax, bel_mun, facecolor='none', edgecolor='#4D4D4D', lw=0.7, ls=(0, (4, 2)), zorder=5)

# rótulos dos bairros do CPC I
halo = [pe.withStroke(linewidth=1.2, foreground='white')]
NUDGE = {'Reduto': (0.0004, 0.0003), 'Campina': (-0.0015, 0.0), 'Cidade Velha': (-0.0012, 0.0006),
         'Batista Campos': (-0.0012, -0.0006), 'Cremação': (0.0022, 0.0008), 'Barreiro': (-0.0025, 0.0),
         'Sacramenta': (0.0025, -0.0008), 'Castanheira': (-0.0012, -0.0012),
         'Montese (Terra Firme)': (0.0, 0.0), 'Canudos': (0.0008, -0.0004), 'São Brás': (-0.0006, 0.0), 'Curió-Utinga': (0.004, 0.004), 'Universitário': (0.003, -0.004)}
for nm, g in cpc_named:
    p = g.representative_point() if nm not in ('Curió-Utinga', 'Universitário') else g.centroid
    dx, dy = NUDGE.get(nm, (0, 0))
    label = 'Terra Firme' if nm.startswith('Montese') else nm
    small = g.area < 1.2e-4
    ax.text(p.x + dx, p.y + dy, label.replace(' ', '\n') if (len(label) > 9 and not small) or label in ('Cidade Velha', 'Batista Campos', 'São Brás') else label,
            fontsize=4.6 if small else 5.4, ha='center', va='center', color='#3A2C0C',
            path_effects=halo, zorder=7, linespacing=0.9)

# rótulos de contexto
def lab(x, y, s, **kw):
    ax.text(x, y, s, zorder=8, path_effects=halo, **kw)
lab(-48.5115, -1.434, 'Baía do Guajará', fontsize=6.2, style='italic', color='#2B5C8A', ha='center', va='center', rotation=84)
lab(-48.440, -1.488, 'Rio Guamá', fontsize=6.5, style='italic', color='#2B5C8A', ha='center')
lab(-48.385, -1.380, 'ANANINDEUA', fontsize=5.5, color='#6E6E6E', ha='center')
lab(-48.428, -1.360, 'BELÉM', fontsize=6, color='#4D4D4D', ha='center', weight='bold')

ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect(asp)
xt = [-(48 + m / 60) for m in (32, 30, 28, 26, 24, 22)]; yt = [-(1 + m / 60) for m in (29, 27, 25, 23, 21)]
ax.set_xticks(xt); ax.set_xticklabels([dms(v, False) for v in xt], fontsize=6)
ax.set_yticks(yt); ax.set_yticklabels([dms(v, True) for v in yt], fontsize=6, rotation=90, va='center')
ax.set_yticklabels([dms(v, True) for v in yt], fontsize=6)
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=2.5, width=0.5, direction='in', pad=2)
for lbl in ax.get_yticklabels(which='both'):
    lbl.set_rotation(90)
ax.grid(color='#7F7F7F', lw=0.3, ls=(0, (2, 3)), alpha=0.7, zorder=6)
for s in ax.spines.values():
    s.set_linewidth(0.8)

# escala gráfica (km) e norte
km_deg = 111.32 * math.cos(math.radians((Y0 + Y1) / 2))
sx, sy, seg = -48.528, -1.488, 1.0 / km_deg
for i in range(4):
    ax.add_patch(Rectangle((sx + i * seg, sy), seg, 0.0012, facecolor='black' if i % 2 == 0 else 'white',
                           edgecolor='black', lw=0.4, zorder=9))
for i in (0, 2, 4):
    ax.text(sx + i * seg, sy + 0.0022, str(i), fontsize=5.8, ha='center', zorder=9, path_effects=halo)
ax.text(sx + 4 * seg + 0.0015, sy + 0.0005, 'km', fontsize=5.8, va='center', zorder=9, path_effects=halo)
nx, ny = -48.377, -1.477
ax.add_patch(MPoly([(nx, ny + 0.011), (nx - 0.0035, ny), (nx, ny + 0.003)], closed=True, facecolor='black', edgecolor='black', lw=0.4, zorder=9))
ax.add_patch(MPoly([(nx, ny + 0.011), (nx + 0.0035, ny), (nx, ny + 0.003)], closed=True, facecolor='white', edgecolor='black', lw=0.4, zorder=9))
ax.text(nx, ny + 0.0125, 'N', fontsize=7, ha='center', weight='bold', zorder=9, path_effects=halo)

# ---- mapas de localização ----
def inset(rect, title):
    a = fig.add_axes(rect); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values():
        s.set_linewidth(0.6)
    a.set_title(title, fontsize=6.5, pad=2)
    return a

a1 = inset([0.735, 0.655, 0.245, 0.28], 'Brasil')
a1.set_facecolor('white')
for r, g in ufs:
    g2 = g.simplify(0.05)
    draw(a1, g2, facecolor=C_CPC if r['SIGLA_UF'] == 'PA' else '#E3E3E3', edgecolor='#7F7F7F', lw=0.25)
a1.set_xlim(-74.5, -34); a1.set_ylim(-34.5, 6); a1.set_aspect('equal')

a2 = inset([0.735, 0.325, 0.245, 0.28], 'Pará')
for r, g in muns:
    g2 = g.simplify(0.01)
    draw(a2, g2, facecolor=C_CPC_EDGE if r['NM_MUN'] == 'Belém' else '#F4F1EA', edgecolor='#BDBDBD', lw=0.15)
pa = [g for r, g in ufs if r['SIGLA_UF'] == 'PA'][0].simplify(0.01)
draw(a2, pa, facecolor='none', edgecolor='#4D4D4D', lw=0.5)
a2.set_xlim(-59.2, -45.8); a2.set_ylim(-10.0, 2.8); a2.set_aspect('equal')
bx, by = bel_mun.centroid.x, bel_mun.centroid.y
a2.annotate('Belém', (bx, by), xytext=(bx - 4.2, by + 1.3), fontsize=6, arrowprops=dict(arrowstyle='-', lw=0.4))

# ---- legenda e créditos ----
lg = fig.add_axes([0.735, 0.175, 0.245, 0.13]); lg.axis('off')
handles = [
    MPoly([[0, 0]], facecolor=C_CPC, edgecolor=C_CPC_EDGE, lw=1.0, label='Área do CPC I (bairros)'),
    MPoly([[0, 0]], facecolor=C_BEL, edgecolor='#B5B5B5', lw=0.4, label='Demais bairros de Belém'),
    MPoly([[0, 0]], facecolor=C_OTHER, edgecolor=C_EDGE, lw=0.4, label='Municípios vizinhos'),
    MPoly([[0, 0]], facecolor=C_WATER, edgecolor='none', label='Corpos d’água'),
    Line2D([], [], color='#4D4D4D', lw=0.7, ls=(0, (4, 2)), label='Limite municipal de Belém'),
]
lg.legend(handles=handles, loc='upper left', fontsize=6, frameon=False, title='Legenda', title_fontsize=6.8,
          handlelength=1.6, handleheight=1.0, borderaxespad=0, labelspacing=0.3, alignment='left')
fig.text(0.735, 0.02, 'Sistema de Referência Geográfica:\nSIRGAS 2000\nBase: IBGE (2022; 2024)\nÁrea do CPC I: PMPA (2026)',
        fontsize=5.6, va='bottom', linespacing=1.15)
lg.set_ylim(0, 1)

for OUT in OUTS:
    fig.savefig(OUT, dpi=300)
print('ok', [n for n, _ in cpc_named])
