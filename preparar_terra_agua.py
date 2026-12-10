# Gera terra_agua.pkl (terra por município e corpos d'água) a partir dos setores censitários do IBGE (Censo 2022).
# Só é necessário se quiser refazer o arquivo; o pacote já traz terra_agua.pkl pronto.
# Antes, baixe PA_setores_CD2022.zip (malha de setores censitários do Censo 2022, IBGE; ver README.md) e extraia em dados/setores/.
import os, pickle
import shapefile
from shapely.geometry import shape
from shapely.ops import unary_union

os.chdir(os.path.dirname(os.path.abspath(__file__)))
X0, Y0, X1, Y1 = -48.60, -1.56, -48.28, -1.28   # recorte em torno de Belém (graus, SIRGAS 2000)
r = shapefile.Reader('dados/setores/PA_setores_CD2022.shp', encoding='utf-8')
land, water = {}, []
for s in r.iterShapeRecords():
    b = s.shape.bbox
    if b[0] > X1 or b[2] < X0 or b[1] > Y1 or b[3] < Y0:
        continue
    d = s.record.as_dict(); g = shape(s.shape.__geo_interface__).buffer(0)
    if d['CD_SIT'] == '9':          # situação 9 = massa d'água
        water.append(g)
    else:
        land.setdefault(d['NM_MUN'], []).append(g)
land = {k: unary_union(v).buffer(0) for k, v in land.items()}
pickle.dump({'land': land, 'water': unary_union(water)}, open('terra_agua.pkl', 'wb'))
print('ok:', sorted(land))
