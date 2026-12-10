# Filtragem espectral bidimensional na identificação de hotspots criminais

Código e dados do experimento sintético do artigo **"Filtragem espectral bidimensional na identificação de hotspots criminais:
experimento com dados simulados na área do CPC I, Belém-PA"**.

Ocorrências são simuladas por um processo de Poisson sobre a área do Comando de Policiamento da Capital I (CPC I) da
Polícia Militar do Pará, levadas ao domínio dos números de onda pela FFT bidimensional e filtradas. O filtro passa-banda
(diferença de dois KDEs gaussianos) é comparado com o KDE e com a contagem bruta, numa grade de 50 m.
Todos os dados de ocorrência são **sintéticos**: nenhum registro policial real é usado.

## Como reproduzir

Requer Python 3.14 (testado com NumPy 2.5, Matplotlib 3.11, Shapely 2.2 e pyshp 3.1).

```
pip install -r requirements.txt
python simulacao_fk_crime.py      # Figura 3 do artigo (caso base, semente 42)
python espectro_radial.py         # Figura 4 (espectro radial e corte em função do volume de dados)
python varredura_fk.py            # Figura 5 e varredura_fk.csv (4 experimentos, 20 simulações cada)
python experimentos_revisao.py    # Tabela 2 e Seção 5.5: corte regional λ2 e manchas em posições sorteadas
python fluxograma.py              # Figura 1 (fluxograma do método)
python Figura1_Mapa_CPC_I_script.py   # Figura 2 (mapa da área de estudo)
```

`varredura_fk.py` leva alguns minutos. As figuras são gravadas em PNG e SVG na pasta do projeto.

## Reprodutibilidade

- Gerador pseudoaleatório: PCG64 (`numpy.random.default_rng`).
- Caso base ilustrado (Figura 3): semente 42.
- Experimentos de sensibilidade: sementes 0 a 19 em cada condição (média ± desvio-padrão).
- Métrica de acerto: selecionam-se as *n* células de maior valor, com *n* igual ao número de células de hotspot verdadeiro;
  empates são desfeitos por uma ordem aleatória fixa das células (semente 0).
- `varredura_fk.csv` traz os resultados usados no artigo, para conferência.
- `experimentos_revisao.csv` traz os resultados da Seção 5.5 e as diferenças pareadas (passa-banda − KDE) com IC de 95%; as manchas sorteadas usam as sementes 1000 a 1049.

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `simulacao_fk_crime.py` | grade, intensidade simulada, FFT, filtros, métrica de acerto e PAI |
| `espectro_radial.py` | espectro de potência médio por anel e patamar do ruído |
| `varredura_fk.py` | experimentos de ruído, tamanho das manchas, largura de banda e tendência regional |
| `experimentos_revisao.py` | sensibilidade ao corte regional λ2 e à disposição das manchas |
| `fluxograma.py` | fluxograma do método |
| `Figura1_Mapa_CPC_I_script.py` | mapa de localização |
| `preparar_terra_agua.py` | gera `terra_agua.pkl` (usado só no mapa) a partir dos setores censitários; não é preciso rodar |
| `dados/cpc1/` | polígono da área do CPC I |
| `dados/bairros/` | malha de bairros do Censo 2022 (IBGE), Pará |
| `dados/mun/`, `dados/uf/` | malhas municipal e estadual de 2024 (IBGE), usadas no mapa |

## Licença

Código sob licença MIT (arquivo `LICENSE`). As malhas territoriais são do IBGE, de uso público.
