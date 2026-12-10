# Filtragem espectral bidimensional na identificação de hotspots criminais

Código e dados do experimento sintético do artigo **"Filtragem espectral bidimensional na identificação de hotspots criminais:
experimento com dados simulados na área do CPC I, Belém-PA"**.

Ocorrências são simuladas por um processo de Poisson sobre a área do Comando de Policiamento da Capital I (CPC I) da
Polícia Militar do Pará, levadas ao domínio dos números de onda pela FFT bidimensional e filtradas. O filtro passa-banda
(diferença de dois KDEs gaussianos) é comparado com o KDE e com a contagem bruta, numa grade de 50 m.
Todos os dados de ocorrência são **sintéticos**: nenhum registro policial real é usado.

## Como reproduzir

### 1. Instalar o Python

Instale o Python 3.14 ou mais recente (https://www.python.org/downloads/). No Windows, marque a opção
**"Add python.exe to PATH"** na instalação. Para conferir, abra um terminal (PowerShell no Windows, Terminal no Linux/Mac) e rode:

```
python --version
```

### 2. Baixar o repositório

Com o Git:

```
git clone https://github.com/sanmurilo/simulacao-fk.git
cd simulacao-fk
```

Sem o Git: na página do repositório, clique em **Code → Download ZIP**, descompacte e abra o terminal dentro da pasta.

### 3. Criar o ambiente virtual e instalar as bibliotecas

O ambiente virtual mantém as bibliotecas do projeto separadas das do sistema.

Windows (PowerShell):

```
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

Se o PowerShell recusar a ativação, rode antes `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`.

Linux/Mac:

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Testado com NumPy 2.5, Matplotlib 3.11, Shapely 2.2 e pyshp 3.1. Nas próximas sessões, basta ativar o ambiente de novo (segunda linha).

### 4. Gerar as figuras e as tabelas

Com o ambiente ativado, rode cada script na pasta do repositório. As figuras são gravadas em PNG (300 dpi) e SVG na própria pasta;
os resultados numéricos, em CSV.

| Comando | Gera | No artigo | Tempo aprox. |
|---|---|---|---|
| `python fluxograma.py` | `Figura_Fluxograma.png` / `.svg` | Figura 1 (fluxograma do método) | ~1 s |
| `python Figura1_Mapa_CPC_I_script.py` | `Figura1_Mapa_CPC_I.png` / `.svg` | Figura 2 (mapa da área de estudo) | ~5 s |
| `python simulacao_fk_crime.py` | `Figura2_Simulacao_FK.png` / `.svg` | Figura 3 (caso base, semente 42) | ~7 s |
| `python espectro_radial.py` | `Figura3_Espectro_Radial.png` / `.svg` | Figura 4 (espectro radial e corte pelo espectro) | ~10 s |
| `python varredura_fk.py` | `Figura4_Varredura_FK.png` / `.svg` e `varredura_fk.csv` | Figura 5 e Tabela 1 | ~1 min |
| `python experimentos_revisao.py` | `experimentos_revisao.csv` | Tabela 2 e Seção 5.5 | ~2 min |

Atenção: **o número no nome do arquivo não é o número da figura no artigo** (os nomes vêm de uma versão anterior, com outra
ordem). Use a coluna "No artigo".

Os tempos foram medidos num computador pessoal comum e variam com a máquina. Os scripts podem ser rodados em qualquer ordem.
Para conferir a reprodução, compare os CSV gerados com os do repositório (`git diff` mostra se algo mudou): com as mesmas
versões das bibliotecas, os números devem ser idênticos.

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
