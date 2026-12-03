# motor_climex

Reimplementação aberta, em Python, do modelo bioclimático CLIMEX versão 4
(Sutherst & Maywald 1985; Sutherst et al. 1995; Kriticos et al. 2015,
*CLIMEX Version 4: Exploring the effects of climate on plants, animals and
diseases*, CSIRO). O código calcula os índices de crescimento, os índices de
estresse e o Índice Ecoclimático (EI) a partir das equações publicadas no
Capítulo 5 do Guia do Usuário do CLIMEX v4 ("CLIMEX Model Theory").

Não é uma cópia do software proprietário da CSIRO/Hearne Scientific (que é
fechado, licenciado e só roda em Windows): é uma implementação independente
do algoritmo publicado, escrita para que a modelagem de *Cuscuta partita* seja
reprodutível em qualquer máquina. As referências de seção citadas abaixo
(por exemplo "5.3.2") são as mesmas usadas nos comentários do código e
remetem ao Guia do Usuário do CLIMEX v4.

A pasta foi movida de `.claude/skills/climex-model/scripts/` para a raiz do
repositório. O arquivo `.claude/skills/climex-model/SKILL.md` continua
descrevendo o fluxo de uso original.

## Sumário

1. [Arquivos](#arquivos)
2. [Convenções de entrada](#convenções-de-entrada)
3. [Equações implementadas](#equações-implementadas)
4. [Esquema de parâmetros](#esquema-de-parâmetros-params_templatejson)
5. [Uso pela linha de comando](#uso-pela-linha-de-comando)
6. [Diferenças conhecidas em relação ao CLIMEX oficial](#diferenças-conhecidas-em-relação-ao-climex-oficial)
7. [Como a análise usa o motor](#como-a-análise-usa-o-motor)
8. [Dependências](#dependências)

## Arquivos

| Arquivo | Papel |
|---|---|
| `climex_engine.py` | Núcleo do modelo: classes `ClimexParams` (parâmetros da espécie) e `WeeklyClimate` (clima semanal), graus-dia, índices de crescimento, estresses e a função `run_climex`, que devolve o EI. Não tem CLI. |
| `climate_prep.py` | Preparação do clima: interpolação de normais mensais (12 valores) para 52 semanas, fotoperíodo por latitude, leitura da grade CliMond em `.npz` (classe `ClimondGrid`) e download de climatologia pela API Open-Meteo. Não tem CLI. |
| `climond_export.py` | Exportador único: lê uma grade CliMond em formato `.mm` (banco Microsoft Jet/Access 4.0) e grava um cache compacto `.npz`. |
| `cxp_to_params.py` | Converte um arquivo de espécie do CLIMEX/DYMEX (`.cxp`) para o JSON de parâmetros do motor. |
| `run_climex.py` | Roda o motor sobre uma lista de pontos (CSV com nome, lat, lon). |
| `map_ei.py` | Roda o motor sobre todas as células de uma grade CliMond (ou um recorte) e gera CSV e mapa PNG do EI. |
| `fit_params.py` | Ajuste simples, por busca em grade, das taxas de estresse de frio e calor contra pontos de presença. |
| `params_template.json` | Modelo de arquivo de parâmetros, com todos os campos de `ClimexParams`. |

## Convenções de entrada

O motor trabalha sempre com séries **semanais de 52 valores** para um ano
médio (normais climáticas). As unidades esperadas por `WeeklyClimate` são:

| Variável | Unidade | Obrigatória |
|---|---|---|
| `tmin`, `tmax` | °C | sim |
| `rainfall` | mm por semana | sim |
| `tavg` | °C | não (se ausente, `(tmin + tmax) / 2`) |
| `radiation` | MJ/m²/dia | não (só usada se `use_radiation = true`) |
| `daylength` | horas | não (necessária para índice de luz e diapausa) |

### Conversão de normais mensais para semanas (`climate_prep.py`)

`monthly_to_weekly_climate(tmin, tmax, precip, radiation=None, lat=None)`:

- Cada mês é posicionado no seu ponto médio (em "semanas", usando a duração
  real dos meses, com fevereiro = 28,25 dias e ano = 365,25 dias).
- Uma spline cúbica periódica (`scipy.interpolate.CubicSpline` sobre três
  cópias consecutivas do ano, para garantir continuidade entre a semana 52 e a
  semana 1) é avaliada no meio de cada uma das 52 semanas.
- Precipitação: o total mensal é convertido para mm por semana
  (`total / dias_do_mês × 365,25 / 52`), interpolado pela mesma spline e
  truncado em zero. A spline não conserva exatamente o total mensal.
- Se `lat` é informada, o fotoperíodo semanal é calculado analiticamente
  (`weekly_daylength`): declinação solar `23,44° × sen(2π(dia − 81)/365,25)`
  e ângulo horário do pôr do sol `arccos(−tan(lat)·tan(decl))`, resultando em
  `24 × ângulo / π` horas.

A docstring do módulo justifica a interpolação pelo fato de o próprio CLIMEX
derivar o ciclo semanal a partir de médias mensais (Guia do Usuário, seção 4).

### Fontes de clima suportadas

1. **CliMond** (Kriticos et al. 2012), offline: grade gerada por
   `climond_export.py` e lida por `ClimondGrid` (busca do vizinho mais
   próximo com `scipy.spatial.cKDTree`, já que a grade só contém pontos de
   terra). O `.npz` contém `location_id`, `lat`, `lon`, `tmin`, `tmax`,
   `rain`, `rham`, `rhpm` (12 meses cada). Umidade relativa (`rham`, `rhpm`)
   é carregada mas **não** é usada pelo motor.
2. **Open-Meteo**, online e sem chave: `fetch_openmeteo_climatology(lat, lon,
   start_year=1991, end_year=2020)` baixa séries diárias de Tmin, Tmax e
   precipitação do arquivo histórico (`archive-api.open-meteo.com/v1/archive`)
   e as agrega em 12 normais mensais.

## Equações implementadas

As fórmulas abaixo descrevem o que o código faz (não o que o manual diz
quando os dois divergem; as divergências estão listadas mais adiante).

### Graus-dia (auxiliar)

`dd_above_threshold(tmin, tmax, limiar)` calcula graus-dia **por dia** acima de
um limiar pelo método do seno simples (Allen 1976), descrito no código como o
equivalente fechado do procedimento de Baskerville & Emin (1969) citado pelo
CLIMEX:

- se `Tmin ≥ limiar`: `GD = Tmédia − limiar`;
- se `Tmax ≤ limiar`: `GD = 0`;
- caso contrário: `θ = arcsen((2·limiar − Tmax − Tmin)/(Tmax − Tmin))` e
  `GD = [(Tmédia − limiar)(π/2 − θ) + (Tmax − Tmin)·cos θ / 2] / π`.

`weekly_dd_above` multiplica por 7 (graus-dia semanais) e `weekly_dd_between`
calcula `7 × max(GD(DV0) − GD(DV3), 0)`, isto é, graus-dia semanais confinados
entre dois limiares.

### Índice de Temperatura, TI (5.3.2)

```
Q   = 7 × [GD_dia(DV0) − GD_dia(DV3)]          (graus-dia semanais entre DV0 e DV3)
A   = 7 × (DV1 − DV0)                           (graus-dia de uma semana a DV1 constante)
Iq  = min(Q / A, 1)
Ih  = 1                          se Tmax < DV2
    = 1 − (Tmax − DV2)/(DV3 − DV2) se DV2 ≤ Tmax < DV3
    = 0                          se Tmax ≥ DV3
TIw = Iq × Ih
```

O componente `Iq` responde ao acúmulo térmico acima do limiar inferior e o
componente `Ih` penaliza temperaturas máximas acima do ótimo superior.

### Balanço hídrico do solo e Índice de Umidade, MI (5.3.3)

O índice de umidade do solo `SM` vem de um modelo de balde simples
(linhagem Fitzpatrick 1963 / Sands & Hughes 1976), percorrido uma vez de
janeiro a dezembro a partir do solo seco (`S = 0` na semana 1):

```
ET0_dia = 0,0023 × (Tmédia + 17,8) × √(max(Tmax − Tmin, 0,1)) × 15      (mm/dia, Hargreaves)
E_sem   = max(ET0_dia, 0) × 7 × evap_coef
S       = max(S_anterior + P_sem − E_sem, 0)
SM_w    = S / Smax                    (pode passar de 1 na semana em que chove muito)
S       = min(S, Smax)                (o excedente escoa e não passa para a semana seguinte)
```

O fator 15 é uma aproximação fixa da radiação extraterrestre (MJ/m²/dia), sem
dependência de latitude ou época do ano.

O índice de umidade é a função trapezoidal (rampa 0, platô 1, rampa
descendente, 0) aplicada a `SM`:

```
MI = 0                          se SM ≤ SM0 ou SM ≥ SM3
   = (SM − SM0)/(SM1 − SM0)     se SM0 < SM < SM1
   = 1                          se SM1 ≤ SM ≤ SM2
   = 1 − (SM − SM2)/(SM3 − SM2) se SM2 < SM < SM3
```

### Índices opcionais

- **Radiação, RI (5.3.4)**: mesma função trapezoidal com `RV0..RV3` sobre a
  radiação semanal. Vale 1 se `use_radiation = false` ou se não houver
  radiação. Os scripts deste repositório nunca fornecem radiação, logo RI = 1.
- **Substrato (5.3.5)**: não implementado; tratado como 1 (não limitante).
- **Luz, LI (5.3.7)**: 0 se fotoperíodo ≤ `LT1`, 1 se ≥ `LT0`, linear entre
  os dois. Vale 1 se `use_light = false`.
- **Diapausa, DI (5.3.6 e 5.6.2)**: só atua se `use_diapause = true`,
  `DPD0 > 0` e houver fotoperíodo. Percorre as 52 semanas; para diapausa de
  inverno (`DPSW = 0`) a indução ocorre quando o fotoperíodo é menor que `DPD0`,
  Tmin menor que `DPT0` e o dia está encurtando; o término exige Tmin maior que
  `DPT1`, dia alongando e, se `DPD > 0`, pelo menos `DPD` dias de
  desenvolvimento acumulados (7 por semana com Tmin < `DPT0`). A diapausa de
  verão (`DPSW = 1`) usa Tmax e as condições invertidas. Semanas em diapausa
  têm `DI = 0`. Se a diapausa obrigatória não é completada, o EI final é 0.

### Índice de Crescimento, GI (5.3)

```
GIw = TIw × MIw × RIw × LIw × DIw        (índice biótico BIw = 1, rodada de espécie única)
GIa = 100 × Σ GIw / 52
```

Requisito térmico (`PDD`): calcula-se a soma anual de graus-dia semanais acima
de `DV0`; o número de gerações por ano é `soma / PDD`. Se `PDD > 0` e houver
menos de uma geração, o EI final é 0.

### Índices de estresse (5.4)

Todos os estresses seguem a regra de acumulação exponencial citada do Guia
(seção 5.4, p. 41): "cada semana de estresse é multiplicada pelo número de
semanas desde que o estresse ultrapassou zero". Em código
(`_accumulate_stress`):

```
c_w = c_{w−1} + 1  se base_w > 0;  c_w = 0 caso contrário
V_w = base_w × c_w
S_anual = min(100 × Σ V_w, 100)
```

O fator 100 sem divisão por 52 segue a seção 5.4 (p. 42): "um estresse
acumulado de 1,0 ou mais torna-se um índice anual de 100". O contador
reinicia a cada semana sem estresse e não atravessa a virada do ano.

Bases semanais de cada estresse:

| Estresse | Sub-modelo | Condição | Base semanal |
|---|---|---|---|
| Frio, CS (5.4.1) | temperatura mínima | Tmin < TTCS | (TTCS − Tmin) × THCS |
| | graus-dia | GD_sem(DVCS) < DTCS | (DTCS − GD_sem) × DHCS |
| | temperatura média | Tmédia < TTCSA | (TTCSA − Tmédia) × THCSA |
| Calor, HS (5.4.2) | temperatura máxima | Tmax > TTHS | (Tmax − TTHS) × THHS |
| | graus-dia | GD_sem(DVHS) > DTHS | (GD_sem − DTHS) × DHHS |
| Seca, DS (5.4.3) | umidade | SM < SMDS | (SMDS − SM) × HDS |
| Umidade, WS (5.4.4) | umidade | SM > SMWS | (SM − SMWS) × HWS |

`DVCS` vale `DV0` quando nulo e `DVHS` vale `DV3` quando nulo. `GD_sem` são
graus-dia semanais (×7).

Cada sub-modelo só é ativado quando sua taxa é maior que zero. No modo
`"auto"` (padrão de `cold_stress_mode` e `heat_stress_mode`) todos os
sub-modelos ativos são calculados separadamente e seus índices anuais são
**somados** e limitados a 100; um modo explícito (`"temperature"`,
`"degree_day"`, `"average_temperature"`) restringe o cálculo a um sub-modelo.

### Estresses de interação (5.5)

Cada um é ativado por sua taxa (`PCD`, `PHD`, `PCW`, `PHW` > 0). Nas semanas em
que a condição é verdadeira, a base é a própria taxa (constante), e a
acumulação segue a mesma regra acima.

| Estresse | Condição semanal |
|---|---|
| Frio-seco, CDX | GD_sem acima de 0 °C < DTCD **e** SM < MTCD |
| Calor-seco, HDX | Tmax > TTHD **e** SM < MTHD |
| Frio-úmido, CWX | GD_sem acima de 0 °C < DTCW **e** SM > MTCW |
| Calor-úmido, HWX | Tmax > TTHW **e** SM > MTHW |

### Índice Ecoclimático, EI (5.7)

```
SI = (1 − CS/100)(1 − DS/100)(1 − HS/100)(1 − WS/100)
SX = (1 − CDX/100)(1 − CWX/100)(1 − HDX/100)(1 − HWX/100)
EI = GIa × SI × SX                       (arredondado a 2 casas)
EI = 0 se o requisito PDD ou a diapausa obrigatória não forem satisfeitos
```

`run_climex(clima, params)` devolve um dicionário com as séries semanais
(`TI`, `MI`, `RI`, `LI`, `DI`, `SM`, `GIw`), os escalares `GIa`, `CS`, `HS`,
`DS`, `WS`, `CDX`, `HDX`, `CWX`, `HWX`, `SI`, `SX`, `EI`, além de
`annual_degree_days_DV0`, `generations_per_year`, `pdd_satisfied` e
`diapause_satisfied`.

## Esquema de parâmetros (`params_template.json`)

Os campos correspondem 1:1 aos atributos de `ClimexParams` e usam os
mnemônicos do próprio CLIMEX, de modo que arquivos de espécie publicados
possam ser reaproveitados (via `cxp_to_params.py`). Chaves iniciadas por `_`
(comentários, nome de origem, processos desativados) são ignoradas na
leitura. Os valores entre parênteses são os do template.

**Índice de temperatura**

| Campo | Significado | Unidade |
|---|---|---|
| `DV0` (10) | limiar inferior de temperatura | °C |
| `DV1` (20) | ótimo inferior | °C |
| `DV2` (30) | ótimo superior | °C |
| `DV3` (35) | limiar superior | °C |
| `PDD` (0) | graus-dia acima de DV0 por geração (0 desativa) | °C·dia |

**Índice de umidade e balanço hídrico**

| Campo | Significado | Unidade |
|---|---|---|
| `SM0` (0,1) | limiar inferior de umidade do solo | fração da capacidade |
| `SM1` (0,3) | ótimo inferior | fração |
| `SM2` (0,8) | ótimo superior | fração |
| `SM3` (1,5) | limiar superior | fração |
| `Smax` (100) | capacidade de armazenamento de água do solo | mm |
| `evap_coef` (0,8) | coeficiente multiplicador da evapotranspiração | adimensional |

**Índices opcionais**

| Campo | Significado | Unidade |
|---|---|---|
| `use_radiation` (false), `RV0`..`RV3` (5, 10, 25, 35) | ativa e define o trapézio de radiação | MJ/m²/dia |
| `use_light` (false), `LT0` (12), `LT1` (8) | ativa o índice de luz; fotoperíodo de crescimento máximo e nulo | h |
| `use_diapause` (false) | ativa a diapausa | booleano |
| `DPD0` (0) | fotoperíodo de indução (0 desativa) | h |
| `DPT0` (10), `DPT1` (15) | temperatura de indução e de término | °C |
| `DPD` (0) | dias mínimos de desenvolvimento em diapausa | dias |
| `DPSW` (0) | 0 = diapausa de inverno, 1 = de verão | inteiro |

**Estresse por frio**

| Campo | Significado | Unidade |
|---|---|---|
| `cold_stress_mode` ("auto") | `auto`, `temperature`, `degree_day` ou `average_temperature` | texto |
| `TTCS` (0), `THCS` (0) | limiar de Tmin e taxa | °C; semana⁻¹ por °C |
| `DVCS` (null), `DTCS` (20), `DHCS` (0) | base dos graus-dia (null = DV0), limiar de graus-dia semanais e taxa | °C; °C·dia/semana; semana⁻¹ por °C·dia |
| `TTCSA` (0), `THCSA` (0) | limiar de temperatura média e taxa | °C; semana⁻¹ por °C |

**Estresse por calor**

| Campo | Significado | Unidade |
|---|---|---|
| `heat_stress_mode` ("auto") | `auto`, `temperature` ou `degree_day` | texto |
| `TTHS` (40), `THHS` (0,1) | limiar de Tmax e taxa | °C; semana⁻¹ por °C |
| `DVHS` (null), `DTHS` (0), `DHHS` (0) | base dos graus-dia (null = DV3), limiar e taxa | °C; °C·dia/semana; semana⁻¹ por °C·dia |

**Estresses de seca e umidade**

| Campo | Significado | Unidade |
|---|---|---|
| `SMDS` (0), `HDS` (0) | limiar de SM para seca e taxa | fração; semana⁻¹ |
| `SMWS` (2), `HWS` (0) | limiar de SM para excesso de umidade e taxa | fração; semana⁻¹ |

**Estresses de interação** (todos 0 no template, isto é, desativados)

| Campos | Significado |
|---|---|
| `DTCD`, `MTCD`, `PCD` | frio-seco: limiar de graus-dia semanais, limiar de SM, taxa semanal |
| `TTHD`, `MTHD`, `PHD` | calor-seco: limiar de Tmax (°C), limiar de SM, taxa |
| `DTCW`, `MTCW`, `PCW` | frio-úmido: limiar de graus-dia semanais, limiar de SM, taxa |
| `TTHW`, `MTHW`, `PHW` | calor-úmido: limiar de Tmax (°C), limiar de SM, taxa |

Todas as taxas devem ser **positivas** no motor. Nos arquivos `.cxp` do CLIMEX
as taxas de frio e seca aparecem com sinal negativo; `cxp_to_params.py` e
`climex_lote.clean()` aplicam o valor absoluto.

## Uso pela linha de comando

Todos os scripts com CLI inserem a própria pasta no `sys.path`, então podem ser
chamados de qualquer diretório. Os exemplos assumem a raiz do repositório
como diretório atual.

### `climond_export.py`

Converte uma grade CliMond `.mm` (que, apesar da extensão, é um banco
Microsoft Jet/Access 4.0, conforme o cabeçalho "Standard Jet DB") em `.npz`.
Lê as tabelas `Locations` e `Monthly` (meses 0 a 11; `MinTemp`, `MaxTemp`,
`Rainfall` em mm/mês, `RHam`, `RHpm`) e descarta locais sem lat/lon ou sem os
12 meses de Tmin/Tmax. Precisa ser rodado uma única vez por grade.

```bash
python motor_climex/climond_export.py \
    --mm "software/Dymex - PPV690/MetData/CM30_1975H_V1.1.mm" \
    --out data/external/climond/cm30_1975h.npz
```

| Opção | Descrição |
|---|---|
| `--mm` | caminho do arquivo `.mm` (obrigatório) |
| `--out` | caminho do `.npz` de saída (obrigatório) |

Os caches já gerados ficam em `data/external/climond/` (`cm30_1975h.npz`,
`cm10_1975h.npz`, `cm10_2080_a2.npz`, `cm30_2000h_v3.npz`, cenários RCP 8.5 e
CMIP6 para 2050).

### `cxp_to_params.py`

Lê o formato texto `.cxp` (DYMEX Parameter Version 2.1, linhas com tokens
entre aspas e blocos `Begin Process`/`Begin Action`/`Begin Parameter`),
mapeia cada par (processo, parâmetro) para o campo correspondente de
`ClimexParams` e grava o JSON.

- Processos marcados como `"Unused"` são desativados (taxas zeradas ou
  `use_* = false`).
- `use_radiation`, `use_light` e `use_diapause` só ficam verdadeiros se o
  processo existe no arquivo e não está marcado como `Unused`; a diapausa
  também é desligada se `DPD0 = 0`.
- Taxas (`THCS`, `DHCS`, `THCSA`, `THHS`, `DHHS`, `HDS`, `HWS`, `PCD`, `PHD`,
  `PCW`, `PHW`) recebem valor absoluto.
- Os modos de estresse são fixados em `"auto"`.
- Parâmetros sem correspondência vão para a chave `_unmapped`, e processos
  desativados para `_unused_processes`, ambos ignorados pelo motor.

```bash
python motor_climex/cxp_to_params.py --cxp "Species/Bufo marinus - Cane toad.cxp" --out bufo.json
python motor_climex/cxp_to_params.py --list "software/Dymex - PPV690/Models/Climex/Species/"
```

| Opção | Descrição |
|---|---|
| `--cxp` | arquivo `.cxp` de entrada |
| `--out` | JSON de saída |
| `--list DIR` | apenas imprime, para cada `.cxp` da pasta, os valores DV0-3 e SM0-3 |

### `run_climex.py`

Roda o motor para uma lista de pontos.

```bash
python motor_climex/run_climex.py --points pontos.csv --params especie.json \
    --out resultados.csv --climate-source climond \
    --climond-npz data/external/climond/cm30_1975h.npz
```

| Opção | Padrão | Descrição |
|---|---|---|
| `--points` | obrigatória | CSV com colunas `name`, `lat`, `lon` |
| `--params` | obrigatória | JSON de parâmetros (esquema acima) |
| `--out` | obrigatória | CSV de saída |
| `--climate-source` | `climond` | `climond` (grade local, vizinho mais próximo) ou `openmeteo` (download por ponto) |
| `--climond-npz` | ver nota | caminho do `.npz` da grade CliMond |
| `--climate-cache` | nenhum | JSON de cache das climatologias baixadas (só tem efeito com `openmeteo`) |
| `--start-year`, `--end-year` | 1991, 2020 | período da climatologia Open-Meteo |
| `--sleep` | 1,0 | segundos entre chamadas à API Open-Meteo |

Saída: uma linha por ponto com `name`, `lat`, `lon`, `EI`, `GIa`, `CS`, `HS`,
`DS`, `WS`, `generations_per_year`, `pdd_satisfied`, `diapause_satisfied`; a
tabela ordenada por EI também é impressa no terminal.

**Nota sobre `--climond-npz`:** sem a opção, o script usa
`data/external/climond/cm30_1975h.npz` na raiz do repositório.

### `map_ei.py`

Roda o motor em todas as células de um `.npz` CliMond, em paralelo
(`multiprocessing.Pool`), e grava um CSV e um mapa.

```bash
python motor_climex/map_ei.py --params especie.json \
    --npz data/external/climond/cm30_1975h.npz \
    --out-csv ei.csv --out-png ei.png --bbox -82,-56,-34,13 \
    --occurrences ocorrencias.csv
```

| Opção | Descrição |
|---|---|
| `--params`, `--npz`, `--out-csv`, `--out-png` | obrigatórias |
| `--bbox minlon,minlat,maxlon,maxlat` | recorte geográfico |
| `--occurrences` | CSV com `lat`, `lon` sobreposto ao mapa em preto |
| `--limit N` | processa só as N primeiras células (teste rápido) |
| `--workers N` | número de processos (padrão: todos os núcleos) |
| `--title` | título do mapa |

O CSV tem as colunas `lat, lon, EI, GIa, CS, HS, DS, WS` (4 casas decimais).
Células em que o cálculo falha recebem `NaN` e aparecem em cinza no mapa. A
escala de cor vai de 0 a 100 (`YlOrRd`).

### `fit_params.py`

Busca em grade das taxas `THCS` e `THHS` (cada uma em `0; 0,02; 0,05; 0,1`, ou
seja, 16 combinações) a partir de um arquivo de parâmetros base. Para cada
combinação calcula a sensibilidade, isto é, a fração de pontos de presença
com EI > 0, e grava a combinação de maior sensibilidade.

```bash
python motor_climex/fit_params.py --occurrences presencas.csv \
    --base-params especie.json --climate-cache clima_cache.json --out especie_fit.json
```

| Opção | Descrição |
|---|---|
| `--occurrences` | CSV com `lat`, `lon` de presenças confirmadas |
| `--base-params` | JSON de partida |
| `--climate-cache` | cache JSON gerado por `run_climex.py --climate-source openmeteo --climate-cache ...` (chave `lat_lon` com 3 casas decimais; todos os pontos precisam estar no cache) |
| `--out` | JSON com os parâmetros escolhidos |

Limitações, conforme o próprio código: é um substituto rudimentar do ajuste
por algoritmo genético do CLIMEX (Guia, seção 6.7). Apesar de a docstring
mencionar manter a área adequada "tão restrita quanto possível", o critério
implementado é **apenas** a sensibilidade; em caso de empate fica a primeira
combinação testada (taxas menores), o que favorece modelos permissivos. A
recomendação registrada no código é fixar DV0-DV3 e SM0-SM3 pela literatura
ecofisiológica e calibrar só as taxas de estresse (Guia, seção 6.1). A análise
de *Cuscuta* não usa este script; a calibração foi feita por rodadas
explícitas em `analise_cuscuta_climex/scripts/02_calibracao.py`.

### Uso como biblioteca

```python
import sys; sys.path.insert(0, "motor_climex")
from climex_engine import ClimexParams, run_climex
from climate_prep import monthly_to_weekly_climate

p = ClimexParams(DV0=12, DV1=22, DV2=30, DV3=36, THCS=0.05, TTCS=5)
clima = monthly_to_weekly_climate(tmin12, tmax12, chuva12, lat=-18.2)
r = run_climex(clima, p)
print(r["EI"], r["GIa"], r["CS"], r["DS"])
```

## Diferenças conhecidas em relação ao CLIMEX oficial

Os pontos abaixo estão documentados nos comentários do código ou decorrem
diretamente dele. Os resultados devem ser apresentados como uma estimativa
reprodutível do CLIMEX, não como uma réplica exata.

1. **Evapotranspiração aproximada.** O Guia não publica os coeficientes exatos
   (baseados em Tetens/Fitzpatrick) usados internamente pelo CLIMEX. O motor usa
   uma fórmula do tipo Hargreaves com radiação extraterrestre fixa em
   15 MJ/m²/dia, multiplicada por `evap_coef`. Isso afeta diretamente `SM`, e
   portanto MI, DS e WS. É a principal fonte de divergência (ver o teste de
   equivalência abaixo).
2. **Balanço hídrico em passada única.** O balde começa vazio na semana 1 e o
   ano é percorrido uma só vez, sem repetir o ciclo até o equilíbrio. Em
   locais úmidos no início do ano isso pode subestimar a umidade das
   primeiras semanas.
3. **Escala do índice anual de estresse.** O índice anual é `100 × Σ V_w`
   limitado a 100 (Guia, seção 5.4, p. 42), sem média sobre 52 semanas, e o
   contador de semanas consecutivas reinicia a cada semana sem estresse.
4. **Combinação de sub-modelos de frio e calor.** Quando o arquivo de espécie
   ativa mais de um sub-modelo (por exemplo, limiar de temperatura e
   graus-dia), o modo `auto` soma os índices anuais e limita em 100. O Guia
   não descreve explicitamente essa combinação; é uma interpretação do motor.
5. **Graus-dia pelo método do seno simples** (Allen 1976), tratado no código
   como equivalente ao procedimento de Baskerville & Emin citado pelo Guia.
6. **Estresses frio-seco e frio-úmido** usam graus-dia acima de 0 °C (não
   acima de DV0), e a base semanal é a própria taxa, constante enquanto a
   condição for verdadeira.
7. **Índices não implementados ou neutros:** substrato (= 1), índice biótico
   (= 1, apenas uma espécie), radiação (= 1 sempre que a radiação não é
   fornecida, o que é o caso em todos os scripts deste repositório).
8. **Clima.** Sempre normais mensais interpoladas para 52 semanas por spline
   cúbica periódica. A grade CliMond é centrada em 1975 e a Open-Meteo usa
   1991-2020, de modo que os EI das duas fontes não são diretamente
   comparáveis. A umidade relativa da CliMond não é usada.
9. **Saída.** O CLIMEX exporta inteiros; o motor devolve o EI com 2 casas
   decimais e os demais índices em ponto flutuante.

## Como a análise usa o motor

### `analise_cuscuta_climex/scripts/climex_lote.py`

Módulo utilitário importado por praticamente todos os scripts de
`analise_cuscuta_climex/scripts/`. Ele:

- calcula `ROOT` (raiz do repositório) a partir de `__file__` e insere
  `ROOT / "motor_climex"` no `sys.path`, importando `ClimexParams`,
  `run_climex` e `monthly_to_weekly_climate`;
- define os caminhos das grades CliMond usadas (`cm30_1975h.npz`,
  `cm10_1975h.npz`, `cm10_2080_a2.npz`, `cm30_2000h_v3.npz`,
  `cm30_access1_rcp85_2050.npz`, `cm30_cnrm_rcp85_2050.npz`);
- `run_idx(params, npz, idx)` roda o motor em paralelo (pool com `fork`) sobre
  os índices de célula pedidos e devolve, por célula, `EI`, `GIa`, `TI`, `MI`,
  `CS`, `HS`, `DS`, `WS` (TI e MI como média anual × 100);
- `bbox_idx` seleciona células por retângulo e `nearest_idx` associa pontos de
  ocorrência à célula mais próxima (`cKDTree`);
- `clean(params)` descarta chaves desconhecidas e converte as taxas `THCS`,
  `DHCS`, `THCSA` e `HDS` para valores positivos (convenção do CLIMEX para o
  motor).

As rodadas de calibração de *C. partita* (`02_calibracao.py`) variam, entre
outros, `evap_coef` (0,6; 0,5; 0,4) além dos parâmetros térmicos e de umidade.

### `analise_cuscuta_climex/scripts/20_equivalencia_climex.py`

Teste de equivalência contra saídas do CLIMEX oficial existentes no
repositório (não há saída oficial para *Cuscuta partita*):

1. **Bufo marinus (sapo-cururu), estações da Austrália.** Usa o arquivo
   `Bufo marinus Reference.csv` (função "Compare Locations", rodada de 2005) e
   o arquivo de espécie `Species/Bufo marinus - Cane toad.cxp`, ambos em
   `software/Dymex - PPV690/Models/Climex/`. Os parâmetros são convertidos
   chamando `motor_climex/cxp_to_params.py` por subprocesso e limpos com
   `climex_lote.clean`; o clima vem do banco de estações
   `MetData/CX_Station_Metdata.mm` (médias mensais lidas com `access_parser`).
   O motor roda com os padrões `evap_coef = 0,8` e `Smax = 100`.
2. **CU_21 em CliMond CM10 (hipótese).** Compara `cu21.csv` com a linha
   "CU_21" de `data/processed/climex_params/Parameters_Tested.xlsx`. A
   própria docstring registra que a hipótese **não** foi confirmada (DS
   oficial igual a 0 em todas as células, r do EI = 0,18), então esse caso
   fica só como registro no CSV.

Métricas por índice: n, médias, diferença média, erro absoluto médio,
diferença máxima, correlação de Pearson, percentual idêntico após
arredondamento para inteiro e percentual com diferença ≤ 5; para o EI também
concordância de classe (0; 0-10; 10-20; ≥ 20) e concordância de EI > 0.
Saídas: `analise_cuscuta_climex/tabelas/equivalencia_climex.csv`,
`analise_cuscuta_climex/tabelas/equivalencia_climex_pontos.csv` e
`analise_cuscuta_climex/artigo/tab_equivalencia.tex`.

Na última execução registrada em `tabelas/equivalencia_climex.csv`, para
*Bufo marinus* (227 estações):

| Índice | r de Pearson | Diferença média (Python − oficial) | % idêntico (inteiro) |
|---|---|---|---|
| EI | 0,96 | −2,1 | 75,3 |
| GI | 0,96 | −2,9 | 46,7 |
| CS | 0,999 | +0,9 | 68,3 |
| HS | 0,97 | −0,6 | 85,0 |
| DS | 0,52 | +16,8 | 1,8 |

Concordância de classe do EI: 85,0 %; concordância de EI > 0: 94,3 %. Os
índices térmicos reproduzem o CLIMEX de perto, enquanto o estresse por seca é
superestimado, o que é coerente com a aproximação da evapotranspiração
(diferença 1 da seção anterior).

## Dependências

- `numpy`, `scipy` (spline periódica e `cKDTree`)
- `pandas` (`run_climex.py`, `fit_params.py`)
- `matplotlib` (`map_ei.py`)
- `requests` (somente para a fonte Open-Meteo)
- `access_parser` (somente `climond_export.py` e o teste de equivalência)
