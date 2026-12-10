# Validação e produtos visuais — Radar Storm Tracker

Scripts auxiliares para avaliar os produtos publicados pelo rastreador. Eles são diagnósticos offline e **não alteram** os produtos operacionais.

## Scripts

- `validate_tracking.py`: continuidade de `track_uid`, associações, deslocamento observado e erro da previsão causal de posição/velocidade/direção.
- `evaluate_forecasts.py`: avaliação por horizonte (padrão: 20, 40 e 60 min), incluindo erro de posição, velocidade, direção, IoU do footprint e taxa de acerto.
- `render_visual_products.py`: PNG por frame e GIF com núcleos, IDs, trilhas, vetores e corredores de tendência.

## Dependências

As dependências são as já declaradas em `requirements.txt` do projeto: `numpy`, `scipy`, `rasterio`, `shapely`, `pyproj` e `Pillow`.

## Execução

Execute a partir de qualquer diretório; os caminhos padrão são resolvidos a partir da raiz do projeto. Como as saídas são agrupadas por evento/sequência, informe uma única pasta de evento para evitar misturar execuções:

```powershell
python scripts/validate_tracking.py --output-root "outputs\\validacao_20261209_completa"
python scripts/evaluate_forecasts.py --output-root "outputs\\validacao_20261209_completa"
python scripts/render_visual_products.py --output-root "outputs\\validacao_20261209_completa"
```

Os relatórios são gravados em `outputs/validation/tracking` e `outputs/validation/forecast`; os produtos visuais em `outputs/visual`.

Para renderização, cada frame também precisa de `manifest.json` e `radar.png`, além de `metadata.json`, `cells.geojson`, `tracks.geojson` e `trends.geojson` (quando disponíveis). Frames sem `manifest.json` ou `radar.png` são ignorados.

## Estrutura de leitura

A descoberta de frames é recursiva (`metadata.json` dentro de subpastas), pois as saídas do projeto usam a estrutura `outputs/<evento>/<timestamp>/`. Os scripts ordenam os frames pelo timestamp e interrompem a execução se houver timestamps repetidos no mesmo `--output-root`. Isso evita combinar acidentalmente dois eventos ou duas reexecuções do mesmo evento.

## Interpretação científica

- A validação usa o `motion` publicado no frame de origem e compara com a observação posterior; a previsão não é recalculada com dados futuros.
- A avaliação por `track_uid` depende da identidade sobreviver até o frame-alvo. Perdas de identidade não são contabilizadas como acertos.
- O IoU compara o polígono de origem transladado rigidamente com o polígono observado. Crescimento, dissipação, cisalhamento, divisão e fusão influenciam essa métrica.
- A taxa de acerto combina simultaneamente os limites configurados de posição, IoU e direção. Os padrões são 20 km, 0,10 e 45°, respectivamente.
- Sem verdade-terreno independente, as métricas de associação/continuidade são diagnósticos internos do sistema, não comprovação da identidade física da célula.
- O corredor visual representa a tendência direcional publicada pelo rastreador; não deve ser interpretado como cone probabilístico calibrado.

## Saídas

- `tracking_validation_frames.csv`
- `tracking_validation_associations.csv`
- `tracking_validation_report.json`
- `forecast_validation_cases.csv`
- `forecast_validation_report.json`
- `visual/<timestamp>_visual.png`
- `visual/radar_tracking_visual.gif`
