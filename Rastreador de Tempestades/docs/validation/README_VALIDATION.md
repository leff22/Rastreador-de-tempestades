# Validação e produtos visuais — Radar Storm Tracker

Scripts auxiliares para avaliar os produtos publicados pelo rastreador. Eles são diagnósticos offline e **não alteram** os produtos operacionais.

## Scripts

- `validate_tracking.py`: continuidade de `track_uid`, associações, deslocamento observado e erro da previsão causal de posição/velocidade/direção.
- `evaluate_forecasts.py`: avaliação por horizonte (padrão: 20, 40 e 60 min), com associação espacial global um-a-um independente de `track_uid`; previsões sem núcleo correspondente entram como falhas.
- `render_visual_products.py`: PNG por frame e GIF com núcleos, IDs, trilhas e cones de projeção.

## Dependências

As dependências são as já declaradas em `requirements.txt` do projeto: `numpy`, `scipy`, `rasterio`, `shapely`, `pyproj` e `Pillow`.

## Execução

Execute a partir de qualquer diretório; os caminhos padrão são resolvidos a partir da raiz do projeto. Como as saídas são agrupadas por evento/sequência, informe uma única pasta de evento para evitar misturar execuções:

```powershell
python scripts/validate_tracking.py --output-root "outputs\\validacao_20261209_completa"
python scripts/evaluate_forecasts.py --output-root "outputs\\validacao_20261209_completa"
python scripts/render_visual_products.py --output-root "outputs\\validacao_20261209_completa"

# GIF operacional com cobertura e cones
python scripts/radar_tracker_cli.py gif
```

Os relatórios são gravados em `outputs/validation/tracking` e `outputs/validation/forecast`; os produtos visuais em `outputs/visual`.

Para renderização, cada frame também precisa de `manifest.json` e `radar.png`, além de `metadata.json`, `cells.geojson`, `tracks.geojson` e `trends.geojson` (quando disponíveis). Frames sem `manifest.json` ou `radar.png` são ignorados.

## Estrutura de leitura

A descoberta de frames é recursiva (`metadata.json` dentro de subpastas), pois as saídas do projeto usam a estrutura `outputs/<evento>/<timestamp>/`. Os scripts ordenam os frames pelo timestamp e interrompem a execução se houver timestamps repetidos no mesmo `--output-root`. Isso evita combinar acidentalmente dois eventos ou duas reexecuções do mesmo evento.

## Interpretação científica

- A validação usa o `motion` publicado no frame de origem e compara com a observação posterior; a previsão não é recalculada com dados futuros.
- A avaliação de previsões não usa `track_uid` para associar origem e alvo. O matching húngaro usa a distância geodésica entre posição prevista e centróide observado, com raio máximo configurável; previsões sem correspondência são contabilizadas como falhas.
- O IoU compara o polígono de origem transladado rigidamente com o polígono observado. Crescimento, dissipação, cisalhamento, divisão e fusão influenciam essa métrica.
- A taxa de acerto combina simultaneamente os limites configurados de posição, IoU e direção. Os padrões são 20 km, 0,10 e 45°, respectivamente.
- Sem verdade-terreno independente, as métricas de associação/continuidade são diagnósticos internos do sistema, não comprovação da identidade física da célula.
- A associação temporal combina elegibilidade geométrica com coerência do movimento causal como critério de desempate global. A sobreposição dos núcleos continua sendo o critério de elegibilidade.
- O GIF principal seleciona no máximo 15 trajetórias: núcleos com área ≥60 km² ou intensidade máxima ≥50 dBZ. A seleção é apenas visual e não remove detecções operacionais.
- O `core_tracking_preview.gif` usa uma janela fixa do Sudeste (longitude -51 a -42,5; latitude -26 a -19,5), apenas para inspeção visual/testes; isso não altera o recorte nem a cobertura dos produtos operacionais. Os rótulos exibem somente `Núcleo 1`, `Núcleo 2` etc. Os cones usam `motion` causal publicado ou, quando ausente, deslocamento entre as duas últimas posições observadas; a largura é ilustrativa, não probabilística nem calibrada.

## Saídas

- `tracking_validation_frames.csv`
- `tracking_validation_associations.csv`
- `tracking_validation_report.json`
- `forecast_validation_cases.csv`
- `forecast_validation_report.json`
- `visual/<timestamp>_visual.png`
- `visual/radar_tracking_visual.gif` (renderer auxiliar)
- `core_tracking_preview.gif` (GIF principal gerado pelo comando `gif`)
