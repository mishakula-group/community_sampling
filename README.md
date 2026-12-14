# Flux sampling: анализ сообщества `zr20_oryzae_gilardi`

Репозиторий содержит обновлённые таблицы и текстовый анализ 5000 существующих решений flux sampling для сообщества *Azospira oryzae* — *Methylotuvimicrobium alcaliphilum* — *Cupriavidus gilardii*. Сэмплирование не запускается повторно этим анализом.

## Содержание

- [`grant_analysis/report_sample20_grant_analysis_ru.md`](grant_analysis/report_sample20_grant_analysis_ru.md) — отчёт с распределениями потоков, межвидовым обменом и кандидатными сигнатурами реакций в наиболее выгодных решениях.
- [`grant_analysis/favorable_solution_analysis_methods_ru.md`](_grant_analysis/favorable_solution_analysis_methods_ru.md) — описание метода отбора и ограничений интерпретации.
- [`grant_analysis/best5_solutions_per_substrate.csv`](grant_analysis/best5_solutions_per_substrate.csv) — пять точек с максимальным поглощением каждого из четырёх веществ и их индексы в исходном sampling.
- [`grant_analysis/favorable_solution_candidate_signatures.csv`](grant_analysis/favorable_solution_candidate_signatures.csv) — потоки выбранных кандидатных реакций в лучших точках и средние потоки в остальных 4995 точках.
- [`grant_analysis/favorable_solution_full_reaction_screen.csv`](grant_analysis/favorable_solution_full_reaction_screen.csv) — полный описательный скрининг внутренних реакций, транспорта, обменов и `TF`-реакций.
- [`grant_analysis/exchange_pairs_full_sampling_model_mapped.csv`](grant_analysis/exchange_pairs_full_sampling_model_mapped.csv) и [`top_solutions_exchange_pairs_model_mapped.csv`](grant_analysis/top_solutions_exchange_pairs_model_mapped.csv) — обменные пары во всей выборке и в ранее выбранных решениях.
- [`grant_analysis/exchange_fluxes_model_mapped.html`](grant_analysis/exchange_fluxes_model_mapped.html) — интерактивная визуализация межвидового обмена.

## Данные и запуск

Для запуска скрипта подготовьте входную папку, содержащую SBML-модель `zr20_oryzae_gil.xml` и 20 архивов `flux_samples_0001.csv.gz` … `flux_samples_0020.csv.gz`. Исходная модель и архивы sampling не включены в репозиторий: они должны быть доступны локально.

Нужны Python 3.10 или новее и пакеты COBRApy, NumPy и pandas:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install cobra numpy pandas
```

Запуск анализа:

```bash
python sample_three_member_community.py \
  --sample-dir /path/to/sample_20 \
  --outdir grant_analysis
```

Скрипт выбирает по пять решений с наибольшим поглощением CH₄, ClO₄⁻, NO₃⁻ и CO₂ отдельно для каждой цели. Поглощение вычисляется как `−v(EX)`, поэтому положительное значение соответствует потреблению из среды. Потоки в пяти выбранных точках сопоставляются с потоками в остальных 4995.

В анализ допускаются нетаргетные обменные реакции, межвидовые реакции `TF` и транспорт. Исключаются прямая реакция обмена/транспорта целевого вещества, реакции его непосредственного превращения, biomass, а также технические `sink`/`demand`-реакции. Поток биомассы не используется как ковариата. Скрипт формирует три CSV в указанном `--outdir`: список лучших решений, таблицу кандидатных сигнатур и полный скрининг реакций.

## Как читать результаты

В текущем анализе потоковые различия между пятью лучшими решениями и остальными точками используются как **описательные сигнатуры** для приоритизации гипотез. Это не p-значения и не проверка причинного эффекта вмешательства.

В отчёте выделены следующие кандидатные узлы:

- CH₄ — обмен ацетатом от *M. alcaliphilum* в общий пул и его потребление *C. gilardii*;
- ClO₄⁻ — реакция `gilardi_rxn10044` дыхательной цепи;
- NO₃⁻ — `oryzae_HYD2pp`, реакция пуринового биосинтеза `oryzae_PPRGL` и обмен NH₃ между *C. gilardii* и *A. oryzae*;
- CO₂ — обмен глутаматом от *A. oryzae* к *C. gilardii*.

Эти узлы сопутствуют решениям с высоким поглощением соответствующего вещества. Они не доказывают, что изменение их потоков повысит ассимиляцию. Пять решений с максимальным поглощением нитрата — точки 2–6, расположенные подряд в начале первого архива; эта особенность отмечена в отчёте как ограничение воспроизводимости нитратных сигнатур.

## Таблицы и визуализация межвидового обмена

Отдельный скрипт сопоставляет `TF`-реакции по метаболитам общего пула и отбирает пять точек по суммарному поглощению CH₄ и ClO₄⁻. Этот отбор отличается от четырёх независимых наборов топ‑5, используемых в `analyze_favorable_solution_signatures.py`.

```bash
python analyze_model_mapped_exchanges.py \
  /path/to/sample_20 \
  /path/to/sample_20/zr20_oryzae_gil.xml \
  --outdir grant_analysis \
  --top 5

python visualize_three_member_exchangesodel_mapped.csv \
  --solutions grant_analysis/top_solutions_model_mapped.csv \
  --out grant_analysis/exchange_fluxes_model_mapped.html
```