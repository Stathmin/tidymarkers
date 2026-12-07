# T-HOUSEKEEPING — карта, дубли, мёртвый код, sprawl (2026-12-07)

Спринт 2026-11-30, задача `T-HOUSEKEEPING`. Запись фиксирует карту R-кода,
найденные дубли, удалённые экспорты, мёртвые помощники, sprawl и шум тестов.
Все числа сняты на дереве после правок, если не сказано иное.

## Итог

| Метрика | До | После |
| --- | ---: | ---: |
| `export()` в `NAMESPACE` | 224 | **167** |
| строк в `docs/user-api-surface.csv` | 278 | **221** |
| узлов в API-графе | 225 | **168** |
| типизированных рёбер в API-графе | 1036 | **902** |
| `user_facing = FALSE` в CSV | 124 | **67** |
| записей в `dev/dead.yml` | 6 | **17** |
| R-файлов / юнитов | 110 / 1134 | 110 / 1134 |
| тестовых файлов | 194 | 194 |

Публичная поверхность сокращена на 57 функций; ни одна функция не удалена и
ни один тест не снят. Дублирующихся тел >20 строк — 0 (нормализованный AST).

## 1. Карта R-кода (`graphify`)

`graphify update . --no-cluster --force` перестроил граф из 31 изменённого
файла без LLM (14597 узлов, 25820 рёбер). Карта по областям:

| Область | Узлов |
| --- | ---: |
| `tests/` | 3926 |
| `data-raw/` | 2954 |
| `dev/` | 2543 |
| `docs/` | 1868 |
| `R/` | 1685 |
| `NEWS.md` | 465 |
| `ROADMAP.md` | 337 |
| `inst/` + `vignettes/` | 201 |

Хабы вызовов: `assemble_kasp_assay()` 155 рёбер, `check_window()` и
`marker_scheme()` по 15, далее `abort_msg()` 297 (весь граф). Карта лежит в
`graphify-out/2026-12-07/graph.json` (каталог в `.gitignore`).

Замечание: пересборка без кластеризации схлопывает 142 пары рёбер с общими
концами; `dev/graphify-health.R` это ловит. Курированный граф восстановлен из
датированной копии, health-гейт снова зелёный (WARN только про 373
некурированные метки сообществ).

## 2. Дубли тел

Нормализованный AST-скан 1134 юнитов (альфа-эквивалентность имён и
литералов) не нашёл ни одной группы тел >20 строк.

Байт-идентичных групп — 5, все ≤3 строк и все намеренные:

| Группа | Строк | Статус |
| --- | ---: | --- |
| `capabilities.marker_engine` = `capabilities.genome_index` | 3 | объявлена в `dev/deps-duplicates.yml` |
| `marker_map_dpcr` = `marker_map_taqman` | 3 | объявлена там же |
| `marker_primers.marker_taqman` = `marker_primers.marker_dpcr` | 1 | объявлена там же |
| `vec_restore.marker_criteria` = `vec_cast.marker_criteria.*` | 1 | объявлена там же |
| `as_marker_solved.marker_solved` = `marker_chunk.marker_chunk` | 1 | S3-identity, `audit-deps` её не судит |

`Rscript dev/audit-deps.R --strict` — `ok`, exit 0.

## 3. Мёртвый код

### 3.1 Удалённые экспорты (57)

Все 57 — `user_facing = FALSE` в `docs/user-api-surface.csv`, не названы ни в
`vignettes/`, ни в `README.md`, ни в `inst/mcp/tools.R`/`schema.json`, ни в
`tests/testthat/fixtures/scenarios/paths.csv`. Их `@export` снят, `NAMESPACE`
перегенерирован (`224 → 167`), строки удалены из CSV, API-граф и счётчики
пересчитаны. Один кандидат из 58, `snp_template()`, оставлен экспортом: его
вызывает документированный пример `assemble_primer_assay()`, а примеры не
могут звать неэкспортируемую функцию.

У неэкспортируемой темы `\examples{}` не может исполняться в `R CMD check`
(примеры идут с одним attach, без `:::`), поэтому `@examples` снят из 50
roxygen-блоков этих тем (49 изменённых `man/*.Rd`). Это документация, не тесты:
те же функции остаются покрыты тестами.

Причина по каждой функции:

| Функция | Файл | Причина |
| --- | --- | --- |
| `alignment_from` | `R/marker_rprimer.R` | слой rprimer, отдельной стадии нет |
| `allele_templates` | `R/marker_design.R` | шаблон/преобразование данных |
| `as_3p_interval` | `R/marker_core.R` | шаблон/преобразование данных |
| `as_anchor` | `R/marker_core.R` | шаблон/преобразование данных |
| `build_blast_db` | `R/marker_scan.R` | обвязка движка/индекса |
| `caps_fragments` | `R/marker_caps.R` | разбор CAPS-фрагментов |
| `chunk_alignment` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `chunk_genome` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `chunk_haplotypes` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `chunk_reference` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `chunk_variants` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `chunk_weight` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `count_variants_in` | `R/marker_core.R` | шаблон/преобразование данных |
| `decision_palette` | `R/marker_decision_render.R` | рендерер решения |
| `decision_render` | `R/marker_decision_render.R` | рендерер решения |
| `decision_style` | `R/marker_decision_render.R` | рендерер решения |
| `design_as_primers_indel` | `R/marker_design.R` | внутренний шаг дизайна |
| `design_search_frames` | `R/marker_search_anim.R` | внутренний шаг дизайна |
| `duplex_dg_thermo` | `R/marker_thermo.R` | обвязка движка/индекса |
| `fasta_index` | `R/marker_io.R` | обвязка движка/индекса |
| `find_repeats` | `R/marker_thermo.R` | шаблон/преобразование данных |
| `has_bowtie` | `R/marker_bowtie.R` | обвязка движка/индекса |
| `has_repeat` | `R/marker_thermo.R` | шаблон/преобразование данных |
| `homeolog_axes` | `R/marker_homeolog.R` | шаблон/преобразование данных |
| `internal_duplex_dg` | `R/marker_dg_internal.R` | обвязка движка/индекса |
| `internal_hairpin_dg` | `R/marker_dg_internal.R` | обвязка движка/индекса |
| `is_marker_assay` | `R/marker_object.R` | предикат класса |
| `marker_as_granges` | `R/marker_io.R` | шаблон/преобразование данных |
| `marker_beagle_jar` | `R/marker_phase.R` | обвязка движка/индекса |
| `marker_blast_index` | `R/marker_scan.R` | обвязка движка/индекса |
| `marker_chunk` | `R/marker_chunk.R` | внутренний accessor `marker_chunk()` |
| `marker_engine_stamp` | `R/marker_engines_versions.R` | провенанс/ингест, вызывается через артефакт |
| `marker_engine_stamp_field` | `R/marker_engines_versions.R` | провенанс/ингест, вызывается через артефакт |
| `marker_engine_versions` | `R/marker_engines_versions.R` | провенанс/ингест, вызывается через артефакт |
| `marker_evaluation_stamp` | `R/marker_engines_versions.R` | провенанс/ингест, вызывается через артефакт |
| `marker_failure_registry` | `R/marker_failure_registry.R` | провенанс/ингест, вызывается через артефакт |
| `marker_failure_summary` | `R/marker_failure_registry.R` | провенанс/ингест, вызывается через артефакт |
| `marker_filter_blocks` | `R/marker_filter_blocks.R` | фильтр/график |
| `marker_from_granges` | `R/marker_io.R` | шаблон/преобразование данных |
| `marker_genome_cache_dir` | `R/marker_genome_fetch.R` | обвязка движка/индекса |
| `marker_ingest_approve` | `R/marker_ingest.R` | провенанс/ингест, вызывается через артефакт |
| `marker_ingest_literature` | `R/marker_ingest.R` | провенанс/ингест, вызывается через артефакт |
| `marker_ingest_registry` | `R/marker_ingest.R` | провенанс/ингест, вызывается через артефакт |
| `marker_trace_migrate` | `R/marker_trace_schema.R` | провенанс/ингест, вызывается через артефакт |
| `marker_trace_schema` | `R/marker_trace_schema.R` | провенанс/ингест, вызывается через артефакт |
| `normalise_allele` | `R/marker_io.R` | шаблон/преобразование данных |
| `one_pot_matrix` | `R/marker_one_pot.R` | шаблон/преобразование данных |
| `plot_design_search_step` | `R/marker_search_anim.R` | фильтр/график |
| `plot_self_complementarity` | `R/marker_plots_map.R` | фильтр/график |
| `primer_interval` | `R/marker_core.R` | шаблон/преобразование данных |
| `restriction_enzymes` | `R/marker_caps.R` | шаблон/преобразование данных |
| `rprimer_assays` | `R/marker_rprimer.R` | слой rprimer, отдельной стадии нет |
| `scan_question` | `R/marker_genome.R` | шаблон/преобразование данных |
| `specificity_blast` | `R/marker_scan.R` | обвязка движка/индекса |
| `specificity_bowtie` | `R/marker_bowtie.R` | обвязка движка/индекса |
| `variant_confidence` | `R/marker_depth.R` | шаблон/преобразование данных |
| `with_unafloddat` | `R/marker_thermo.R` | обвязка движка/индекса |

### 3.2 Помощники без вызовов (11)

`dev/check-dead.R` после снятия экспорта увидел 11 функций, которые называют
только тесты; каждая зарегистрирована в `dev/dead.yml` с причиной:

`chunk_reference`, `chunk_genome`, `chunk_variants`, `chunk_haplotypes`,
`chunk_alignment`, `chunk_weight`, `is_marker_assay`, `alignment_from`,
`rprimer_assays`, `with_unafloddat`, `duplex_dg_thermo`.

Это read-side `marker_chunk()`, предикат класса, слой rprimer, обвязка
`UNAFOLDDAT` и тест-оракул дуплексного Tm. Ни одна не вызывается из
production-тела; ни одна не удалена, потому что тесты держат их контракт.
Гейт: `ok 17 uncalled helper(s), 17 registered`.

### 3.3 Файлы без тестов

Три файла не имеют теста, называющего их юниты по имени:

| Файл | Юнитов | Покрытие |
| --- | ---: | --- |
| `R/marker_checks_generic.R` | 2 | вызывается из `marker_solved_checks()` и проверок решения |
| `R/marker_decision_svg.R` | 10 | SVG-примитивы рендерера, проверяются через `test-decision.R` |
| `R/marker_stages.R` | 2 | стадии читаются план-тестами через `marker_stages()` |

Это не дыра покрытия, а отсутствие прямого имени в тексте теста; отдельные
smoke-тесты не добавлены, чтобы не дублировать уже исполняемый путь.

### 3.4 Тестовый шум

- тестовых файлов без единого `expect_*`: **0**;
- пустых `skip()`: **0**;
- одинаковых `test_that()` блоков: **0**.

## 4. Sprawl

### 4.1 Файлы >900 строк (9)

| Файл | Строк |
| --- | ---: |
| `R/marker_artefact.R` | 1140 |
| `R/marker_core.R` | 1100 |
| `R/marker_thermo.R` | 1094 |
| `R/marker_locus_crate.R` | 1070 |
| `R/marker_io.R` | 1040 |
| `R/marker_specificity.R` | 952 |
| `R/marker_crate.R` | 918 |
| `R/marker_assemble_kasp.R` | 901 |
| `R/marker_lamp.R` | 901 |

### 4.2 Функции >200 строк (3)

| Функция | Тело | Аргументов | Файл |
| --- | ---: | ---: | --- |
| `assemble_kasp_assay` | 377 | 33 | `R/marker_assemble_kasp.R` |
| `marker_generic_checks` | 353 | 5 | `R/marker_checks_generic.R` |
| `marker_design_checks` | 230 | 4 | `R/marker_checks.R` |

### 4.3 Функции с 10+ аргументами (31)

`assemble_kasp_assay` 33, `crate_record` 21, `marker_as_candidates` 18,
`design_as_primers` 16, `decision_style` 16, `criterion_tbl` 14,
`marker_locus_crate` 14, `design_sanger_marker` 14, `design_castpcr_marker` 13,
`design_crispr_marker` 13, `design_as_primers_indel` 13,
`design_taqman_marker` 13, `marker_targets` 13, `design_snapshot_marker` 13,
`zone_dropouts` 12, `design_dpcr_marker` 12, `design_lamp_marker` 12,
`marker_design_panel` 12, `design_rpa_marker` 12, `sanger_seq_primers` 12,
`assemble_primer_assay` 11, `caps_candidates` 11, `zone_dropout` 11,
`design_common_primers` 11, `design_indel_size_marker` 11,
`design_ssr_marker` 11, `marker_as_zone_metrics` 10, `marker_pick_as` 10,
`marker_phase_locus` 10, `select_flanking_pair` 10, `svg_rect` 10.

Разбиение не выполнено в этом проходе: это меняет сигнатуры и поведение
оркестраторов, acceptance его не требует. Долг записан в ROADMAP (раздел
T-HOUSEKEEPING), чтобы следующий проход резал по одной функции с тестами.

## 5. Проверки

- `Rscript dev/check.R --quick` — `all checks passed` (styler, lintr, roxygen,
  docs, ledgers, user-api, metrics, artifacts, graphify health).
- `Rscript dev/check.R --full` — полный набор тестов и
  `R CMD check --as-cran`; результат финального прогона:
  см. `dev/logs` и коммит этой записи (заполняется последним прогоном).
- **Память — такой же потолок, как время.** Полный прогон 2026-12-07 был
  убит OOM хоста (26/29 GB, swap 31/31 GB) на параллельной фазе тестов, а не
  гейтом. Финальный прогон идёт одним процессом с `TESTTHAT_CPUS=2`;
  165-минутный ceiling CI — это ещё и memory-риск, а не только таймаут.
- `BiocCheck` в этом окружении не стартует: `bioconductor.org` недоступен
  (TLS EOF), проверка deprecated-пакетов падает до чтения пакета. Это
  окружение, не изменение; CI этот шаг не запускает.
- Покрытие: `covr` в гейте не подключён; ни один тест не снят, ни одна
  функция не удалена, поэтому тестовое покрытие не уменьшилось. 40 тестовых
  файлов называют функции из удалённого набора.

## 6. Что пропущено (риск)

- 9 длинных файлов и 3 длинные функции не разрезаны — отдельная задача,
  требует переноса тестов вместе с кодом.
- 57 экспортов убраны из публичной поверхности: это видимое изменение API.
  Оно записано в `NEWS.md`; откат — вернуть `@export` и строки CSV.
- `graphify` с `--no-cluster` даёт схлопнутые рёбра; health-гейт это ловит,
  поэтому курированный граф хранится датированной копией.
