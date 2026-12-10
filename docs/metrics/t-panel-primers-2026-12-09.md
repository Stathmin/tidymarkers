# Panel primers: кросс-димерный скрин для one-pot заявки

Спринт 2026-11-30, задача `T-PANEL-PRIMERS` (order 6). Закрывает разрыв между
`T-OPTIMIZE-PANEL` и `T-PANEL-GWAS`: `optimize_panel()` отдаёт «minimal one-pot
set», но кросс-димерный скрин включается только при наличии `assays$primers`,
а панель из `panel_from_gwas()` праймеров не имеет. Реальный прогон был
структурным, и `proven = TRUE` читалось как «панель готова».

Итог: контракт `optimize_panel()` теперь называет `screen` и `n_primers`, а
`one_pot_ready` истинно только при `proven && screen == "cross_dimer"`.
`panel_design_primers()` проектирует ARMS-праймеры по кандидатным локусам и
кладёт их в list-column `primers`. Измеренный выход панели — **26 designed,
27 failed, 0 no_sequence на `n = 53`** (один локус на процесс, без внешнего
таймаута; `docs/metrics/f-panel53-5-2026-12-10.md`). Прогон 2026-12-09 под
бюджетом внешнего драйвера:
**22 designed, 31 failed, 0 no_sequence** — `superseded`;
это не измерение панельного выхода (7 из 31 — `timeout` драйвера, файла
прогона в дереве нет); сверка —
`docs/metrics/panel-53-claim-reconcile-2026-12-10.md`. Структурный прогон даёт
**6 реакций** (но упирается в `max_nodes`, `proven = FALSE`), кросс-димерный —
**19 реакций** (`proven = TRUE`); цена в обеих моделях 88, потому что
`optimize_panel()` суммирует стоимость ассеев, а не реакций. Все 30 пар,
которые структурный прогон держал вместе, кросс-димер разводит.
`panel_design_primers()` по умолчанию fail-fast (`on_failure = "stop"`), полный
прогон идёт с `on_failure = "collect"` — см. §2.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`.
Геном: `/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(RefSeq GCF_000004515.6, Wm82.a4.v1, 946 MB, `.fai` рядом).

## 1. Контракт `optimize_panel()`

Новые поля S3 `marker_panel_optim`:

| Поле | Смысл |
|---|---|
| `screen` | `"cross_dimer"`, если у каждого выбранного ассея есть пригодный набор праймеров и скрин прогнан; иначе `"structural"` |
| `n_primers` | сколько олиго дают выбранные ассеи; набор без пригодных праймеров даёт 0 |
| `one_pot_ready` | `TRUE` только при `proven && screen == "cross_dimer"`; структурный прогон — никогда не one-pot заявка |

`print.marker_panel_optim()` печатает `screen`, `n_primers` и
`one_pot_ready`, а для структурного прогона — строку
`cross-dimer screen: not run (no usable primers on every selected assay)`.
Пригодность набора проверяет `primer_set_usable()`: именованный непустой
character без `NA`; половина набора не читается как «скрин прошёл».

`proven` остаётся отдельным утверждением: бюджет ветвления закрыт. Он больше не
подразумевает готовность панели.

## 2. Данные: праймеры для отгружаемой панели

`panel_design_primers(panel, genome, flank = 300L,
on_failure = c("stop", "collect"), ...)` принимает `marker_panel_candidates`
или data frame с `locus/chrom/pos/ref/alt`, проверяет `build` против генома и
по каждому локусу:

1. `genome_length(genome, chrom)` — нет хромосомы → `no_sequence`;
2. фланк `pos - flank .. pos + flank` вне хромосомы → `no_sequence`;
3. `design_arms_marker(genome, snp, flank = flank)` — `NULL`/ошибка → `failed`;
4. успех → строка `assays` (`label`, `locus`, `scheme = "arms"`, `tm`
   = среднее `primer_tm()` по четырём олиго, `amplicon` = `outer$product`,
   `cost` = 4) и `primers` = `marker_primers(marker)`.

Возврат — `marker_panel_assays`: `assays`, `design` (`locus`, `status`,
`reason`), `counts` (`designed`, `failed`, `no_sequence`) и `genome`
(`build`, `path`). Неспроектированный локус остаётся в `design` и в счётчиках,
поэтому пропуск генома не выглядит чистой панелью.

### Fail-fast, а не fail-slow

Раньше `panel_design_primers()` ловил `NULL` от `design_arms_marker()` и шёл
дальше. Систематическая невозможность (10/10 первых локусов) растворялась в
таблице, и прогон 53 локусов × ~35 с ≈ 31 мин заканчивался отчётом, в котором
всё уже было известно на первом локусе. Теперь:

- `on_failure = "stop"` — дефолт: первый локус без ассея останавливает прогон.
  Сообщение называет локус, `i/n`, статус, конкретную причину и счётчики на
  этот момент;
- `on_failure = "collect"` — только по явному запросу: продолжает и отдаёт
  полную таблицу;
- каждая попытка печатает
  `locus i/n <locus> status=<designed|failed|no_sequence> reason=<...> s=<...>`,
  поэтому лог показывает прогресс и стоимость каждого локуса;
- причина `failed` — сообщение самого `design_arms_marker()`
  (`An inner primer is missing on one strand.`, `No outer primer pair passed
  the Tm/GC filters.`), а не общее «no primer set cleared the arms gates».

Пример остановки на одном невозможном локусе:

```text
locus 1/1 all:days_flowering_end_to_ripening_start:L02 status=failed reason=An inner primer is missing on one strand. s=1.1
Error: `panel_design_primers()` stopped at locus 1/1
(all:days_flowering_end_to_ripening_start:L02): failed - An inner primer is
missing on one strand. Counts so far: designed=0, failed=1, no_sequence=0.
Use `on_failure = "collect"` to continue.
```

### Полный прогон 53 локусов

Вход: `tests/testthat/fixtures/gwas/g-kasp-export.tsv`, 53 локуса
(`panel_from_gwas()`), геном Wm82.a4.v1, `flank = 300`,
`on_failure = "collect"` — дефолт `"stop"` отключён явно, потому что нужен
полный `design` на всю панель.

| Статус | Локусов |
|---|---|
| `designed` | 22 |
| `failed` | 31 |
| `no_sequence` | 0 |

Таблица — исторический прогон 2026-12-09 под бюджетом внешнего драйвера,
`superseded`: семь строк `design exceeded budget` — `timeout` драйвера, а не
вердикт локуса. Измеренный 53-локусный выход без таймаута — 26 designed /
27 failed / 0 no_sequence (`docs/metrics/f-panel53-5-2026-12-10.md`;
построчный замер — `docs/metrics/panel-53-yield-unmeasured-2026-12-10.md`,
вердикт строки 46 — `docs/metrics/f-panel53-2-2026-12-10.md`).

Причины отказов:

- **24** — `no primer set cleared the arms gates`: ни одна внешняя/внутренняя
  пара не проходит GC/Tm-фильтры `design_as_primers()`; это свойство локуса,
  а не отсутствие FASTA;
- **7** — `design exceeded budget` (420 с в первом проходе, 1800 с в повторе):
  `all:productivity_g_per_plant:L01`, `all:protein_pct:L03`,
  `shared:growing_period_days:L02`, `shared:plant_height_cm:L03`,
  `shared:plant_height_cm:L04`, `shared:productivity_g_per_plant:L01`,
  `shared:protein_pct:L02`.

Список 24 отказов по гейтам: `all:days_flowering_end_to_ripening_start:L02`,
`all:growing_period_days:L03`, `L04`, `L05`, `all:oil_pct:L02`–`L06`,
`all:plant_height_cm:L06`, `all:productivity_g_per_plant:L02`, `L04`,
`all:protein_pct:L01`, `L04`, `all:thousand_seed_weight_g:L01`, `L02`,
`shared:days_flowering_end_to_ripening_start:L01`, `L02`,
`shared:growing_period_days:L01`, `L03`, `shared:oil_pct:L01`,
`shared:plant_height_cm:L02`, `shared:productivity_g_per_plant:L02`,
`shared:thousand_seed_weight_g:L01`. Полный список локусов панели остаётся в
`panel$candidates$locus` (53 строки); каждый отказ остаётся в `design`.

### Пилот на 3 локусах

Первые три локуса фикстуры, `on_failure = "collect"`, чистый прогон без
параллельной нагрузки:

| Локус | Время, с | Статус | Причина |
|---|---|---|---|
| `L01` | 46.4 | designed | — |
| `L02` | 1.1 | failed | `An inner primer is missing on one strand.` |
| `L03` | 36.7 | designed | — |

Итого 84.2 с; счётчики — 2 designed, 1 failed, 0 no_sequence. На двух
спроектированных ассеях `cross_dimer` даёт 1 → 2 реакции, цена 8,
`n_primers = 8`, `one_pot_ready = TRUE` (см. §3).

Операционный замер: первый прогон этих же трёх локусов дал `L01 = 1705.9 с`,
потому что параллельно работал ещё один 53-локусный
`dev/panel-primers-run.R` (PID 2870572, 51 мин). Оба процесса остановлены;
чистый замер — в таблице пилота. Это не свойство `design_arms_marker()`:
скорость на локус совпадает с `origin/main` (42.8 / 1.1 / 33.5 с у оператора).

## 3. До и после: что меняет кросс-димер

Один и тот же набор 22 спроектированных ассеев прогнан дважды: `structural` —
без list-column `primers`, `cross_dimer` — с ней. С набором из 26 ассеев
замер 2026-12-10 даёт `structural` 7 реакций и `cross_dimer` 23 при
`cost = 104` (`docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` §4).

| Прогон | Реакций | Цена | Покрытие | `proven` | Узлов | `screen` | `n_primers` | `one_pot_ready` |
|---|---|---|---|---|---|---|---|---|
| structural | 6 | 88 | 22/22 | FALSE (кап 200001) | 200001 | structural | 0 | FALSE |
| cross_dimer | 19 | 88 | 22/22 | TRUE | 65 | cross_dimer | 88 | TRUE |

Две вещи важны для чтения таблицы:

1. **Структурный прогон не доказан.** Он упирается в `max_nodes = 200000`,
   поэтому 6 реакций — лучший найденный набор, а не минимум. Кросс-димерный
   прогон, наоборот, закрывает границу за 65 узлов и даёт `proven = TRUE`.
   `one_pot_ready` истинно только у второго.
2. **Цена не отличает реакции.** `optimize_panel()` суммирует `cost` выбранных
   ассеев; 22 × 4 = 88 в обеих моделях. Цена реакции/плашки не моделируется
   (`experimental = TRUE`), поэтому 6 → 19 реакций не меняет опубликованную
   стоимость. Это ограничение модели, а не свойство панели.

Из 22 выбранных ассеев 20 меняют реакцию; 224 из 231 пар несовместимы по
кросс-димеру. Структурный прогон держит вместе 30 таких пар, кросс-димер
разводит все 30 (в кросс-димерном прогоне вместе не остаётся ни одной
несовместимой пары). Пары с наибольшим комплементарным участком:

| Пара | `run`, bp | Было | Стало |
|---|---|---|---|
| `all:days_flowering_end_to_ripening_start:L03` × `all:plant_height_cm:L05` | 9 | реакция 1 | 1 и 9 |
| `all:growing_period_days:L02` × `shared:protein_pct:L03` | 8 | реакция 4 | 3 и 17 |
| `all:plant_height_cm:L10` × `shared:days_flowering_end_to_ripening_start:L03` | 8 | реакция 2 | 19 и 18 |
| `all:growing_period_days:L02` × `all:oil_pct:L07` | 7 | реакция 4 | 3 и 5 |
| `all:plant_height_cm:L01` × `shared:plant_height_cm:L01` | 7 | реакция 6 | 6 и 15 |
| `all:plant_height_cm:L02` × `all:plant_height_cm:L03` | 7 | реакция 3 | 7 и 8 |

Полный список 30 разведённых пар и 19 реакций печатает
`dev/panel-primers-report.R`; правило то же, что у `optimize_pairs()`:
пул олиго пары с префиксами `label:`, `primer_set_compatibility(min_cross_run = 6)`.

Пилот на двух спроектированных ассеях (`L01` и `L03`, `scheme = "arms"`, цена 4
каждый) даёт тот же переход в миниатюре: `structural` — 1 реакция, `cross_dimer`
— 2, `n_primers = 8` при цене 8; пара `L01`×`L03` имеет
`worst_cross_run = 6 bp`, `dg = -4.59` и при `min_cross_run = 6` перестаёт быть
совместимой.

Проверка на синтетической фикстуре (`tests/testthat/test-optimize-panel.R`)
даёт тот же контраст в миниатюре: два ассея структурно делят одну реакцию, а
кросс-димер разводит их в две.

| Фикстура | Реакций | `screen` | `n_primers` | `one_pot_ready` |
|---|---|---|---|---|
| structural | 1 | structural | 0 | FALSE |
| cross_dimer | 2 | cross_dimer | 4 | TRUE |

Частично заполненная панель (`primers = list(set, NULL)`) остаётся
`structural` с `n_primers = 2` и `one_pot_ready = FALSE`: половина набора не
читается как пройденный скрин.

## 4. Приёмка

- `tests/testthat/test-optimize-panel.R`: фикстура, где структурный прогон
  даёт 1 реакцию, а кросс-димер — 2; проверены `screen`, `n_primers`,
  `one_pot_ready` для обоих, плюс частично заполненная панель остаётся
  `structural`.
- `tests/testthat/test-panel-primers.R`: дизайн на
  `inst/extdata/example_region.fa`, статусы `designed/no_sequence`, четыре
  именованных олиго в `primers`, переход в `screen == "cross_dimer"`;
  fail-fast на первом локусе без ассея (статус, причина, счётчики);
  сохранение причины `design_arms_marker()`; отказ при чужом `build`.
- `Rscript dev/test.R 'optimize-panel|panel-primers'` — 72 проверки, 0 fail
  (53 + 19).
- `Rscript dev/check.R --quick --no-artifacts` — all checks passed.
- `Rscript dev/check.R --full` — `all checks passed`, EXIT 0; `R CMD check`
  чистый (3 NOTE: время примеров), BiocCheck чистый кроме разрешённой
  проверки support-site; полный suite — 15219 pass, 0 fail.
- `marker_criteria()` — 216 строк до и после; опубликованное в T4 число 213
  не менялось этой задачей, но уже не совпадало с измеренным baseline до неё
  (см. находку).

## 5. Если генома нет

Геном в этом окружении есть, поэтому `blocked: no genome` не наступил. Но
код не подменяет отсутствие генома структурной панелью: без `genome`
`panel_design_primers()` — ошибка, а `optimize_panel()` на панели без
`primers` возвращает `screen = "structural"` и `one_pot_ready = FALSE`.

Если FASTA нет, блокер фиксируется так:

- `blocked: no genome`;
- список локусов — `panel$candidates$locus` (53 строки из
  `tests/testthat/fixtures/gwas/g-kasp-export.tsv`);
- FASTA: `GCF_000004515.6_Glycine_max_v4.0_genomic.fna.gz` из
  `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/004/515/GCF_000004515.6_Glycine_max_v4.0/`,
  распаковать в
  `/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`;
- `Rscript -e 'tidymarkers:::fasta_index(path)'` строит `.fai`, после чего
  `marker_genome(path, chrom_map = ..., build = "Wm82.a4.v1")` готов.

## 6. Воспроизведение

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
TMPDIR=/root/development/.tmp-epic Rscript dev/panel-primers-run.R
TMPDIR=/root/development/.tmp-epic Rscript dev/panel-primers-report.R \
  /root/development/.tmp-epic/panel-primers-design.rds
```

Скрипт: `panel_from_gwas()` → `panel_design_primers(on_failure = "collect")` →
`/root/development/.tmp-epic/panel-primers-design.rds`; второй скрипт считает
`optimize_panel()` без `primers` и с ними, затем таблицу пар, которые
структурный прогон держал вместе, а кросс-димер развёл.
`TIDYMARKERS_PANEL_LOCI` ограничивает число локусов (по умолчанию — вся
панель). Записанный прогон 2026-12-09 проектировал локусы параллельно (7–8
процессов, бюджет 420 с на локус, повтор 1800 с для семи медленных); результат
сведён в `/tmp/opencode/panel-primers-run.rds`. Один процесс на 946 MB геноме
идёт десятки минут на локус, поэтому скрипт назван, но не обязан быть быстрым.
