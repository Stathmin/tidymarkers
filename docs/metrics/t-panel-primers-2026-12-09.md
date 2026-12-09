# Panel primers: кросс-димерный скрин для one-pot заявки

Спринт 2026-11-30, задача `T-PANEL-PRIMERS` (order 6). Закрывает разрыв между
`T-OPTIMIZE-PANEL` и `T-PANEL-GWAS`: `optimize_panel()` отдаёт «minimal one-pot
set», но кросс-димерный скрин включается только при наличии `assays$primers`,
а панель из `panel_from_gwas()` праймеров не имеет. Реальный прогон был
структурным, и `proven = TRUE` читалось как «панель готова».

Итог: контракт `optimize_panel()` теперь называет `screen` и `n_primers`, а
`one_pot_ready` истинно только при `proven && screen == "cross_dimer"`.
`panel_design_primers()` проектирует ARMS-праймеры по кандидатным локусам и
кладёт их в list-column `primers`, поэтому кросс-димерный скрин на отгружаемой
панели действительно прогоняется. Пилот на трёх локусах: **2 designed,
1 failed** (правило внутреннего праймера), **0 no_sequence**; полный прогон 53
локусов не запускался — см. §2.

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

### Пилот на 3 локусах

Полный прогон 53 локусов не выполнялся. Вход:
`tests/testthat/fixtures/gwas/g-kasp-export.tsv`, первые три локуса
(`panel_from_gwas()`), геном Wm82.a4.v1, `flank = 300`,
`on_failure = "collect"` — чтобы получить строку на каждый из трёх локусов.
Чистый прогон, без параллельной нагрузки:

| Локус | Время, с | Статус | Причина |
|---|---|---|---|
| `L01` | 46.4 | designed | — |
| `L02` | 1.1 | failed | `An inner primer is missing on one strand.` |
| `L03` | 36.7 | designed | — |

Итого 84.2 с; счётчики:

| Статус | Локусов |
|---|---|
| `designed` | 2 |
| `failed` | 1 |
| `no_sequence` | 0 |

`L02` падает до выбора внешней пары: на плюс- или минус-цепи нет
allele-specific внутреннего праймера, проходящего GC/Tm-фильтр
(`design_as_primers()`). Это свойство локуса, а не отсутствие FASTA:
`no_sequence` отдельно и означает, что геном не покрывает локус. Полный
список локусов панели остаётся в `panel$candidates$locus` (53 строки);
прогон всех 53 не выполнялся, поэтому полные `designed/failed/no_sequence`
для отгружаемой панели здесь не заявлены.

Операционный замер: первый прогон этих же трёх локусов дал `L01 = 1705.9 с`,
потому что параллельно работал ещё один 53-локусный
`dev/panel-primers-run.R` (PID 2870572, 51 мин). Оба процесса остановлены;
чистый замер — в таблице выше. Это не свойство `design_arms_marker()`:
скорость на локус совпадает с `origin/main` (42.8 / 1.1 / 33.5 с у оператора).

## 3. До и после: что меняет кросс-димер

Два спроектированных ассея (`L01` и `L03`, `scheme = "arms"`, цена 4 каждый)
прогнаны дважды: `structural` — без list-column `primers`, `cross_dimer` — с
ней.

| Прогон | Реакций | Цена | Покрытие | `proven` | `screen` | `n_primers` | `one_pot_ready` |
|---|---|---|---|---|---|---|---|
| structural | 1 | 8 | 2/2 | TRUE | structural | 0 | FALSE |
| cross_dimer | 2 | 8 | 2/2 | TRUE | cross_dimer | 8 | TRUE |

Кросс-димер разводит `L01` и `L03` по разным реакциям. Пара:
`worst_cross_run = 6 bp`, `dg = -4.59`; при `min_cross_run = 6` она перестаёт
быть совместимой, и поиск добавляет вторую реакцию. Цена не меняется (8):
обе реакции несут по одному ассею.

Синтетическая фикстура `tests/testthat/test-optimize-panel.R` пинит тот же
переход: структурно `a`/`b` делят одну реакцию, кросс-димер даёт две,
`n_primers = 4`, `one_pot_ready = TRUE`. Частично заполненная панель
(`primers = list(set, NULL)`) остаётся `structural` с `n_primers = 2` и
`one_pot_ready = FALSE`: половина набора не читается как пройденный скрин.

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
- `marker_criteria()` — 216 строк до и после; опубликованное в T4 число 213
  уже не совпадало с baseline до этой задачи (см. находку).
- `Rscript dev/check.R --full` локально не запускался: по правилу воркера
  полный прогон идёт в CI после push, а до коммита гоняются targeted tests.
  Артефакт не заявляет полный гейт зелёным до CI.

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
TMPDIR=/root/development/.tmp-epic timeout 200s Rscript dev/panel-primers-run.R
TMPDIR=/root/development/.tmp-epic Rscript dev/panel-primers-report.R \
  /root/development/.tmp-epic/panel-primers-design.rds
```

`dev/panel-primers-run.R` берёт первые три локуса
(`TIDYMARKERS_PANEL_LOCI`, по умолчанию 3), печатает строку прогресса на
локус и сохраняет `design`; `on_failure = "collect"` здесь явный, потому что
нужна полная таблица на трёх локусах. Тот же мост на одном `L02` с дефолтным
`on_failure = "stop"` показывает остановку. Второй скрипт
(`dev/panel-primers-report.R`) считает `optimize_panel()` до/после. Геном
ищется по пути выше.
