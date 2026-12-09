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
панели действительно прогоняется. Пилот на двух локусах: **1 designed,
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

`panel_design_primers(panel, genome, flank = 300L, ...)` принимает
`marker_panel_candidates` или data frame с `locus/chrom/pos/ref/alt`, проверяет
`build` против генома и по каждому локусу:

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

### Пилот на 2 локусах

Полный прогон 53 локусов вслепую занимал десятки минут без строк прогресса,
поэтому здесь — пилот на первых двух локусах фикстуры с жёстким бюджетом
**90 с на попытку** и печатью `locus: attempt k, reason`. Каждый локус
проверен на двух фланках; это два параметрических кандидата на локус, а не
перебор всех внутренних кандидатов `design_as_primers()`.

Вход: `tests/testthat/fixtures/gwas/g-kasp-export.tsv`, локусы `L01` и `L02`
(`panel_from_gwas()`), геном Wm82.a4.v1.

| Локус | Попытка | `flank` | Время, с | Результат |
|---|---|---|---|---|
| `L01` | 1 | 300 | 72.8 | designed |
| `L01` | 2 | 450 | 58.0 | designed |
| `L02` | 1 | 300 | 1.1 | failed: `An inner primer is missing on one strand.` |
| `L02` | 2 | 450 | 1.4 | failed: `An inner primer is missing on one strand.` |

Через публичный мост (`panel_design_primers()` на тех же двух локусах,
`flank = 300`):

| Статус | Локусов |
|---|---|
| `designed` | 1 |
| `failed` | 1 |
| `no_sequence` | 0 |

`L02` падает до выбора внешней пары: на плюс- или минус-цепи нет
allele-specific внутреннего праймера, проходящего GC/Tm-фильтр
(`design_as_primers()`). Это свойство локуса, а не отсутствие FASTA:
`no_sequence` отдельно и означает, что геном не покрывает локус. Полный
список локусов панели остаётся в `panel$candidates$locus` (53 строки);
прогон всех 53 не выполнялся, поэтому полные `designed/failed/no_sequence`
для отгружаемой панели здесь не заявлены.

## 3. До и после: что меняет кросс-димер

Один и тот же спроектированный ассей (`L01`, `scheme = "arms"`, Tm 58.2,
ампликон 379 bp, цена 4) прогнан дважды: `structural` — без list-column
`primers`, `cross_dimer` — с ней.

| Прогон | Реакций | Цена | Покрытие | `proven` | `screen` | `n_primers` | `one_pot_ready` |
|---|---|---|---|---|---|---|---|
| structural | 1 | 4 | 1/1 | TRUE | structural | 0 | FALSE |
| cross_dimer | 1 | 4 | 1/1 | TRUE | cross_dimer | 4 | TRUE |

Один ассей не может показать разведение по реакциям: обе реакции — это одна и
та же реакция, меняется только статус скрина. Разведение проверяет
синтетическая фикстура `tests/testthat/test-optimize-panel.R`: два ассея
`a`/`b` структурно делят одну реакцию, а кросс-димер разводит их в две.

| Фикстура | Реакций | `screen` | `n_primers` | `one_pot_ready` |
|---|---|---|---|---|
| structural | 1 | structural | 0 | FALSE |
| cross_dimer | 2 | cross_dimer | 4 | TRUE |

Пара `a`/`b` — та, которую разводит кросс-димер: её олиго дают
комплементарный участок `run >= 6` при `min_cross_run = 6`, поэтому пара
перестаёт быть совместимой и поиск добавляет вторую реакцию. Частично
заполненная панель (`primers = list(set, NULL)`) остаётся `structural` с
`n_primers = 2` и `one_pot_ready = FALSE`: половина набора не читается как
пройденный скрин.

## 4. Приёмка

- `tests/testthat/test-optimize-panel.R`: фикстура, где структурный прогон
  даёт 1 реакцию, а кросс-димер — 2; проверены `screen`, `n_primers`,
  `one_pot_ready` для обоих, плюс частично заполненная панель остаётся
  `structural`.
- `tests/testthat/test-panel-primers.R`: дизайн на
  `inst/extdata/example_region.fa`, статусы `designed/no_sequence`, четыре
  именованных олиго в `primers`, переход в `screen == "cross_dimer"`; отказ
  при чужом `build`.
- `Rscript dev/test.R 'optimize-panel|panel-primers'` — 68 проверок, 0 fail
  (53 + 15), 18.3 с.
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
TMPDIR=/root/development/.tmp-epic Rscript /tmp/opencode/probe-panel-2loci.R
TMPDIR=/root/development/.tmp-epic Rscript /tmp/opencode/probe-panel-2loci-assay.R
```

Пилот: `panel_from_gwas()` → два локуса → `design_arms_marker()` с бюджетом
90 с на попытку и печатью `locus: attempt k, reason`. Второй скрипт:
`panel_design_primers()` на тех же двух локусах → `optimize_panel()` без
`primers` и с ними. Геном ищется по пути выше.
