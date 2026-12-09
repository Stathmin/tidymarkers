# GWAS handoff: контракт G-KASP-EXPORT и панель-кандидат

Спринт 2026-11-30, задача `T-PANEL-GWAS` (order 4). Потребительская сторона
пары tidymarkers ← GWASILIY: `panel_from_gwas()` принимает таблицу
G-KASP-EXPORT, проверяет её схему и возвращает панель-кандидат с provenance.
Producer-задача `G-KASP-EXPORT` ещё не реализована, поэтому контракт
публикуется здесь: таблица входа собрана из
`GWASILIY/results/tables/gwas-loci.tsv` (53 локуса, 35 колонок) и приведена к
схеме ниже.

Итог: **53 из 53 валидных локусов приняты**, все 9 классов невалидной строки
отклонены с номером строки и полем, фильтры MAF/эффект/локус/хром возвращают
отброшенные строки в `excluded`. Пакетный гейт — `Rscript dev/check.R`.

## 1. Контракт входа

Схема: `tidymarkers/g-kasp-export@1`. Одна строка — один lead-вариант локуса.

| Поле | Тип | Обяз. | Правило |
|---|---|---|---|
| `locus` | character | да | непустой id, уникальный в таблице |
| `trait` | character | да | непустой признак |
| `chrom` | character | да | непустая хромосома |
| `pos` | integer | да | положительное целое ( `bad_position()` ) |
| `ref` | character | да | одна буква `ACGTN`, отличается от `alt` |
| `alt` | character | да | одна буква `ACGTN` |
| `maf` | number | да | конечное число в `[0, 0.5]` |
| `effect` | number | да | конечное число |
| `se` | number | да | конечное число `> 0` |
| `build` | character | да | непустая сборка |
| `provenance` | character | да | непустой источник строки |
| `index_snp` | character | нет | `<accession>_<pos>_<REF>_<ALT>`; при наличии должен совпасть с `pos`/`ref`/`alt` |
| `p` | number | нет | конечное число в `[0, 1]` |
| `nearest_gene` | character | нет | имя гена или пусто |
| `tier` | character | нет | тир ассоциации |

Прочие колонки игнорируются. `flank`/`sequence window` в контракт не входят:
читателю не нужна последовательность, чтобы отфильтровать локус, а генома
сои на этой машине нет. Если producer добавит flanks позже, это будет
дополнительная колонка, а не ломающее изменение схемы.

## 2. Замер на 53 локусах

Команда:

```sh
Rscript dev/test.R panel-from-gwas
```

| Метрика | Значение |
|---|---|
| строк входа | 53 |
| принято кандидатов | 53 |
| отброшено фильтрами по умолчанию | 0 |
| уникальных локусов | 53 |
| признаков | 7 |
| хромосом | 18 (`1,2,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20`) |
| MAF, диапазон | 0.04145729 … 0.4977548 |
| effect, диапазон | -8.034209 … 11.18951 |
| SHA-256 входа | `90012c937c2acad0b3d7255f5d620a7e91e654e20771f560ca6130e94aaed8a2` |
| байт входа | 12922 |
| тест | 62 проверки, 0 fail / 0 error / 0 skip |

Фильтры на той же таблице:

| фильтр | кандидатов |
|---|---|
| `min_maf = 0.1` | 26 |
| `min_maf = 0.2` | 13 |
| `min_maf = 0.3` | 6 |
| `min_maf = 0.4` | 3 |
| `min_effect = 1` | 25 |
| `min_effect = 2` | 20 |
| `min_effect = 3` | 15 |
| `chrom = "4"` | 3 |

`min_effect` сравнивает модуль эффекта: направление эффекта не отбрасывает
сильный локус. Каждый отброшенный ряд попадает в `excluded` с `reason`
(`maf`, `effect`, `locus`, `chrom`) и `detail` (наблюдаемое значение и порог).
Запрошенный `loci`/`chrom`, которого нет во входе, — ошибка, а не пустая
панель: опечатка не должна читаться как «локусов не нашлось».

## 3. Невалидные строки

Тест копирует фикстуру во временный TSV, портит одно поле и требует отказа с
номером строки. Проверены девять случаев:

| порча | поле в ошибке | номер строки |
|---|---|---|
| `pos = 0` | `pos` | 1 |
| `pos = 18969495.5` | `pos` | 1 |
| `ref = "AA"` | `ref` | 1 |
| `alt = ref` | `alt` | 1 |
| `maf = 0.6` | `maf` | 1 |
| `se = 0` | `se` | 1 |
| пустой `locus` | `locus` | 1 |
| дубль локуса | `locus` | 2 |
| `index_snp` спорит с аллелями | `index_snp` | 1 |

Порядок проверки — строка за строкой; отчёт называет ту строку, которую
прочитал первым, и не маскирует её векторной ошибкой без адреса.

## 4. Provenance

`panel_from_gwas()` возвращает список класса
`c("marker_panel_candidates", "list")`:

- `candidates` — `locus, trait, chrom, pos, ref, alt, maf, effect, se, build,
  index_snp, p, nearest_gene, tier, provenance`;
- `excluded` — `locus, reason, detail`;
- `filters` — применённые `min_maf`, `min_effect`, `loci`, `chrom`;
- `provenance` — `path`, `sha256`, `bytes`, `n_rows`, `n_candidates`,
  `n_excluded`;
- `schema` — `tidymarkers/g-kasp-export@1`.

Путь и хэш считает тот же `crate_input()`, что и остальные readers пакета:
для файла — SHA-256 байт, для data frame — хэш объекта, `path` = `NA`.
Печать (`print.marker_panel_candidates`) называет число локусов, кандидатов,
отброшенных строк и схему.

## 5. Что осталось producer'у

`G-KASP-EXPORT` должен выдать ровно эти колонки; `index_snp` можно не
заполнять, но если он заполнен, позиция и аллели должны совпадать со
строкой. `ref`/`alt` — одна буква, не многонуклеотидный аллель: indel в этот
контракт не входит и должен получить отдельную схему.

## 6. Проверка

Повторено на ветке `t-panel-gwas` 2026-12-09 после ревью артефакта.

- `Rscript dev/test.R panel-from-gwas` — 62/62, 0 fail, 0 error, 0 skip.
- `Rscript dev/check.R` (default, с install smoke) — exit 0, `all checks passed`.
- `Rscript dev/check.R --full` (2026-12-08) — exit 1 по двум причинам, обе вне
  этого изменения: BiocCheck не скачал `meat-index.dcf` с bioconductor.org
  (Connection timed out), а полный `dev/test.R --full` падал на уже
  существующих `test-selection.R:279/281/308/309` и
  `test-invariants.R:318/323`. Ни один файл `R/` вне нового reader'а не
  изменён, поэтому эти падения не связаны с `panel_from_gwas()`.
- Те же падения повторились в CI на merge `1e2deefc` (macOS и Windows) и
  исправлены коммитом `2ad409b0` (T-PCR-TAIL-FIX) в `main`; ветка влила
  `origin/main` merge-коммитом `6b89050e`.
- `Rscript dev/check.R --full` на влитой ветке (2026-12-09) — exit 0,
  `all checks passed`: полный `dev/test.R --full` плюс BiocCheck, плюс
  `R CMD build` и `R CMD check --as-cran` на тарболе. Сам check идёт с
  `--no-tests` по устройству гейта (тесты уже прогнаны шагом 7, CI повторяет
  их внутри check).
- `lintr` по `R/panel_from_gwas.R` — без замечаний; `styler` диффа не даёт.

Ветка `t-panel-gwas` @ `8a4975e8`, PR #5; merge делает steward.

Повторная проверка worker'а `T-PANEL-GWAS` 2026-12-09: ветка
`t-panel-gwas-2026-12-09` от `main` `5f95ef58`, реализация уже влита, код не
менялся. Прогон с проектным окружением R 4.6.1:

- `Rscript dev/test.R panel-from-gwas` — 62/62, 0 fail / 0 error / 0 skip;
- `Rscript dev/check.R --full` — exit 0, `all checks passed`; `R CMD check
  --as-cran` дал 2 NOTE (время примеров), тесты в check пропущены по
  устройству гейта и прогнаны шагом 7.
