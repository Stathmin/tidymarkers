# Provenance связанных целей в claims, 2026-11-30 (T2)

Задача T2: проверить, что claims локус-крейта (`claims.tsv`) и GWAS-крейта
(`patent-markers.csv`) называют, какой SNP реально читает анализ, включая
linked-fallback, и что каждый набор несёт `target_source`, `linked_from`,
`linkage_r2`, `distance_bp`, `search_ring_bp`, `linked_reason`.

## Что проверено

| файл | кто пишет | поля линковки |
|---|---|---|
| `claims.tsv` | `marker_locus_crate()` → `locus_claims()` | `target_source`, `linked_to`, `linked_from`, `linkage_r2`, `linkage_source`, `distance_bp`, `search_ring_bp`, `linked_reason` |
| `patent-markers.csv` | `marker_crate()` / `marker_patent_markers()` | `target_source`, `linked_from`, `linkage_r2`, `distance_bp`, `search_ring_bp`, `linked_reason` |

До правки `claims.tsv` нёс только `linked_to` и `linkage_r2`: не было
расстояния, кольца поиска и причины, то есть claim нельзя было проверить по
самому файлу. Теперь все шесть полей в обоих файлах.

## Замер на фикстуре AGP10 (forced linked fallback)

`locus_claim_plan(doss, failed = TRUE, reasons = "No candidate assay survived
even the relaxed constraints.")` на `inst/extdata/locus-crate/soybean/`,
кандидат `Gm06:13323400` с r² 0.989:

| поле | значение |
|---|---|
| `target_source` | linked |
| `linked_from` | AGP10_branch_chr6_13.30Mb |
| `linkage_r2` | 0.989 |
| `distance_bp` | 20089 |
| `search_ring_bp` | 20089 |
| `linked_reason` | the lead assay could not be designed: No candidate assay survived even the relaxed constraints. |

Заголовок записанного `claims.tsv`:

```
locus  requested_target  target  target_source  linked_to  linked_from  linkage_r2
linkage_source  distance_bp  search_ring_bp  linked_reason  chrom  pos_assembly
scheme  discrimination  discrimination_band  specificity_verdict  specificity_tier
n_tolerated  status
```

Лид-строка того же досье: все шесть полей `NA` (`linked_to`, `linked_from`,
`linkage_r2`, `distance_bp`, `search_ring_bp`, `linked_reason`) — лид не несёт
чужой связи.

## Замер на GWAS-крейте (patent-markers.csv)

Синтетическая selection-запись Gm09: лид 1699098, связанная цель 1702673,
r² 0.966, расстояние 3575 bp (`tests/testthat/test-crate-fixes.R`). Строка
`patent-markers.csv`:

```
target_source = linked, linked_from = Gm09:1699098 G>A, linkage_r2 = 0.966,
distance_bp = 3575, search_ring_bp = 3575, linked_reason = no surviving primer pair ...
claim = assay targets linked marker Gm09:1702673 G>T (r²=0.966, distance=3575 bp)
        in place of lead Gm09:1699098 G>A because no surviving primer pair ...
```

## Отказы, которые теперь ловит валидация

`locus_claims_validate()` (класс `tidymarkers_claims_error`):

- `target_source = "linked"` без конечного `linkage_r2` в [0, 1];
- `linked_to`/`linked_from` не называют лид, который заменяют;
- `distance_bp` отсутствует или отрицательный;
- `search_ring_bp` отсутствует или меньше `distance_bp` (кольцо обязано
  накрывать найденную цель);
- `linked_reason` пустой;
- лид-строка несёт любое из полей `linked_to`, `linked_from`, `linkage_r2`,
  `distance_bp`, `search_ring_bp`, `linked_reason`.

## Regression

- `tests/testthat/test-locus-crate.R`: forced linked fallback — поля в плане,
  в `locus_claims()` и после записи/чтения TSV; плюс четыре отказа валидации
  (нет расстояния, кольцо меньше расстояния, нет причины, чужой `linked_from`).
- `tests/testthat/test-patent.R` и `test-crate-fixes.R`: та же шестёрка в
  строке патентного claim (r² 0.8565 и 0.966, расстояние 3575 bp).

Прогон: `Rscript dev/test.R locus-crate` → `FAIL 0 | PASS 119`;
`Rscript dev/test.R patent` → зелёный.

## Границы

`distance_bp` в `claims.tsv` считается по координатам досье (разность позиций,
то есть bp в сборке досье), в `patent-markers.csv` — по координатам записи
selection; для одной и той же пары значения совпадают, но читателю нужно
помнить, что основа счёта разная. Кольцо `search_ring_bp` — максимум
расстояния до любого кандидата досье для этого локуса, а не параметр
пользователя: досье не хранит исходный радиус поиска.
