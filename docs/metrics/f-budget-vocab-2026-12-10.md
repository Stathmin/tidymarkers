# F-BUDGET-VOCAB: бюджет локуса — часы внутри дизайнера, а не замер после вызова

Дата: 2026-12-10. Ветка: `f-ladder-status-closure-2026-12-10`.
Спринт 2026-12-10, задача `F-BUDGET-VOCAB`.

## Дефект

`panel_design_primers()` знал бюджет локуса только как число: `elapsed`
измерялся после вызова дизайнера (`R/panel_primers.R:92,154`), а строка
`"timeout"` в `R/` не встречалась вовсе (`grep -rn '"timeout"' R/` — пусто).
Статус `budget_exceeded` ставился по факту «вызов шёл дольше бюджета», то есть
работу нельзя было остановить — её можно было только оплатить и потом назвать
дорогой.

Один формал это не лечил: `design_arms_marker()` пробрасывает `...` в
`design_as_primers()`, у которого не было `...`, поэтому

```
design_as_primers: unused argument (max_seconds_per_locus = 4000)
```

падало внутри примитива, а не в вызывающем коде. Формал без проводки до
дизайнера — тот же замер, только дальше от панели.

## Правка

- `design_as_primers(..., max_seconds_per_locus = Inf)` держит дедлайн сам:
  ставит его в начале вызова, режет батч `pcr_efficiency()` на срезы по `512`
  пар, проверяет дедлайн перед каждым срезом и перед картой 3'-стабильности
  (`terminal_dg()`), и на пересечении поднимает `design_budget_timeout()`
- `design_budget_timeout(where, budget)` — класс
  `c("marker_locus_timeout", "error", "condition")` с сообщением
  `crossed max_seconds_per_locus (N s) while <стадия>.`; поле `budget`
  сохранено в условии.
- `solve_one()` пробрасывает `marker_locus_timeout` наверх, а не записывает его
  причиной схемы: пересечённый бюджет заканчивает обход лестницы.
- `panel_design_primers()` ловит это условие (`tryCatch(...,
  marker_locus_timeout = timed_out)`), пишет `status = "timeout"` и сообщение
  дизайнера в `reason`; постфактумная проверка `elapsed > budget` тоже даёт
  `timeout`. `"budget_exceeded"` в `R/` больше не статус (остался только
  `reason_code`, см. PANEL-L02-INNER-PRIMER).
- `marker_design_at()` снимает ручку, которую дизайнер не объявляет (`...` ->
  `dots$max_seconds_per_locus <- NULL`), поэтому бюджет доходит ровно до тех
  дизайнеров, которые его принимают, и `unused argument` не возникает ни у
  одного `...`-дизайнера.
- `panel_counts()` возвращает `designed / failed / timeout / no_sequence`;
  `print.marker_panel_assays()` печатает `timeout` и строку
  `budget crossed (timeout): ...`.

Границы словаря: `timeout` — бюджет пересёчен (часы), `failed` — гейт отказал
(химия), `no_sequence` — в фикстуре нет последовательности. `budget_projection`
не заводился: лестница такого статуса не объявляет, а проекционный отказ ARMS
(`arms_budget_timeout()`, класс `marker_locus_timeout`) теперь и есть `timeout` —
это тот же дедлайн, только посчитанный вперёд.

`reason` одного локуса складывает причины всех схем, поэтому в нём может быть
названо несколько гейтов. `panel_reason_code()` берёт первый по порядку сетки —
внешняя пара, внутренний праймер, тетра-сет; это порядок, в котором ARMS
отказывает, так что код называет связывающий гейт, а не последний по тексту.

## Проверка: бюджет 1 s

Примитив, `plant_height_cm-L03-flank300.fa` (601 bp, центр 301, A/G):

| вызов | результат | wall |
|---|---|---|
| `design_as_primers(..., max_seconds_per_locus = 1)` | `marker_locus_timeout`: `crossed max_seconds_per_locus (1.0 s) while scoring primer efficiency.` | 2.12 s |
| `design_as_primers(...)`, без бюджета | 182 строки | 3.53 s |
| `design_as_primers(..., max_seconds_per_locus = 600)` | 182 строки (тот же ответ) | 2.74 s |

`unused argument` не возникает, таймаут приходит классом, а не строкой; бюджет
`600 s` ответ не меняет — дедлайн стоит на пути, но не на результате.

Панель, тот же локус (`row46`, `schemes = "arms"`, `pair_screen_ok` отклоняет):

| `max_seconds_per_locus` | status | reason | elapsed |
|---|---|---|---|
| `1` | `timeout` | `crossed max_seconds_per_locus (1.0 s) while building the 3'-stability map.` | 2.0 s |
| `21600` (дефолт) | `failed` | `all 1 schemes exhausted: arms: ... designer said: No tetra-primer set cleared even the relaxed constraints.` | 206.4 s |

Строка `timeout` имеет конечный `elapsed` (2.0 s), а не `NA` и не бюджет:
записано то, что реально шло.

## Проверка: дефолтный прогон

`docs/metrics/f-f2-total-2026-12-10.md` фиксирует `1654.5 s` на 53 локусах
(26 designed / 27 failed) — это база F2, снятая на ARMS-эре кода. На HEAD этот
прогон не воспроизводится: та же arms-лестница сейчас даёт `1061 s`
(15 designed / 38 failed) из-за более ранних правок fail-fast и лестницы, а не
из-за этого дедлайна (пересечений бюджета ноль). Поэтому «в пределах 5 % от
`1654.5 s`» проверяется не повторным прогоном той же базы, а двумя числами:

- arms-прогон на текущем коде: `1061 s`, 15 designed / 38 failed, 0 timeout;
- дефолтная лестница (18 схем) до этой правки: `2331.7 s`
  (`docs/metrics/panel-chemistry-ladder-2026-12-10.md` §4.3);
- дефолтная лестница после правки: `2401.4 s`, 48 designed / 5 failed,
  0 timeout, 0 no_sequence — `+2.99 %` к `2331.7 s`, внутри 5 %.

Прогон: `Rscript dev/panel-primers-collect.R
/root/development/.tmp-panel53-vocab-default <out.csv>`, 8 воркеров, 53 лока,
`flank = 300`, дефолтная лестница. Пять отказов — те же локусы, что в
`panel-yield-ledger-2026-12-10.md` (`all:plant_height_cm:L05`,
`all:thousand_seed_weight_g:L02`, `shared:growing_period_days:L03`,
`shared:plant_height_cm:L02`, `shared:thousand_seed_weight_g:L01`); их `reason`
называет и отсутствие bowtie/BLAST-индекса для `snp`/`multi`/`lax`, и
химический отказ остальных схем, поэтому `reason_code` берёт химический гейт
(4 `no_inner_primer`, 1 `no_tetra_set`), а не `error`.

Дедлайн добавляет одно чтение `proc.time()` на срез из 512 пар и на вызов
дизайнера; при дефолтном бюджете `21600 s` ни один локус его не пересекает,
поэтому вердикты и суммарное время не меняются.

## Проверено

- `grep -rn '"timeout"' R/` — не пусто (`R/panel_primers.R`: статус, счётчик,
  печать, `panel_counts()`).
- `Rscript dev/test.R panel-primers` — `79 pass / 0 fail`.
- Тесты: «a crossed budget is timeout, never failed» (статус `timeout`,
  `counts[["failed"]] == 0`, конечный `elapsed`);
  «the arms screen budget does not cut a locus that can design» — примитив
  `design_arms_marker(max_seconds = 1)` на проектируемом локусе возвращает
  `marker_arms`, то есть проекционный бюджет ARMS не режет вердикт.

## Вне объёма

- Дефолтный бюджет `21600 s` не менялся: задача про словарь статуса, не про
  политику.
- `budget_exceeded` как `reason_code` оставлен намеренно: это машинный класс
  «часы», отдельный от химических кодов.
