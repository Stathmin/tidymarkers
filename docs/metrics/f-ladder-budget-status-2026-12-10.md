# Пересёчённый бюджет локуса — свой статус, а не таймаут (2026-12-10)

Спринт 2026-12-10, задача `F-LADDER-BUDGET-STATUS`. До правки
`panel_design_primers()` писал локус, пересёкший
`max_seconds_per_locus`, как `timeout`. Это имя описывало часы процесса, а не
химию: в отчёте 53 локусов срезанный бюджет читался как «этот локус нельзя
спроектировать», хотя рецепт не был исчерпан. Обратная ошибка была не менее
дорогой: `failed` не требовал ни вердикта каждой схемы, ни промаха LD-прокси,
поэтому «нет ассей» и «нет времени» сливались в одно слово.

Итог: бюджет — четвёртый статус `budget_exceeded` с причиной
`crossed max_seconds_per_locus (N s)`; `failed` значит «каждая схема дала
вердикт и (при callset) прокси на `ld_min` нет». `timeout` больше не
существует ни в коде, ни в сборщике шардов.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
dplyr 1.2.1, cli 3.6.6, pkgload 1.5.3, testthat 3.3.2. Геном Wm82.a4.v1
(`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`).
Модель не используется: расчёт детерминированный, на R.

## 1. Что было не так

**(a) Один статус на два разных факта.** Дизайн-лестница возвращает вердикт
за конечное время; бюджет локуса — стена процесса, которая может кончиться
раньше. Записывать оба как `failed`/`timeout` — значит потерять ответ на
вопрос «локус недизайнибелен или мы не дали ему досчитать?».

**(b) `failed` был слишком широк.** Локус объявлялся `failed`, даже если не
все схемы успели ответить, и даже если callset предлагал вариант на
`r2 >= 0.8`. Такая запись запрещает следующий шаг: перезапуск с большим
бюджетом или прокси.

**(c) Сборщик повторял неправильное имя.** `dev/panel-primers-collect.R`
считал `timeout`, поэтому таблица 53 локусов не могла показать новый статус
без правки сборщика.

## 2. Правило 2026: бюджет — часы, статус — химия

1. **`budget_exceeded`** — локус пересёк `max_seconds_per_locus` до того, как
   химия дала ассей. Причина несёт число секунд.
2. **`failed`** — все разрешённые схемы вернули вердикт, и (когда дан callset)
   `panel_ld_proxy()` не нашёл вариант на `r2 >= ld_min`.
3. **`designed`** — ассей есть; пересечённый бюджет готовый дизайн не
   срезает, потому что платить больше не за что.
4. **`no_sequence`** — хромосомы или фланка нет; это не отказ химии.
5. **Счётчики** — `designed`, `failed`, `budget_exceeded`, `no_sequence`;
   `print()` печатает превысившие бюджет локусы отдельной строкой.

## 3. Измерения

Строка 46 — `shared:plant_height_cm:L03`, chr7:14431727 `A>G`.

| прогон | статус | причина | сек | экранов | failed |
|---|---|---|---:|---:|---:|
| `schemes = "arms"`, бюджет `1 s` | `budget_exceeded` | `crossed max_seconds_per_locus (1 s)` | 42.1 | 1 | 0 |
| полная лестница, бюджет `1 s` | `designed` (`hrm`) | — | 51.9 | — | 0 |
| `shared:plant_height_cm:L02`, callset, бюджет `21600 s` | `failed` | `…; no proxy at r2 >= 0.8` | 22.1 | 0 | 1 |

- первый прогон реальный: ARMS отказала, часы локуса пересекли `1 s`, статус
  `budget_exceeded`, `failed = 0`; второй показывает, что бюджет не отменяет
  уже готовый дизайн;
- третий — исчерпанный локус: каждая из 18 схем ответила, прокси нет, поэтому
  `failed` — честное слово, а не маска таймаута;
- тест «a crossed budget is budget_exceeded, never failed» (`2.9 s`):
  `status == "budget_exceeded"`, `reason` содержит
  `max_seconds_per_locus`, `counts[["failed"]] == 0`, стена `< 60 s`;
- 53-локусная запись (`docs/metrics/panel-yield-ledger-2026-12-10.csv`):
  `48 designed / 5 failed / 0 budget_exceeded / 0 no_sequence`; у всех пяти
  `failed` причина начинается `all 18 schemes exhausted`, то есть вердикт
  каждой схемы на месте.

## 4. Правка

Уже в `36e42ebd` (ветка `panel-chemistry-ladder-2026-12-10`):

- `panel_counts()` и `design$status` несут `budget_exceeded`;
- причина — `paste0("crossed max_seconds_per_locus (", max_seconds_per_locus,
  " s)")`;
- `print.marker_panel_assays()` печатает
  `budget exceeded: <локусы>` отдельно от `failed`;
- `dev/panel-primers-collect.R` считает `budget_exceeded`, не `timeout`;
- документация `panel_design_primers()` перечисляет четыре статуса и говорит,
  что `failed` требует вердикта всех схем и промаха прокси.

## 5. Проверка

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/test.R panel-primers     # 62 pass / 0 fail
```

Строка 46, бюджет `1 s`:

```sh
Rscript -e '
pkgload::load_all(".", quiet = TRUE); source("dev/panel-genome.R")
loci <- panel_candidates()$candidates
panel_design_primers(loci[46, ], panel_genome(), flank = 300L,
  on_failure = "collect", schemes = "arms", max_seconds_per_locus = 1)$design
'
```

Запись 53 локусов:

```sh
Rscript dev/check-panel-yield.R
```

## 6. Блокер

Нет.

## 7. Пределы

Бюджет — стена часов процесса локуса, а не отмена дизайна: локус,
спроектированный после пересечения, остаётся `designed`, потому что ассей
уже есть. Проверка бюджета стоит после лестницы, поэтому статус
`budget_exceeded` может появиться только у локуса без ассей.
