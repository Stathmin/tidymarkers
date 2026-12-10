# F-F2-PREMISE-FALSE-1: посылка F2 перемерена на влитом `main` — ложна на обоих названных локусах

Спринт 2026-12-10, задача `F-F2-PREMISE-FALSE-1`, ветка
`f-f2-premise-false-1-2026-12-10` от `origin/main` (`7b73e9b5`, steward-merge
предыдущей задачи). Находка оркестратора поверх
[`f-f2-premise-false-2026-12-10.md`](f-f2-premise-false-2026-12-10.md).
Задача ничего не проектирует и не меняет `R/`: она перемеряет прежний вывод
на том дереве, из которого теперь читают, и фиксирует, что исправленная
посылка `F2` стоит в `ROADMAP.md` § `F-F2-PREMISE-FALSE`.

Итог: **прежний замер воспроизводится без расхождений.**

1. `shared:productivity_g_per_plant:L01` — `failed` за 1818.5 s с причиной
   `No tetra-primer set cleared even the relaxed constraints.`; это вердикт
   тетра-гейта, а не таймаут.
2. `all:productivity_g_per_plant:L01` — `failed` за 1778.0 s, ниже бюджета
   1800 s: плоский бюджет его не режет.
3. `26 designed / 27 failed`, сумма 18616.6 s; самый медленный designed —
   318.6 s; designed локусов дороже 1800 s нет.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось; версии пакетов не менялись.
Модель/LLM и LAYA не используются: расчёт детерминированный, целиком R.

## 1. Что проверяется

Очередь (`/root/night/plan-2026-11-30.json`, `T-PANEL-PRIMERS-F2`) держала
посылку «a flat 1800 s budget would have cut two loci that design», называя
`shared:productivity_g_per_plant:L01` (1818.5 s) и
`all:productivity_g_per_plant:L01` (1778.0 s), и приёмку «2000 s budget
returns the 1818.5 s locus as designed». Находка `F-F2-PREMISE-FALSE` объявила
обе ложными. Эта задача проверяет, что находка верна на влитом `main`, а не
только на ветке, где её писали.

## 2. Измерено на `7b73e9b5`

| вход | результат |
|---|---|
| `docs/metrics/f-panel53-1-2026-12-10.csv`, обе строки `productivity_g_per_plant:L01` | `failed`, 1778.0 и 1818.5 s, причина `No tetra-primer set cleared even the relaxed constraints.` — обе |
| 53-локусный сбор из `/root/development/.tmp-panel53` | `26 designed / 27 failed`, `total locus seconds 18616.6` |
| причины сбора | 23 `An inner primer is missing on one strand.`, 3 `No tetra-primer set cleared…`, 1 `No outer primer pair passed the Tm/GC filters.`, 26 `NA` |
| самый медленный designed | `shared:protein_pct:L02` 318.6 s; designed max 318.6 |
| строки дороже 1800 s | ровно две: строка 46 `shared:plant_height_cm:L03` `failed` 12828.5 s и `shared:productivity_g_per_plant:L01` `failed` 1818.5 s |
| `formals(select_flanking_pair)` | 10 аргументов: `grid, gates, relax, tiers, margins, floors, ties, confirm, max_alternatives, skip_on_failure`; `time args: 0` |
| `formals(design_arms_marker)` | `genome, snp, flank, min_band_gap, ...`; `time args: 0` |
| тела обеих функций | 5651 и 1005 символов `deparse`, совпадений `time|budget|seconds|elapsed|Sys.time|proc.time` — **0** |

Запись среза `locus-48.log` того же вердикта:

```
locus 1/1 shared:productivity_g_per_plant:L01 status=failed reason=No tetra-primer set cleared even the relaxed constraints. s=1818.5
shard 48 48 elapsed 1818.7 s
```

Причина привязана к `status=failed`, а `shard … elapsed` — время процесса,
не потолок. Бюджет в эту запись не входит.

## 3. Механизм: причина выдаётся после пустого `best`, время в выбор не входит

`R/marker_arms.R:310`:

```r
  best <- pick$best
  if (is.null(best)) {
    cli::cli_inform(gettext("No tetra-primer set cleared even the relaxed constraints."))
    return(NULL)
  }
```

Строка исполняется только после `select_flanking_pair()` (`R/marker_arms.R:297`),
который возвращает `best = NULL`, когда ни один кандидат не прошёл релаксацию
гейтов. `select_flanking_pair()` (`R/marker_sanger.R:316`) — чистый ранжировщик
сетки через `select_with_ladder()`; ни один аргумент и ни одна строка тела не
касаются часов. Значит бюджет, добавленный сверху, может только оборвать вызов
и записать `timeout`; он не может превратить `best = NULL` в `designed`.
Чтобы 1818.5 s локус стал `designed`, надо менять вход или гейты — это редизайн,
а не бюджет.

## 4. Что эта задача добавляет к предыдущему артефакту

Ничего в выводах: цифры совпадают до последнего знака, `R/` не тронут. Новое —
только то, что замер снят на влитом `main` (`7b73e9b5`), а не на ветке
`f-f2-premise-false-2026-12-10`, и что секция `ROADMAP.md` §
`F-F2-PREMISE-FALSE` подтверждена как присутствующая в `main` до записи этого
артефакта. Остальные строки той же находки остаются отдельными задачами:
`F-F2-PREMISE-FALSE-2` (исправленная приёмка `F2`) и
`F-F2-PREMISE-FALSE-3` (утверждать вердикт на уровне выбора, а бюджет резать на
строке 46).

## 5. Команды

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
cd /root/development/tidymarkers
git checkout -b f-f2-premise-false-1-2026-12-10 origin/main   # 7b73e9b5

# 1. закоммиченный join: обе строки L01 — failed на тетра-гейте
Rscript -e 'x <- read.csv("docs/metrics/f-panel53-1-2026-12-10.csv"); y <- x[grepl("productivity_g_per_plant:L01", x$locus), ]; stopifnot(nrow(y) == 2, all(y$new_status_2026_12_10 == "failed"), all(grepl("No tetra-primer set", y$new_reason_2026_12_10)), identical(sort(y$new_seconds_2026_12_10), c(1778, 1818.5))); cat("OK join\n")'
# exit 0; OK join

# 2. пересборка 53-локусного сбора
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/opencode/f2-false-1-collect.csv
# exit 0; designed 26 / failed 27; total locus seconds 18616.6

# 3. причины, designed max, строки дороже 1800 s
Rscript -e 'x <- read.csv("/tmp/opencode/f2-false-1-collect.csv"); print(table(x$status)); print(table(x$reason, useNA = "ifany")); d <- x[x$status == "designed", ]; cat("designed max", max(d$seconds), "\n"); cat("total", sum(x$seconds, na.rm = TRUE), "\n"); print(x[x$seconds > 1800, c("locus", "status", "seconds")], row.names = FALSE)'
# 26/27; 23/3/1/26; designed max 318.6; total 18616.6; две строки 12828.5 и 1818.5

# 4. сигнатуры и тела: времени нет
Rscript -e 'suppressMessages(pkgload::load_all(".", quiet = TRUE)); f <- tidymarkers:::select_flanking_pair; cat("n formals:", length(formals(f)), "\n"); cat("time args:", length(grep("time|budget|seconds|elapsed", names(formals(f)))), "\n"); for (nm in c("design_arms_marker", "select_flanking_pair")) { b <- paste(deparse(body(get(nm, envir = asNamespace("tidymarkers")))), collapse = " "); cat(nm, "body chars:", nchar(b), "time hits:", length(gregexpr("time|budget|seconds|elapsed|Sys.time|proc.time", b, ignore.case = TRUE)[[1L]][gregexpr("time|budget|seconds|elapsed|Sys.time|proc.time", b, ignore.case = TRUE)[[1L]] > 0]), "\n") }'
# n formals: 10; time args: 0; design_arms_marker time hits: 0; select_flanking_pair time hits: 0

# 5. граф документации
Rscript dev/check-docs.R
```

## 6. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| обе строки L01 — `failed` на тетра-гейте | 1 §5 | exit 0, `OK join` |
| сбор сходится с прежним | 2 §5 | `26 / 27`, `18616.6` s |
| designed max 318.6; дороже 1800 s только две `failed`-строки | 3 §5 | 12828.5 и 1818.5 s |
| причина после пустого `best` | `R/marker_arms.R:310` | `return(NULL)` до бюджета |
| времени нет ни в сигнатурах, ни в телах | 4 §5 | `time args: 0`, `time hits: 0`/`0` |
| секция roadmap есть в `main` | `git grep F-F2-PREMISE-FALSE origin/main -- ROADMAP.md` | есть |
| граф документации | 5 §5 | exit 0 |

## 7. Что этот артефакт не говорит

1. **Что `F2` надо менять в коде.** Нет: меняются посылка, приёмка и
   документация; `R/`, тесты и зависимости не тронуты.
2. **Что строка 46 измерена в 7-строчном join.** В нём она `unmeasured`;
   `failed` и 12828.5 s берутся из 53-локусного сбора.
3. **Что сбор воспроизводится с чистого checkout.** Срезы машино-локальны
   (`/root/development/.tmp-panel53`); в дереве — команда пересборки и счётчики.
4. **Что исправленная приёмка машинно-устойчива.** Запас между 1818.5 s
   (срез 1818.7 s) и бюджетом 2000 s — 181.3 s, около 9%; на машине заметно
   медленнее эталонной тот же локус станет `timeout`. Это предмет
   `F-F2-PREMISE-FALSE-3`, не этой задачи.
