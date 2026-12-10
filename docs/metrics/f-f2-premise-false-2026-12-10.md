# Посылка `T-PANEL-PRIMERS-F2` ложна: локус 1818.5 s падает на тетра-гейте и не проектируется

Спринт 2026-12-10, задача `F-F2-PREMISE-FALSE`, ветка
`f-f2-premise-false-2026-12-10` от `origin/main` (`cd667f3d`). Находка
оркестратора поверх `F-PANEL53-F2-PREMISE` (артефакт
[`f-panel53-f2-premise-2026-12-10.md`](f-panel53-f2-premise-2026-12-10.md),
влит steward'ом в `origin/main`). Задача ничего не проектирует и не меняет
`R/`: она перемеряет посылку на том дереве, из которого читают, и фиксирует
исправленную приёмку `F2` в `ROADMAP.md` до запуска `F2`.

Итог: **посылка ложна в двух местах, а приёмка невыполнима**.

1. `shared:productivity_g_per_plant:L01` за 1818.5 s записан `failed` с
   причиной `No tetra-primer set cleared even the relaxed constraints.` —
   это вердикт тетра-гейта, а не таймаут. Бюджет 2000 s вернёт его `failed`,
   а не `designed`.
2. `all:productivity_g_per_plant:L01` за 1778.0 s ниже бюджета 1800 s, то
   есть плоский бюджет его не режет вовсе.
3. Из 26 designed локусов самый медленный — 318.6 s; designed локусов дороже
   1800 s нет.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось. Модель/LLM и LAYA не
используются: расчёт детерминированный, целиком R.

## 1. Что утверждает очередь

`/root/night/plan-2026-11-30.json`, `tasks[714]`, `order 50.03`:

> A flat 1800 s budget would have cut two loci that design
> (`shared:productivity_g_per_plant:L01` 1818.5 s and
> `all:productivity_g_per_plant:L01` 1778.0 s), while leaving row 46 seven
> times over.

Приёмка той же строки:

> a test with a 2000 s budget returns the 1818.5 s locus as designed (not
> timed out) and an all-failed locus as failed within budget + 2 s

Обе цитаты противоречат закоммиченному замеру в §2.

## 2. Что измерено

Два входа, оба названы командой в §5:

| вход | что это | где |
|---|---|---|
| закоммиченный 7-строчный join | 7 бюджетных строк 2026-12-09 против замера 2026-12-10 | `docs/metrics/f-panel53-1-2026-12-10.csv` |
| 53-локусный сбор | пересобран из срезов `/root/development/.tmp-panel53` | `/tmp/opencode/f2-false-collect.csv` |

### 2.1 Обе строки L01 — `failed` на тетра-гейте

| locus | status | seconds | reason | источник |
|---|---|---|---|---|
| `all:productivity_g_per_plant:L01` | `failed` | 1778.0 | `No tetra-primer set cleared even the relaxed constraints.` | join + сбор |
| `shared:productivity_g_per_plant:L01` | `failed` | 1818.5 | `No tetra-primer set cleared even the relaxed constraints.` | join + сбор |
| `shared:plant_height_cm:L03` (строка 46) | `failed` | 12828.5 | `No tetra-primer set cleared even the relaxed constraints.` | сбор (в join — `unmeasured`) |

Счёт причин 53-локусного сбора: 23 `An inner primer is missing on one strand.`,
3 `No tetra-primer set cleared even the relaxed constraints.`,
1 `No outer primer pair passed the Tm/GC filters.`, 26 `NA` (designed).
Строка `locus-48.log` пишет тот же вердикт вместе со временем среза:

```
locus 1/1 shared:productivity_g_per_plant:L01 status=failed reason=No tetra-primer set cleared even the relaxed constraints. s=1818.5
shard 48 48 elapsed 1818.7 s
```

Причина записана для `status=failed`, а не для внешнего `timeout`
(`shard ... elapsed` — это время процесса, не потолок).

### 2.2 Ни один designed локус не превышает 1800 s

`26 designed / 27 failed`, `total locus seconds 18616.6`. Самый медленный
designed — `shared:protein_pct:L02` 318.6 s. Designed локусов дороже 1800 s —
**0**. Значит плоский бюджет 1800 s не режет ни одного проектирующегося
локуса; «cut two loci that design» неверно и по этой причине.

### 2.3 Что режет плоский бюджет 1800 s

Строки дороже 1800 s в сборе — ровно две, обе `failed` на собственном гейте:
`shared:plant_height_cm:L03` (12828.5 s) и
`shared:productivity_g_per_plant:L01` (1818.5 s). Бюджет меняет у них запись
(`timeout` вместо `failed`), но не вердикт. `all:productivity_g_per_plant:L01`
(1778.0 s) в этот набор не входит: 1778.0 < 1800.

## 3. Механизм: причина выдаётся до бюджета, а не им

`R/marker_arms.R:309-311`:

```r
  best <- pick$best
  if (is.null(best)) {
    cli::cli_inform(gettext("No tetra-primer set cleared even the relaxed constraints."))
    return(NULL)
  }
```

Строка 310 исполняется только после того, как `select_flanking_pair()` вернул
`best = NULL`, то есть после перебора кандидатов и релаксации гейтов. Ноль
кандидатов — свойство входа (геном, локус, гейты), а не часов.

Время не является входом выбора и на уровне сигнатур. `formals()`:

```r
tidymarkers:::select_flanking_pair
# grid, gates, relax, tiers, margins, floors, ties, confirm,
# max_alternatives, skip_on_failure          -- 10 аргументов, ни одного времени
design_arms_marker(genome, snp, flank = 300L, min_band_gap = 20L, ...)
```

Бюджета нет и у `design_arms_marker()`, который вызывает линию 310. Значит
бюджет, добавленный сверху, может только оборвать вызов и записать
`timeout`; он не может изменить `best = NULL` на `designed`. Чтобы 1818.5 s
локус стал `designed`, нужно менять вход или гейты, а это редизайн, а не
бюджет.

## 4. Исправленная посылка и приёмка `F2`

Посылка вместо ложной:

> A flat 1800 s budget would have cut the 1818.5 s locus and row 46
> `shared:plant_height_cm:L03` (12828.5 s), both of which fail on their own
> tetra gate; it would not cut `all:productivity_g_per_plant:L01` (1778.0 s,
> below the budget) and no designing locus (slowest designed: 318.6 s).

Приёмка вместо невыполнимой:

> a test with a 2000 s budget returns `shared:productivity_g_per_plant:L01`
> (1818.5 s) as `failed` with `No tetra-primer set cleared even the relaxed
> constraints.` (not `timeout`), returns `all:productivity_g_per_plant:L01`
> (1778.0 s) as `failed` on the same gate, and cuts the all-failed row 46
> `shared:plant_height_cm:L03` as `timeout` within budget + 2 s.

Обе формулировки внесены в `ROADMAP.md` § `F-F2-PREMISE-FALSE`.

## 5. Команды

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
cd /root/development/tidymarkers

# 1. приёмка F-PANEL53-F2-PREMISE: обе строки L01 — failed на тетра-гейте
Rscript -e 'x <- read.csv("docs/metrics/f-panel53-1-2026-12-10.csv"); y <- x[grepl("productivity_g_per_plant:L01", x$locus), ]; stopifnot(nrow(y) == 2, all(y$new_status_2026_12_10 == "failed"), all(grepl("No tetra-primer set", y$new_reason_2026_12_10)), identical(sort(y$new_seconds_2026_12_10), c(1778, 1818.5)))'
# exit 0

# 2. пересборка 53-локусного сбора из срезов
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/opencode/f2-false-collect.csv
# exit 0; designed 26 / failed 27; total locus seconds 18616.6

# 3. счёт причин, designed max, строки дороже 1800 s
Rscript -e 'x <- read.csv("/tmp/opencode/f2-false-collect.csv"); print(table(x$status)); print(table(x$reason, useNA = "ifany")); d <- x[x$status == "designed", ]; cat("designed max", max(d$seconds), "\n"); print(x[x$seconds > 1800, c("locus", "status", "seconds")], row.names = FALSE)'
# 26/27; 23/3/1/26; designed max 318.6; две строки 12828.5 и 1818.5

# 4. механизм: линия причины после пустого best; времени нет в сигнатурах
sed -n '309,311p' R/marker_arms.R
Rscript -e 'suppressMessages(pkgload::load_all(".", quiet = TRUE)); f <- tidymarkers:::select_flanking_pair; cat(paste(names(formals(f)), collapse = ", "), "\n"); cat("time args:", length(grep("time|budget|seconds|elapsed", names(formals(f)))), "\n")'
# time args: 0

# 5. граф документации
Rscript dev/check-docs.R
```

## 6. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| обе строки L01 — `failed` на тетра-гейте | команда 1 §5 | exit 0 |
| 53-локусный сбор сходится | команда 2 §5 | `26 / 27`, `18616.6` s |
| три тетра-отказа и designed max | команда 3 §5 | 1778.0, 1818.5, 12828.5 s; `318.6` |
| причина после пустого `best` | `R/marker_arms.R:309-311` | `return(NULL)` до бюджета |
| времени нет в выборе | команда 4 §5 | `time args: 0` |
| граф документации | `Rscript dev/check-docs.R` | exit 0 |

## 7. Что этот артефакт не говорит

1. **Что `F2` надо переписать в коде.** Нет: меняются только посылка, приёмка
   и документация; `R/` не тронут.
2. **Что строка 46 измерена в 7-строчном join.** В нём она `unmeasured`; её
   `failed` и 12828.5 s берутся из 53-локусного сбора (`locus-<n>` записи).
3. **Что бюджет 2000 s достаточен для строки 46.** Нет: 12828.5 > 2000,
   поэтому исправленная приёмка ждёт у неё `timeout`, а не `failed`, и требует
   обрыва внутри бюджета — то есть бюджет должен проверяться по ходу обхода
   сетки, а не только вокруг вызова.
4. **Что приёмка «1818.5 s as `failed` under 2000 s» машинно-устойчива.** Запас
   между измеренными 1818.5 s (срез 1818.7 s) и бюджетом 2000 s — 181.3 s,
   около 9%. На машине заметно медленнее эталонной тот же локус станет
   `timeout`, и тест упадёт. Лучше утверждать вердикт на уровне выбора
   (пустой `best` → тетра-причина), а бюджет проверять на строке 46.
5. **Что 53-локусный сбор воспроизводится с чистого checkout.** Срезы
   машино-локальны (`/root/development/.tmp-panel53`); в дереве — команда
   пересборки и счётчики, как и у предыдущих артефактов серии.
