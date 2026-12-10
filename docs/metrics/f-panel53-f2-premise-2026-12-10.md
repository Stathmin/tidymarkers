# Посылка `T-PANEL-PRIMERS-F2` ложна: локус 1818.5 s падает на своём гейте, а не проектируется

Спринт 2026-12-10, задача `F-PANEL53-F2-PREMISE`, ветка
`f-panel53-f2-premise-2026-12-10` от `origin/main` (`b251aa18`). Очередь держит
строку `T-PANEL-PRIMERS-F2` с посылкой, которую опровергает уже
закоммиченный замер. Задача ничего не перепроектирует и не меняет код: она
сверяет посылку с двумя записями и переписывает предложение приёмки `F2` до
того, как `F2` будет запущена.

Итог: **посылка ложна в двух местах**. Локус `shared:productivity_g_per_plant:L01`
за 1818.5 s записан `failed` с причиной `No tetra-primer set cleared even the
relaxed constraints.` — это вердикт гейта, а не таймаут, поэтому бюджет 2000 s
вернёт его `failed`, а не `designed`. Локус `all:productivity_g_per_plant:L01`
за 1778.0 s вообще ниже бюджета 1800 s, то есть плоский бюджет его не режет.
Из 26 designed локусов самый медленный — 318.6 s, ни один не превышает 1800 s.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось, версии зависимостей не
менялись. Модель/LLM и LAYA не используются: расчёт детерминированный,
целиком R.

## 1. Текущее предложение `F2`

Строка очереди `T-PANEL-PRIMERS-F2` (`/root/night/plan-2026-11-30.json`,
`order 50.03`) утверждает:

> A flat 1800 s budget would have cut two loci that design
> (`shared:productivity_g_per_plant:L01` 1818.5 s and
> `all:productivity_g_per_plant:L01` 1778.0 s), while leaving row 46 seven
> times over.

и требует в приёмке:

> a test with a 2000 s budget returns the 1818.5 s locus as designed (not
> timed out) and an all-failed locus as failed within budget + 2 s

Оба утверждения противоречат закоммиченному замеру: 1818.5 s — это `failed` на
собственном гейте, а 1778.0 s меньше 1800 s.

## 2. Что измерено

Два входа, оба названы командой в §5:

| вход | что это | где |
|---|---|---|
| 53-локусный сбор | `designed 26 / failed 27 / 0 no_sequence`, `total locus seconds 18616.6` | `/tmp/opencode/panel-53-recheck.csv` (машино-локальный, пересобран из `/root/development/.tmp-panel53`) |
| закоммиченный 7-строчный join | 7 бюджетных строк 2026-12-09 против замера 2026-12-10 | `docs/metrics/f-panel53-1-2026-12-10.csv` |

### 2.1 Три тетра-отказа, построчно

`docs/metrics/f-panel53-3-2026-12-10.md` §4 называет ровно эти три строки
лишними `failed`; колонка `reason` 53-локусного сбора даёт по ним один и тот
же текст (`No tetra-primer set cleared even the relaxed constraints.`):

| locus | status | seconds | reason |
|---|---|---|---|
| `all:productivity_g_per_plant:L01` | `failed` | 1778.0 | `No tetra-primer set cleared even the relaxed constraints.` |
| `shared:productivity_g_per_plant:L01` | `failed` | 1818.5 | `No tetra-primer set cleared even the relaxed constraints.` |
| `shared:plant_height_cm:L03` (строка 46) | `failed` | 12828.5 | `No tetra-primer set cleared even the relaxed constraints.` |

Счёт причин 53-локусного сбора: 23 `An inner primer is missing on one strand.`,
3 `No tetra-primer set cleared even the relaxed constraints.`,
1 `No outer primer pair passed the Tm/GC filters.`, 26 `NA` (designed).

### 2.2 Ни один designed локус не превышает 1800 s

По 53-локусному сбору: 26 designed, самый медленный —
`shared:protein_pct:L02` 318.6 s; designed локусов со временем больше 1800 s —
**0**. Значит плоский бюджет 1800 s не режет ни одного проектирующегося локуса;
утверждение «cut two loci that design» неверно и по этой причине тоже.

### 2.3 Что режет плоский бюджет 1800 s

Строки со временем больше 1800 s в 53-локусном сборе — ровно две:

| locus | status | seconds |
|---|---|---|
| `shared:plant_height_cm:L03` (строка 46) | `failed` | 12828.5 |
| `shared:productivity_g_per_plant:L01` | `failed` | 1818.5 |

Обе падают на собственном тетра-гейте, поэтому бюджет меняет только запись
(`timeout` вместо `failed`), а не вердикт. `all:productivity_g_per_plant:L01`
(1778.0 s) в этот набор не входит: 1778.0 < 1800.

## 3. Механизм: причина выдаётся до бюджета, а не им

`R/marker_arms.R:297-311`:

```r
  pick <- select_flanking_pair(
    cand,
    gates = KASP_GATES_ARMS, relax = KASP_RELAX_ARMS,
    ...
  )
  best <- pick$best
  if (is.null(best)) {
    cli::cli_inform(gettext("No tetra-primer set cleared even the relaxed constraints."))
    return(NULL)
  }
```

Строка `R/marker_arms.R:310` исполняется только после того, как
`select_flanking_pair()` вернул `best = NULL`, то есть после перебора
кандидатов и релаксации гейтов. Ноль кандидатов — свойство входа (геном,
локус, гейты), а не часов. Поэтому бюджет 2000 s не может превратить
`return(NULL)` в `designed`: увеличивается только потолок времени, а
множество кандидатов, проходящих гейты, остаётся пустым.

## 4. Исправленная посылка и исправленная приёмка `F2`

Посылка вместо ложной:

> A flat 1800 s budget would have cut the 1818.5 s locus and row 46
> `shared:plant_height_cm:L03` (12828.5 s), both of which fail on their own
> tetra gate; it would not cut `all:productivity_g_per_plant:L01` (1778.0 s,
> below the budget) and no designing locus (slowest designed: 318.6 s).

Исправленное предложение приёмки `F2`:

> a test with a 2000 s budget returns `shared:productivity_g_per_plant:L01`
> (1818.5 s) as `failed` with `No tetra-primer set cleared even the relaxed
> constraints.` (not `timeout`), returns `all:productivity_g_per_plant:L01`
> (1778.0 s) as `failed` on the same gate, and cuts the all-failed row 46
> `shared:plant_height_cm:L03` as `timeout` within budget + 2 s

## 5. Команды

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
cd /root/development/tidymarkers

# 1. приёмка: обе строки productivity_g_per_plant:L01 — failed на тетра-гейте
Rscript -e 'x <- read.csv("docs/metrics/f-panel53-1-2026-12-10.csv"); y <- x[grepl("productivity_g_per_plant:L01", x$locus), ]; stopifnot(nrow(y) == 2, all(y$new_status_2026_12_10 == "failed"), all(grepl("No tetra-primer set", y$new_reason_2026_12_10)), identical(sort(y$new_seconds_2026_12_10), c(1778, 1818.5)))'
# exit 0

# 2. пересборка 53-локусного сбора из срезов
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/opencode/panel-53-recheck.csv
# exit 0; designed 26 / failed 27; total locus seconds 18616.6

# 3. три тетра-отказа и максимум designed
Rscript -e 'x <- read.csv("/tmp/opencode/panel-53-recheck.csv"); print(x[grepl("No tetra-primer set", x$reason), c("locus","status","seconds")], row.names = FALSE); d <- x[x$status == "designed", ]; cat("designed max", max(d$seconds), "\n")'
# 1778.0 / 1818.5 / 12828.5; designed max 318.6

# 4. механизм: причина после пустого best
sed -n '297,313p' R/marker_arms.R | grep -n "select_flanking_pair\|No tetra-primer"
```

## 6. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| обе строки L01 — failed на тетра-гейте | команда 1 §5 | exit 0 |
| 53-локусный сбор сходится | команда 2 §5 | `26 / 27`, `18616.6` s |
| три тетра-отказа названы | команда 3 §5 | 1778.0, 1818.5, 12828.5 s |
| designed не превышает 1800 s | команда 3 §5 | `designed max 318.6` |
| причина после пустого `best` | `R/marker_arms.R:310` | `return(NULL)` до бюджета |
| граф документации | `Rscript dev/check-docs.R` | exit 0 |

## 7. Что этот артефакт не говорит

1. **Что `F2` надо переписать в коде.** Нет: эта задача меняет только
   посылку и приёмку очереди; `R/` не тронут.
2. **Что строка 46 измерена в 7-строчном join.** В закоммиченном CSV она
   `unmeasured` (замер 2026-12-10 её не дождался); её `failed` и 12828.5 s
   берутся из 53-локусного сбора и записи `locus-46`, а не из колонки
   `new_status_2026_12_10`.
3. **Что бюджет 2000 s достаточен для row 46.** Нет: 12828.5 > 2000, поэтому
   исправленная приёмка ожидает у неё `timeout`, а не `failed`.
4. **Что 53-локусный сбор воспроизводится с чистого checkout.** Срезы
   машино-локальны (`/root/development/.tmp-panel53`); в дереве — команда
   пересборки и счётчики, как и у предыдущих артефактов серии.
