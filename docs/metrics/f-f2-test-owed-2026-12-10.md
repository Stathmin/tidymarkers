# F-F2-TEST-OWED: исполнимый тест `F2` по-прежнему не на что писать — в пакете нет бюджета на локус

Спринт 2026-12-10, задача `F-F2-TEST-OWED`, ветка
`f-f2-test-owed-2026-12-10` от `origin/main` (`4d4898df`). Только
документация: `R/`, `tests/` и зависимости не тронуты.

`F-F2-PREMISE-FALSE-2` довёл исправленную приёмку `F2` до промпта, но сам
исполнимый тест остался за `T-PANEL-PRIMERS-F2`. Эта задача называет блокер и
команду, которая его доказывает; тест она не пишет, потому что писать его
не против чего.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось, версии не менялись. Модель/LLM
и LAYA не используются: работа детерминированная.

## 1. Блокер: аргумента бюджета в `R/` нет

```sh
! grep -rq max_seconds_per_locus R/ && echo 'no per-locus budget in R/: owed by T-PANEL-PRIMERS-F2'
```

```
no per-locus budget in R/: owed by T-PANEL-PRIMERS-F2
```

exit 0 (`! grep` инвертирует пустой поиск). Подстрока `max_seconds_per_locus`
не встречается ни в одном файле `R/`.

Сигнатура выбора тоже без времени:

```sh
Rscript -e 'suppressMessages(pkgload::load_all(".", quiet = TRUE)); stopifnot(length(grep("time|budget|seconds|elapsed", names(formals(tidymarkers:::select_flanking_pair)))) == 0L); cat("no time argument in select_flanking_pair\n")'
```

```
no time argument in select_flanking_pair
```

exit 0. `formals(select_flanking_pair)` — 10 аргументов:

```
grid, gates, relax, tiers, margins, floors, ties, confirm, max_alternatives, skip_on_failure
```

`design_arms_marker(genome, snp, flank, min_band_gap, ...)` и
`panel_design_primers(panel, genome, flank, on_failure, ...)` времени в
собственных аргументах не несут.

## 2. Почему тест нельзя написать даже «на будущее»

1. **Статуса `timeout` нет в словаре панели.** `panel_design_primers()`
   пишет только `designed`, `failed`, `no_sequence`
   (`R/panel_primers.R:99-150`); `grep -rn '"timeout"' R/` пуст. Ошибка
   локуса ловится и записывается как `failed` с текстом условия
   (`R/panel_primers.R:121,146`), поэтому оборванный вызов неотличим от
   гейтового отказа.
2. **Время на локус измеряется после вызова и только печатается.**
   `t0 <- proc.time()[["elapsed"]]` стоит до тела локуса, `elapsed` считается
   после (`R/panel_primers.R:92,154`) и уходит в строку лога
   `locus i/n ... s=<sec>`; сравнения с бюджетом и прерывания нет.
3. **Передать аргумент внутрь нельзя.** `design_arms_marker()` несёт `...`,
   а `design_as_primers()` — нет, и `...` уходит именно туда
   (`R/marker_arms.R:237-240`). Измерено:

   ```
   design_as_primers: unused argument (max_seconds_per_locus = 4000)
   ```

   То есть вызов с бюджетом падает на внутреннем примитиве, а не режет
   локус.
4. **Внешний `timeout` строку не перемаркирует.** `dev/panel-primers-shard.R`
   запускает каждый локус своим процессом и говорит прямо: «no external
   timeout has to bound the run». Убитый процесс не оставит ни строки
   таблицы, ни статуса `timeout`.

Итог: тест «бюджет 4000 s режет строку 46 `shared:plant_height_cm:L03` как
`timeout` в пределах бюджета + 2 s» не может ни скомпилироваться, ни упасть
осмысленно — бюджета нет ни на одном уровне вызова.

## 3. Что должен добавить владелец (`T-PANEL-PRIMERS-F2`)

Минимальный контракт, против которого тест вообще возможен:

1. именованный аргумент бюджета на локус (например
   `max_seconds_per_locus`) на входной точке `panel_design_primers()`,
   проброшенный до тела локуса;
2. проверка часов вокруг тела локуса: превышение обрывает локус;
3. статус `timeout` в возвращаемой таблице с записанной причиной, отличимый
   от `failed`;
4. тест на строке 46 с бюджетом из промпта `F2` (4000 s; roadmap-цитата
   приёмки говорит 2000 s — расхождение названо в
   [`f-f2-premise-false-2`](f-f2-premise-false-2-2026-12-10.md) § 3) и на
   1818.5 s локусе — `failed`, не `timeout`.

Пункты 1-4 — работа владельца, не этой задачи. Замечание на будущее: тест с
реальным бюджетом 4000 s стоит не меньше ~67 минут стены, поэтому владельцу
придётся решить, масштабируется ли бюджет в тесте или тест помечается
`skip_on_cran()`; это видно только после появления API.

## 4. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| бюджета на локус в `R/` нет | § 1 | exit 0, `no per-locus budget in R/: owed by T-PANEL-PRIMERS-F2` |
| у `select_flanking_pair` нет аргумента времени | § 1 | exit 0, `no time argument in select_flanking_pair` |
| бюджет не передаётся внутрь | § 2.3 | `unused argument (max_seconds_per_locus = 4000)` |
| артефакт слинкован из `docs/INDEX.md` | `grep -q f-f2-test-owed docs/INDEX.md` | exit 0 |
| граф документации | `Rscript dev/check-docs.R` | exit 0 |

## 5. Что этот артефакт не говорит

1. **Что тест написан.** Нет: он невозможен без API из § 3.
2. **Что 53-локусная таблица перемерена.** Нет: числа (1818.5 s, 12828.5 s,
   1778.0 s) взяты из сданных `F-F2-PREMISE-FALSE` и `-1`, здесь не
   снимались.
3. **Что приёмка `F2` из § `F-F2-PREMISE-FALSE` верна для любой машины.**
   Нет: она опирается на запас 181.3 s между 1818.5 s и 2000 s, как и
   записано в разделе roadmap.
4. **Что `R/` или `tests/` тронуты.** Нет: только этот файл, строка в
   `docs/INDEX.md` и секция в `ROADMAP.md`.
