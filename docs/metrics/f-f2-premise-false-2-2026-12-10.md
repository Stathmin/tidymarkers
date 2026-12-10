# F-F2-PREMISE-FALSE-2: исправленная приёмка `F2` дошла до `ROADMAP.md`, но не до промпта задачи — теперь дошла

Спринт 2026-12-10, задача `F-F2-PREMISE-FALSE-2`, ветка
`f-f2-premise-false-2-2026-12-10` от `origin/main` (`d2c89ce9`, steward-merge
`F-F2-PREMISE-FALSE-1`). Только документация: `R/`, `tests/` и зависимости не
тронуты.

Измерение и текст приёмки уже сданы. `F-F2-PREMISE-FALSE` (коммиты `72189228`,
`cd667f3d`) и `F-F2-PREMISE-FALSE-1` (`019a6d51`) перемерили три тетра-строки
(1778.0 s, 1818.5 s, строка 46 при 12828.5 s) и записали исправленную приёмку в
`ROADMAP.md` § `F-F2-PREMISE-FALSE`. Эта задача 53-локусную таблицу не
повторяет; она проверяет одно: приёмка, записанная в roadmap, дошла до промпта,
которым `F2` уходит в работу, и что исполнимый тест пока существовать не может.

Итог:

1. Промпт `T-PANEL-PRIMERS-F2` в `/root/night/plan-2026-11-30.json` переписан
   2026-12-10 (файл, `mtime` 08:49:45 MSK): снятой фразы «as designed (not timed
   out)» в нём нет, причина тетра-гейта есть, вердикт утверждается на уровне
   выбора, строка 46 режется бюджетом 4000 s.
2. Бюджета на локус в пакете нет: `grep -rn max_seconds_per_locus R/` пуст, у
   `select_flanking_pair()` нет аргумента времени. Исполнимый тест — долг
   `T-PANEL-PRIMERS-F2`, не этой задачи.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось, версии не менялись. Модель/LLM и
LAYA не используются: работа детерминированная.

## 1. Исправленная приёмка в `ROADMAP.md`

`ROADMAP.md` § `F-F2-PREMISE-FALSE`, блок «Исправленная приёмка `F2`» (в `main`
с `72189228`, подтверждён в `019a6d51`; заменён 2026-12-10 задачей
`F-F2-PREMISE-FALSE-4` на бюджет 4000 s):

> A test with a 4000 s budget asserts the 1818.5 s verdict at the selection
> level, never by elapsed time: `select_flanking_pair()` returns an empty `best`
> and `design_arms_marker()` reports `failed` with `No tetra-primer set cleared
> even the relaxed constraints.`; `all:productivity_g_per_plant:L01`
> (1778.0 s) is `failed` on the same gate; the all-failed row 46
> `shared:plant_height_cm:L03` is cut as `timeout` within budget + 2 s; and no
> locus recorded `designed` in the 53-locus run times out.

Тот же блок называет бюджет работой `T-PANEL-PRIMERS-F2` («Только
документация… `R/`, тесты и зависимости не меняются»).

## 2. Снятая фраза и механизм

Снятая фраза, которую промпт `F2` держал до 2026-12-10:

> a test with a 2000 s budget returns the 1818.5 s locus as designed (not timed
> out)

Механизм одной строкой: `R/marker_arms.R:309-311` возвращает `NULL` сразу
после пустого `best`, поэтому причина тетра-гейта записывается раньше, чем
какой-либо бюджет может существовать; бюджет способен только оборвать вызов и
записать `timeout`. Разбор и запись среза `locus-48.log` — в
[`f-f2-premise-false-2026-12-10.md`](f-f2-premise-false-2026-12-10.md) § 3-4 и
в [`f-f2-premise-false-1-2026-12-10.md`](f-f2-premise-false-1-2026-12-10.md).

## 3. Промпт задачи теперь несёт исправленную приёмку

Проверка промпта, как он лежит в очереди:

```sh
python3 -c 'import json; p=json.load(open("/root/night/plan-2026-11-30.json")); t=[x for x in p["tasks"] if x["id"]=="T-PANEL-PRIMERS-F2"][0]["prompt"]; assert "a test with a 2000 s budget returns the 1818.5 s locus as designed (not timed out)" not in t; assert "No tetra-primer set cleared even the relaxed constraints." in t; print("F2 prompt carries the corrected acceptance")'
```

```
F2 prompt carries the corrected acceptance
```

Две строки из живого промпта:

> 3. The 1818.5 s verdict is asserted at the selection level, never by elapsed
> time: `select_flanking_pair()` returns an empty `best` and
> `design_arms_marker()` reports `failed` with `No tetra-primer set cleared
> even the relaxed constraints.` The test must still pass on a machine 10%
> slower than this one; the measured margin between 1818.5 s (shard elapsed
> 1818.7 s) and a 2000 s budget is only 181.3 s, so a `2000 s -> failed`
> wall-clock assertion is forbidden; item 4 therefore uses a 4000 s budget.

> 4. A test with a 4000 s budget cuts row 46 `shared:plant_height_cm:L03` as
> `timeout` within budget + 2 s, and no locus recorded `designed` in the
> 53-locus run times out.

**Расхождение текстов (закрыто 2026-12-10).** На момент этой задачи приёмка в
§ 1 ещё требовала вердикт «2000 s → `failed`», а промпт прямо запрещал такое
wall-clock утверждение: 1818.5 s × 1.10 = 2000.4 s, тест падал бы на машине на
10% медленнее. Для исполнимого теста был авторитетен промпт — он и есть
диспетчерский текст; roadmap-цитата осталась формулировкой находки. Расхождение
записано находкой P2 и не переписывалось здесь: правка roadmap-приёмки — отдельное
решение, и оно не входило в «Только документация» этой задачи. Задачу закрыла
`F-F2-PREMISE-FALSE-4`: roadmap-блокquote теперь несёт ту же приёмку 4000 s, что
и промпт, а снятая формулировка осталась историей в § 2.

## 4. Блокер исполнимого теста

Бюджета на локус в пакете нет:

```sh
! grep -rq max_seconds_per_locus R/ && echo "no per-locus budget in R/: owed by T-PANEL-PRIMERS-F2"
```

```
no per-locus budget in R/: owed by T-PANEL-PRIMERS-F2
```

Сигнатура выбора тоже без времени:

```sh
Rscript -e 'suppressMessages(pkgload::load_all(".", quiet = TRUE)); stopifnot(length(grep("time|budget|seconds|elapsed", names(formals(tidymarkers:::select_flanking_pair)))) == 0L); cat("no time argument in select_flanking_pair\n")'
```

```
no time argument in select_flanking_pair
```

`formals(select_flanking_pair)` — 10 аргументов (`grid, gates, relax, tiers,
margins, floors, ties, confirm, max_alternatives, skip_on_failure`);
`design_arms_marker(genome, snp, flank, min_band_gap, ...)` — тоже без бюджета.
Пока аргумента нет, тест «бюджет режет строку 46» написать не на что. Владелец
— `T-PANEL-PRIMERS-F2`; эта задача ставит блокер, а не реализует его.

## 5. Наблюдение: бюджет 2000 s, навешенный снаружи

Пока ТЗ ещё требовало замера, три строки были прогнаны с бюджетом 2000 s так,
как это сделал бы производственный вызывающий: один процесс на локус,
`timeout 2000 Rscript dev/panel-primers-shard.R i i`, `TMPDIR` на диске
рабочего каталога. Это не тест пакета — API бюджета в нём нет (§ 4) — и не
замена `T-PANEL-PRIMERS-F2`; это проверка, что исправленная приёмка
эмпирически достижима.

| строка | локус | exit | wall | вердикт в логе |
|---|---|---|---|---|
| 26 | `all:productivity_g_per_plant:L01` | 0 | 1823 s | `status=failed … No tetra-primer set cleared even the relaxed constraints. s=1818.1` |
| 46 | `shared:plant_height_cm:L03` | 124 | 2001 s | лога нет, RDS не записан |
| 48 | `shared:productivity_g_per_plant:L01` | 0 | 1840 s | `status=failed … No tetra-primer set cleared even the relaxed constraints. s=1834.3` |

Читать так: обе «медленные» строки вернулись `failed` своей тетра-причиной, а
не `timeout`; строка 46 обрезана на 2001 s, то есть в пределах budget + 2 s.
Запас по строке 48 — 165.7 s (8.3%), а не 181.3 s эталонного замера: эта машина
в этот прогон была на 0.9% медленнее. Поэтому приёмка из § 1 была верна на
эталонной машине в тот прогон, но оставалась wall-clock утверждением, и промпт
правильно требовал для строки 46 бюджет 4000 s (§ 3); задача
`F-F2-PREMISE-FALSE-4` сняла это утверждение из приёмки.

## 6. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| промпт `F2` несёт исправленную приёмку | § 3 | exit 0, `F2 prompt carries the corrected acceptance` |
| бюджета на локус в `R/` нет | § 4 | exit 0, `no per-locus budget in R/…` |
| у `select_flanking_pair` нет аргумента времени | § 4 | exit 0, `no time argument in select_flanking_pair` |
| артефакт на месте и слинкован из `docs/INDEX.md` | `test -f … && grep -q …` | exit 0, `artefact present and linked` |
| граф документации | `Rscript dev/check-docs.R` | exit 0 |

## 7. Что этот артефакт не говорит

1. **Что 53-локусная таблица перемерена.** Нет: она сдана `F-F2-PREMISE-FALSE`
   и `-1`; здесь повторно не снималась.
2. **Что исполнимый тест существует.** Нет: он невозможен без
   `max_seconds_per_locus`, а это `T-PANEL-PRIMERS-F2`.
3. **Что приёмку в `ROADMAP.md` надо править здесь.** Нет: правку сдала
   `F-F2-PREMISE-FALSE-4`; § 1 цитирует блок после замены, снятая формулировка
   остаётся историей в § 2.
4. **Что `R/` тронут.** Нет: только этот файл, строка в `docs/INDEX.md` и одна
   строка в `ROADMAP.md`.
5. **Что § 5 — тест пакета.** Нет: бюджет навешен снаружи, `timeout` вокруг
   одного процесса; в API пакета бюджета по-прежнему нет.
