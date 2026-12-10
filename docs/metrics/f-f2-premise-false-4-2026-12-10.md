# F-F2-PREMISE-FALSE-4: приёмка `F2` перестала быть wall-clock утверждением — бюджет 4000 s вместо 2000 s

Спринт 2026-12-10, задача `F-F2-PREMISE-FALSE-4`, ветка
`f-f2-premise-false-4-2026-12-10` от `origin/main` (`e08d7031`) поверх
`f-f2-premise-false-2-2026-12-10`. Только документация: `R/`, `tests/` и
зависимости не тронуты; в дереве меняются `ROADMAP.md`, строка в
`docs/INDEX.md`, этот артефакт и § 1/§ 3 артефакта `-2`.

Причина задачи: `F-F2-PREMISE-FALSE-3` закрыли, объявив его клаузу поглощённой
приёмкой `T-PANEL-PRIMERS-F2`. Поглощена она не была. До 2026-12-10 и живая
приёмка (пункт 4 промпта), и «Исправленная приёмка `F2`» в `ROADMAP.md`
утверждали, что строка 46 — единственный локус, который упирается в таймаут, а
локус 1818.5 s укладывается в 2000 s и остаётся `failed`. Это утверждение о
времени с запасом 9%, и оно противоречит пункту 3 того же списка, который
требует прохождения на машине на 10% медленнее.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось, версии не менялись. Модель/LLM и
LAYA не используются: работа детерминированная.

## 1. Снятая формулировка, дословно

`ROADMAP.md` § `F-F2-PREMISE-FALSE`, блок «Исправленная приёмка `F2`» до правки:

> a test with a 2000 s budget returns `shared:productivity_g_per_plant:L01`
> (1818.5 s) as `failed` with `No tetra-primer set cleared even the relaxed
> constraints.` (not `timeout`), returns `all:productivity_g_per_plant:L01`
> (1778.0 s) as `failed` on the same gate, and cuts the all-failed row 46
> `shared:plant_height_cm:L03` as `timeout` within budget + 2 s.

Ту же клаузу нёс пункт 4 промпта `T-PANEL-PRIMERS-F2` до переписи 2026-12-10:

> row 46 is the only locus that times out (the 1818.5 s locus finishes inside
> 2000 s and stays failed)

Оба текста — одно утверждение: «1818.5 s < 2000 s, значит на этой машине
таймаут только один». Оно верно ровно на эталонной машине и ни на какой другой.

## 2. Арифметика, которая его ломает

| величина | значение |
|---|---|
| локус `shared:productivity_g_per_plant:L01` | 1818.5 s (shard elapsed 1818.7 s) |
| бюджет | 2000 s |
| запас | 2000 − 1818.7 = 181.3 s, то есть **9.1%** |
| машина на 10% медленнее, локус | 1818.5 × 1.10 = **2000.4 s** (elapsed 1818.7 × 1.10 = 2000.6 s) |
| та же машина, `all:productivity_g_per_plant:L01` | 1778.0 × 1.10 = 1955.8 s — остаётся внутри бюджета |

Машина, на которой приёмка падает: **любая на 10% медленнее эталонной** — то
есть именно та, на которой пункт 3 обязан держаться. На ней локус 1818.5 s
переходит 2000 s, получает `timeout` вместо тетра-причины, и таймаутов
становится два (строка 46 и он). Отсюда два нарушения сразу: локус не «finishes
inside 2000 s and stays failed», и строка 46 не «the only locus that times out».

Запись предела в § 7.4
[`f-f2-premise-false-2026-12-10.md`](f-f2-premise-false-2026-12-10.md) (запас
181.3 s, около 9%, на медленной машине локус станет `timeout`) проблему не
решала: записанный предел остаётся тестом, который падает на медленной машине.
Поэтому запас убран из приёмки, а не задокументирован в ней.

## 3. Новый бюджет и оба запаса

Пункт 4 промпта `T-PANEL-PRIMERS-F2` переписан 2026-12-10 на бюджет **4000 s**:

> A test with a 4000 s budget cuts row 46 `shared:plant_height_cm:L03` as
> `timeout` within budget + 2 s, and no locus recorded `designed` in the
> 53-locus run times out.

| проверка относительно 4000 s | число | отношение |
|---|---|---|
| строка 46 `shared:plant_height_cm:L03` | 12828.5 s | **3.2x** над бюджетом — режется всегда |
| самый медленный не-46 локус `shared:productivity_g_per_plant:L01` | 1818.5 s | 0.455 бюджета, **2.2x запас** |
| самый медленный designed `shared:protein_pct:L02` | 318.6 s | 12.6x запас |
| `all:productivity_g_per_plant:L01` | 1778.0 s | 0.445 бюджета |

Отсюда свойство, которого не было у 2000 s: **ни одна проверка не зависит от
скорости машины в пределах 2x.** На машине вдвое медленнее 1818.7 × 2 = 3637.4 s
< 4000 s (локус остаётся `failed` своей тетра-причиной), а строка 46 даже вдвое
быстрее стоит 6414 s > 4000 s (по-прежнему `timeout`). Оба края держатся, и
утверждение о вердикте перенесено на уровень выбора: пустой `best` →
`No tetra-primer set cleared even the relaxed constraints.`

## 4. Доказательство переписи очереди

Перепись сделана кондуктором 2026-12-10 (цикл 08:47, inbox
`tidymarkers/084726`), не этой задачей: `python3 /root/night/taskqueue.py
remove` + `add-json`, остальной prompt сохранён дословно. Спека переписи
лежит в `/tmp/opencode/conductor-084726/f2-rewrite.json`; запись — в
`/root/night/conductor-log.md`, цикл «Cycle 2026-12-10 08:47 — inbox
tidymarkers/084726».

Приёмочная команда 1 этой задачи читает живой prompt и различает требование и
цитату по фразе:

```sh
python3 -c 'import json; p=json.load(open("/root/night/plan-2026-11-30.json")); t=[x for x in p["tasks"] if x["id"]=="T-PANEL-PRIMERS-F2"][0]["prompt"]; assert "with a 4000 s budget cuts row 46" in t; assert "finishes inside 2000 s" not in t; assert "asserted at the selection level" in t; print("F2 prompt carries a margin-safe acceptance")'
```

```
F2 prompt carries a margin-safe acceptance
```

Команда держит три вещи сразу: пункт 4 несёт бюджет 4000 s, снятой фразы
«finishes inside 2000 s» в промпте нет, вердикт утверждается на уровне выбора.

## 5. `ROADMAP.md` после правки

Блокquote заменён на ту же приёмку, что в промпте:

> A test with a 4000 s budget asserts the 1818.5 s verdict at the selection
> level, never by elapsed time: `select_flanking_pair()` returns an empty `best`
> and `design_arms_marker()` reports `failed` with `No tetra-primer set cleared
> even the relaxed constraints.`; `all:productivity_g_per_plant:L01`
> (1778.0 s) is `failed` on the same gate; the all-failed row 46
> `shared:plant_height_cm:L03` is cut as `timeout` within budget + 2 s; and no
> locus recorded `designed` in the 53-locus run times out.

Под «Только документация» добавлена одна фраза: предел 2000 s снят из приёмки,
а не записан в неё; историю держит § 7.4
[`f-f2-premise-false-2026-12-10.md`](f-f2-premise-false-2026-12-10.md).

Артефакт `-2`
([`f-f2-premise-false-2-2026-12-10.md`](f-f2-premise-false-2-2026-12-10.md))
обновлён там, где он цитировал приёмку как текущую: § 1 теперь цитирует текст
после замены, § 3 помечает расхождение закрытым, § 7.3 говорит, кто правил. Его
§ 2 не тронут: снятая фраза остаётся там историей.

## 6. `F-F2-PREMISE-FALSE-3` остаётся retired

Задача `-3` закрыта как retired, и переоткрывать её не нужно: её клаузу —
«приёмка `F2` не должна быть wall-clock утверждением» — доставляет этот артефакт
и правка § 5. Второй doc-артефакт только повторил бы эту работу.

## 7. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| промпт `F2` несёт margin-safe приёмку | команда 1 § 4 | exit 0, `F2 prompt carries a margin-safe acceptance` |
| roadmap-приёмка использует 4000 s и не содержит 2000 s | `python3 -c '…split("Исправленная приёмка `F2`:")…'` | exit 0, `roadmap corrected acceptance uses the 4000 s budget` |
| артефакт на месте и слинкован из `docs/INDEX.md` | `test -f … && grep -q …` | exit 0, `artefact present and linked` |
| артефакт `-2` не публикует снятую фразу как текущую | `test ! -f … \|\| grep -q "4000 s" …` | exit 0 |
| граф документации | `Rscript dev/check-docs.R` | exit 0 |

## 8. Что этот артефакт не говорит

1. **Что 53-локусная таблица перемерена.** Нет: числа 1778.0 / 1818.5 /
   12828.5 / 318.6 s взяты из сданных замеров `F-F2-PREMISE-FALSE` и `-1`; эта
   задача их не повторяет.
2. **Что исполнимый тест существует.** Нет: бюджета на локус в `R/` по-прежнему
   нет, владелец — `T-PANEL-PRIMERS-F2`.
3. **Что бюджет 4000 s — это выбор `F2`.** Нет: 4000 s — минимум, при котором
   приёмка не зависит от скорости машины в пределах 2x; значение по умолчанию
   выбирает `T-PANEL-PRIMERS-F2` по SOTA-стандарту.
4. **Что `R/` тронут.** Нет: меняются только документы из шапки.
