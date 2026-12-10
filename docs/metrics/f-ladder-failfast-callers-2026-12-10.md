# Fail-fast был флагом у четырёх вызывающих; теперь это политика шва

Спринт 2026-12-10, задача `F-LADDER-FAILFAST-CALLERS`, ветка
`panel-chemistry-ladder-2026-12-10` от `main` (`41d35972`).
`select_flanking_pair()` уже по умолчанию был fail-fast, но четыре вызывающих
переопределяли его `max_alternatives = Inf, skip_on_failure = TRUE`:

```text
R/marker_arms.R:363       max_alternatives = Inf, skip_on_failure = TRUE
R/marker_caps.R:682       max_alternatives = Inf, skip_on_failure = TRUE
R/marker_indel_size.R:227 max_alternatives = Inf, skip_on_failure = TRUE
R/marker_sanger.R:597     max_alternatives = Inf, skip_on_failure = TRUE
```

Новый вызывающий без флагов получал другое поведение, чем все существующие:
политика жила в четырёх копиях, а не в шве. Итог: `skip_on_failure` удалён из
`select_flanking_pair()` и `select_with_ladder()`, `max_alternatives`
ограничен `clamp_confirm_walk()` до `KASP_CONFIRM_WALK = 8L` (`Inf` → `8`),
все четыре переопределения удалены. Строка 46 ARMS: `6 → 4` экрана,
`206.4 → 136.75 s`.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
dplyr 1.2.1, cli 3.6.6, pkgload 1.5.3, testthat 3.3.2. Геном:
`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(Wm82.a4.v1). Модель не используется.

## 1. Что было не так

**(a) Дефолт шва ничего не значил.** `select_with_ladder()` при
`skip_on_failure = TRUE` возвращал «наименее плохую» строку с атрибутом
`no_winner`, а `select_flanking_pair()` при том же флаге отдавал её как `best`.
Все четыре вызывающих ставили флаг явно, поэтому фактическое поведение
лестницы задавали четыре вызова, а не сигнатура.

**(b) `Inf` отключал потолок.** `max_alternatives = Inf` означал «идти по
всей сетке»; при `384` кандидатах и `~34 s` на экран худший случай не имел
верхней границы.

**(c) Третий вызывающий выбирал сам.** Копия флагов означает, что новый
вызывающий (или тест) по умолчанию получает поведение, отличное от всех
существующих; ошибка не видна в диффе.

## 2. Стандарт 2026: политика — в шве, потолок — в константе

1. **Политика принадлежит шву.** Если fail-fast — правильное поведение, оно
   задаётся дефолтом единственной функции, а не повторяется у вызывающих.
2. **Бесконечность — не значение.** `Inf` не должно доходить до цикла: вход
   клампится на границе (`KASP_CONFIRM_WALK = 8L`), `NA`/`Inf`/`NaN` дают
   потолок, нечисловое — минимум `1`.
3. **Дефолт проверяется тестом вызывающего.** Тест «a new caller inherits
   fail-fast» вызывает шов без флагов и требует `best = NULL` и ноль
   подтверждений.

## 3. Что изменено

- `R/marker_sanger.R`: из формалов `select_flanking_pair()` удалён
  `skip_on_failure` (осталось 10 аргументов:
  `grid, gates, relax, tiers, margins, floors, ties, confirm, max_alternatives, group`);
  из `select_with_ladder()` — тоже; добавлен
  `clamp_confirm_walk(x)`; `max_alternatives <- clamp_confirm_walk(max_alternatives)`
  до цикла; `KASP_CONFIRM_WALK <- 8L` — именованная константа.
- `R/marker_arms.R`, `R/marker_caps.R`, `R/marker_indel_size.R`,
  `R/marker_sanger.R:597`: четыре переопределения удалены.
- `tests/testthat/test-panel-primers.R`: «a new caller inherits fail-fast:
  nothing clean means best = NULL» (0 подтверждений) и «the confirmation walk
  is capped at 8, never Inf» (40 строк, `Inf` → `<= 8` вызовов).

## 4. Измерения

`grep -rn 'skip_on_failure|max_alternatives' R/ tests/testthat/` — 8 строк, и
ни один вызывающий не передаёт флаг:

| файл:строка | что это |
|---|---|
| `R/marker_select.R:511` | doc-комментарий |
| `R/marker_sanger.R:339` | doc-комментарий шва |
| `R/marker_sanger.R:347` | дефолт `max_alternatives = 8L` |
| `R/marker_sanger.R:361` | doc `clamp_confirm_walk()` |
| `R/marker_sanger.R:366` | вызов клампа |
| `R/marker_sanger.R:394` | doc `KASP_CONFIRM_WALK` |
| `R/marker_sanger.R:396` | объявление `KASP_CONFIRM_WALK` |
| `tests/testthat/test-panel-primers.R:197,225` | два новых теста |

Формалы и кламп (пробник `callers`):

```text
select_flanking_pair: grid gates relax tiers margins floors ties confirm max_alternatives group
select_with_ladder:   data gates relax_order tiers ties gate_margin gate_floor bncc
KASP_CONFIRM_WALK:    8
Inf -> 8    40 -> 8    8 -> 8    0 -> 1    -3 -> 1    NA -> 8
```

Эффект на строке 46 (`shared:plant_height_cm:L03`, `A>G`):

| величина | до | после |
|---|---|---|
| экранов ARMS | `6` | `4` |
| стена ARMS | `206.4 s` | `136.75 s` (перезамер `145.14–151.47 s`) |
| вердикт | `failed` | `failed`, то же сообщение |

## 5. Приёмка

| критерий | результат |
|---|---|
| `select_flanking_pair()` fail-fast по умолчанию | 10 формалов, флага нет |
| `select_with_ladder()` без `skip_on_failure` | формалы `data gates relax_order tiers ties gate_margin gate_floor bncc` |
| `Inf` не доходит до цикла | `clamp_confirm_walk()`: `Inf → 8`, `40 → 8`, `0 → 1` |
| четыре переопределения удалены | `grep` даёт только doc/default/тесты |
| новый вызывающий наследует fail-fast | тест: `best = NULL`, 0 подтверждений |
| потолок прогулки | тест: 40 строк, `Inf` → `<= 8` |
| целевые тесты | `Rscript dev/test.R panel-primers` — `62 pass / 0 fail` |

## 6. Воспроизведение

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/panel-ladder-probe.R callers
grep -rn 'skip_on_failure\|max_alternatives' R/ tests/testthat/
Rscript dev/test.R panel-primers
```

Пробник `callers` печатает формалы обоих швов, значение
`KASP_CONFIRM_WALK` и таблицу клампа для `Inf`, `40`, `8`, `0`, `-3`, `NA`.

## 7. Что этот замер не говорит

1. **Что `8` — измеренный оптимум.** Это потолок худшего случая, а не
   найденная цена/качество: он ограничивает прогулку и оставляет одну и ту же
   границу у всех схем.
2. **Что fail-fast всегда дешевле по качеству.** Для локуса, где
   «наименее плохая» строка раньше принималась, теперь будет `NULL` и переход
   к следующей схеме; это политика, а не бесплатное ускорение. Прогон лестницы
   (`docs/metrics/panel-chemistry-ladder-2026-12-10.md`) даёт `48 designed / 5
   failed` из 53.
3. **Что константа названа правильно.** `KASP_CONFIRM_WALK` исторически
   KASP-имя, но потолок теперь общий для arms/caps/indel/hrm; переименование —
   отдельный долг, здесь оно не делалось.
4. **Что секунды — свойство шва.** `136.75` и `145.14` — разные прогоны одного
   и того же кода; разница — геномный экран, не логика клампа.
