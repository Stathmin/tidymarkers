# Физический гейт праймера стоит до геномного скрина и называет себя

Спринт 2026-12-10, задача `F-LADDER-NO-SANITY-GATE`, ветка
`panel-chemistry-ladder-2026-12-10` от `main` (`41d35972`). До правки
`primer_candidates()` фильтровал только окно схемы (её собственные `Tm`/`GC`
плюс `run >= 4`), а гейты ARMS (`disc`/`bands`/`outer`) не несли `Tm`-гейта
вовсе: кандидат с `Tm = 99 °C` физически не мог стать праймером, но доходил до
`pair_screen_ok()` и оплачивал `~34–40 s` геномного экрана (на реальном геноме
— до `40 s` и больше под нагрузкой).

Итог: `PRIMER_SANITY` (длина 15–35, `Tm` 35–75 °C, `GC` 0.15–0.85,
`max_run = 4`) и `primer_sanity_gate()` стоят в `primer_candidates()` до окна
схемы и в `select_flanking_pair()` до лестницы; гейт стоит ноль экранов,
снимает строки и печатает своё имя. 11 из 53 локусов ARMS-пробы сняты гейтом
гомополимера за `1.61–2.55 s` и `0` скринов.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
dplyr 1.2.1, cli 3.6.6, pkgload 1.5.3, testthat 3.3.2. Геном:
`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(Wm82.a4.v1). Модель не используется.

## 1. Что было не так

**(a) Окно схемы — не физика.** Окно ARMS подбирает `Tm`/`GC` под реакцию, но
не отбрасывает праймер, который не может отжечься в принципе. Отсутствие
`Tm`-гейта означало, что `Tm = 99 °C` проходит отбор и проверяется по геному.

**(b) Гейт стоял после самой дорогой работы.** `pair_screen_ok()` — это
выравнивание по 946 MB геному, `~34 s` на пару. Всё, что можно решить по
последовательности праймера, должно быть решено до него.

**(c) Отказ не называл себя.** Без имени гейта лог и `reason` исчерпанного
локуса говорили только «нет тетра-праймерного набора», и было не отличить
физический отказ от неудачного выравнивания.

## 2. Стандарт 2026: физический гейт первым, дешёвый и именованный

1. **Порядок по цене.** Сначала свойства строки (длина, `Tm`, `GC`,
   гомополимер), потом окно схемы, потом специфичность по геному.
2. **Гейт — функция, а не разбросанные `if`.** `primer_sanity_gate(grid)`
   возвращает по строке имя первого проваленного гейта (`NA` — прошла),
   проверяет `primer_f`/`primer_r` (и `tm_f`/`gc_f`), `primer`, а также
   `outer_forward`/`outer_reverse`/`ref_primer`/`alt_primer`.
3. **Имя гейта доходит до пользователя.** Сообщение
   `No candidate passed the physical primer sanity gate (homopolymer).` /
   `(tm)`, поля `res$sanity` (сколько строк и по какому гейту) и
   `res$sanity_gate`; в отчёте панели имя остаётся в `reason` после
   `designer said:`.

## 3. Что изменено

- `R/marker_primer_pairs.R`: `PRIMER_SANITY` (границы выше) и
  `primer_sanity_gate(grid, window = PRIMER_SANITY)`; порядок проверок
  `length → GC → Tm → homopolymer`; `primer_candidates()` вызывает гейт до
  окна схемы.
- `R/marker_sanger.R`: `select_flanking_pair()` вызывает
  `primer_sanity_gate(grid)` до лестницы и до `pair_screen_ok()`; на пустом
  результате возвращает `NULL` с `sanity`/`sanity_gate`.
- `R/marker_arms.R`: отказ печатает `sanity_refusal(pick)`, затем терминальное
  сообщение; `Tm 99` больше не доходит до экрана.
- `tests/testthat/test-panel-primers.R`: «a Tm-99 candidate costs zero genome
  screens and names its gate» — смешанная сетка → `1` экран, вся `Tm-99` →
  `0` экранов, `best = NULL`, `sanity_gate = "tm"`; отдельные тесты на
  гомополимер и `GC`.

## 4. Измерения

**(a) Цена гейта.** 53-локусная ARMS-проба с бюджетом `1 s` (гейт виден
раньше бюджета):

| вердикт | локусов |
|---|---|
| гейт `homopolymer` | `11` |
| бюджет исчерпан | `5` |
| снято релаксированными гейтами | `2` |
| прочие вердикты (`designed` на `1 s` и т.п.) | `35` |

Гейт гомополимера: `0` экранов у всех 11 локусов, `1.61–2.55 s` на локус
(`all:days_flowering_end_to_ripening_start:L01` `2.29`, `all:growing_period_days:L01`
`2.34`, `L02` `2.55`, `all:plant_height_cm:L01` `1.88`, `L02` `1.81`, `L05`
`1.66`, `L07` `1.79`, `L10` `1.61`,
`all:productivity_g_per_plant:L03` `1.64`, `shared:plant_height_cm:L01` `2.32`,
`shared:protein_pct:L03` `1.61`). Всего в пробе `16` экранов, `500.98 s`.

**(b) Дешёвый отказ вместо дорогого.** Локус
`all:days_flowering_end_to_ripening_start:L01`:

| путь | время | экранов | исход |
|---|---|---|---|
| ARMS | `1.73 s` | `0` | гейт `homopolymer`, затем терминальное сообщение |
| CAPS | `19.3 s` | `0` | `designed`: `Tm 58.3078`, ампликон `120 bp`, цена `5` |

В прогоне лестницы тот же локус: ARMS снята за `2.01 s` и `0` экранов, CAPS
проектирует за `31.1 s`.

**(c) Имя гейта не теряется.** Исчерпанный локус `all:plant_height_cm:L05`
(`schemes = "arms"`) возвращает `failed` за `1.6 s` с `reason`:
`all 1 schemes exhausted: arms: the designer returned no marker object (it may
have errored); designer said: No candidate passed the physical primer sanity
gate (homopolymer).; No tetra-primer set cleared even the relaxed constraints.`
Строка `attempts` при этом несёт общую причину-обёртку (та же форма, что
`F-PANEL53-3`), но имя гейта остаётся в `reason` после `designer said:`.

**(d) Тест на нулевую цену.**

| сетка | экранов | `best` | `sanity_gate` |
|---|---|---|---|
| смешанная (есть годные) | `1` | найден | — |
| все `Tm = 99 °C` | `0` | `NULL` | `tm` |

## 5. Приёмка

| критерий | результат |
|---|---|
| физический гейт до геномного скрина | `primer_sanity_gate()` в `primer_candidates()` и в `select_flanking_pair()` до лестницы |
| `Tm = 99` не доходит до ПЦР | тест: `0` экранов, `best = NULL` |
| гейт стоит ~0 с и ноль экранов | 11/53 локусов, `0` экранов, `1.61–2.55 s` |
| гейт называет себя | сообщение `(homopolymer)`/`(tm)`, `res$sanity_gate`, `reason` панели |
| имя переживает отказ | `all:plant_height_cm:L05`: `designer said: ... (homopolymer)` |
| целевые тесты | `Rscript dev/test.R panel-primers` — `62 pass / 0 fail` |

## 6. Воспроизведение

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
TMPDIR=/root/development/.tmp-epic \
  Rscript dev/panel-ladder-probe.R sanity
Rscript dev/test.R panel-primers
```

Пробник пишет `/tmp/opencode/panel-ladder-sanity-probe.csv`, печатает таблицу
гейтов по 53 локусам, статистику гомополимера, затем дизайн
`all:days_flowering_end_to_ripening_start:L01` схемами `arms` и `caps`
(попытки и ассай) и `reason` локуса `all:plant_height_cm:L05`.

## 7. Что этот замер не говорит

1. **Что гейт заменяет специфичность.** Он отбрасывает физически
   невозможное, но не проверяет уникальность в геноме: это остаётся за
   `pair_screen_ok()` и схемами.
2. **Что `max_run = 4` — оптимум.** Это порог политики; другой порог меняет
   число снятых локусов, а не порядок гейтов.
3. **Что `1.61–2.55 s` — цена гейта.** Это цена отказа локуса целиком
   (сборка сетки + гейт); сам гейт — проход по строкам, экранов ноль.
4. **Что «designed на 1 s» — доказательство качества.** Бюджет `1 s` в пробе
   стоит намеренно низко, чтобы гейт был виден раньше бюджета; качество
   дизайна доказывает прогон лестницы, не эта таблица.
