# Лестница химий: fail-fast — дефолт шва, а не выбор вызывающего; локус 46 проектирует HRM за 55 s

Спринт 2026-12-10, задача `PANEL-CHEMISTRY-LADDER`, ветка
`panel-chemistry-ladder-2026-12-10` от `main` (`41d35972`). Дефект измерен:
`panel_design_primers()` считал локус закрытым после одного ARMS, поэтому 27
локусов панели получали `failed` при том, что более дешёвые химии не
пробовались; все четыре вызывающих шва
`select_flanking_pair()` (`R/marker_sanger.R:319`) передавали
`max_alternatives = Inf, skip_on_failure = TRUE`, превращая лестницу в полный
перебор сетки; и ни один физический гейт праймера не стоял до ПЦР, так что
кандидат с `Tm = 99 °C` доходил до экрана генома.

Итог: fail-fast — политика шва (`KASP_CONFIRM_WALK = 8`, `Inf` не
принимается, `skip_on_failure` удалён), физический гейт праймера стоит до
`pair_screen_ok()` и стоит ноль экранов, а `panel_design_primers()` ведёт
каждый локус по `plan_schemes()`/`solve_one()` через все схемы в порядке
стоимости и только потом пробует LD-прокси. Строка 46
(`shared:plant_height_cm:L03`, хромосома 7, 14431727, `A>G`): ARMS возвращает
вердикт за `136.75 s` и 4 экрана вместо `206.4 s` и 6, после чего локус
проектирует HRM (цена 3 против 4) за `55.1 s` в прогоне панели — тот же локус в записи F2
(`docs/metrics/t-panel-primers-f2-2026-12-10.md`) был `failed`.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
dplyr 1.2.1, cli 3.6.6, pkgload 1.5.3, testthat 3.3.2. Геном:
`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(RefSeq GCF_000004515.6, Wm82.a4.v1, 946 MB, `.fai` рядом). Модель не
используется, расчёт детерминированный.

## 1. Что было не так

**(a) Fail-fast был выбором вызывающего.** `select_with_ladder()` при
`skip_on_failure = TRUE` возвращал «наименее плохую» строку с атрибутом
`no_winner`, а `select_flanking_pair()` при том же флаге отдавал её как `best`.
Четыре вызывающих ставили флаг и `max_alternatives = Inf` явно:

```text
R/marker_arms.R:363      max_alternatives = Inf, skip_on_failure = TRUE
R/marker_caps.R:682      max_alternatives = Inf, skip_on_failure = TRUE
R/marker_indel_size.R:227 max_alternatives = Inf, skip_on_failure = TRUE
R/marker_sanger.R:597    max_alternatives = Inf, skip_on_failure = TRUE
```

Новый вызывающий, не поставивший флаг, получал другое поведение, чем все
существующие: политика жила в четырёх вызовах, а не в шве. Расширение
`Inf` означало, что цена локусa — это цена сетки, а не цена решения.

**(b) Физический гейт стоял после экрана, а не до него.** `primer_candidates()`
фильтровал только окно схемы; строка сетки с `Tm = 99 °C` проходила дальше,
получала `pair_screen_ok()` (полный ПЦР по геному, ~33–40 s) и лишь потом
отбраковывалась. На панели это оплаченный отказ: сетка `384` кандидата ×
`40 s` — это то, что строка 46 платила в записи F2.

**(c) `failed` означал «ARMS не смог», а не «химия исчерпана».**
`panel_design_primers()` вызывал `design_arms_marker()` на каждый локус и
больше ничего, поэтому более дешёвая химия (HRM, цена 3; CAPS, 5) и
LD-прокси не рассматривались вовсе.

## 2. Стандарт 2026: дефолт шва, порядок гейтов, кэш оракула

Три механизма, все три взяты:

1. **Политика — в шве, а не у вызывающих.** Планировщики задают поведение
   отказа в одном месте конфигурации (Nextflow `errorStrategy`
   <https://www.nextflow.io/docs/latest/reference/process.html>), а не в
   каждом процессе; библиотечный дефолт «fail fast» — то же правило
   (`Rust` `Result`, <https://doc.rust-lang.org/std/result/>). Отвергнуто:
   оставить флаг, но поставить `TRUE` по умолчанию — тогда вызывающий может
   выключить политику, и она снова не дефолт.
2. **Дешёвые предикаты раньше дорогих.** Guard clauses и ранний отказ по
   композиции — стандартная практика дизайна праймеров: Primer3 отбрасывает
   кандидата по `PRIMER_MAX_POLY_X`, `PRIMER_MIN/MAX_TM`, `PRIMER_MIN/MAX_GC`
   до любого выравнивания (<https://primer3.org/manual.html>), а IDT
   публикует те же окна как требования к олигонуклеотиду
   (<https://www.idtdna.com/pages/tools/oligoanalyzer>). Отвергнуто:
   проверять `Tm` внутри схемы — тогда каждый новый шов повторяет проверку.
3. **Мемоизировать детерминированный оракул по ключу.** `functools.lru_cache`
   (<https://docs.python.org/3/library/functools.html#functools.lru_cache>) и
   кэш задач Nextflow по хешу входов
   (<https://www.nextflow.io/docs/latest/cache-and-resume.html>): экран пары
   — чистый оракул, ключ — `(family, forward, reverse, target)`.

## 3. Что изменено

**(a) Шов объявляет fail-fast.** `select_flanking_pair()` не принимает
`skip_on_failure`; `max_alternatives` ограничен
`max(1L, min(as.integer(x), KASP_CONFIRM_WALK))`, `KASP_CONFIRM_WALK = 8L`,
`Inf`/`NA` → 8. Все четыре переопределения удалены. `select_with_ladder()`
больше не возвращает `no_winner`: если ни одна строка не проходит гейты,
`best = NULL`. Тест «a new caller inherits fail-fast» вызывает шов без
аргумента и получает `NULL` и ноль подтверждений; тест «confirmation walk
capped at 8, never Inf» передаёт `Inf` на 40 строках и видит ≤ 8 вызовов.

**(b) Физический гейт праймера до ПЦР.** `PRIMER_SANITY` (длина `15–35`,
`Tm 35–75 °C`, `GC 0.15–0.85`, гомополимер ≥ `KASP_LIMITS$max_run = 4`) и
`primer_sanity_gate()` читают любую форму строки: `primer`+`tm`/`gc`,
`primer_f`/`primer_r`, `outer_forward`/`outer_reverse`, `ref_primer`/
`alt_primer`, список `primers`. Гейт стоит в `primer_candidates()` (до окна
схемы) и в `select_flanking_pair()` до лестницы; отклонённые строки
отбрасываются, `res$sanity` — `tibble(gate, n)`, `res$sanity_gate` — имена
гейтов, а пустой вердикт называет гейт: `No candidate passed the physical
primer sanity gate (tm).` Кандидат с `Tm = 99` делает **ноль** экранов
генома (тест).

**(c) Панель идёт лестницей.** `panel_design_primers(panel, genome, flank,
on_failure, max_seconds_per_locus, schemes = NULL, haplotypes = NULL,
ld_min = 0.8, ld_window = 50000L, ...)`: `marker_plan()` +
`marker_tech(schemes)` + `marker_context(haplotypes)`, `plan_schemes()` —
все схемы в порядке `KASP_TECH_COSTS`, `solve_one()` — по одной, с кэшем
дизайна. `dots$max_seconds` доезжает только до схемы, которая его объявляет
(`marker_design_at()`), иначе `lax` падал `unused argument (max_seconds)`.
Статусы: `designed`, `failed` (все схемы вернули вердикт и прокси на
`ld_min` нет), `budget_exceeded` (часы локуса пересекли
`max_seconds_per_locus`), `no_sequence`. Возврат: `assays`, `design` (с
`scheme`, `elapsed`, `proxy`, `ld_r2`, `ld_distance`), `counts`, `by_scheme`,
`attempts(locus, scheme, cost, ok, cause)`, `genome`.

**(d) LD-прокси и кэш экрана.** После исчерпания химий
`panel_ld_proxy()` берёт таблицу гаплотипов (объединённый callset), считает
`r2` через `panel_dosage()`/`cor(dosage)^2`, требует `r2 >= ld_min` и
расстояние в пределах `ld_window`, возвращает `marker`, `r2`, `distance` —
измеренные, не выдуманные; затем прокси-вариант проходит ту же лестницу.
`pair_screen_ok()` кэшируется в `genome$cache` по
`(family, forward, reverse, target)`.

## 4. Измерения

### 4.1 Строка 46, `shared:plant_height_cm:L03`, chr7:14431727 `A>G`

Один локус, полная лестница, `max_seconds = 21600`, каждый вердикт на чистом
кэше дизайна (`/tmp/opencode/ladder-measure.R row46`):

| схема | цена | сек | экранов | вердикт |
|---|---|---|---|---|
| snp | 1 | 3.34 | 0 | нужен bowtie/BLAST индекс генома |
| multi | 1.5 | 2.51 | 0 | нужен bowtie/BLAST индекс генома |
| lax | 1.5 | 1.83 | 0 | нужен bowtie/BLAST индекс генома |
| **hrm** | 3 | **43.02** | 6 | **спроектировал**, `Tm 60.3`, ампликон `71 bp` |
| arms | 4 | 136.75 | 4 | `No tetra-primer set cleared even the relaxed constraints.` |
| caps | 5 | 51.29 | 0 | нет dCAPS-сайта |
| castpcr | 6 | 11.79 | 0 | гейт probe/blocker |
| taqman | 6 | 7.73 | 0 | гейт probe/Tm |
| indel_size | 10 | 0.01 | 0 | `ref` и `alt` одной длины |
| ssr | 12 | 0.01 | 0 | повтора нет |
| snapshot | 15 | 3.73 | 0 | гейт композиции |
| dpcr | 20 | 6.34 | 0 | гейт probe/Tm |
| lamp | 25 | 0.84 | 0 | гейт набора |
| rpa | 25 | 4.79 | 0 | гейт пары |
| crispr | 30 | 0.15 | 0 | гейт спейсера |
| sanger | 40 | 1.69 | 0 | нет пары, чистой от стартов чтения |
| indel | 1 | 1.85 | 0 | не InDel |
| asq | 6 | 1.04 | 0 | гейт схемы |

Лестница останавливается на HRM: цена 3 — первая, которая даёт ассей.
`panel_design_primers()` на этом локусе в прогоне 53 локусов: `designed`,
`scheme = hrm`, `elapsed = 55.1 s` (свежий процесс, холодный кэш). В
однолокусном замере с уже прогретым кэшем экрана пары тот же вердикт —
`8.1 s`; сам HRM с нуля — `43.02 s` и 6 экранов.

ARMS на том же локусе: было `206.4 s`, 6 экранов, `failed` (F2); стало
`136.75 s`, 4 экрана, `failed` — fail-fast вернул вердикт после четвёртого
отказа, а не прошёл остаток сетки.

### 4.2 Локус F2 (фикстура `plant_height_cm-L03-flank300.fa`, chr7:301 `A>G`)

Полная лестница на 600 bp фикстуре: `snp` проектирует за `27.69 s`
(цена 1), `hrm` — за `2.57 s` и 6 экранов, `arms` — за `2.48 s` и 1 экран,
`sanger` — за `1.09 s`. `panel_design_primers()` выбирает `snp`:
`designed`, `scheme = snp`, `elapsed = 16.0 s`, `Tm 55.5`. Это и есть
проверка порядка: панель не тратит ARMS там, где KASP дешевле.

### 4.3 Панель 53 локуса

Тот же вход, что у записи F2 (`panel_candidates()`, 53 локуса, `flank = 300`,
`max_seconds_per_locus = 21600`, `on_failure = "collect"`), 8 шардов — семь
по `7` локусов и один на `4` (позиции 50-53), один процесс на шард
(`dev/panel-primers-shard.R`):

```text
F2 (только ARMS):  26 designed / 27 failed / 0 timeout   1654.5 s
лестница химий:    48 designed /  5 failed / 0 budget_exceeded / 0 no_sequence   2331.7 s
```

| спроектировал | локусов |
|---|---|
| hrm (цена 3) | 28 |
| caps (цена 5) | 12 |
| arms (цена 4) | 3 |
| snapshot (цена 15) | 2 |
| crispr (30) | 1 |
| dpcr (20) | 1 |
| taqman (6) | 1 |
| **итого** | **48** |

Секунды локуса: медиана `46.6 s`, максимум `111.4 s` (`shared:growing_period_days:L03`,
`failed`), у спроектированных — медиана `47.2 s`, диапазон `16.5–68.2 s`.
`failed` — 5 локусов (`all:plant_height_cm:L05`,
`all:thousand_seed_weight_g:L02`, `shared:growing_period_days:L03`,
`shared:plant_height_cm:L02`, `shared:thousand_seed_weight_g:L01`), каждый
несёт вердикт всех 18 схем: `all 18 schemes exhausted: snp: …; multi: …;
…; asq: as: No AS primer passed the GC/Tm filter.`.

Бюджет локуса: `failed` — это сумма 18 вердиктов, где дешёвая схема
отвечает за `0.01–6 s` без экрана, а `hrm`/`arms` платят только за реальные
экраны (6 и ≤ 4 на локусе, не 384); строка 46 в этом прогоне — `55.1 s`
(`hrm`), а не `206.4 s` ARMS из F2. `budget_exceeded` на бюджете по
умолчанию — `0`: самый долгий локус `111.4 s` от `21600 s` далёк.

### 4.4 Пример спасения: ARMS отказывает на физическом гейте, CAPS проектирует

`all:days_flowering_end_to_ripening_start:L01` (хромосома 4, 18969495):

| шаг | цена | сек | экранов | вердикт |
|---|---|---|---|---|
| hrm | 3 | — | — | `No short flanking primer pair in the HRM amplicon window passed the Tm/GC filters.` |
| **arms** | 4 | **2.01** | **0** | `No candidate passed the physical primer sanity gate (homopolymer).` |
| caps | 5 | — | — | **спроектировал**: `Tm 58.3`, ампликон `120 bp`, `cost = 5` |

Весь локус — `31.1 s` лестницы. ARMS здесь не «дорогая химия, которая
перебирала сетку»: её сетку снял физический гейт гомополимера за два
секунды и ноль экранов, и это имя гейта стоит в причине локуса. Такой же
отказ по гомополимеру ARMS получила на 11 из 53 локусов панели: отдельный
ARMS-прогон с бюджетом `1 s` (`/tmp/opencode/arms-probe.log`,
`arms-probe.csv`) снял её гейтом за `1.54–2.54 s`; экранов ноль по
устройству — гейт стоит в шве до `pair_screen_ok()`, поэтому сетка пустеет
до первого подтверждения. Десять из этих 11 локусов спроектированы другой
химией в полной лестнице (hrm или caps), один —
`all:plant_height_cm:L05` — исчерпал все 18 схем и остался `failed`. Без гейта эти 11 локусов платили бы за ARMS до `136.75 s` и
четырёх экранов, как строка 46.

## 5. Приёмка

| № | Проверка | Команда / тест | Результат |
|---|---|---|---|
| 1 | fail-fast наследуется без флага | тест «a new caller inherits fail-fast» | `best = NULL`, 0 подтверждений |
| 2 | прогулка не `Inf` | тест «confirmation walk capped at 8, never Inf» | `max_alternatives = Inf` → ≤ 8 подтверждений |
| 3 | `Tm = 99` — ноль экранов и имя гейта | тест «a Tm-99 candidate costs zero genome screens and names its gate» | `sanity_gate = "tm"`, 0 экранов |
| 4 | GC и гомополимер вне окна | тест «homopolymer and GC outside window rejected» | `sanity_gate ⊆ {homopolymer, gc}`, `best = NULL` |
| 5 | переопределений нет | `grep -rn "skip_on_failure\|max_alternatives" R/ tests/testthat/` | только документация шва и тест на кап |
| 6 | другая химия спасает локус | тест «a locus is designed by another chemistry after ARMS is exhausted» | `scheme = sanger`, `attempts` = ARMS FALSE → sanger TRUE |
| 7 | прокси измерен, не выдуман | тест «LD proxy measured from callset not invented» | `r2 = 1`, `distance = 200`, отсутствующий локус → `NULL` |
| 8 | локус проектируется на прокси | тест «an exhausted locus is designed on its proxy» | `proxy = TRUE`, `ld_r2 = 1`, ассей на позиции прокси |
| 9 | targeted-тесты | `Rscript dev/test.R panel-primers` | `62 pass / 0 fail`, `exit 0` |
| 10 | соседние схемы | `Rscript dev/test.R arms`, `caps`, `sanger`, `plan`, `target`, `indel` | `230 / 199 / 173 / 258 / 61 / 134 pass`, `exit 0` |

## 6. Воспроизведение

```sh
cd /root/development/tidymarkers
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

Rscript dev/test.R panel-primers
Rscript /tmp/opencode/ladder-measure.R row46      # по схеме, свежий кэш
Rscript /tmp/opencode/arms-probe.R                # -> /tmp/opencode/arms-probe.csv

# панель: семь шардов по 7 локусов плюс один на 4 (позиции 50-53),
# затем сборка -> 48 / 5 / 0 / 0, 2331.7 s
for i in 1 2 3 4 5 6 7 8; do
  from=$(( (i - 1) * 7 + 1 )); to=$(( from + 6 ))
  if [ "$to" -gt 53 ]; then to=53; fi
  Rscript dev/panel-primers-shard.R "$from" "$to" /tmp/opencode/ladder-shards/s$i.rds
done
Rscript /tmp/opencode/collect-shards.R            # -> /tmp/opencode/panel-53-ladder.rds
                                                  #    /tmp/opencode/panel-53-ladder-design.csv

Rscript dev/check-docs.R
```

`/tmp/opencode/panel-53.rds` — это прогон F2 (только ARMS, `26 / 27`), а не
результат лестницы: у лестницы свой файл `panel-53-ladder.rds`.

Пересчёт сохранённого прогона, без повторного дизайна:

```sh
Rscript -e '
d <- readRDS("/tmp/opencode/panel-53-ladder.rds")$design
table(d$status)                            # designed 48, failed 5
sum(d$elapsed); median(d$elapsed)          # 2331.7; 46.6
max(d$elapsed)                             # 111.4
table(d$scheme[d$status == "designed"])    # hrm 28, caps 12, arms 3, ...
'
grep -c "\"homopolymer\"" /tmp/opencode/arms-probe.csv   # 11
```

Каждое число §4 взято из своего файла: по-схемная цена строки 46 —
`/tmp/opencode/measure-row46.log`, фикстура F2 — `/tmp/opencode/measure-f2.log`,
53 локуса — `/tmp/opencode/panel-53-ladder.rds` (плюс `-design.csv`),
гейт гомополимера — `/tmp/opencode/arms-probe.csv`.

## 7. Что этот замер не говорит

1. **Что `snp` и `multi` на этой машине недоступны по существу.** Они
   отказали потому, что у проба нет bowtie2/BLAST индекса
   (`Build marker_bowtie_index(genome)` в причине). Порядок лестницы от этого
   не зависит, но на индексированном геноме цена первых трёх схем иная.
2. **Что `8` — оптимум прогулки.** `KASP_CONFIRM_WALK = 8` — потолок
   fail-fast, а не измеренный оптимум; он ограничивает худший случай и
   оставляет одну и ту же цену у всех схем.
3. **Что `failed` значит «локус недизайнабелен».** Он значит: все схемы
   вернули вердикт и прокси на `ld_min` не нашёлся. База гаплотипов в этом
   прогоне — тот callset, что передан в `haplotypes`; без него прокси не
   ищется вовсе.
4. **Что секунды — свойство панели.** Это 946 MB геном и эта машина; число
   экранов и вердикты от загрузки не зависят.
