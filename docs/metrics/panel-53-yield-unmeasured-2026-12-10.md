# Выход панели без таймаута: 52 локуса измерены, 1 не завершается

Спринт 2026-12-10, задача `PANEL-53-YIELD-UNMEASURED`, ветка
`panel-53-yield-2026-12-10`. Вопрос: сколько из 53 кандидатных локусов
отгружаемой панели доходят до спроектированного ARMS-ассея, и остаётся ли
панель панелью (сколько реакций) после кросс-димерного скрина.

Измерены `n = 52` локуса, **1 locus unmeasured**: строка 46
(`shared:plant_height_cm:L03`) не завершается за 53 минуты без внешнего
таймаута. Панельного выхода на всех 53 локусах этот отчёт не даёт.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
cli 3.6.6. Геном: `/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(RefSeq GCF_000004515.6, Wm82.a4.v1, 946 MB, `.fai` рядом). Панель:
`tests/testthat/fixtures/gwas/g-kasp-export.tsv`, 53 локуса через
`panel_from_gwas()`.

## 1. Что было не измерено

`docs/metrics/t-panel-primers-2026-12-09.md` §2 публикует панельный выход
**22 designed, 31 failed, 0 no_sequence** и замер пилота на трёх локусах
(2/1/0). Панельное число не является измерением панели, по двум причинам.

1. **Файл прогона не в дереве.** §6 называет
   `/tmp/opencode/panel-primers-run.rds`. `/tmp` локален для машины, в git
   его нет, поэтому свежий checkout не может ни открыть запись, ни
   пересчитать её счётчики. На рабочей машине файл есть (7128 байт,
   2026-12-09 19:23), и в нём 53 строки `design` с теми же 22/31/0.
2. **7 из 31 отказа — статус внешнего драйвера, а не локуса.** Колонка
   `reason` в записанном `design`:

   ```text
   design exceeded budget (420 s first pass; 1800 s retry) or the worker crashed   7
   no primer set cleared the arms gates                                           24
   <NA> (designed)                                                                22
   ```

   Такой статус пишет не пакет: `panel_design_primers()` ставит только
   `designed`, `failed`, `no_sequence` и причину берёт из
   `design_arms_marker()` или из зафиксированных сообщений
   (`R/panel_primers.R:99-151`). Строка про бюджет — это `timeout` того
   параллельного драйвера, которым шёл прогон 2026-12-09 (коммит
   `06d14310` пишет то же: «7 on the 1800 s design budget»). Значит семь
   локусов `panel_design_primers()` не отказал — драйвер оборвал их, и что
   они дают при неограниченном времени, записано не было.

Единственный полный замер выхода в отчёте — пилот на трёх локусах. Переносить
его 2/1/0 на 53 локуса — overclaim: три локуса не покрывают ни один из двух
режимов отказа, которые дают основную массу (гейты праймеров и медленный
дизайн).

## 2. Метод

Один локус — один процесс, без внешнего `timeout`: медленный локус — это
время дизайна, а не отказ. Параллельность 8 (каждый процесс держит около
1 GB RSS: 16 процессов упирались в память машины и замедлялись).

```sh
# один срез: <from> <to> — индексы строк panel$candidates
Rscript dev/panel-primers-shard.R <from> <to> <shard-dir>/locus-<n>.rds
# сборка срезов: таблица локусов с секундами + marker_panel_assays
Rscript dev/panel-primers-collect.R <shard-dir> <out.csv>
# реакции и пары — тем же скриптом, что и в T-PANEL-PRIMERS
Rscript dev/panel-primers-report.R <out.rds>
```

Параметры дизайна — дефолтные для задачи: `flank = 300`,
`on_failure = "collect"` (иначе первый отказ прекращает прогон), геном
Wm82.a4.v1, `design_arms_marker()` без модификаций. Время каждого локуса —
строка, которую печатает `panel_design_primers()` (`s=`), её читает
`dev/panel-primers-collect.R` и падает, если строка отсутствует или
`status` в логе расходится с `status` в таблице.

## 3. Выход панели



`n = 52` локуса из 53, **1 locus unmeasured** (`shared:plant_height_cm:L03`,
строка 46 панели). Счётчики из собранного объекта:

```text
designed      failed no_sequence
      26          26           0
```

Сумма времени по локусам — 5788.1 s: 2150.8 s на 26 спроектированных
(медиана 47.25 s) и 3637.3 s на 26 отказов, из которых 3596.5 s — два локуса
`productivity_g_per_plant` (см. ниже). Сумма по локусам не равна времени
прогона: 8 процессов параллельно, 52 среза закрылись за 33 минуты
(старт 01:12:10, последний срез 01:45).

Таблица по каждому локусу — `seconds` из строки `s=`, которую печатает
`panel_design_primers()`:

| locus | status | seconds |
|---|---|---|
| `shared:protein_pct:L02` | designed | 318.6 |
| `all:protein_pct:L03` | designed | 318.0 |
| `shared:plant_height_cm:L04` | designed | 247.9 |
| `shared:growing_period_days:L02` | designed | 245.3 |
| `all:plant_height_cm:L08` | designed | 55.2 |
| `all:plant_height_cm:L05` | designed | 50.6 |
| `all:plant_height_cm:L03` | designed | 50.5 |
| `all:plant_height_cm:L09` | designed | 49.5 |
| `all:protein_pct:L05` | designed | 49.0 |
| `all:plant_height_cm:L07` | designed | 48.3 |
| `all:plant_height_cm:L04` | designed | 48.0 |
| `shared:days_flowering_end_to_ripening_start:L03` | designed | 47.9 |
| `all:plant_height_cm:L10` | designed | 47.3 |
| `all:productivity_g_per_plant:L03` | designed | 47.2 |
| `all:days_flowering_end_to_ripening_start:L01` | designed | 47.1 |
| `shared:protein_pct:L01` | designed | 46.6 |
| `all:plant_height_cm:L01` | designed | 45.7 |
| `all:days_flowering_end_to_ripening_start:L03` | designed | 45.5 |
| `all:oil_pct:L01` | designed | 45.4 |
| `shared:protein_pct:L03` | designed | 43.7 |
| `all:growing_period_days:L02` | designed | 43.6 |
| `shared:plant_height_cm:L01` | designed | 42.9 |
| `all:growing_period_days:L01` | designed | 42.3 |
| `all:protein_pct:L02` | designed | 42.0 |
| `all:oil_pct:L07` | designed | 41.5 |
| `all:plant_height_cm:L02` | designed | 41.2 |
| `shared:productivity_g_per_plant:L01` | failed | 1818.5 |
| `all:productivity_g_per_plant:L01` | failed | 1778.0 |
| `all:oil_pct:L06` | failed | 2.5 |
| `all:productivity_g_per_plant:L02` | failed | 2.5 |
| `shared:productivity_g_per_plant:L02` | failed | 2.5 |
| `all:growing_period_days:L05` | failed | 2.4 |
| `all:protein_pct:L04` | failed | 2.0 |
| `all:protein_pct:L01` | failed | 1.9 |
| `all:oil_pct:L04` | failed | 1.8 |
| `all:thousand_seed_weight_g:L02` | failed | 1.8 |
| `shared:thousand_seed_weight_g:L01` | failed | 1.8 |
| `all:growing_period_days:L03` | failed | 1.7 |
| `all:thousand_seed_weight_g:L01` | failed | 1.7 |
| `shared:growing_period_days:L03` | failed | 1.7 |
| `all:days_flowering_end_to_ripening_start:L02` | failed | 1.6 |
| `all:growing_period_days:L04` | failed | 1.6 |
| `all:oil_pct:L05` | failed | 1.6 |
| `shared:days_flowering_end_to_ripening_start:L02` | failed | 1.6 |
| `all:oil_pct:L03` | failed | 1.5 |
| `shared:plant_height_cm:L02` | failed | 1.5 |
| `all:oil_pct:L02` | failed | 1.4 |
| `shared:days_flowering_end_to_ripening_start:L01` | failed | 1.4 |
| `all:plant_height_cm:L06` | failed | 1.3 |
| `shared:growing_period_days:L01` | failed | 1.2 |
| `shared:oil_pct:L01` | failed | 1.2 |
| `all:productivity_g_per_plant:L04` | failed | 0.6 |

Причины отказа (26 строк, все — собственные сообщения
`design_arms_marker()`): `An inner primer is missing on one strand.` 23,
`No tetra-primer set cleared even the relaxed constraints.` 2,
`No outer primer pair passed the Tm/GC filters.` 1. Оба тетра-праймерных
отказа — вариант `productivity_g_per_plant` от 6711859 на хромосоме 6
(`all:` 1778.0 s, `shared:` 1818.5 s): локус, который полчаса доказывает
собственную неосуществимость, а не падает на гейте.

### Не измеренный локус

`shared:plant_height_cm:L03` (строка 46, хромосома 7, позиция 14431727) — не
отказ и не `no_sequence`: `design_arms_marker()` по нему не вернул ни
результат, ни сообщение. Процесс среза шёл 53 минуты на 99 % одного ядра,
лог пуст, RSS 1.7 GB; драйвер 2026-12-09 записал этот локус под бюджет
1800 s. Это патология времени дизайна, а не гейта праймеров: бюджет на локус
— область `T-PANEL-PRIMERS-F2`, здесь таймаут не добавляется. Измерить его
отдельно можно ровно той же командой, без правок кода:

```sh
Rscript dev/panel-primers-shard.R 46 46 /root/development/.tmp-panel53/locus-46.rds
```

После появления `locus-46.rds` таблица пересобирается тем же
`dev/panel-primers-collect.R`, и счётчики станут 53-локусными.

## 4. Одна реакция или несколько

Тот же `dev/panel-primers-report.R` на объекте из 52 срезов (26 ассеев):

```text
            n_pots cost  covered proven  screen        n_primers ready
structural  "7"    "104" "26"    "FALSE" "structural"  "0"       "FALSE"
cross_dimer "23"   "104" "26"    "TRUE"  "cross_dimer" "104"     "TRUE"
```

Читается так: `one_pot_ready = TRUE` — это контракт T-PANEL-PRIMERS
(`proven && screen == "cross_dimer"`), а не одна физическая пробирка. Все 26
спроектированных ассеев проходят кросс-димерный скрин, и уложить их в 7
реакций, как в структурной модели, больше нельзя: кросс-димер разводит пары
по 23 реакциям. `cost = 104` — это 26 ассеев по четыре олиго, сумма по
ассеям, а не по реакциям; для 22 ассеев 2026-12-09 было 88 и 19 реакций, то
есть четыре дополнительных локуса стоили четырёх реакций.

Праймеры у всех 26 ассеев непустые (`n_primers = 104`), поэтому
`primer_set_usable()` даёт `TRUE` на каждом и скрин не подменяется
структурным.

## 5. Приёмка

Приёмка задачи — измеренный артефакт либо названный блокер с доказывающей
командой. Здесь и то и другое: замер на 52 локусах плюс названный остаток.

| Проверка | Команда | Результат |
|---|---|---|
| счётчики | `Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/panel-52.csv` | exit 0, `designed 26`, `failed 26`, `total locus seconds 5788.1` |
| n назван | `grep -E 'n = (52\|53)' docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` | `n = 52` |
| остаток назван | тот же файл | `1 locus unmeasured`, `shared:plant_height_cm:L03`, команда `dev/panel-primers-shard.R 46 46` |
| гейт | `Rscript dev/check.R --no-render` | exit 0 |

Все семь разделов скелета заполнены замерами: маркеров-заглушек в файле
нет.

Что закрыто: панельный выход больше не читается с трёх локусов. 26 designed
и 26 failed — это результат 52 отдельных процессов без таймаута, каждый с
записанной строкой `s=`.

Что остаётся: локус 46. Пока он не завершён, 53-локусного сплита не
существует, и этот артефакт его не заявляет. Бюджет на локус — задача
`T-PANEL-PRIMERS-F2`.

## 6. Воспроизведение

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

OUT=/root/development/.tmp-panel53
# 52 среза уже лежат в $OUT (строки 1..53 без 46): 26 designed / 26 failed / 0 no_sequence
ls "$OUT"/locus-*.rds | wc -l    # 52
# недостающий срез повторяется по одному: Rscript dev/panel-primers-shard.R <i> <i> "$OUT/locus-<i>.rds"
Rscript dev/panel-primers-collect.R "$OUT" /tmp/panel-52.csv
Rscript dev/panel-primers-report.R /tmp/panel-52.rds
# единственный остаток, без таймаута:
Rscript dev/panel-primers-shard.R 46 46 /root/development/.tmp-panel53/locus-46.rds
```

Сборка стартует от существующих 52 срезов, а не от пустого каталога: заново
проектировать уже измеренные локусы не нужно. Имена срезов — индексы строк
`panel$candidates`; срез 46 отсутствует, пока не выполнена последняя команда.

Прогон 2026-12-10: старт 01:12:10, 52 среза готовы к 01:45, сборка и отчёт —
тем же вечером; процесс строки 46 на 02:05 шёл 53 минуты и не завершился.

## 7. Что этот замер не говорит

1. **Выход всей отгружаемой панели.** `n = 52`, 1 локус не измерен.
   Пропорция по 52 строкам — это не выход панели из 53 локусов, и в отчёте
   её нет; строку 46 надо мерить отдельно (команда в §3).
2. **Что 7 «бюджетных» локусов 2026-12-09 были отказами.** Здесь они
   разрешаются так: четыре проектируются за 245.3–318.6 s
   (`all:protein_pct:L03`, `shared:growing_period_days:L02`,
   `shared:plant_height_cm:L04`, `shared:protein_pct:L02`), один отказывает
   за 1778.0 s (`all:productivity_g_per_plant:L01`), один — за 1818.5 s
   (`shared:productivity_g_per_plant:L01`), седьмой — не измерен (локус 46).
   Шесть из семи уложились бы в 1800 s, но не в первые 420 s; драйвер
   2026-12-09 резал по бюджету, а не по вердикту.
3. **Что изменилась панель.** Множества совпадают: все 22 designed
   2026-12-09 спроектированы и сейчас, и ни один локус, спроектированный
   тогда, не отказал теперь. Вся разница 22 → 26 — это бюджетные строки.
4. **Что `reason` старой записи — вывод пакета.** 24 отказа, которые
   2026-12-09 записаны как `no primer set cleared the arms gates`, сейчас
   несут собственные сообщения `design_arms_marker()` (23 inner, 1 outer).
   Строка из старого файла — это fallback `R/panel_primers.R:127`, то есть
   сообщение потерялось у драйвера, а не у пакета.
5. **Что 23 реакции — предел.** `optimize_panel()` минимизирует реакции при
   фиксированном наборе ассеев; другой выбор ассея на локус даёт другой
   минимум. Здесь набор задан `panel_from_gwas()`, как и в 2026-12-09.
6. **Время как характеристика машины.** 33 минуты — это 8 процессов на
   32 ядрах с 29 GB RAM; сумма по локусам (5788.1 s) от параллельности не
   зависит. R детерминирован, LLM и внешних сервисов в замере нет.


