# Бюджет на локус: 384 экрана строки 46 сведены к 6, прогон 53 локусов — к 1654.5 s

Спринт 2026-12-10, задача `T-PANEL-PRIMERS-F2`, ветка
`t-panel-primers-f2-2026-12-10` от `main` (`f7f18e83`). Дефект измерен:
прогон 53 локусов стоит `18616.6 s`, из них строка 46
(`shared:plant_height_cm:L03`, хромосома 7, позиция 14431727, `A>G`) —
`12828.5 s`. Причина не в дизайне, а в цене повтора: сетка `6 внешних пар ×
8 fwd × 8 rev = 384` кандидата, и каждый кандидат заново сканирует геном своей
внешней пары, поэтому шесть экранов оплачены 64 раза
(`64 × 207.94 = 13308.3 s`, отношение 1.037 к записи).

Итог: экран внешней пары мемоизирован и отклоняется целой группой, поэтому
строка 46 делает **6** настоящих экранов вместо 384 и стоит 206.4 s.
Добавлен `max_seconds_per_locus` с номинальной моделью стоимости: бюджет
списывается по размеру сетки **до** оплаты, а не по часам после. Прогон 53
локусов с бюджетом по умолчанию даёт `26 designed / 27 failed / 0 timeout` и
1654.5 s против `18616.6 s` (в 11.25 раза быстрее). При бюджете
`4000 s` строка 46 закрывается статусом `timeout`, не `failed`.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
dplyr 1.2.1, cli 3.6.6, pkgload 1.5.3, testthat 3.3.2. Геном:
`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(RefSeq GCF_000004515.6, Wm82.a4.v1, 946 MB, `.fai` рядом). Модель не
используется, расчёт детерминированный.

## 1. Что было не так

`design_arms_marker()` строил сетку `384` кандидата и вызывал
`select_flanking_pair(confirm = pair_screen_ok)`. `confirm()` получал только
внешнюю пару, но вызывался на каждого кандидата: `8 × 8 = 64` кандидата
делят одну пару, и каждый платил полный геномный ПЦР. Запись прогона и
независимый замер (`docs/metrics/f-panel53-2-1-2026-12-10.md`) дают одно и то
же: `384` экрана, `12828.5 s`, терминальное сообщение
`No tetra-primer set cleared even the relaxed constraints.`

Плоский бюджет на локус эту цену не лечит. По решённой посылке
`F-F2-PREMISE-FALSE` (ROADMAP.md, раздел `F-F2-PREMISE-FALSE`) бюджет `1800 s`
срезал бы и `shared:productivity_g_per_plant:L01` (`1818.5 s`), и строку 46,
хотя оба локуса падают на собственных тетра-гейтах; он не срезал бы
`all:productivity_g_per_plant:L01` (`1778.0 s`) и ни один спроектированный
локус (самый медленный — `318.6 s`). Константа одновременно слишком мала
(строка 46 идёт семь раз сверх неё) и слишком груба: она переименовывает
вердикт, но не экономит работу.

## 2. Стандарт 2026: мемоизация, модель стоимости, отмена до оплаты

Для ограничения перебора внутри пакетного задания в 2026 стандартны три
механизма, и здесь взяты все три:

1. **Мемоизировать детерминированный оракул по ключу.** Nextflow кэширует
   задачу по хешу входов и переиспользует результат при `-resume`
   (<https://www.nextflow.io/docs/latest/cache-and-resume.html>); в Python
   тот же приём — `functools.lru_cache`
   (<https://docs.python.org/3/library/functools.html#functools.lru_cache>).
   Экран `pair_screen_ok(genome, fwd, rev)` — чистый детерминированный
   оракул, ключ — пара праймеров.
2. **Объявить модель стоимости и списывать её до работы.** Планировщики
   требуют заявленный лимит заранее: `time`/`errorStrategy` в Nextflow
   (<https://www.nextflow.io/docs/latest/reference/process.html>), `runtime`
   в Snakemake
   (<https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html#resources>),
   `--time` в Slurm (<https://slurm.schedmd.com/sbatch.html>),
   `timeoutStrategy` в Argo
   (<https://argo-workflows.readthedocs.io/en/latest/fields/>).
3. **Отменять по бюджету, а не измерять после.** `activeDeadlineSeconds`
   Kubernetes Job
   (<https://kubernetes.io/docs/concepts/workloads/controllers/job/>),
   `timeout` в Optuna
   (<https://optuna.readthedocs.io/en/stable/reference/generated/optuna.study.Study.optimize.html>),
   `max_t`/`time_budget_s` в Ray Tune
   (<https://docs.ray.io/en/latest/tune/api/doc/ray.tune.TuneConfig.html>); в R
   страховка — `setTimeLimit()` / `R.utils::withTimeout()`.

Отвергнуто:

- **Плоский `1800`/`2000 s` по часам.** Режет спроектированные и медленные
  локусы, вердикт меняет, работу не экономит; на машине на 10 % медленнее
  `1818.5 × 1.10 = 2000.4 s`, то есть порог сам нестабилен.
- **Проверка только по прошедшему времени.** Строка 46 всё равно оплачивает
  `12828 s` до первой проверки.
- **Немемоизированный обход.** Платит `64×` за один и тот же ответ.
- **Только директива планировщика (`time`, `--time`).** Переименовывает
  `failed` в `timeout`, не сокращая сетку.

## 3. Что изменено

**(a) Экран внешней пары переиспользуется, отклоняется вся группа.**
В `R/marker_arms.R` кандидаты получают ключ
`.screen_group = paste(outer_forward, outer_reverse, sep = "\r")`. `confirm()`
держит окружение `screens` и для повторного ключа возвращает сохранённый
`list(ok, seconds)`. При `FALSE` `select_flanking_pair(group =
".screen_group")` выбрасывает не одного кандидата, а все 64 с той же парой:
у строки 46 остаётся ровно 6 вызовов `pair_screen_ok()`, по одному на
внешнюю пару.

**(b) `max_seconds_per_locus` и номинальная модель стоимости.**
`panel_design_primers(max_seconds_per_locus = 21600)` передаёт
`max_seconds` в `design_arms_marker()`. При первом `FALSE` считается
`projected = nrow(cand) × ARMS_SCREEN_SECONDS`, где
`ARMS_SCREEN_SECONDS = 40` — худшее из шести измеренных значений
(`40.77/33.40/32.24/31.45/34.68/35.40 s`, среднее `34.66 s`). Если
`projected > max_seconds`, бросается условие класса `marker_locus_timeout`;
работа не оплачивается. `Inf` выключает бюджет. Порог по умолчанию `21600 s`
(6 ч) выбран так, чтобы номинальные `384 × 40 = 15360 s` проходили: иначе
строка 46 и спроектированный локус с одним `FALSE`-экраном получали бы
`timeout` по умолчанию. Бюджет ограничивает худший случай, а мемоизация
делает фактическую цену на порядок ниже.

**(c) Статус `timeout` считается и называется.**
`panel_design_primers()` ловит `marker_locus_timeout` до общего `error` и
пишет `status = "timeout"`, `reason = conditionMessage()`, фактический
`elapsed`. `counts` — `designed`, `failed`, `timeout`, `no_sequence`;
`print.marker_panel_assays()` печатает число таймаутов и перечисляет их
локусы. `dev/panel-primers-collect.R` собирает `timeout` в общий счёт.

## 4. Измерения до и после

Прогон после правки: `/root/development/.tmp-panel53-f2`, те же 53 среза,
`JOBS=8`, бюджет по умолчанию `21600 s`, один процесс на локус.

```text
до:    26 designed / 27 failed / 0 timeout   total 18616.6 s
после: 26 designed / 27 failed / 0 timeout   total 1654.5 s
```

Строка 46:

| | до | после |
|---|---|---|
| статус | `failed` | `failed` |
| экранов `pair_screen_ok()` | 384 | 6 |
| время локуса | 12828.5 s | 206.4 s |

`384` → `6` — это то же число, что требует приёмка: `6 внешних пар × 8 × 8`
кандидатов, но экран пары один. Остальные локусы ускоряются тем же приёмом
пропорционально числу кандидатов на пару; самый медленный спроектированный
локус в новом прогоне — 82.1 s (было `318.6 s`).

## 5. Приёмка

| № | Проверка | Команда / тест | Результат |
|---|---|---|---|
| 1 | targeted-тесты | `Rscript dev/test.R panel-primers` | `29 pass / 0 fail`, `exit 0` |
| 2 | 384 кандидата → 6 экранов | тест «a 384-candidate grid screens each outer pair once» | `nrow(grid) = 384`, `screens = 6` |
| 3 | вердикт 1818.5 s на уровне выбора | тест «the 1818.5 s locus fails on its own gates, not on a clock» | `select_flanking_pair()$best = NULL`, сообщение `No tetra-primer set cleared even the relaxed constraints.` |
| 4 | бюджет `4000 s` режет строку 46 | тест «a 4000 s budget cuts the all-failed row-46 grid as timeout» | `status = "timeout"`, `< 4002 s`; спроектированный локус при бюджете `1 s` остаётся `designed` |
| 5 | 53 локуса, бюджет по умолчанию | `dev/panel-primers-collect.R` | `26 / 27 / 0`, 1654.5 s ≤ `6000 s` |
| 6 | артефакт, индекс, NEWS, docs | `Rscript dev/check-docs.R` | `exit 0` |

Пункт 3 не зависит от часов: тест утверждает пустой `best` и штатное
сообщение, а не `elapsed`. Пункт 4 не зависит от скорости машины: при
`4000 s` номинальные `15360 s` строки 46 превышают бюджет в 3.8 раза, а
медленнейший не-46 локус (`1818.5 s`) — лишь `0.455` бюджета, запас 2.2×.
Запрещённое утверждение «при `2000 s` строка 46 — единственный таймаут» не
возвращено.

## 6. Воспроизведение

```sh
cd /root/development/tidymarkers
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

Rscript dev/test.R panel-primers
Rscript dev/panel-primers-collect.R \
  /root/development/.tmp-panel53-f2 /tmp/opencode/panel-53-f2.csv
Rscript dev/check-docs.R
```

Тесты на фикстурах идут ~18 s; полный прогон 53 локусов — 5 мин на
этой машине при `JOBS=8`.

## 7. Что этот замер не говорит

1. **Что `40 s` — цена скрина на любой машине.** Это верхняя граница шести
   измеренных значений здесь; модель намеренно консервативна.
2. **Что бюджет по умолчанию что-то режет.** Он не режет: `15360 < 21600`.
   Режет явный бюджет (проверено на `4000 s`), а экономию даёт мемоизация.
3. **Что `timeout` означает «кандидатов нет».** Это отдельный статус:
   работа не выполнена в бюджете, вердикт по гейтам не вынесен.
4. **Что сумма секунд — свойство панели.** Это 946 MB геном и `JOBS=8` на
   этой машине; число экранов и вердикты от загрузки не зависят.
