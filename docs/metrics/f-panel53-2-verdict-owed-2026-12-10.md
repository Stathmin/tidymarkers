# Строка 46 получила вердикт: `failed` за 12828.5 s, панель на n = 53 — 26/27/0

Спринт 2026-12-10, задача `F-PANEL53-2-VERDICT-OWED`, ветка
`f-panel53-2-verdict-2026-12-10` от `main`. Вопрос задачи: у строки 46
(`shared:plant_height_cm:L03`, хромосома 7, позиция 14431727) нет статуса
`designed` / `failed` / `no_sequence`, потому что статус существует только
после возврата `design_arms_marker()`. `F-PANEL53-2` измерил цену прогона
(384 геномных скрина по ~37.5 s ≈ 4.0 h) и назвал блокером PID 727160, но
сам вердикт оставил follow-up.

**Итог:** процесс закрылся сам в `04:48:35.187` MSK 2026-12-10, когда
`locus-46.log` и `locus-46.rds` легли на диск; `04:48:39` — первый `ps`, уже
не показавший PID. Вернул
`status=failed` с причиной `No tetra-primer set cleared even the relaxed
constraints.` за `12828.5 s`. Панель на `n = 53` — `designed 26 / failed 27 /
no_sequence 0`, суммарно `18616.6 s`. Строка 46 больше не `unmeasured`: у неё
измеренный отказ, в семь раз дороже бюджета 1800 s и в семь раз дороже
следующего по цене локуса.

Окружение: `R 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; пакеты `Biostrings 2.80.2`,
`Rsamtools 2.28.0`, `TmCalculator 1.1.3`, `tibble 3.3.1`, `cli 3.6.6`; геном
`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`
(RefSeq GCF_000004515.6, Wm82.a4.v1, 946 MB, `.fai` рядом). Модель не
используется, расчёт детерминированный.

## 1. Что было должно

`F-PANEL53-2` записал состояние на 04:04 MSK: `ps -o etime,pcpu,rss -p 727160`
= `02:49:55`, `99.6 %`, `1569960 KB`; `locus-46.log` — 0 байт с меткой
01:14:42; `locus-46.rds` отсутствует; ожидаемое завершение ~05:14 MSK.
Следствие для записи: пока follow-up не выполнен,
[`panel-53-yield-unmeasured-2026-12-10.md`](panel-53-yield-unmeasured-2026-12-10.md)
§3 стоит на `n = 52`, а строка 46 снова читается как `unmeasured`.

## 2. Чем закрылся процесс

Файлы `locus-46.log` и `locus-46.rds` записаны в `04:48:35.187` MSK, когда
процесс ещё писал; `ps -p 727160` перестал показывать PID к 04:48:39 MSK —
на 26 минут раньше оценки и без внешнего таймаута. Старт 01:14:42, значит
настенное время до исчезновения PID — 3 h 33 m 57 s. Таймер дизайна локуса
(`t0` в `panel_design_primers()`) дал `12828.5 s` = 3 h 33 m 48.5 s от
01:14:46.687, то есть разница
8.5 s — это 4.7 s запуска R после метки 01:14:42 плюс 3.8 s до опроса `ps`.
Оба выхода появились в 04:48: `locus-46.log` — 230 байт, `locus-46.rds` —
538 байт. Лог целиком:

```
locus 1/1 shared:plant_height_cm:L03 status=failed reason=No tetra-primer set cleared even the relaxed constraints. s=12828.5
shard 46 46 elapsed 12828.7 s
   designed      failed no_sequence 
          0           1           0 
```

Пустой лог до 04:48 не был зависанием: `panel_design_primers()` печатает
строку `s=` только после возврата `design_arms_marker()`
(`R/panel_primers.R:99-151`), а циклы в `R/marker_arms.R`,
`R/marker_primers.R`, `R/marker_sanger.R`, `R/marker_specificity_pcr.R`,
`R/marker_plan.R`, `R/panel_primers.R` отсутствуют.

## 3. Счётчики на n = 53

```
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/opencode/panel-53.csv
```

```
designed   failed 
      26       27 
total locus seconds 18616.6 
```

Арифметика сходится с опубликованным 52-локусным замером: `5788.1 s` (52
локуса) + `12828.5 s` (строка 46) = `18616.6 s`. Прогон collect на одних
завершённых 52 шардах до появления строки 46 воспроизвёл прежние числа
(`designed 26 / failed 26 / no_sequence 0`, `5788.1 s`), то есть инструмент
не изменился — изменился только добавленный локус.

Самые дорогие локусы:

| локус | статус | секунды |
|---|---|---|
| `shared:plant_height_cm:L03` | failed | 12828.5 |
| `shared:productivity_g_per_plant:L01` | failed | 1818.5 |
| `all:productivity_g_per_plant:L01` | failed | 1778.0 |
| `shared:protein_pct:L02` | designed | 318.6 |
| `all:protein_pct:L03` | designed | 318.0 |

`failed` не добавляет ассей, поэтому набор из 26 пар и его раскладка
`structural` / `cross_dimer` на `n = 53` те же, что на `n = 52`: вердикт
строки 46 меняет счётчик неудач, а не состав панели.

## 4. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| процесс завершился сам, без внешнего таймаута | `ps -p 727160` в 04:49 MSK; `stat` файлов | пусто; файлы `04:48:35.187`, PID исчез к 04:48:39 |
| статус строки 46 записан | `cat locus-46.log` | `status=failed reason=No tetra-primer set cleared even the relaxed constraints. s=12828.5` |
| шард собран | `ls -la locus-46.rds` | 538 байт, 04:48 |
| счётчики на `n = 53` | `dev/panel-primers-collect.R` | `designed 26 / failed 27 / no_sequence 0` |
| сумма секунд = 5788.1 + 12828.5 | collect | `18616.6` |
| строка 46 не `unmeasured` | эта страница + секция `F-PANEL53-2-VERDICT-OWED` в `ROADMAP.md` | закрытая запись |

## 5. Воспроизведение

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library

Rscript dev/panel-primers-shard.R 46 46 /root/development/.tmp-panel53/locus-46.rds
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/panel-53.csv
Rscript dev/panel-primers-report.R /tmp/panel-53.rds
```

Первый прогон шарда стоит ~3.6 h на этом железе; collect и report — секунды.

## 6. Что этот замер не говорит

- Числа относятся к этому железу и этому геному (Wm82.a4.v1, 946 MB).
  Переносить `12828.5 s` на другую машину нельзя.
- Причина отказа — строка из `design_arms_marker()`: набор тетрапраймеров не
  прошёл даже ослабленные ограничения. Почему именно — этот замер не
  разбирает; он фиксирует вердикт, а не диагноз.
- Бюджет не меняется: вход на локус остаётся `T-PANEL-PRIMERS-F2`, здесь он
  не пересматривается.
- Замер один, записей две. Тот же прогон `727160` вписан в секцию
  `F-PANEL53-2` и в `docs/metrics/f-panel53-2-2026-12-10.md` вторым
  писателем (коммиты `235143bc`, `bb21c4e1`, ветка
  `origin/f-panel53-2-2026-12-10`). Эта страница — запись задачи, счётчики
  пересчитаны независимо и совпали, так что это не два прогона. Метка
  закрытия у обеих записей одна — `04:48:35.187`, mtime обоих файлов
  (`F-PANEL53-2-VERDICT-OWED-1-2`).
