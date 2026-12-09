# Сверка панельного выхода: одно измеренное число вместо двух (2026-12-10)

Спринт 2026-12-10, задача `PANEL-53-CLAIM-RECONCILE`, ветка
`panel-53-claim-reconcile-2026-12-10` от `panel-53-yield-2026-12-10`
(`5f126077`). Задача: каждое опубликованное утверждение о выходе панели
должно совпадать с измеренным артефактом
[`panel-53-yield-unmeasured-2026-12-10.md`](panel-53-yield-unmeasured-2026-12-10.md).

Итог: в трёх местах старые 22/31/0 помечены `superseded` и назван измеренный
сплит; старые числа сохранены как историческая строка. Новых измерений эта
задача не делает — она сверяет опубликованное с уже измеренным.

## 1. Два числа

| Источник | Прогон | n | designed | failed | no_sequence | Чем получено |
|---|---|---|---|---|---|---|
| `T-PANEL-PRIMERS` (2026-12-09) | под бюджетом драйвера | 53 строки | 22 | 31 | 0 | `readRDS("/tmp/opencode/panel-primers-run.rds")$design$counts` |
| `PANEL-53-YIELD` (2026-12-10) | без таймаута, 1 локус = 1 процесс | 52 измерены, 1 нет | 26 | 26 | 0 | `dev/panel-primers-collect.R /root/development/.tmp-panel53` |

### Новое число (принято)

```text
designed   failed
      26       26
total locus seconds 5788.1
```

`n = 52` — 52 среза `locus-<n>.rds` в `/root/development/.tmp-panel53`
(`ls "$OUT"/locus-*.rds | wc -l` → `52`); строка 46
(`shared:plant_height_cm:L03`) не завершилась и в счётчики не входит.
Измеренный сплит — 26 designed / 26 failed / 0 no_sequence при `n = 52`.
Поэтому 53-локусного сплита не существует: сумма по панели — это
`26 + 26 + 0` на 52 строках плюс `1 locus unmeasured`, а не 53 строки.
Команда, которой получено число:

```sh
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 \
  /tmp/opencode/panel-52-recheck.csv
```

### Старое число (историческое)

```text
   designed      failed no_sequence
         22          31           0
```

В записанном прогоне 53 строки, но это прогон внешнего драйвера с бюджетом,
а не вердикт панели. Команда на рабочей машине:

```sh
Rscript -e 'x <- readRDS("/tmp/opencode/panel-primers-run.rds");
  print(x$design$counts);
  print(sort(table(x$design$design$reason, useNA = "ifany"), decreasing = TRUE))'
```

Печатает `22 31 0` и 24 `no primer set cleared the arms gates` / 22 `<NA>` /
7 `design exceeded budget (420 s first pass; 1800 s retry) or the worker crashed`.

## 2. Почему 22/31/0 — не измерение панельного выхода

1. **Файл прогона не в дереве.** `/tmp/opencode/panel-primers-run.rds` есть
   только на машине прогона (7181 байт, 2026-12-09 19:23) и не коммитится:
   `/tmp` локален. Свежий checkout не может открыть запись или пересчитать её
   счётчики.
2. **7 из 31 отказа — статус драйвера.** Строку про бюджет пишет `timeout`
   параллельного драйвера, а не пакет: `panel_design_primers()` ставит только
   `designed`, `failed`, `no_sequence` (`R/panel_primers.R:99-151`). Без
   таймаута эти семь локусов разрешаются как 4 designed, 2 failed, 1
   unmeasured (`panel-53-yield-unmeasured-2026-12-10.md` §7).
3. **Причина отказа потеряна драйвером.** 24 строки несут fallback
   `R/panel_primers.R:127`; замер 2026-12-10 даёт по тем же локалям
   собственные сообщения `design_arms_marker()` (23 inner, 1 outer).
4. **Пилот на трёх локусах панель не покрывает.** 2/1/0 на трёх локусах — не
   перенос на 53: три локуса не задевают ни гейты праймеров, ни медленный
   дизайн.

## 3. Что исправлено

| Место | Было | Стало |
|---|---|---|
| `ROADMAP.md` § `PANEL-53-YIELD` | «без бюджета»; сумма статусов названа без числа, в 53-локусной формулировке | сумма по измеренным 52 строкам `26 + 26 + 0`; бюджет — `T-PANEL-PRIMERS-F2`, таймаут в замере не ставится; 22/31/0 помечено `superseded` |
| `ROADMAP.md` строка итога `T-PANEL-PRIMERS` | «Полный прогон 53 локусов: 22 designed, 31 failed …» | историческая строка прогона под бюджетом драйвера, `superseded`; назван замер `n = 52` (26/26/0) и ссылка на этот артефакт |
| `docs/metrics/t-panel-primers-2026-12-09.md:13` и таблица §2 | тот же 53-локусный 22/31/0 как панельный результат | `superseded`, не измерение; названы `timeout` драйвера, `n = 52`, 26/26/0; таблица сохранена как историческая |

Раздел §3 того же отчёта (22 ассея, 19 реакций) оставлен как исторический
замер 2026-12-09 с одной строкой о том, что набор из 26 ассеев даёт 23
реакции при `cost = 104`.

На базовом коммите `5f126077` команда `grep -c 'равна 53' ROADMAP.md` уже
печатала `0`: строка про сумму была без числа. Бюджетная фраза «без бюджета»
в том разделе была, и она заменена ссылкой на `T-PANEL-PRIMERS-F2`; сумма
теперь названа числом по измеренным строкам.

## 4. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| `равна 53` нет | `grep -c 'равна 53' ROADMAP.md` | `0` |
| старое число не публикуется без пометки | `grep -n '22 designed, 31 failed' ROADMAP.md docs/metrics/t-panel-primers-2026-12-09.md \| grep -v 'superseded\|not a measurement\|panel-53-yield-unmeasured'` | пусто |
| §6 не перезапускает всё | `grep -c 'seq 1 53' docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` | `0` |
| остаток назван | `grep -c 'panel-primers-shard.R 46 46' docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` | `2` (§3 и §6) |
| ссылки в обоих разделах ROADMAP и в отчёте | `grep -c 'panel-53-yield-unmeasured-2026-12-10.md' ROADMAP.md docs/metrics/t-panel-primers-2026-12-09.md` | `2` и `3` |
| файл в индексе | `grep -c 'panel-53-yield-unmeasured-2026-12-10.md' docs/INDEX.md` | `1` |
| гейт | `Rscript dev/check.R --no-render` | exit 0 |

## 5. Что остаётся

- Строка 46 по-прежнему не измерена; её команда без таймаута —
  `Rscript dev/panel-primers-shard.R 46 46 /root/development/.tmp-panel53/locus-46.rds`.
  После появления `locus-46.rds` `dev/panel-primers-collect.R` даёт
  53-локусный сплит, и все три места обновляются одним числом.
- Бюджет на локус — `T-PANEL-PRIMERS-F2`; эта задача таймаут не добавляет и
  панель не меняет.
- Окружение сверки: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`,
  Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
  cli 3.6.6; новых пакетов задача не требует. Модель не используется:
  расчёт детерминированный, LLM и внешних сервисов нет.
