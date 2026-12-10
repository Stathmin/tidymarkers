# Все три публикации выхода панели называют замер n = 52

Спринт 2026-12-10, задача `F-PANEL53-RECONCILE-1`, ветка
`f-panel53-reconcile-1-2026-12-10` от `origin/main`. Вопрос: три места
пакета публиковали старый 22/31/0 (или 53-локусную сумму) как выход панели,
а измеренный выход — 26/26/0 на `n = 52`. Нужно проверить, что каждая из
трёх публикаций называет оба числа и помечает старое `superseded`, и
записать это свежим замером, а не утверждением.

Итог: все три публикации сверены — `ROADMAP.md` § `PANEL-53-YIELD`,
историческая строка `[x] T-PANEL-PRIMERS` и
`docs/metrics/t-panel-primers-2026-12-09.md:13`. Каждая называет
измеренный сплит `n = 52` (26 designed / 26 failed / 0 no_sequence) и
помечает 22/31/0 `superseded`. Оба числа пересчитаны из записей этой
машины.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`,
`R_LIBS_SITE = /opt/R-4.6.1/lib/R/library`. Пакеты замера: pkgload 1.5.3,
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
cli 3.6.6. Новых пакетов задача не ставит; модель не используется, расчёт
детерминированный.

## 1. Что измерено

Старая запись — `/tmp/opencode/panel-primers-run.rds` (машина прогона
2026-12-09, 7181 байт, sha256
`5527bd58f50092f068f45896853191f95dcbc49fd6800f81b0fa2c10b01c9b2a`):

```sh
Rscript -e 'd <- readRDS("/tmp/opencode/panel-primers-run.rds")$design$design;
  print(table(d$status));
  cat("budget rows", sum(grepl("exceeded budget", d$reason, fixed = TRUE)), "\n")'
# designed   failed
#       22       31
# budget rows 7
```

Новый замер — 52 среза в `/root/development/.tmp-panel53` (`locus-1..53`
без 46), пересобраны заново:

```sh
Rscript dev/panel-primers-collect.R /root/development/.tmp-panel53 /tmp/opencode/panel-52-recheck.csv
# designed   failed
#       26       26
# total locus seconds 5788.1
```

Обе записи машино-локальные, как и у замера: свежий checkout не может
открыть ни RDS 2026-12-09, ни 52 среза. В дереве — счётчики, sha256 старой
записи и команды, которые их воспроизводят.

## 2. Три публикации

| # | Место | Что сказано | Проверка |
|---|---|---|---|
| 1 | `ROADMAP.md:5395` § `PANEL-53-YIELD` | таблица 22/31/0 помечена `superseded`; сумма по измеренным 52 строкам названа `26 + 26 + 0`; следствие — `26 designed / 26 failed / 0 no_sequence на n = 52` | обе стороны названы, старое помечено |
| 2 | `ROADMAP.md:964`, итог строки `[x] T-PANEL-PRIMERS` | `22 designed, 31 failed (superseded)` — история бюджета драйвера; рядом `Замер без таймаута … (n = 52: 26 designed, 26 failed, 0 no_sequence)` | обе стороны названы, старое помечено |
| 3 | `docs/metrics/t-panel-primers-2026-12-09.md:13` | `22 designed, 31 failed, 0 no_sequence — superseded`; `Измеренный выход без таймаута — n = 52: 26 designed / 26 failed / 0 no_sequence` | обе стороны названы, старое помечено |

Сверка по смыслу: 22 designed старой записи — подмножество 26 designed
новой; ни один тогда спроектированный локус не отказал теперь; разница
22 → 26 — ровно четыре бюджетные строки, которые замер без таймаута
проектирует. Построчно это уже зафиксировано в
[`f-panel53-1-2026-12-10.md`](f-panel53-1-2026-12-10.md), здесь
переиспользуется, а не пересчитывается.

## 3. Приёмка

| Проверка | Команда | Результат |
|---|---|---|
| старой формулировки о сумме 53 строк нет | `grep -cE 'равна[[:space:]]+53' ROADMAP.md` | `0` |
| старое число не публикуется без пометки | `grep -nE '22 designed, 31 faile[dl]' ROADMAP.md docs/metrics/t-panel-primers-2026-12-09.md \| grep -v 'superseded\|not a measurement\|panel-53-yield-unmeasured'` | пусто, `0` строк |
| перезапуска всех 53 локусов нет | `grep -cE 'seq 1 5[3]' docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` | `0` |
| остаток назван | `grep -cE 'panel-primers-shard\.R 46 4[6]' docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` | `3` |
| ссылка на сверку одна | `grep -c 'panel-53-claim-reconcile-2026-12-10.md' docs/INDEX.md` | `1` |
| старый счётчик | §1, команда 1 | `22 / 31 / 0`, 7 бюджетных строк |
| новый счётчик | §1, команда 2 | `26 / 26 / 0`, 5788.1 s |
| гейт | `Rscript dev/check.R --no-render` | exit 0 |

## 4. Что этот артефакт не говорит

1. **Что 53-локусный сплит измерен.** Строка 46
   (`shared:plant_height_cm:L03`) не измерена; 26/26/0 — это 52 локуса.
   Бюджет на локус — `T-PANEL-PRIMERS-F2`.
2. **Что 22/31/0 можно починить пересчётом.** Число остаётся историческим
   счётчиком драйвера 2026-12-09; правильная запись — `superseded` плюс
   замер `n = 52`.
3. **Что старый файл прогона теперь в дереве.** Он по-прежнему лежит в
   `/tmp`; в дереве только его sha256, чтобы проверка была возможна на
   машине прогона.
