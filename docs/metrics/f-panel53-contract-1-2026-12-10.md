# У защиты панельного выхода есть владелец: 53 строки локусов или подписанный пилот

Спринт 2026-12-10, задача `F-PANEL53-CONTRACT-1`, ветка
`f-panel53-contract-1-2026-12-10` от `panel-53-yield-contract-2026-12-10`
(`9cb53cdd`) — защиты ещё нет в `main`, поэтому ветка продолжает ту, которая её
принесла; steward мержит обе. Находка оркестратора к
`PANEL-53-YIELD-CONTRACT`: `PANEL-53-YIELD-UNMEASURED` можно было закрыть
пилотом из 3 локусов (2 designed / 1 failed / 0 no_sequence), пока
`docs/metrics/t-panel-primers-2026-12-09.md` публиковал 53-локусное число.
Приёмка не назвала владельца защиты, и ни одна строка `ROADMAP` не обязывала
запускать сравнение панельного заявления с измеренным числом локусов.

Итог: владелец назван — строка `T-PANEL-PRIMERS` (её итог публикует
53-локусный выход) и шаг `2b3m. panel yield contract` в `dev/check.R`. На
дереве `dev/check-panel-yield.R` печатает
`ok   53 loci: designed=26 failed=27 no_sequence=0`, exit 0; удалённая строка
46 и 3 строки под заголовком `Full panel yield` дают exit 1; корректный пилот
(`n = 3` + команда на остаток) — `ok pilot n=3`, exit 0. Код не менялся.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`R_LIBS_SITE = /opt/R-4.6.1/lib/R/library`. Новых пакетов задача не ставит;
модель не используется, расчёт детерминированный.

## 1. Что именно не было закрыто

Гейт `dev/check-panel-yield.R` требует числовой статус
`designed` / `failed` / `no_sequence` в каждой строке лока, сумму счётчиков,
равную числу строк, и точный набор 53 локусов из
`tests/testthat/fixtures/gwas/g-kasp-export.tsv` при `n = 53`. Меньшая
таблица допустима только как пилот: она обязана назвать `n = <строк>` и
команду `dev/panel-primers-shard.R` / `dev/panel-primers-run.R`, а отчёт
панели — слово `pilot` и ту же команду. При 53 строках отчёт панели обязан
содержать измеренное `<designed> designed`.

Этого достаточно, чтобы сравнить панельное заявление с измеренным числом
локусов, но приёмка назвала только скрипт. Строка `ROADMAP`, которая держит
число, на гейт не ссылалась, поэтому защиту никто не был обязан поддерживать:
заявление и проверка могли разойтись молча.

## 2. Владелец защиты

- **Строка `T-PANEL-PRIMERS`** в `ROADMAP.md` — её итог публикует 53-локусный
  выход и теперь называет контракт, шаг гейта и `F-PANEL53-CONTRACT-1`.
- **Шаг `2b3m. panel yield contract`** в `dev/check.R` — единственное место,
  где гейт запускается; ненулевой статус останавливает `dev/check.R`.
- **`tests/testthat/test-panel-yield.R`** — три случая контракта, чтобы гейт
  не потерял поведение при правке скрипта.

## 3. Замер на дереве

```sh
Rscript dev/check-panel-yield.R
#   ok   53 loci: designed=26 failed=27 no_sequence=0
# EXIT=0
```

Строк 53, сумма `26 + 27 + 0 = 53`, набор локусов равен фикстуре. Это тот же
измеренный выход, что в `docs/metrics/panel-53-yield-unmeasured-2026-12-10.md`
(`n = 53`, 18616.6 с), и отчёт панели содержит `26 designed`.

### 3.1 Удалённая строка названа по имени

```sh
cp docs/metrics/panel-53-yield-unmeasured-2026-12-10.md /tmp/opencode/mut.md
grep -v 'shared:plant_height_cm:L03` | failed | 12828.5' /tmp/opencode/mut.md \
  > /tmp/opencode/mut2.md && mv /tmp/opencode/mut2.md /tmp/opencode/mut.md
Rscript dev/check-panel-yield.R /tmp/opencode/mut.md
#   fail missing locus shared:plant_height_cm:L03
#   fail pilot artifact must state `n = 52`
# fail: panel yield contract (52 locus row(s))
# EXIT=1
```

### 3.2 Пилот, подписанный как полная панель, отвергнут

```sh
printf '# Full panel yield\n\n| locus | status | seconds |\n|---|---|---|\n| L01 | designed | 46.4 |\n| L02 | failed | 1.1 |\n| L03 | designed | 36.7 |\n' > /tmp/opencode/pilot3.md
Rscript dev/check-panel-yield.R /tmp/opencode/pilot3.md
#   fail missing locus all:days_flowering_end_to_ripening_start:L01, ... (+50 more)
#   fail pilot artifact must state `n = 3`
#   fail pilot artifact must name the command that produces the remaining loci
# fail: panel yield contract (3 locus row(s))
# EXIT=1
```

### 3.3 Корректный пилот проходит

```sh
printf '# Pilot: panel yield scope\n\nn = 3\n\ncommand: `Rscript dev/panel-primers-shard.R`\n\n| locus | status | seconds |\n|---|---|---|\n| shared:plant_height_cm:L01 | designed | 46.4 |\n| shared:plant_height_cm:L02 | failed | 1.1 |\n| shared:plant_height_cm:L03 | failed | 12828.5 |\n' > /tmp/opencode/pilot-ok.md
Rscript dev/check-panel-yield.R /tmp/opencode/pilot-ok.md
#   ok   pilot n=3: designed=1 failed=2 no_sequence=0
# EXIT=0
```

Обе стороны области исполнимы: полная панель или пилот с `n` и командой.

## 4. Целевые тесты

```sh
Rscript dev/test.R panel-yield
# test-panel-yield.R | 7 | 0 | +279.1
# pass 7 / fail 0 / error 0 / warn 0 / skip 0
```

Три случая: 53-строчная таблица проходит и печатает `53 loci` и
`designed=26 failed=27 no_sequence=0`; удалённая строка 46 даёт exit 1 и
`missing locus shared:plant_height_cm:L03`; 3 строки под заголовком
`Full panel yield` дают exit 1.

`dev/check.R` (и `--full`) не запускался: полный гейт — не ход этой задачи.
Целевые проверки выше и `dev/check-docs.R` покрывают изменённые документы.

## 5. Что изменено

- `ROADMAP.md` — новая секция `F-PANEL53-CONTRACT-1` (владелец, замер,
  проверка) и одна фраза в итоге `T-PANEL-PRIMERS` со ссылкой на контракт.
- `docs/INDEX.md` — строка для этого артефакта.
- `docs/metrics/f-panel53-contract-1-2026-12-10.md` — этот файл.
- Код и тесты не менялись: гейт уже на дереве, задача делает его владельца
  явным и перемеряет поведение.

## 6. Источники

- `dev/check-panel-yield.R` — исполняемый контракт (53 строки или пилот);
- `dev/check.R:441-449` — шаг `2b3m. panel yield contract`;
- `tests/testthat/test-panel-yield.R` — три случая, 7 утверждений;
- `docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` — 53 строки
  `| локус | статус | секунды |`, 26/27/0, 18616.6 с;
- `docs/metrics/panel-53-yield-contract-2026-12-10.md` — предыдущий артефакт
  контракта;
- `tests/testthat/fixtures/gwas/g-kasp-export.tsv` — эталон набора 53 локусов.
