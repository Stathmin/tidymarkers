# Панельный выход — это 53 локуса: `dev/check-panel-yield.R` не даёт опубликовать пилот как панель

Спринт 2026-12-10, задача `PANEL-53-YIELD-CONTRACT`, ветка
`panel-53-yield-contract-2026-12-10` от `main`. Находка: приёмка
`PANEL-53-YIELD-UNMEASURED` («измеренный артефакт или названный блокер»)
позволяла закрыть задачу на пилоте из 3 локусов (2 designed / 1 failed /
0 no_sequence), пока `docs/metrics/t-panel-primers-2026-12-09.md` публиковал
53-локусную таблицу 22/31/0. Отчёт архитектора от 2026-12-10 называет риск, но
ни одна задача не владела защитой.

Итог: `dev/check-panel-yield.R` — исполняемый контракт. Полный выход
`26 designed / 27 failed / 0 no_sequence`, сумма 53; пилот допустим только с
`n = <n>` и командой на остаток. Скрипт подключён к `dev/check.R` шагом
`2b3m. panel yield contract`.

## 1. Полный выход: 53 локуса, сумма 53

Источник — `docs/metrics/panel-53-yield-unmeasured-2026-12-10.md`, таблица §3
(53 строки `| локус | статус | секунды |`), сверенная с
`tests/testthat/fixtures/gwas/g-kasp-export.tsv` (канонический список 53
локусов).

```text
designed     26
failed       27
no_sequence   0
------------- --
sum          53
```

Суммарное машинное время 18616.6 с; из них designed 2150.8 с (медиана 47.25 с),
failed 16465.8 с, включая 12828.5 с последней строки 46
`shared:plant_height_cm:L03` (`status=failed`, вердикт `F-PANEL53-2`). Строк
`no_sequence` в таблице нет; счётчик печатается нулём.

Проверка на текущем дереве:

```sh
Rscript dev/check-panel-yield.R
#   ok   53 loci: designed=26 failed=27 no_sequence=0
```

`Rscript (R) version 4.6.1 (2026-06-24)`; новых пакетов не ставилось.

## 2. Что именно запрещено

Скрипт читает артефакт `panel-53-yield-unmeasured-2026-12-10.md` и таблицу
панели в `t-panel-primers-2026-12-09.md`, извлекает каждую строку
`locus | status | seconds` (и строки прогона
`locus i/n <locus> status=<...> reason=<...> s=<...>`), и падает, если:

- статус вне `designed` / `failed` / `no_sequence`, или секунды не число;
- счётчики не складываются в число строк;
- при 53 строках набор локусов не равен фикстуре (лишний или пропавший локус);
- при 53 строках опубликованный отчёт панели не содержит измеренное
  `<designed> designed`;
- при меньшем числе строк артефакт не называет `n = <n>` и команду
  `dev/panel-primers-shard.R` / `dev/panel-primers-run.R`, либо отчёт панели не
  говорит `pilot` и не называет ту же команду;
- артефакт заявляет панельный выход (`53 loci`, `full panel`, `n = 53`) при
  неполном наборе локусов, без пометки `pilot` и списка локусов.

Пилот из 3 строк, подписанный как полная панель, падает с
`missing locus ... (+50 more)`; корректный пилот печатает
`ok pilot n=3: designed=2 failed=1 no_sequence=0` и требует команду на
остальные 50 локусов.

## 3. Мутация: удалённая строка названа по имени

Копия артефакта без строки 46:

```sh
cp docs/metrics/panel-53-yield-unmeasured-2026-12-10.md /tmp/opencode/mut.md
grep -v 'shared:plant_height_cm:L03` | failed | 12828.5' /tmp/opencode/mut.md > /tmp/opencode/mut2.md
mv /tmp/opencode/mut2.md /tmp/opencode/mut.md
Rscript dev/check-panel-yield.R /tmp/opencode/mut.md
#   fail missing locus shared:plant_height_cm:L03
#   fail pilot artifact must state `n = 52`
# fail: panel yield contract (52 locus row(s))
# EXIT=1
```

Одна удалённая строка не проходит молча: имя лока взято из фикстуры, а не из
самого документа.

## 4. Подключение к воротам и тесты

`dev/check.R`: заголовок шага
`#   2b3m. a panel-level yield is 53 loci or a scoped pilot (dev/check-panel-yield.R)`
и блок `step("panel yield contract", ...)` перед `2b4. run metrics`. Шаг зовёт
скрипт через `system2(file.path(R.home("bin"), "Rscript"), "dev/check-panel-yield.R")`
и падает на ненулевом статусе; успех печатает
`panel yield claims are 53 loci or a scoped pilot`.

`tests/testthat/test-panel-yield.R` — три случая, 7 утверждений:

1. реальная 53-строчная таблица проходит и печатает `53 loci` и
   `designed=26 failed=27 no_sequence=0`;
2. удалённая строка 46 даёт ненулевой статус и
   `missing locus shared:plant_height_cm:L03`;
3. 3 строки под заголовком `Full panel yield` дают ненулевой статус.

```sh
Rscript dev/test.R panel-yield
# pass 7 / fail 0 / error 0 / warn 0 / skip 0
```

## 5. Источники

- `docs/metrics/t-panel-primers-2026-12-09.md` — измеренный выход 26/27/0 на
  `n = 53` (`:12-16`), историческая таблица 22/31/0 помечена `superseded`,
  пилот на 3 локусах — `§2`;
- `docs/metrics/f-panel53-2-2026-12-10.md` — вердикт строки 46
  `failed`, 12828.5 с;
- `docs/metrics/f-panel53-5-2026-12-10.md` — сборка 53 срезов, 26/27/0,
  18616.6 с;
- `tests/testthat/fixtures/gwas/g-kasp-export.tsv` — 53 лока, эталон набора.
