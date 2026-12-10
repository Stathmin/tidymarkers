# У гейта панельного выхода есть названный владелец, и контракт перемерен на слитом дереве

Спринт 2026-12-10, задача `F-PANEL53-OWNER-CLOSED`, ветка
`f-panel53-owner-closed-2026-12-10` от `origin/main` (`e1a17490`).
Продолжение `F-PANEL53-CONTRACT-1-OWNER`: та задача назвала владельца
защиты на ветке `f-panel53-contract-1-2026-12-10` (коммит `0de8f2d5`), а
steward влил её в `main` merge-коммитом `e1a17490`. После мержа контракт
никто не перемерил, поэтому утверждение «у гейта есть владелец» опиралось
на ветку, а не на то дерево, из которого читают. Эта задача перемеряет
контракт на `main` и проверяет, что обе ссылки владельца пережили мерж.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`; `renv.lock` пинит R 4.6.1 /
Bioconductor 3.23. Новых пакетов не ставилось, версии зависимостей не
менялись. Модель/LLM и LAYA не используются: расчёт детерминированный,
целиком R.

## 1. Что проверялось

Оркестраторская находка к `PANEL-53-YIELD-CONTRACT`: гейт
`dev/check-panel-yield.R` сравнивает панельное заявление с измеренной
таблицей на 53 локуса, но если у проверки нет владельца и ни одна строка
`ROADMAP` не обязана её запускать, `PANEL-53-YIELD-UNMEASURED` снова можно
закрыть пилотом из 3 локусов (2 designed / 1 failed / 0 no_sequence), пока
`docs/metrics/t-panel-primers-2026-12-09.md` публикует 53-локусное число
(`26 designed`, строка 12).

Проверялись две вещи на слитом дереве:

1. ссылки владельца существуют и указывают на исполняемый шаг гейта;
2. контракт ведёт себя так же, как до мержа: полная панель проходит,
   удалённый локус и подписанный пилот падают, корректный `n = 3` пилот
   проходит.

## 2. Владелец на дереве `e1a17490`

| Что | Где | Что делает |
|---|---|---|
| Итог `T-PANEL-PRIMERS` | `ROADMAP.md:931-975` | публикует 53-локусный выход; указатель на контракт и владельца — `ROADMAP.md:971` |
| Секция `F-PANEL53-CONTRACT-1` | `ROADMAP.md:6003-6045` | долг, замер, правка, проверка, блокера нет |
| Шаг `2b3m. panel yield contract` | `dev/check.R:441-450` | единственное место запуска гейта; ненулевой статус останавливает `dev/check.R` |
| `tests/testthat/test-panel-yield.R` | — | три случая контракта, 7 утверждений |
| Гейт | `dev/check-panel-yield.R` | 53 строки или подписанный пилот |

Указатель `ROADMAP.md:971` читается как «Панельный выход защищён
исполняемым контрактом `dev/check-panel-yield.R` (шаг `2b3m` в
`dev/check.R`); владелец — эта строка и `F-PANEL53-CONTRACT-1`». Шаг
`2b3m` после мержа остаётся на `dev/check.R:441-450` (текст шага при мерже
не менялся).

## 3. Перемер контракта

Исходное состояние: `git rev-parse --short HEAD` → `e1a17490`, дерево
чистое.

### 3.1 Полная панель проходит

```sh
Rscript dev/check-panel-yield.R
#   ok   53 loci: designed=26 failed=27 no_sequence=0
# EXIT=0
```

53 строки, `26 + 27 + 0 = 53`, набор равен фикстуре
`tests/testthat/fixtures/gwas/g-kasp-export.tsv` (53 строки, 53 уникальных
локуса); отчёт панели несёт `26 designed`
(`docs/metrics/t-panel-primers-2026-12-09.md:12`), поэтому измеренное число
не может стоять в одиночку.

### 3.2 Удалённый локус назван по имени

```sh
grep -v '`shared:plant_height_cm:L03`' \
  docs/metrics/panel-53-yield-unmeasured-2026-12-10.md > /tmp/opencode/f53/no-row.md
Rscript dev/check-panel-yield.R /tmp/opencode/f53/no-row.md
#   fail missing locus shared:plant_height_cm:L03
#   fail pilot artifact must state `n = 52`
# fail: panel yield contract (52 locus row(s))
# EXIT=1
```

### 3.3 Три строки под заголовком `Full panel yield` отвергнуты

```sh
printf '%s\n' '### Full panel yield' '' '| locus | status | seconds |' '|---|---|---|' \
  '| `L01` | designed | 1.0 |' '| `L02` | failed | 1.0 |' '| `L03` | designed | 1.0 |' \
  '' 'n = 53' > /tmp/opencode/f53/full-claim.md
Rscript dev/check-panel-yield.R /tmp/opencode/f53/full-claim.md
#   fail missing locus all:days_flowering_end_to_ripening_start:L01, ... (+50 more)
#   fail pilot artifact must state `n = 3`
#   fail pilot artifact must name the command that produces the remaining loci
# fail: panel yield contract (3 locus row(s))
# EXIT=1
```

Это ровно сценарий находки: заявление о полной панели рядом с тремя
локусами не проходит.

### 3.4 Корректный пилот `n = 3` проходит

```sh
{ printf '%s\n\n' '### Scoped pilot, n = 3';
  printf '%s\n\n' 'Полная панель производится командой `Rscript dev/panel-primers-run.R`; это scoped pilot.';
  sed -n '144,148p' docs/metrics/t-panel-primers-2026-12-09.md; } > /tmp/opencode/f53/pilot.md
Rscript dev/check-panel-yield.R /tmp/opencode/f53/pilot.md \
  docs/metrics/t-panel-primers-2026-12-09.md
#   ok   pilot n=3: designed=2 failed=1 no_sequence=0
# EXIT=0
```

Взята настоящая пилотная таблица отчёта панели (§«Пилот на 3 локусах»,
`L01/L02/L03`, 46.4 / 1.1 / 36.7 с), а не синтетика: гейт не запрещает
исследовательский пилот, он запрещает выдавать его за панель.

## 4. Целевые проверки

```sh
Rscript dev/test.R panel-yield
# test-panel-yield.R 0.8s | pass 7 / fail 0 / error 0 / warn 0 / skip 0
Rscript dev/check-docs.R
# ok: docs graph is consistent
Rscript dev/check-criteria.R
# criterion fixtures (ZW1): 141 registered ... every citation resolves to a real test
Rscript dev/check-artifacts.R
# ok: artifacts graph is fresh
Rscript dev/check-repair-row.R
# ok   newest shift d328a038 (2026-12-10) has a log row; self-test passed
# EXIT=0 у каждой команды
```

Полный `dev/check.R`, `--full` и `R CMD check` не запускались: это не ход
задачи. Шаг `2b3m` читается как код (`dev/check.R:441-450`), а его
содержимое — гейт и его четыре случая — запущено напрямую выше.

## 5. Предел защиты (честно)

Шаг `2b3m` вызывает гейт без аргументов, значит проверяется ровно пара
`docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` +
`docs/metrics/t-panel-primers-2026-12-09.md`. Новый документ, публикующий
панельное число, гейт сам не найдёт: его нужно передать аргументом или
добавить в вызов шага. Это не блокер принятия (владелец назван, защита
исполнима на текущих публикующих документах), но это следующий долг, если
панельное число появится в третьем месте. Здесь он только назван, чтобы не
выглядеть закрытым.

## 6. Что изменено этим коммитом

- `docs/metrics/f-panel53-owner-closed-2026-12-10.md` — этот артефакт.
- `docs/INDEX.md` — строка на артефакт.
- `ROADMAP.md` — секция `F-PANEL53-OWNER-CLOSED` с долгом, перемером,
  правкой, проверкой и блокером.
- Код, тесты, зависимости не меняются.

## 7. Источники

- `dev/check-panel-yield.R` — исполняемый контракт (53 строки или пилот);
- `dev/check.R:441-450` — шаг `2b3m. panel yield contract`;
- `tests/testthat/test-panel-yield.R` — три случая, 7 утверждений;
- `tests/testthat/fixtures/gwas/g-kasp-export.tsv` — эталон, 53 уникальных
  локуса;
- `docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` — 53 строки, 26/27/0;
- `docs/metrics/t-panel-primers-2026-12-09.md` — публикует `26 designed`,
  §«Пилот на 3 локусах»;
- `docs/metrics/f-panel53-contract-1-owner-2026-12-10.md` — закрытие
  владельца до мержа;
- `docs/metrics/f-panel53-contract-1-2026-12-10.md` — первый артефакт задачи;
- `docs/metrics/panel-53-yield-contract-2026-12-10.md` — артефакт контракта.
