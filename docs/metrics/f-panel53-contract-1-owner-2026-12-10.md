# У гейта панельного выхода есть названный владелец: шаг `2b3m` и строка `T-PANEL-PRIMERS`

Спринт 2026-12-10, задача `F-PANEL53-CONTRACT-1-OWNER`, ветка
`f-panel53-contract-1-2026-12-10` (продолжение `panel-53-yield-contract-2026-12-10`).
Оркестраторская находка к `F-PANEL53-CONTRACT-1`: скрипт
`dev/check-panel-yield.R` сравнивал панельное заявление с измеренной таблицей на
53 локуса, но приёмка не назвала владельца, и ни одна строка `ROADMAP` не
ссылалась на гейт. Поэтому `PANEL-53-YIELD-UNMEASURED` снова можно было закрыть
пилотом из 3 локусов (2 designed / 1 failed / 0 no_sequence), пока
`docs/metrics/t-panel-primers-2026-12-09.md` публиковал 53-локусное число
(`26 designed`).

Итог: владелец назван — секция `F-PANEL53-CONTRACT-1` и итог строки
`T-PANEL-PRIMERS` в `ROADMAP.md` (коммит `6f13a6b5`), обе ссылаются на шаг
`2b3m. panel yield contract` в `dev/check.R` (`dev/check.R:441-449`). Контракт
перемерен на этом дереве: полная панель проходит, удалённый локус и подписанный
пилот падают, корректный `n = 3` пилот проходит. Код не менялся; эта задача
добавляет артефакт закрытия и перемер.

Окружение: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
`PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH`,
`R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`. Новых пакетов не ставилось, версии
зависимостей не менялись. Модель/LLM и LAYA не используются: расчёт
детерминированный, целиком R.

## 1. Что не было закрыто

`dev/check-panel-yield.R` требует в каждой строке лока числовой статус
`designed` / `failed` / `no_sequence`, сумму счётчиков, равную числу строк, и
точный набор 53 локусов из `tests/testthat/fixtures/gwas/g-kasp-export.tsv`
(проверено: 53 уникальных локуса). Меньшая таблица допустима только как пилот:
она обязана назвать `n = <строк>` и команду `dev/panel-primers-shard.R` /
`dev/panel-primers-run.R`; отчёт панели обязан содержать слово `pilot` и ту же
команду. При 53 строках отчёт панели обязан нести измеренное
`<designed> designed`.

Проверка существовала, но не была ничьей обязанностью: приёмка называла только
скрипт, строка `ROADMAP`, которая держит число, на гейт не ссылалась. Владелец
без строки в очереди — это защита, которую можно потерять при следующей правке
документа; с строкой `T-PANEL-PRIMERS` потеря видна сразу.

## 2. Владелец и где он теперь записан

| Что | Где | Что делает |
|---|---|---|
| Итог `T-PANEL-PRIMERS` | `ROADMAP.md:931-975` | публикует 53-локусный выход; называет контракт, шаг гейта и `F-PANEL53-CONTRACT-1` |
| Секция `F-PANEL53-CONTRACT-1` | `ROADMAP.md:6003-6045` | долг, замер, правка, проверка, блокера нет |
| Шаг `2b3m. panel yield contract` | `dev/check.R:441-449` | единственное место запуска гейта; ненулевой статус останавливает `dev/check.R` |
| `tests/testthat/test-panel-yield.R` | — | три случая контракта, 7 утверждений |
| Этот артефакт | `docs/metrics/f-panel53-contract-1-owner-2026-12-10.md` | закрытие задачи владельца: перемер, предел защиты |

Артефакт `F-PANEL53-CONTRACT-1` (`docs/metrics/f-panel53-contract-1-2026-12-10.md`)
описывает правку и первый замер; этот файл — отдельное закрытие задачи
владельца, чтобы у неё был свой путь сдачи.

## 3. Перемер на дереве

Исходное состояние: `git rev-parse --short HEAD` → `6f13a6b5`, дерево чистое.

### 3.1 Полная панель проходит

```sh
Rscript dev/check-panel-yield.R
#   ok   53 loci: designed=26 failed=27 no_sequence=0
# EXIT=0
```

53 строки, `26 + 27 + 0 = 53`, набор равен фикстуре; отчёт панели содержит
`26 designed` (`docs/metrics/t-panel-primers-2026-12-09.md:12`), поэтому
измеренное число не может стоять в одиночку.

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

Это ровно сценарий находки: заявление о полной панели рядом с тремя локусами
больше не проходит.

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

Взята настоящая пилотная таблица отчёта панели (`L01/L02/L03`,
46.4 / 1.1 / 36.7 с), а не синтетика: пилот остаётся законным путём, если он
подписан как пилот и называет команду на остаток. Гейт не запрещает
исследовательский пилот, он запрещает выдавать его за панель.

## 4. Целевые проверки

```sh
Rscript dev/test.R panel-yield
# test-panel-yield.R 0.8s | pass 7 / fail 0 / error 0 / warn 0 / skip 0
Rscript dev/check-docs.R
# ok: docs graph is consistent
# EXIT=0
```

Три случая теста: 53-строчная таблица проходит и печатает сплит; удалённая
строка 46 даёт exit 1 и `missing locus shared:plant_height_cm:L03`; 3 строки под
заголовком `Full panel yield` дают exit 1.

`dev/check.R`, `--full` и `R CMD check` не запускались: полный гейт — не ход
задачи. Шаг `2b3m` читается как код (`dev/check.R:441-449`), а его содержимое
запущено напрямую выше.

## 5. Предел защиты (честно)

Шаг `2b3m` вызывает гейт без аргументов, значит проверяется ровно пара
`docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` +
`docs/metrics/t-panel-primers-2026-12-09.md`. Новый документ, публикующий
панельное число, гейт сам не найдёт: его нужно передать аргументом или добавить
в вызов шага. Это не блокер принятия (защита названа и исполнима на текущих
публикующих документах), но это следующий долг, если панельное число появится в
третьем месте. Здесь он только назван, чтобы не выглядеть закрытым.

## 6. Что изменено этим коммитом

- `docs/metrics/f-panel53-contract-1-owner-2026-12-10.md` — этот артефакт.
- `docs/INDEX.md` — строка на артефакт.
- `ROADMAP.md` — одна фраза в секции `F-PANEL53-CONTRACT-1` со ссылкой на
  артефакт закрытия (сама секция и фраза в `T-PANEL-PRIMERS` пришли коммитом
  `6f13a6b5`).
- Код, тесты, зависимости не меняются.

## 7. Источники

- `dev/check-panel-yield.R` — исполняемый контракт (53 строки или пилот);
- `dev/check.R:441-449` — шаг `2b3m. panel yield contract`;
- `tests/testthat/test-panel-yield.R` — три случая, 7 утверждений;
- `tests/testthat/fixtures/gwas/g-kasp-export.tsv` — эталон, 53 уникальных локуса;
- `docs/metrics/panel-53-yield-unmeasured-2026-12-10.md` — 53 строки, 26/27/0;
- `docs/metrics/t-panel-primers-2026-12-09.md` — публикует `26 designed`, §Пилот
  на 3 локусах;
- `docs/metrics/f-panel53-contract-1-2026-12-10.md` — первый артефакт задачи;
- `docs/metrics/panel-53-yield-contract-2026-12-10.md` — артефакт контракта.
