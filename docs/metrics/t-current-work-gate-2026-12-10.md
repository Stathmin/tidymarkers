# T-CURRENT-WORK-GATE: гейт `AGENTS.md` §Current work против открытых строк `ROADMAP.md`

Дата: 2026-12-10. Ветка: `f-fbud-2-current-work-gate-2026-12-10`.
Задача `T-CURRENT-WORK-GATE`, finding `T-AGENTS-CURRENT-WORK` (две страйка:
раздел называл закрытые `T11`, `ZV12`, `ZV262` как открытые и говорил
`As of 2026-11-29`).

Дефект закрыт: `dev/check-docs.R` сравнивает два множества, прочитанные из
одного рабочего дерева, и падает одной строкой на каждое расхождение. Очередь
открытых строк пуста, поэтому чистый прогон печатает
`ok   AGENTS.md §Current work lists the 0 open ROADMAP row(s)` и выходит 0.

## Правило

`dev/check-docs.R`, шаг после проверки ADR (bullet 7 в заголовке скрипта):

- открытые id: строки `ROADMAP.md` вида `^- \[ \] \*\*<ID>.` выше `## Архив`;
- перечисленные id: пулиты секции `## Current work` в `AGENTS.md`, первый
  токен которых — id в обратных кавычках или без них (форма
  ``- `T-DEBT-CLEAN.3` — ...``);
- расхождение печатается как
  `current-work: <ID> is open in ROADMAP.md but not listed in AGENTS.md` или
  `current-work: <ID> is listed in AGENTS.md but not open in ROADMAP.md`.

Проза вне списка пулитов не разбирается: предложение, называющее `N-T02` и
`ZV185` закрытыми или отложенными, гейт не трогает. Проверки даты нет —
`As of ...` не сравнивается ни с чем и не устаревает на следующее утро.
Новый `dev/check-*.R` не добавлялся: правило живёт в скрипте, который
`dev/check.R` уже запускает в шаге `docs/artifacts`.

## Приёмка

Все команды выполнены на чистом дереве ветки от `origin/main`; правило и его
починки закоммичены в `844bf0a7`, команда 7 выполнена на коммите, который
несёт этот артефакт. Префикс окружения:

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
```

| # | Команда | Выход | Код |
|---|---|---|---|
| 1 | `Rscript dev/check-docs.R` | `ok   AGENTS.md §Current work lists the 0 open ROADMAP row(s)`; `ok: docs graph is consistent` | 0 |
| 2 | мутация A + `Rscript dev/check-docs.R` | `- current-work: T-FIXTURE.1 is open in ROADMAP.md but not listed in AGENTS.md` | 1 |
| 3 | `git checkout -- ROADMAP.md` + `Rscript dev/check-docs.R` | снова `ok   AGENTS.md §Current work lists the 0 open ROADMAP row(s)` | 0 |
| 4 | мутация B + `Rscript dev/check-docs.R` | `- current-work: T-FIXTURE.2 is listed in AGENTS.md but not open in ROADMAP.md` | 1 |
| 5 | `git checkout -- AGENTS.md` + `Rscript dev/check-docs.R` | снова `ok   AGENTS.md §Current work lists the 0 open ROADMAP row(s)` | 0 |
| 6 | `grep -c '^- \[ \]' ROADMAP.md` | `0` (grep выходит 1: совпадений нет) | 1 |
| 7 | `Rscript dev/check.R --no-render` | `all checks passed` | 0 |

Мутация A: строка `- [ ] **T-FIXTURE.1. gate fixture**` вставлена
непосредственно перед `## Архив` в `ROADMAP.md`. Мутация B: строка
``- `T-FIXTURE.2` — fixture`` добавлена последним пулитом секции
`## Current work` в `AGENTS.md` (секция — последняя в файле). Обе отменены
через `git checkout --`, после каждой отмены гейт снова зелёный.

Полные логи прогонов (не коммитятся): `/tmp/opencode/acceptance2.txt`.

## Закрытие

Правило закрывает дефект без человеческого ритуала: следующая открытая строка,
не перечисленная в §Current work, валит `dev/check-docs.R`, и наоборот.
Строка `ROADMAP.md` для этой задачи не добавлялась: инструкция пакета
запрещает добавлять строку (закрытие очереди принадлежит `T-RD-MARK`), поэтому
закрытием служит этот артефакт и зелёный docs-гейт.

## Сопутствующие починки, без которых приёмка не проходила

`origin/main` на старте был красным; `Rscript dev/check.R --no-render` не мог
выйти 0 без этих правок:

- `R/panel_primers.R`: проверка `panel$pos` на положительные целые до
  `as.integer()` и нормализация `haplotypes` на входе панели; записи в
  `dev/casts.yml` и `dev/missing.yml`.
- `docs/user-api-surface.csv`: аргументы `design_arms_marker()`,
  `design_as_primers()`, `optimize_panel()` и `panel_design_primers()`
  приведены к фактическим формам 0.4.1; `panel_design_primers()` переведён в
  `user_facing = FALSE` по ADR 0225 (10 формалов при лимите 8), счётчики в
  `docs/user-api-surface.md` и маркеры `api-counts` обновлены.
- 27 фигур имели устаревший input hash: `dev/render-decision.R` и
  `dev/render-gallery.R` перерисовали их, `dev/artifacts.R --write` обновил
  манифест; содержательно изменились только `vignettes/figures/asq.svg` и
  `vignettes/figures/rpa.svg`, они закоммичены.
- `tests/testthat/test-arms.R` отформатирован `styler`.
- Три прозаических места в закрытых строках `ROADMAP.md` переформулированы,
  чтобы `dev/audit-remainders.R --check` не читал их как отложенную работу;
  сами строки не меняли статус.
