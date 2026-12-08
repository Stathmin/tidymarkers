# T-GATE-REPAIR-ROW — строка self-repair для `4b709046` (2026-12-08)

Дата: 2026-12-08. Ветка `main`. Цель — снять единственный красный шаг
`Rscript dev/check.R --quick --no-render` и починить штатный писатель журнала.
Код PCR и научные артефакты не тронуты.

## 1. Что было красным

`dev/check.R` падал ровно на `dev/check-repair-row.R`: коммит `4b709046`
(`fix(dev): keep the api marker in ROADMAP and scan rfree1way only where it
exists`, committer time `2026-12-08T14:55:14Z`) — самый новый shift-коммит
дерева, а строки, которая его называет, в `docs/plans/self-repair-log.md` не
было. Остальные шаги были зелёными.

Вторая половина дефекта нашлась на месте: дефолт `dev/repair.R --dir` указывал
на `data/metrics`, а этот каталог удалён при переезде run-логов в `dev/runlogs`
(`docs/layout.md` §«three metrics homes»). Штатный писатель падал на записи
метрики уже после того, как строка попадала в журнал: строка без MTTR.

`284364b7` (T-TARGET-TRAPS) успел дописать строку для `4b709046` вручную, с
клеткой `2026-12-08T14:55Z` (час коммита, не час починки) и без JSONL-метрики.
Гейт от этого позеленел, но журнал остался без измерения. Эта задача заменила
такую строку строкой штатного писателя: одна строка на коммит, у неё есть
MTTR.

## 2. Правка

- `dev/repair.R`: `--dir` по умолчанию — `file.path("dev", "runlogs")`, тот же
  каталог, что у `dev/metrics.R` (`metrics_dir()`).
- `docs/plans/self-repair-log.md`: строка для `4b709046` дописана
  `dev/repair.R`, не руками.

`--blocker` взят из handoff задачи, `--start`/`--end` — реальные UTC-времена
этой починки (начало разбора — 15:59Z, строка записана — 16:00Z):

```sh
export PATH=/opt/R-4.6.1/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export UNAFOLDDAT=$PWD/.tools/share/oligoarrayaux
TMPDIR=/root/development/.tmp-epic Rscript dev/repair.R \
  --commit 4b709046 \
  --blocker 'the api-marker fix commit left no self-repair row' \
  --class logic \
  --action 'append the missing row for 4b709046; no code change' \
  --result 'fixed: row names 4b709046' \
  --status fixed \
  --start '2026-12-08 15:59' --end '2026-12-08 16:00' \
  --next 'T-GATE-REPAIR-ROW execution'
```

Хвост вывода:

```
ok repair dev/runlogs/2026-12-08-repair.jsonl (60000 ms)
ok report dev/runlogs/metrics-2026-12-08.md
```

Строка в журнале:

```
| 2026-12-08T16:00Z | the api-marker fix commit left no self-repair row | logic | append the missing row for 4b709046; no code change | fixed: row names 4b709046 | 4b709046 | 1 | fixed | T-GATE-REPAIR-ROW execution |
```

Метрика (`dev/runlogs/2026-12-08-repair.jsonl`, MTTR 60 000 мс):

```json
{"run_id":"repair","stage":"repair","object_id":"the_api-marker_fix_commit_left_no_self-repair_row","duration_ms":60000,"status":"ok","retries":0,"tokens_in":null,"tokens_out":null,"cost_usd":null,"cache_hit":false,"queue_depth":0,"gpu_util":null,"language":"en"}
```

Отчёт дня `dev/runlogs/metrics-2026-12-08.md` перерисован тем же запуском
(`Files: 2; rows: 2`), поэтому committed claim и данные совпадают без
отдельного шага (ZV239).

## 3. Проверка

`Rscript dev/check-repair-row.R` — exit 0:

```
  ok   newest shift 4b709046 (2026-12-08) has a log row; self-test passed
```

`TMPDIR=/root/development/.tmp-epic Rscript dev/check.R --quick --no-render` —
exit 0, хвост:

```
== shift repair row ==
  ok   the newest shift commit has a self-repair log row

== run metrics ==
ok metrics 2026-12-08: 2 file(s), 2 row(s); self-repair log rows up to 2026-12-08: 232
  ok   today's run metrics satisfy the row contract
...
== R CMD check ==
  skip (pass --full to build and check)

all checks passed
```

## 4. Приёмка

- Оба гейта зелёные: `dev/check-repair-row.R` exit 0, `dev/check.R --quick
  --no-render` — `all checks passed`.
- Строка называет `4b709046` (`grep -n 4b709046
  docs/plans/self-repair-log.md` — одна строка).
- Времена реальные: 15:59Z–16:00Z этой починки; первая клетка строки —
  16:00Z, в пределах 120 минут от часа коммита (14:55Z), как требует
  `unlogged_shift()`.
- `dev/repair.R` без `--dir` пишет в `dev/runlogs` — проверено этим запуском.
