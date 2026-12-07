# T-DEBT-CLEAN — долги и грязь репозитория (2026-12-07)

Дата: 2026-12-07. Ветка `main`. Цель — закрыть накопленный долг вокруг
worktree, невлитых веток и залежавшихся фич, не трогая научную очередь.

## 1. Два локальных коммита R2-T.11

`main` стоял на `5093ad40` (R2-T.10), а два коммита R2-T.11 жили только в
`roadmap/r2t10-20261206` (`45a7ac9f`, `412a9989`). Ветка была
fast-forward-ancestor, поэтому выполнено:

```sh
git merge --ff-only roadmap/r2t10-20261206   # 5093ad40 -> 412a9989
git push origin main                          # 5093ad40..412a9989
```

После push ветка — ancestor `main`, удалена локально и в origin
(`git branch -d`, `git push origin --delete`). Рабочее дерево
`/root/development/.worktrees/roadmap-r2t10` было чистым и удалено
(`git worktree remove`).

## 2. Слияние orch/merge-f2-f4

```sh
git merge --no-ff orch/merge-f2-f4 \
  -m "Merge branch 'orch/merge-f2-f4' (feat/F-T3, crate docs)"
# 8b9c9f24
```

Дерево результата побитово совпало с первым родителем
(`git diff --quiet HEAD^1 HEAD` → true): оба родителя merge-коммита
(`ea774aae` — crate/panel docs, `4ecbcfb8` — F-T3 indexed screening) уже
были предками `main`. Слияние фиксирует ancestry и закрывает ветку; код и
доки не меняются. Рабочее дерево `/root/development/.worktrees/orch-f2f4`
и ветка `orch/merge-f2-f4` удалены; `orch/merge-r2t10` (== `412a9989`) и
его worktree удалены тем же проходом.

### Метла веток

После слияния все 11 прочих веток origin оказались предками `main`
(`git merge-base --is-ancestor` для каждой → true): `chore/hygiene-20261127`,
`feat/F-T2`, `feat/F-T3`, `feat/F-T4`, `genome/soy-20261129`,
`loci-crates-20261128`, `merge/2026-11-30`, `program/3day-20261127`,
`roadmap/r2t3-20261205`, `roadmap/r2t6-20261206`, `t5/green-20261201`.
Удалены в origin (`git push origin --delete`), origin держит только `main`.
Локальные одноимённые ветки — по одной на каждый оставленный worktree вне
репозитория; все они предки `main`, невлитого кода в них нет. Это рабочие
копии, а не долг: удалить ветку, не убирая worktree, git не даёт.

## 3. Вложенный worktree
`/root/development/tidymarkers/.worktrees/roadmap-r2t3` (ветка
`roadmap/r2t3-20261205`) вынесен наружу:

```sh
git worktree move .worktrees/roadmap-r2t3 \
  /root/development/.worktrees/tidy-roadmap-r2t3
git worktree prune
rmdir .worktrees
```

Файлы не потеряны: до и после переноса 1582 файла (без `.git`) и
одинаковый sha256 манифеста
`5886c15637d8e90965a54e13affb875156a37f59ccc91ccd0ae9ba697e169d36`;
`git status` внутри worktree чистый. В `.gitignore` добавлен блок:

```
# linked worktrees belong beside the repo, never inside it (T-DEBT-CLEAN)
.worktrees/
```

Ветка `roadmap/r2t3-20261205` уже является предком `main`; worktree оставлен
как рабочая копия, долгом не считается.

## 4. Незавершённые фичи

- **F-T3 (indexed screening).** Коммит `4ecbcfb8` — предок `main`;
  `R/marker_bowtie.R`, `tests/testthat/test-bowtie.R` и отчёт
  `docs/metrics/omsk-kasp-2026-12-01.md` на месте. Пункт `W-T-OMSK` в
  `ROADMAP.md` закрыт `[x]` с решением 2026-12-04: 51/51 локус на полном
  геноме, 8 pass / 34 warn / 3 fail / 6 unknown / 0 error, медиана
  с/локус. Код полный, доделывать нечего.
- **R2-T.11 (широкая сетка стабилизирующего мисматча).** Коммиты вошли в
  `main` шагом 1; тест `tests/testthat/test-as-stab-grid.R`, отчёт
  `docs/metrics/roadmap-2026-12-06-r2t11.md` и сигнал
  `docs/metrics/signal-2026-12-06-as-grid.json` на месте. Замер 52/59 → 54/59,
  24 → 23 реакции (exact доказывает 23). Фича завершена, decision не нужен.

## 5. Починка красного CI

`R-CMD-check` на `5093ad40` (R2-T.10) падал на двух тестах. Оба
предполагали, что принятый AS стоит на лучшем по рангу месте и совпадает
с геномом, а retry из R2-T.9/R2-T.11 ставит AS иначе и с внутренним
стабилизирующим мисматчем:

- `tests/testthat/test-search-anim.R` — кадр 1 анимации нумеровал
  rank-1 кандидата (225), а не принятое место (228 локально, 250 в CI).
  Теперь кадр 1 выбирается по `as_start` и `ref_primer` принятого ассея,
  остальные кандидаты идут со сдвинутым шагом; добавлен вердикт
  `rejected: the accepted pairing used another placement`.
- `tests/testthat/test-plots.R` — фикстура кариограммы требовала точного
  попадания AS_ref, которого у мисматч-дизайна нет. Теперь локус
  пропускается, если точных попаданий AS_ref и COM около SNP нет.

Оба файла зелёные локально (`dev/test.R search-anim`, `dev/test.R '^plots$'`).

Второй прогон CI на `7981c40d` показал ещё два красных файла — та же причина:
фикстуры предполагали плейсмент, который R2-T.6/R2-T.11 уже не выбирают.

- `tests/testthat/test-frequencies.R` — фикстура ставила добавочный вариант в
  `as_start + 10` базового ассея, а с вариантами AS уходит на минус-цепь
  (250..275), и вариант оказывался вне следа: `as_n_var = 0`. Теперь фикстура
  проектирует только `strands = "+"` и ставит вариант в `as_end - 10`: этот
  конец привязан к SNP, позиция остаётся в следе при любой длине AS.
  `n_var = 1`, dropout 0.00043 (редкий) против 0.0434 (частый) — шкала цела.
- `tests/testthat/test-marker-assemble.R:171` — фикстура `seed = 22` больше не
  даёт грязный rank-1 плейсмент (R2-T.11 сдвинул сетку), поэтому `as_beam = 1`
  выходил чистым. `seed = 30` воспроизводит обе половины: beam=1 грязный,
  полный beam чистый.

`dev/test.R frequencies` — 23/23, `dev/test.R 'marker-assemble'` — 47/47.

Третий прогон (`4ca2d16a`) упал уже не на тестах, а на шаге гейта
`shift repair row`: коммит `fix(ci)…` — это шифт, и у него не было строки в
`docs/plans/self-repair-log.md`. Строка добавлена `dev/repair.R` (класс
`logic`, статус `fixed`, коммит `4ca2d16a`) вместе с
`data/metrics/2026-12-07-t-debt-clean-20261207.jsonl` и перерендеренным
`data/metrics/metrics-2026-12-07.md`. Пока чинился гейт, в `main` лёг чужой
коммит `464e78d6` (R2-T.12), и его `docs/metrics/roadmap-2026-12-07.md`
оказался сиротой: гейт `docs/artifacts` краснел на «not linked from
docs/INDEX.md». Файл связан из `docs/INDEX.md` (`de851443`), содержимое
R2-T.12 не менялось.

Четвёртый прогон (`96e42b13`, run `47731813845`) упал не на ассерте:
`macos-latest` и `windows-latest` упёрлись в 75-минутный потолок шага
`r-lib/actions/check-r-package` на `* checking tests ...` (`Execution
halted`, без вывода тестов), тогда как ubuntu release и oldrel-1 прошли.
Набор вырос за R2-T.6..R2-T.11; ubuntu release шёл 55 минут вместо 39.
Потолок шага поднят 75 → 105 минут (`235e51c8`). Прогон `0bc7f385` показал,
что 105 мало: macOS прошёл за 73 минуты, а Windows на `fc6803c4` после
2 ч 15 мин всё ещё был внутри `* checking tests ...` (отменён новым push,
не потолком). Потолок поднят до 165 минут, потолок job — до 180
(`3d49edb8`). Это стоимость прогона, а не регрессия одного лока: цену
дизайна отслеживают T11/ZV12.

Пятый прогон (`f1a7858d`, run `47780997384`) упал только на Windows и уже
детерминированно: те же `FAIL 23 | PASS 14956`, что и в диспетчерском
прогоне `47758501122` на `3d49edb8`. Двенадцать ошибок —
`CreateProcess failed to run ...\.tools\bin\hybrid-min.exe`; семнадцать
ассертов `test-crate-real.R` — их следствие (выбор локусов считает Tm и без
движка уходит на внутренний). Это не исчерпание ресурсов раннера: движок не
запускался вовсе. Шаг установки проверяет `hybrid-min` успешно только
потому, что сам кладёт каталог gcc из Rtools в `PATH`, а `R CMD check`
запускает exe без него; `skip_if_no_oligoarrayaux()` видит файл и тесты не
пропускает. Правка в этом коммите: на Windows exe линкуется статически
(`-static` в `data-raw/install-oligoarrayaux.R`), а шаг установки запускает
его с `PATH="/usr/bin:/bin"` и печатает `DLL Name` из `objdump`, чтобы
зависимость от Rtools падала за минуту, а не через два часа прогона.

Шестой прогон (`b9749c64`, run `47814204976`) упал на всех четырёх ногах
не в тестах, а в `R CMD build`: виньетка `kasp-intro.Rmd` вызывала
`marker_design_checks()` на объекте `marker_doomed`. Причина не в сборке:
коммит `0f60a5c3` (точный off-target всех трёх праймеров) закрывает локус,
если у любого из праймеров есть второе точное совпадение, и на поставляемом
`sat2_transcripts.fa` каждый проверенный локус получает
`Every screened pairing has a primer with more than one exact genome match.`
Транскрипты в этом файле паралогичны, так что это ожидаемое поведение нового
гейта. Быстрый старт `kasp-intro` и `reading-results` переведён на другой
поставляемый геном `example_region.fa` (`Chr4:2844 T>C`), который дизайнится.
Отдельно: `marker_design_checks()` на `marker_doomed` падает с
`Unknown marker scheme doomed` (схема берётся из имени класса) — записано в
`ROADMAP.md` как отдельный долг, в этой задаче не чинилось.

## 6. Гейт и CI

```sh
Rscript dev/check.R --quick --no-render
```

Результат: `all checks passed` (roxygen, styler, lintr, criterion, docs
graph, artifacts, formal model). `R CMD check` — в CI.

Полный набор локально (`dev/test.R --full`, 4 потока, 2026-12-07):
`pass 49097 / fail 0 / error 0 / warn 22 / skip 29`, 19m39s; самый
долгий тест — `test-invariants.R` «the design search picks the same
primers in any coordinate frame», 7m54s.

CI: прогон на `main` — `47905566579` (`75e1b035`, 2026-12-08): `success`, все
четыре ноги (`ubuntu-latest` release и oldrel-1, `macos-latest`,
`windows-latest`). Предыдущий завершённый (`47863521195`, `720ac2e3`) был
`failure`; его два падения закрыты в `75e1b035` (§7). Хроника отменённых
прогонов — §7.

## Остаток

- `.tmp/graph-backup/` — единственный разрешённый backup каталога, не долг;
  ветка `backup-main-zed-2026-10-29` — разрешённый backup истории (137
  коммитов, снят 2026-10-29), тоже не долг.
- Остальные worktree лежат вне репозитория (`/root/development/.worktrees/*`);
  вложенных нет.
- Все невлитые ветки из задания влиты; `main` запушен. В `origin` осталась
  одна ветка — `main`; локальные ветки, которые ещё существуют, — это
  рабочая копия своего worktree вне репозитория, все они предки `main`.

## 7. Гонка с общим main и итог CI

`main` в этом спринте пишется не только этой задачей: параллельный writer
довёз T-OFFTARGET-FILTER и T-GRAMMAR-DSL прямо в общий worktree, и каждый
push отменяет предыдущий прогон (`concurrency` с `cancel-in-progress`).
Поэтому зелёный прогон на этой ветке — движущаяся цель; ниже — все прогоны,
которые эта задача наблюдала, чтобы вердикт можно было перепроверить.

| run | SHA | итог |
|---|---|---|
| 47808010528 | 0a4f8a61 | отменён; ubuntu упал на гейте `shift repair row` до отмены |
| 47811849029 | 95664e9e | отменён push'ом `0f60a5c3` |
| 47814204976 | b9749c64 | FAIL: все 4 ноги — `R CMD build`, виньетка `kasp-intro` |
| 47822129492 | 4ec3d8e2 | отменён push'ом `ffe42f72` |
| 47827643918 | ffe42f72 | отменён |
| 47832999227 | 592d05d4 | отменён |
| 47833884751 | d505ab99 | отменён |
| 47842343054 | d5de7642 | отменён |
| 47855927244 | 915b3981 | отменён |
| 47863521195 | 720ac2e3 | FAIL: ubuntu — 1 (`test-invariants`), macOS — 4 (+3 `test-plan`), Windows — 3 (`test-plan`) |
| 47905566579 | 75e1b035 | SUCCESS: все четыре ноги |

Два содержательных итога этого прогона:

- **Windows-движок починен.** Было 23 падения с `CreateProcess failed to
  run hybrid-min.exe` и 2 ч 18 мин; стало 3 падения (все — `test-plan`,
  не движок) и 74 мин. Установочный шаг проверяет запуск с
  `PATH=/usr/bin:/bin`, то есть статическая линковка действительно сняла
  зависимость от каталога gcc из Rtools.
- **Виньетки собираются.** `kasp-intro.Rmd` и `reading-results.Rmd` берут
  `example_region.fa` (`Chr4:2844 T>C`); до этой правки `marker_doomed`
  ронял сборку на всех четырёх ногах.

Что осталось красным на `720ac2e3` (не код этой задачи):

1. `test-plan.R:321/:415/:425` — `marker_solve()` на реальных примерах
   больше не даёт `all(report$ok)`; пришло с T-GRAMMAR-DSL (`720ac2e3`),
   воспроизводится на ногах с движком (macOS, Windows), на ubuntu эти
   тесты пропущены.
2. `test-invariants.R:290` — `covered` 5 при 6 ячейках: новая
   exact-off-target дверь (`0f60a5c3`) добивает одну из шести ячеек
   фикстуры; сама фикстура и её комментарий писались до этой двери.

Оба пункта записаны в `ROADMAP.md` (T-DEBT-CLEAN.4).

Локальный разбор на `ec1588ae` (2026-12-07 23:00) уточнил оба:

- `test-invariants.R:290` — ячейка `c(7L, 30L)` добивается во всех четырёх
  рамках; замена на `c(7L, 50L)` проверена замером (одинаковые
  AS_ref/AS_alt/COM/amplicon во всех рамках). Правка в этом коммите.
- `test-plan.R` — не грамматика, а та же дверь off-target:
  `ENSVATH01332998` (Chr1:18519408) в `snp`, `multi` и `lax` даёт
  `pair: Every screened pairing has a primer with more than one exact
  genome match.`, а `duplex` возвращает ошибку без объекта;
  `ENSVATH02162468` решается нормально. Тест приведён к этой двери:
  `report$ok` ждётся как `c(FALSE, TRUE)`, `marker_primers()` читает
  решённый маркер, `marker_tubes()` — 0 пар. Данные примера не менялись:
  оставить добитый локус в `example_targets.csv` или заменить его —
  решение владельца T-OFFTARGET-FILTER.

Зелёный прогон получен на `75e1b035`: `47905566579` завершился `success`
2026-12-08 00:41 по местному времени, все четыре ноги. Это SHA, на котором
обе выросшие фикстуры приведены к дверям 2026-12-07; следующий push
документов идёт поверх него и меняет только этот файл.
