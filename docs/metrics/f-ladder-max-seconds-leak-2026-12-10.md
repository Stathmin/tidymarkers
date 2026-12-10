# Бюджет локуса не течёт в схемы, которые его не объявляют (2026-12-10)

Спринт 2026-12-10, задача `F-LADDER-MAX-SECONDS-LEAK`. `marker_design_at()`
пересылал `...` дизайнеру без фильтра. Лестница панели передаёт один `dots`
каждой схеме, поэтому ARMS-ручка `max_seconds` доходила и до `lax`, чей
внутренний хелпер её не объявляет: `lax` умирал до дизайна с
`unused argument (max_seconds = 600)`. Панель на каждом локусе платила за
ARMS-настройку ошибкой другой схемы, и `lax` не мог вернуть свой вердикт.

Итог: шов отдаёт дизайнеру только те имена, которые тот объявляет (или
снимает `max_seconds`, если дизайнер — `...`-форвардер без своей ручки).
Бюджет остаётся у вызывающего; `lax` снова отвечает за себя.

Окружение: R 4.6.1 (2026-06-24), `/opt/R-4.6.1/bin/Rscript`, пакеты
Biostrings 2.80.2, Rsamtools 2.28.0, TmCalculator 1.1.3, tibble 3.3.1,
dplyr 1.2.1, cli 3.6.6, pkgload 1.5.3, testthat 3.3.2. Геном Wm82.a4.v1.
Модель не используется: расчёт детерминированный, на R.

## 1. Что было не так

**(a) `...` — общий канал, а ручки у схем разные.** `panel_design_primers()`
несёт `flank` и `max_seconds` в одном списке, потому что лестница обязана
вызывать любую схему одинаково. Но `max_seconds` — ручка ARMS; у `lax` её нет,
и её получал внутренний хелпер, который падает на неиспользованном аргументе.

**(b) Ошибка была невидима до лестницы.** `marker_design_at()` — единственная
точка вызова дизайнера, но фильтра в ней не было, поэтому каждая новая
панель воспроизводила дефект на каждом локусе.

**(c) Диагностика была ложной.** `lax` не отказывал по химии: он вообще не
начинал. `failed` на панели выглядел как «схема не смогла», хотя схема не
запускалась.

## 2. Правило 2026: шов пересылает только объявленное

1. **Есть формалы без `...`** — `dots` фильтруются по `names(formals(f))`.
2. **Есть `...`, но нет `max_seconds`** — `max_seconds` снимается: ручка
   принадлежит вызывающему, а не форвардеру.
3. **Есть `...` и есть своя `max_seconds`** — ручка передаётся.
4. **`variants`/`haplotypes`/`BPPARAM`/`engines`/`scheme`** — как раньше,
   только если дизайнер их объявляет.

## 3. Измерения

Строка 46 — `shared:plant_height_cm:L03`, chr7:14431727 `A>G`:

| вызов | результат | сек |
|---|---|---:|
| `design_lax_marker(genome, snp, flank = 600, max_seconds = 600)` | `unused argument (max_seconds = 600)` | — |
| `marker_design_at(genome, snp, "lax", flank = 600, max_seconds = 600)` | собственный вердикт схемы (нужен bowtie/BLAST индекс) | 2.15 |
| `panel_design_primers(..., schemes = "lax", max_seconds_per_locus = 600)` | `failed`, причина называет индекс схемы | 1.8 |

- прямой вызов дизайнера воспроизводит утечку дословно: `unused argument
  (max_seconds = 600)`;
- через шов та же ручка больше не доходит до внутреннего хелпера: приходит
  вердикт `lax` (в этом дереве — «нет индекса генома»), а не ошибка
  аргумента;
- лестница 53 локусов записывает `lax` за `1.83 s` с тем же вердиктом
  (`docs/metrics/panel-chemistry-ladder-2026-12-10.md`, §4.1);
- тест «the per-locus budget reaches only the scheme that declares it»:
  `marker_design_at(f$genome, f$snp, "lax", flank = 150, max_seconds = 1)` не
  падает.

## 4. Правка

Уже в `36e42ebd`, `R/marker_target.R`:

- `dots <- list(...)`;
- если у дизайнера нет `...` — `dots <- dots[names(dots) %in% fm]`;
- если `...` есть, но `max_seconds` не объявлен —
  `dots$max_seconds <- NULL`;
- остальные аргументы шва (`variants`, `haplotypes`, `BPPARAM`, `engines`,
  `scheme`) передаются по объявлению, как раньше.

## 5. Проверка

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/test.R panel-primers     # 62 pass / 0 fail
Rscript dev/test.R --scheme target   # целевой файл, включая тест бюджета
```

Строка 46:

```sh
Rscript -e '
pkgload::load_all(".", quiet = TRUE); source("dev/panel-genome.R")
loci <- panel_candidates()$candidates
snp <- loci[46, c("chrom", "pos", "ref", "alt")]
g <- panel_genome()
try(design_lax_marker(g, normalise_locus_strand(snp), flank = 600, max_seconds = 600))
marker_design_at(g, snp, "lax", flank = 600, max_seconds = 600)
'
```

## 6. Блокер

Нет.

## 7. Пределы

Фильтр знает только `max_seconds`. Новая ручка, добавленная в `dots` тем же
каналом, потребует такого же решения, иначе повторит утечку; общий фильтр по
формалам покрывает дизайнеров без `...`, но `...`-форвардер нуждается в
явном списке снимаемых имён.
