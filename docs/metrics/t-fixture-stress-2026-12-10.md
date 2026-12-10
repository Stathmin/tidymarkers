# T-FIXTURE-STRESS: 53-локусная фикстура на большом геноме — лестница, гейт и прокси end to end (2026-12-10)

**Это фикстура, а не программная панель.** 53-локусный набор
(`tests/testthat/fixtures/gwas/g-kasp-export.tsv`, sha256 `90012c93…`) взят из
материала обсуждения для отладки на большом геноме и проверок согласованности.
Он не описывает программную панель, не является её срезом и не должен
публиковаться как её выход. Всё, что ниже, — измерение поведения кода
`main` на этой фикстуре.

Задача `T-FIXTURE-STRESS` (order 0.2). Ветка
`t-fixture-stress-2026-12-10` от `main`. Модель детерминированная: R 4.6.1,
без LLM и без внешнего сервиса.

## 1. Вход и что уже было в `main`

Фикстура — 53 строки GWAS-хендоффа, каждая называет один вариант. Геном —
соя Wm82.a4.v1
(`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`,
946 МБ, 20 хромосом). Для проверки «большого генома» важна не длина таблицы, а
цена одного геномного in-silico ПЦР: ARMS-скрин пары — единица ~40 с, поэтому
`PRIMER_SANITY` и fail-fast проверяются по числу скринов, а не по часам.

Проверяемые механизмы уже в `main`, эта задача их не меняет:

- fail-fast — политика шва `select_flanking_pair()`; лестница останавливается
  на первом победителе;
- `PRIMER_SANITY` (`R/marker_primer_pairs.R`) — физический гейт праймера
  (длина 15–35, `Tm` 35–75 °C, `GC` 0.15–0.85, гомополимер < 4) до скрина;
- лестница схем `panel_design_primers()` — 18 химий от дешёвой к дорогой;
- LD-прокси `panel_ld_proxy()` — измеренный сосед по merged callset, не догадка.

## 2. Замер

Один локус — один процесс (`dev/panel-primers-shard.R`), 8 срезов по 7 локусов;
`flank = 300`, `on_failure = "collect"`, бюджет по умолчанию `21600 s`, схемы —
все дизайнибельные (`schemes = NULL`), callset не передаётся. Срезы собраны
`dev/fixture-stress-collect.R`, который отказывается писать таблицу, если
попытки локуса не являются префиксом лестницы, у провального локуса нет
вердикта каждой схемы или отказ физического гейта оплатил скрин.

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
mkdir -p /tmp/opencode/fixture-stress-shards
for i in $(seq 1 8); do
  from=$(( (i - 1) * 7 + 1 )); to=$(( from + 6 ))
  [ "$to" -gt 53 ] && to=53
  Rscript dev/panel-primers-shard.R "$from" "$to" "/tmp/opencode/fixture-stress-shards/s$i.rds" &
done
wait
Rscript dev/fixture-stress-collect.R /tmp/opencode/fixture-stress-shards \
  /tmp/opencode/panel-ladder-sanity-probe.csv
```

Записи замера:

| файл | строк | sha256 |
|---|---:|---|
| `docs/metrics/t-fixture-stress-2026-12-10.csv` | 53 | `0b737012…` |
| `docs/metrics/t-fixture-stress-2026-12-10-attempts.csv` | 346 | `5c9dfcd8…` |
| `docs/metrics/t-fixture-stress-2026-12-10-sanity.csv` | 53 | `57d608ba…` |

`-sanity.csv` — отдельный прогон физического гейта по той же фикстуре
(`Rscript dev/panel-ladder-probe.R sanity`, ARMS на локус с `max_seconds = 1`);
он пишет `/tmp/opencode/panel-ladder-sanity-probe.csv`, коллектор копирует его
рядом с замером. Таблица ниже — чистая функция этих трёх CSV.

## 3. Таблица

<!-- fixture-stress:start -->
Measured 53 fixture loci: 48 designed, 5 failed, 0 no_sequence; total locus wall time 1865.8 s, median 38.1 s, worst `shared:growing_period_days:L03` at 102.4 s; 50 genome screens.

| locus | status | scheme | seconds | screens | ladder verdicts |
|---|---|---|---:|---:|---:|
| `all:days_flowering_end_to_ripening_start:L01` | designed | caps | 28.7 | 1 | 6 |
| `all:days_flowering_end_to_ripening_start:L02` | designed | caps | 17.4 | 2 | 6 |
| `all:days_flowering_end_to_ripening_start:L03` | designed | arms | 39.1 | 1 | 5 |
| `all:growing_period_days:L01` | designed | hrm | 41.4 | 1 | 4 |
| `all:growing_period_days:L02` | designed | hrm | 38.7 | 1 | 4 |
| `all:growing_period_days:L03` | designed | taqman | 18.0 | 0 | 8 |
| `all:growing_period_days:L04` | designed | caps | 15.3 | 1 | 6 |
| `all:growing_period_days:L05` | designed | snapshot | 28.6 | 0 | 11 |
| `all:oil_pct:L01` | designed | hrm | 45.3 | 1 | 4 |
| `all:oil_pct:L02` | designed | snapshot | 18.7 | 0 | 11 |
| `all:oil_pct:L03` | designed | caps | 15.4 | 1 | 6 |
| `all:oil_pct:L04` | designed | caps | 21.2 | 1 | 6 |
| `all:oil_pct:L05` | designed | hrm | 36.1 | 1 | 4 |
| `all:oil_pct:L06` | designed | hrm | 38.3 | 1 | 4 |
| `all:oil_pct:L07` | designed | hrm | 51.1 | 1 | 4 |
| `all:plant_height_cm:L01` | designed | hrm | 38.7 | 1 | 4 |
| `all:plant_height_cm:L02` | designed | caps | 18.6 | 2 | 6 |
| `all:plant_height_cm:L03` | designed | hrm | 40.6 | 1 | 4 |
| `all:plant_height_cm:L04` | designed | hrm | 42.8 | 1 | 4 |
| `all:plant_height_cm:L05` | failed | — | 21.8 | 0 | 18 |
| `all:plant_height_cm:L06` | designed | caps | 16.0 | 1 | 6 |
| `all:plant_height_cm:L07` | designed | hrm | 53.4 | 1 | 4 |
| `all:plant_height_cm:L08` | designed | hrm | 44.3 | 1 | 4 |
| `all:plant_height_cm:L09` | designed | hrm | 40.7 | 1 | 4 |
| `all:plant_height_cm:L10` | designed | hrm | 40.6 | 1 | 4 |
| `all:productivity_g_per_plant:L01` | designed | hrm | 41.4 | 1 | 4 |
| `all:productivity_g_per_plant:L02` | designed | hrm | 39.4 | 1 | 4 |
| `all:productivity_g_per_plant:L03` | designed | hrm | 35.2 | 1 | 4 |
| `all:productivity_g_per_plant:L04` | designed | hrm | 51.6 | 1 | 4 |
| `all:protein_pct:L01` | designed | crispr | 29.0 | 0 | 15 |
| `all:protein_pct:L02` | designed | arms | 42.1 | 1 | 5 |
| `all:protein_pct:L03` | designed | hrm | 42.9 | 1 | 4 |
| `all:protein_pct:L04` | designed | dpcr | 24.9 | 0 | 12 |
| `all:protein_pct:L05` | designed | hrm | 40.0 | 1 | 4 |
| `all:thousand_seed_weight_g:L01` | designed | hrm | 37.6 | 1 | 4 |
| `all:thousand_seed_weight_g:L02` | failed | — | 28.2 | 0 | 18 |
| `shared:days_flowering_end_to_ripening_start:L01` | designed | caps | 29.2 | 2 | 6 |
| `shared:days_flowering_end_to_ripening_start:L02` | designed | caps | 19.3 | 1 | 6 |
| `shared:days_flowering_end_to_ripening_start:L03` | designed | hrm | 41.2 | 1 | 4 |
| `shared:growing_period_days:L01` | designed | caps | 14.5 | 1 | 6 |
| `shared:growing_period_days:L02` | designed | hrm | 37.9 | 1 | 4 |
| `shared:growing_period_days:L03` | failed | — | 102.4 | 3 | 18 |
| `shared:oil_pct:L01` | designed | caps | 27.9 | 1 | 6 |
| `shared:plant_height_cm:L01` | designed | caps | 29.2 | 2 | 6 |
| `shared:plant_height_cm:L02` | failed | — | 25.0 | 0 | 18 |
| `shared:plant_height_cm:L03` | designed | hrm | 40.4 | 1 | 4 |
| `shared:plant_height_cm:L04` | designed | hrm | 39.8 | 1 | 4 |
| `shared:productivity_g_per_plant:L01` | designed | hrm | 38.1 | 1 | 4 |
| `shared:productivity_g_per_plant:L02` | designed | hrm | 37.3 | 1 | 4 |
| `shared:protein_pct:L01` | designed | arms | 53.6 | 1 | 5 |
| `shared:protein_pct:L02` | designed | hrm | 40.8 | 1 | 4 |
| `shared:protein_pct:L03` | designed | hrm | 41.6 | 1 | 4 |
| `shared:thousand_seed_weight_g:L01` | failed | — | 24.5 | 0 | 18 |

### Per-scheme verdicts

The ladder walked 346 (locus, scheme) verdicts. `reached` is how many loci the ladder reached the scheme on; `designed` is how many it won. A designed locus stops at its winner, so a scheme below it is not a refusal by that scheme.

| scheme | cost | reached | designed | refused |
|---|---:|---:|---:|---:|
| snp | 1.0 | 53 | 0 | 53 |
| multi | 1.5 | 53 | 0 | 53 |
| lax | 1.5 | 53 | 0 | 53 |
| hrm | 3.0 | 53 | 28 | 25 |
| arms | 4.0 | 25 | 3 | 22 |
| caps | 5.0 | 22 | 12 | 10 |
| castpcr | 6.0 | 10 | 0 | 10 |
| taqman | 6.0 | 10 | 1 | 9 |
| indel_size | 10.0 | 9 | 0 | 9 |
| ssr | 12.0 | 9 | 0 | 9 |
| snapshot | 15.0 | 9 | 2 | 7 |
| dpcr | 20.0 | 7 | 1 | 6 |
| lamp | 25.0 | 6 | 0 | 6 |
| rpa | 25.0 | 6 | 0 | 6 |
| crispr | 30.0 | 6 | 1 | 5 |
| sanger | 40.0 | 5 | 0 | 5 |
| indel | Inf | 5 | 0 | 5 |
| asq | Inf | 5 | 0 | 5 |

### Physical sanity gate

`PRIMER_SANITY` refused 11 of 53 ARMS grids before a genome screen: 11 homopolymer, 0 screens total.

| gate | loci | screens | seconds |
|---|---:|---:|---|
| homopolymer | 11 | 0 | 1.75–2.58 |
<!-- fixture-stress:end -->

## 4. Что подтверждено end to end

**Лестница.** 53 локуса прошли 346 вердиктов `(локус, схема)`: `48 designed /
5 failed / 0 no_sequence`. Победители — `hrm 28`, `caps 12`, `arms 3`,
`snapshot 2`, `crispr 1`, `dpcr 1`, `taqman 1`. Пять провальных локусов имеют
ровно по 18 вердиктов — по одному от каждой схемы лестницы; ни один не
оборвался посередине.

**Fail-fast.** Спроектированный локус несёт от 4 до 15 вердиктов, а последний
вердикт — схема, записанная победителем. Схемы ниже победителя не вызывались:
`reached` в таблице схем падает с 53 (`snp`, `multi`, `lax`, `hrm`) до 25
(`arms`) и дальше, поэтому «refused» у нижней схемы — это отказ, а не
невызов. Провальный локус, наоборот, доходит до конца лестницы.

**PRIMER_SANITY.** Физический гейт снял 11 из 53 ARMS-сеток на гомополимере за
1.75–2.58 с и **0** геномных скринов; в основном прогоне эти локусы
спроектированы другой химией. Гейт стоит до лестницы и до `pair_screen_ok()`,
поэтому отказ не оплачен скрином.

**LD-прокси.** В основном прогоне callset не передан, и `proxy = FALSE` у всех
53 локусов — это свойство входа, а не пропущенный шаг. Отдельный end-to-end
прогон `Rscript dev/fixture-stress-ld-e2e.R` проводит пять провальных локусов
через лестницу с callset
`tests/testthat/fixtures/panel/haplotypes_ld.csv`: все пять остаются `failed`
(`reason_code no_index`), `proxy = FALSE` у каждой строки, и причина
заканчивается `no proxy at r2 >= 0.8` — шаг `panel_ld_proxy()` вызван на
каждом после исчерпания 18 схем. Положительный контроль на том же callset —
`Chr1:300 A>C` → прокси `Chr1:500 T>G`, `r2 = 1`, дистанция `200`. Шаг
спрашивает измеренную связь и отказывает, когда её нет.

**Согласованность чисел.** `sum(status) = 53`; `sum(attempts) = 346`; сумма
`designed` по схемам = 48; сумма `screens` по статусам = 50 (47 у
спроектированных, 3 у провальных). Ни одна строка не потеряна между срезами:
коллектор падает на дубликате локуса и на разрыве лестницы.

## 5. Воспроизведение таблицы байт в байт

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/fixture-stress-table.R --check   # exit 0, ни одного изменённого байта
Rscript dev/fixture-stress-table.R --table   # печатает регион
```

Скрипт сверяет sha256 трёх CSV с записанными в нём, собирает регион между
маркерами `fixture-stress:start` / `fixture-stress:end` и при `--check`
падает, если документ отличается хотя бы на байт. Повторный запуск без флага
перезаписывает только этот регион.

## 6. Пределы

- Секунды — машинозависимы: это один замер, а не бюджет. Байтовое
  воспроизведение относится к таблице из записанных CSV, не к повторному
  прогону дизайна.
- `PRIMER_SANITY` проверен на ARMS-сетках (у них есть общий гейт); другие
  схемы наследуют тот же `primer_candidates()`.
- LD-прокси на этой фикстуре не имеет положительного случая: в
  GWAS-хендоффе нет гаплотипов. Положительный контроль взят из синтетической
  фикстуры callset и записан выше.
- Пять провальных локусов падают на `no_index` (нет bowtie/BLAST индекса для
  `snp`/`multi`/`lax`/`indel`), а не на химии; это свойство окружения замера и
  названо в их причинах.
