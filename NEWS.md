# tidymarkers

Демонстрационный пайплайн подбора KASP-маркеров для _Arabidopsis thaliana_
на чистом R. Здесь — краткая история значимых изменений; подробный инвентарь и
очередь работ — в `ROADMAP.md`.

## Unreleased (2026-12-17)

### Добавлено

- Заголовок ассоциации/последствия в маркерах и приёмке: строка из реальной
  досье Merovingen v2 / handoff v1 (`trait | ALT effect +... (SE, z, CI) | MAF
  | p | q | tier | consequence | gene`), с `marker$association`,
  `marker$association_header`, полями в `acceptance.csv` (`association_*`,
  `effect/se/z/p/q/ci_low/ci_high/tier`, `association_maf` отдельно от
  selection `maf`, `dossier_path/dossier_sha256`, `feature_class`,
  `protein_effect*`, `annotation_feature_genes`, `consequence_label`).
  Реальные последствия: intron, synonymous, missense (V>A / A>S),
  intergenic, promoter_2kb; неизвестное честно `consequence unknown`.
- AS 3' mismatch: пара всегда показывается (`C:A (ungraded)` / `A:G
  (severe)`); неоценённые Kwok 1990 трансверсии остаются `unknown` (warning)
  с `detail = "C:A terminal mismatch; no published Kwok 1990 class"`, в
  тумблере `C:A ?`/`G:T ?` вместо голого `NA`; в приёмке
  `as_mismatch_pair/observed/class/status/detail`; таблица оценки получила
  `observed_text`.
- Короткие заголовки контекста (`Haplotype context groups`, `Context
  variants`) с компактной подписью в две строки (`S01 = context signature...`
  <=80 символов + window/categorical note); адаптивные подписи идеограммы по
  числу хромосом (numeric 1..20 и wheat chr1A..7D/chrUn: 5.5/5.2 pt, поля
  0.5 pt, интервал 1 pt, высота 0.24*rows, атрибуты
  `tidymarkers_ideogram_*`); схема `tidymarkers/handoff-acceptance@5`,
  анализ `haplotype-context-signature@5`.
- Слой приёмки GWASILIY handoff: экспортируемый
  `marker_handoff_accept(handoff, population, genome, out_dir, created, flank,
  tech = list(), traps = list())` в `R/marker_handoff.R` (+
  `marker_handoff_inputs.R`, `marker_handoff_output.R`) и runner
  `dev/soy-handoff-accept.R`. Читает `marker_crate/*.tsv`,
  `exports/tidymarkers/kasp-candidates.tsv`, 81 `gwas-locus-dossier-v1` JSON и
  population-таблицы по контрактным именам; проверяет build `Wm82.a4.v1`,
  taxid `3847`, crop `soybean`, dossiers, context и измеренные MAF/LD; сверяет
  REF с кэшированным геномом; группирует общие `chrom:pos` (81 locus id над 67
  позициями) и проектирует одну цель на позицию, возвращая маркер каждому
  исходному имени; явно сохраняет `blocked` и `failed` с причиной. Фазовый VCF
  не перечитывается.
- Публичные швы слоя: `marker_screen_policy(defer = TRUE)` (отложенная
  специфичность), `marker_screen_system(designs, genome, BPPARAM = NULL)`
  (один pooled screen праймеров/продуктов/офтаргетов) и
  `marker_crate_candidates(plan)` (ранжирование lead/linked кандидатов, общее с
  `marker_crate()`). Политика отбора `ld_min = 0.9`, `maf_min = 0.2`.
- Выбор химии через `tech` list (`schemes`, `task`, `exclude`, `costs`,
  `priors`) и `marker_tech()/marker_costs()`: по умолчанию разумный codominant-набор
  `kasp`, `caps`, `arms`, `hrm` (из `marker_schemes_for("codominant")$scheme`) в
  порядке стоимости; выбранная схема
  пишется в `acceptance$marker_scheme`/`designs$scheme`, счётчики
  `counts$schemes`/`counts$schemes_accepted`.
- Слой ловушек гомологов: `competitive_homologs()` вокруг локуса (кэшированный
  BLAST+ для Wm82.a4.v1, либо minimap2/kmer), `marker_traps()` +
  `marker_trap_policy()` (`reject`/`penalise`/`report`), кэш в
  `marker_cache_dir()/soy-handoff/<signature>/checkpoint/`, нулевой набор
  честно пишется как `trap_scope = "empty"`.
- Офтаргет-выходы по каждому локусу: exact/body/seed сайты, in-silico PCR
  продукты, tolerant-продукты, вердикт/severity/warnings; `screen$offs` и
  `off-target.csv`. Инкрементальный прогресс `[traps]`/`[design]`/`[screen]`/
  `[accept]`, чекпоинты по позиции и возобновление из `marker_cache_dir()`.
- Анализ-уровневая компрессия гаплотипов по уникальным контекстным
  сигнатурам (`haplotype_context_compress()`): окно target +/- `context_window_bp`
  (50 kb), суммы частот (валидация sum=1 или NA), `n_haplotypes`/sample-haps/
  samples, списки member haplotypes и реальных sample IDs из
  `population-sample-haplotypes.tsv`, target allele/AS-primer; дисплей <=8
  групп + подписанный remainder, полные данные остаются на маркере/в ignored
  output. Схема `tidymarkers/handoff-acceptance@2`, версия анализа
  `haplotype-context-signature@2` в cache signature (старые @1 чекпоинты
  инвалидированы).
- Реальные контекстные SNP (`context-snps.tsv` + MAF/LD из
  `candidate-frequencies.tsv`) попадают в `marker_context()`, `marker$variants`,
  SNP/context-слой `plot(m)` и `context-variants.csv` (consequence, in_window,
  distance_bp); `haplotype-groups.csv` и `haplotype-group-samples.csv` пишут
  member/sample списки. `screens` добавлен в chain как представляемая запись
  `plot.marker`; plot сжатых гаплотипов работает для всех химий, wheat
  golden/KASP png инварианты сохранены.
- Пул ловушек гомологов: `competitive_homologs_pool()` — один BLAST+ запрос
  на все уникальные активные окна целей (с split/parse обратно в target-scoped
  `homolog_set`), raw+sets кэшируются в `checkpoint/traps-pooled.rds`;
  `competitive_homologs()` переиспользует те же execute/parse helpers.
  Дефолт `trap_policy = "penalise"`: попадание ловушки даёт warn/`trap_warn`
  и принимается при прочих pass-критериях, а не отклоняется; `reject` остаётся
  явным. Схема `@3` / `haplotype-context-signature@3`.
- Слоистая 3'-mismatch модель (ADR 0239): существующая единственная строка
  `AS 3' mismatch base pair` (без дублей строк/критериев) теперь всегда пишет
  физический контекст (primer 3'/template/strand/orientation), сохраняет
  качественный класс Kwok 1990 и добавляет DECIPHER Taq-модель для всех 12
  упорядоченных mismatch-пар, включая C:A и G:T (discrimination = match_eff -
  mismatch_eff, пороги strong >= 0.5 / moderate >= 0.4 / weak < 0.4,
  `decipher-taq-3p-mismatch@1`, calibrated = FALSE).  C:A/G:T больше не только
  "ungraded": модель показывает класс и балл; модель-только пары остаются
  unknown/warning (non-blocking, без silent pass), известные классы Kwok
  сохраняют pass/fail, tumbler сохраняет старые коды и показывает `C:A 0.68`.
  Поля добавлены в evaluation, `marker$mismatch_evidence`, acceptance
  `as_mismatch_*`; схема `@6` / `haplotype-context-signature@6`.
  Литература: Ayyadevara 2000 — только abstract (PubMed EFetch: 40-100x для
  3'-T/G/C, не A; penultimate 8-20x), per-pair таблица остаётся pending
  (закрытый доступ); Kwok 1990 — качественный неполный класс; Kalendar 2022
  FastPCR penultimate правило; wheat2019/rice2024 — только whole-assay контекст.
- HRM семантика: HRM — фланкирующая melt-химия без AS-праймера (не баг);
  `primer` для HRM остаётся `NA`, записываются `primer_role =
  flanking_amplicon`, `flanking_primers`, `readout_class = melt`,
  `readout_simulated = FALSE`, `readout_note`, а приёмка требует прохождения
  критерия `family_hrm_resolvable` (`discrimination_*`), иначе fail с причиной
  `hrm_discrimination_not_established`. Аудит L05: G/T dTm mean 0.5187 C pass.
- Исправления после полного kasp+caps прогона: pooled BLAST/minimap2 ловушки
  фильтруют контиги вне `chrom_map` генома; `crate_usable()` принимает
  ungraded `AS 3' mismatch base pair` и при verdict `warn` (если это
  единственная non-pass строка); отфильтрованные по screen маркеры сохраняют
  off-target/evaluation/readout поля в `acceptance.csv`. Скрипт
  `dev/soy-handoff-accept.R` проверяет полные входные счётчики и требует
  явного `--smoke`/`TIDYMARKERS_SOY_SMOKE=1` для частичного фикстура.
- Короткие имена и рисунок контекста: группы контекстных сигнатур получают
  детерминированные метки `S01`, `S02`, ... (по частоте/сигнатуре), полная
  сигнатура и таблица `pos/ref/alt/class` остаются в объекте/RDS
  (`haplotype_signature_map`, `signature_id`, `signature_variants`);
  `haplotype_signature_lookup()` обратимо переводит метка <-> сигнатура.
  График использует компактные подписи (`S01 G AS_alt 0.35 n=247`) и рисует
  все варианты окна на строках групп (SNP, insertion, deletion, MNP, complex
  с разными формами/цветами) плюс компактную дорожку позиций; реальные
  соевые таблицы SNP-only, indel/MNP/complex покрыты фикстурами.
- Порядок хромосом и масштабы контекста: `chromosome_levels()`/
  `chromosome_factor()` дают естественный locale-независимый порядок
  (1,2,...,20; Chr1..Chr10; ChrC,ChrM,X; затем scaffold'ы; wheat
  chr1A..chr7D,chrUn), ideogram facet сортируется этим фактором, а RDS/golden
  rht остаётся тем же. Контекстные варианты и матрица гаплотипов переведены
  на категориальные колонки по геномной позиции с короткими подписями
  (`-145 bp G>T`, `target C>A`, `+15.3 kb G>T`) и отдельной синей рамкой/
  заголовком; локальная карта праймеров имеет свою подписанную локальную ось
  и метаданные `tidymarkers_x_scopes` (local_genomic vs context_categorical),
  чтобы далёкие варианты не выглядели под COM-праймером.

- Сырые nearby-варианты из ALL-MERGED: GWASILIY
  `export_tidymarkers_nearby()`/`R/tidymarkers_nearby.R` извлекает окна
  target +/-150 bp из raw ALL-MERGED, убирает `<*>`, сохраняет
  SNP/indel/MNP/complex/multi-allelic с исходными аллелями, пересчитывает
  AF/AC/AN/NS на тех же 600 образцах, фазирует Beagle 5.5; реальный прогон:
  353 allele rows (320 SNP, 17 insertion, 16 deletion; 97 multiallelic; 222
  rare), 121 общий с king-контекстом и 232 nearby-only (190 rare, 97
  multiallelic), missingness 44.92% -> 0%; 29 ненаблюдаемых аллелей честно
  помечены (не выдуманы). Tidymarkers читает `nearby-*` при наличии
  (`context_window_bp=150`), сохраняет legacy `context-snps.tsv` для
  кандидатных аллелей вне окна; схема `@4` /
  `haplotype-context-signature@4`.
- Реальная аннотация генов/экзонов Wm82.a4.v1: экспортируемая
  `soybean_annotation()` парсит GFF3 один раз в кэш
  `marker_cache_dir()/annotation/soybean-Wm82-a4-v1-gff.rds`, валидирует
  сборку/координаты, маппит `Gm01..Gm20` -> `1..20`, строит гены/экзоны и
  nearest-gene fallback, сверяет locus-annotation/gene-functions/досье.
  Приёмка пишет `feature_*` provenance, `plot(m)` автоматически рисует
  реальные стрелки генов/экзонов и символ `Glyma.*` вместо `no feature
  annotation` (при отсутствии overlap — честная строка nearest gene/status).
  Рендеры из кэша: `protein_pct:L03` Glyma.15G160500,
  `yield_c_per_ha:L13` Glyma.17G022300, `yield_c_per_ha:L03`
  Glyma.08G254000; md5 `ad5b430eda06d8e5b5446888ab9ebc65`,
  `8b0ff58b2834154e8a82315e6956ea68`, `571c9b10e619009eb31477033de34d77`.
  Короткий caption `S01 = context signature (full map in
  marker$haplotype_signature_map)` и короткий заголовок context-панели.
### Удалено (архив `deprecated/`)

- Устаревший оркестратор `marker_design_panel()`, `marker_locus_crate()`,
  `marker_locus_dossier()`, их S3-методы, legacy-ветка
  `marker_crate(gwas = ...)`/`crate_legacy()`, старые тесты и dev-скрипты
  (`build-gwas-locus-crates.R`, `validation-panel-*.R`, `bench-kasp*.R`,
  `soybean-whole-genome.R`, `validation-benchmark.R`, `soybean-phasing.R`)
  перенесены в `deprecated/` (исключён из сборки, API, MCP и гейтов), символы
  внесены в `dev/deleted.yml`. Единственный вход дизайна — план-грамматика и
  слой приёмки handoff; новый soybean-слой не использует bowtie.
## 0.5.0 (2026-12-13)

Ломающий релиз A–F: грамматика плана — единственный вход, один геномный экран
на систему, а каждый химический ридаут читает слои avoid/traps/haplotypes.

### Добавлено

- Грамматика плана как единственный вход дизайна: `marker_plan()` +
  `marker_targets()` + `marker_tech()` + `marker_solve()`; отчёт
  (`$report`) несёт вердикт и причину, `$attempts` — каждую попытку.
- Один геномный экран на систему (ADR 0232): дешёвые гейты сначала, затем
  уникальные праймеры, один BLAST; счётчики `genome_screens`, `blast_calls`,
  `unique_primers`, `duplicates`, `dropped`, `dropped_primers`.
- Таблицы кандидатов живут в маркере: `pair_candidates` (пара, ампликон,
  дискриминация, статус гейтов, причина) и `com_candidates` (пул COM); гены
  гейтов берутся из реестра один раз, отклонённый кандидат остаётся с причиной.
  `system_suite()` выбирает по кандидату на аллель: сигнальные векторы обязаны
  различать аллели, затем худшее разделение, затем цена (бонус за общий COM);
  `sys$suite` несёт выбор и причину, `candidate_hits` — счётчики одного BLAST.
- `scheme_avoid_mode()`: каждая химия читает avoid-слой в своём ридауте
  (efficiency / fragment / presence / melt / size); слои avoid, traps и
  haplotypes доходят до каждой химии (ADR 0234).
- Всегда включённое измерение дизайна: `dev/profile-record.R` пишет
  `stages.csv`, `top.csv` и `counters.json` под
  `docs/metrics/profile/<date>-<label>/`; `dev/check-profile.R` требует такой
  артефакт у каждой speed-волны.
- Дифференциальное доказательство когорт и инварианты:
  `docs/metrics/af-evidence-2026-12-13.md`.

### Изменено

- `design_system()` строит один план на пару (аллель, химия), затем один
  экран на всю систему; `$screen` несёт счётчики, `$allele_matrix` — матрицу
  на химию.
- `screen_system()` возвращает `duplicates` (число вхождений праймера,
  снятых дедупликацией).
- `dev/omsk-kasp-repro.R` сообщает вердикт и причину плана; столбец `note`
  больше не равен снятому `marker_design_summary()`.
- `design_common_primers()` возвращает всех прошедших фильтры; KASP COM
  сохраняет внутреннюю границу 60 кандидатов, чтобы замороженная когорта
  осталась байт-в-байт (ADR 0232).

### Граф решений строится из исполняемого реестра гейтов (2026-12-13, ADR 0232)

`marker_decision_graph()` больше не рисует отдельную таблицу гейтов: его
gate-узлы — записи `marker_scheme_gates()`, которые исполняет
`marker_gates_run()` (в `screen_system()`). Узел несёт `name`, `class`
(`H`/`P`/`S`), `cost`, `stage` и человеческий `title`; `H` — физика (провал
значит, что ридаут не может работать), и именно `class == "H"` рисуется
жирным. Реестр полон для всех 17 схем: общие DNA-алфавит, длина >= 12 nt,
цель внутри ампликона и окно ампликона плюс 3'-база/смещение SNP/3'-окно/Tm
конкуренции (KASP), база варианта и основания экстензии (ASQ), сайт/счётчик
сайтов/дельты фрагментов/чистота праймеров (CAPS), внутренние цепи/3'-базы/
полосы/фланки (ARMS), melt-окно и dTm гомозигот (HRM), PAM/polyT/seed
(CRISPR), probe overlap/5'-G/G-run (TaqMan, dPCR), deltas/uniqueness/ceiling
(InDel-size), регионы/дистанции/димеры (LAMP), длина/гомополимер (RPA),
read distance/uniqueness (Sanger), 3'-adjacency (SNaPshot), мотив/uniqueness/
детекция (SSR), мутантная 3'-база/блокер (castPCR), размеры/димеры (duplex).
Предикат, которому не хватает поля, отвечает `unknown` с именем поля — никогда
не `pass`; всё, что требует генома или BLAST, остаётся поздней стадией.

### Движок раскладки графа решений обязателен (2026-12-13)

`marker_install_tools()` ставит вендорный движок (`.tools/elk`, `npm ci` из
lockfile, кэш npm переиспользуется) и проверяет установку запуском движка, а не
наличием каталога. Версии `ELK`, `ELK-libavoid` и `Node` входят в
`marker_engine_stamp()`, а хэш входов decision-артефакта включает версию
движка — деградировавшая раскладка не может тихо попасть в `docs/`.
`decision_render()` / `plot_decision_tree()` без движка падают с
`marker_layout_missing` (в сообщении — команда установки); прежняя «запасная»
раскладка остаётся только за явным `fallback = TRUE` и предупреждает.

### Удалено: старый вход и его шимы (2026-12-13, ADR 0233)

Обёртки, алиасы и «совместимые» флаги удалены, а не помечены deprecated: шима
нет. Всё, что делал старый вход, делает грамматика плана; удалённый символ
правится в том же коммите, а `Rscript dev/check-no-ghost.R` (шаг 2b3n в
`dev/check.R`) падает на любом его упоминании в живом дереве.

| Удалено | Замена |
|---|---|
| `design_arms_marker()`, `design_asq_marker()`, `design_caps_marker()`, `design_castpcr_marker()`, `design_crispr_marker()`, `design_dpcr_marker()`, `design_hrm_marker()`, `design_indel_size_marker()`, `design_lamp_marker()`, `design_lax_marker()`, `design_rpa_marker()`, `design_sanger_marker()`, `design_snapshot_marker()`, `design_ssr_marker()`, `design_taqman_marker()` | `marker_plan() + marker_targets() + marker_tech(schemes = "<химия>") + marker_solve()` |
| `design_auto_marker()`, `design_marker()` | `marker_plan() + marker_tech(schemes = c(...)) + marker_solve()`; победитель — `$report$scheme`, попытки — `$attempts` |
| `design_kasp_markers()` | один план на таблицу локусов: `marker_targets(loci)` + `marker_solve()`; вердикт — `evaluation_verdict(marker)` |
| `marker_design_summary()`, `as_marker_solved.marker_batch` | `marker_solve()$report` и `marker_design_checks()`: строка отчёта несёт `ok`/`cause`, проверки — свой вердикт |
| `avoid_schemes()`, `scheme_uses_avoid()`, отказ «Scheme X cannot use the plan's avoid set» | `scheme_avoid_mode()`: каждая химия читает слой в своём ридауте (ADR 0234); `design_system()$avoid_unread` остаётся в схеме и всегда пуст |
| `specificity_candidates=`, `pair_screen=`, `as_beam=` (в `kasp_options()` и `assemble_kasp_assay()`) | капов нет: точное отсечение — экран всего фронта, равного лидеру по тирам, и всех прошедших гейт пар; `chain$as_seed_screen` пишет, сколько посмотрено |
| `pick_target_snp(specificity_candidates =)` | seed-скан идёт по всем ранжированным кандидатам; `NA` в `seed_hits` значит «seed не построен», а не «не проверено» |
| `design_common_primers(n =)` | возвращает всех прошедших фильтры, отсортированных по `abs(com_tm - target_tm)` |
| `verdict_cause()`, `apply_trap_verdict()`, `check_search_cap()`, `avoid_unread_cause()` | внутренние части удалённого отчёта; политика ловушек живёт в `marker_apply_traps()` |

Полная миграция KASP-батча:

```r
# было
design_kasp_markers(genome, loci, traps = traps, trap_policy = "reject")

# стало
marker_plan(genome) +
  marker_targets(loci) +
  marker_tech(schemes = "kasp") +
  marker_traps(traps) +
  marker_trap_policy("reject") |>
  marker_solve()
```

- **Один геномный экран на систему (ADR 0232):** `screen_system()` сначала
  прогоняет дешёвые гейты по кандидатам, затем дедуплицирует праймеры по всей
  системе (все аллели и химии), делает один `pattern_hits_batch()` проход и
  строит из него продукты и оффтаргеты каждого маркера. Счётчики
  (`genome_screens`, `blast_calls`, `unique_primers`, `dropped`,
  `dropped_primers`) лежат в `design_system()$screen`; `print.marker_system()`
  печатает строку экрана. `system_specificity()` удалён, его место занял
  `screen_system()`. Тесты `test-screen-system.R`.

- **Гейт — запись с ценой (ADR 0232):** `marker_gate()` связывает имя, цену и
  предикат; `marker_gates_run()` спрашивает их от дешёвого к дорогому и
  останавливается на первом `fail`/`unknown`, а `unknown` никогда не считается
  пропуском. `marker_solve()` читает `plan$gates` до запуска дизайнеров.
  Химия регистрирует только свои предикаты (`caps`: сайт и фрагменты; `hrm`:
  dTm; `arms`: внутренние размеры; `kasp`: концевой base и stabiliser), общие
  `presence`/`size`/`melt` добавлены всем. Тесты `test-marker-gate.R`.

- **Праймер — значение (ADR 0232):** `primer_record()` возвращает GC, Tm,
  шпильку, 3'-концевой dG, гомодимер, run и палиндром, а при переданном
  `genome` — ещё и hit-таблицу. Значения кэшируются по (sequence, conditions),
  hits — по (sequence, chromosome, параметры поиска). Дизайнеры читают их из
  записи и больше не вызывают `primer_thermo()`, `dimer_thermo()`,
  `has_palindrome()` или `primer_hit_table()` напрямую. Тесты
  `test-primer-record.R`.

- **Кейс-архив литературы (ADR 0231):** `inst/extdata/case_archive.csv`,
  `case_alleles.csv` и `case_published_primers.csv` расширяют слой доказательств
  полями `genome` (вид + сборка), `region`, `alleles` и `published_primers`.
  `case_build()` собирает опубликованную тройку через
  `assemble_primer_assay()`, проектирует тот же набор аллелей через
  `design_system()` и записывает три вердикта: `published_ok`, `in_silico_ok`
  и `redesigned_ok`. Частичный кейс называет недостающее поле и не
  запускается; abstract-only кейс перечислен и не запускается. Согласие
  пишется в `dev/out/case-agreement.csv` с подозреваемым полем при
  расхождении; объект — `dev/out/case-<id>.rds`. Тесты
  `test-case-archive.R`.

- **Система отчитывается по каждой паре «аллель × химия»:** `design_system()`
  больше не останавливает лестницу на первой успешной химии. Каждый
  запрошенный `scheme` решается на каждой аллели, а `system` содержит одну
  строку на пару с `ok`, `verdict` и `cause`; запрошенная химия, которую
  задача или `avoid` не допускают, остаётся строкой с причиной, а не исчезает.
  Матрица «аллель × рука» теперь список матриц по химиям: у KASP свои
  `REF`/`ALT_*` и COM, у CAPS — своя пара F/R; матрица одной химии не содержит
  колонок другой. `ref_arm`, `com` и `shared_com` именованы химией, а
  `matrix_notes` говорит, почему матрица пуста. Тесты `test-design-system.R`.
- **Пустой `avoid` больше не блокирует химию:** после среза по цели остаётся
  таблица на 0 строк, а не `NULL`; проверка «есть что читать» смотрит на
  `nrow()`. Плюс конечный `max_footprint_variants` больше не отбрасывает
  кандидата с неоцененным `n_var = NA`, поэтому capped и uncapped прогоны
  совпадают на одном локусе (ADR 0101). Тесты `test-design-system.R`.

- **Система ищет всю объявленную область и все её хромосомы (ADR 0230):**
  `normalise_system_alleles()` больше не требует одну хромосому и одну
  позицию: каждая строка аллеля несёт свои `chrom/pos/ref/alt`, а
  `design_system()` строит по одной биаллельной цели на каждый `alt` и
  передаёт многохромосомный набор в `marker_solve()`. `marker_plan(region =)`
  принимает `GRanges` или таблицу с несколькими интервалами;
  `region_targets()` берёт варианты из любого из них, пропускает строки
  `ref == alt` (это референсный аллель, а не вариант) и отказывает пустой
  области классом `marker_region_empty`. `design_system()` снова передаёт
  область в план решения: цели аллелей — подмножество кандидатов области, а
  остальные кандидаты возвращаются в `region_results`. `avoid` применяется
  только к строкам своей хромосомы; чужие строки перечислены в
  `avoid_skipped`, а химии, чья цель не читает `avoid`, — в `avoid_unread`.
  `system` несёт `chrom/pos/ref/alt` каждой аллели. Тесты
  `test-region-targets.R`.
- **Матрица аллель × рука строится по шаблонным AS-праймерам:** KASP-праймер
  несёт намеренную стабилизирующую замену, поэтому точный virtual PCR
  отправленного праймера не даёт продукта; матрица пересобирает AS-праймер
  через `make_as_primer()` на окне каждой аллели и даёт диагональ «REF-рука на
  референсе, ALT-рука на своём аллеле». Тест `test-region-targets.R`.

- **Молчаливые пропуски закрыты (волна 2026-12-12 #3):** `marker_design_at()`
  больше не отбрасывает knob, которого дизайнер не объявляет: дизайнер с `...`
  получает его целиком, а дизайнер без `...` отказывает по имени классом
  `marker_unused_knob`; `solve_one()` и `design_auto_marker()` передают только
  принятые имена и пишут остальные в `attempts$unsupported`/`tried$unsupported`,
  поэтому knob не исчезает без следа. Тест `test-silent-drops.R`.
- **Набор `avoid` — это объявленная способность химии:** `scheme_uses_avoid()`
  отвечает, читает ли дизайнер `avoid` в своей цели (KASP-семейство, ASQ,
  duplex); `solve_one()` передаёт его только такой химии, а явно названную
  неспособную схему отвергает классом `marker_avoid_unsupported`. Схемы,
  выбранные лестницей по умолчанию, пропускаются с причиной `the avoid set is
  not represented by this chemistry` в `attempts`, а поле `$avoid_used` на
  маркере отделяет вход от утверждения, что он прочитан. Тест
  `test-silent-drops.R`.
- **Слой ловушек у не-KASP химии записан, а не потерян:** `marker_apply_traps()`
  на маркере без `$assay` больше не возвращает объект молча: он ставит
  `$trap_scope`, `$trap_n`, `$trap_note` и поле `$trap_unrepresented` класса
  `marker_unrepresented_input` (`represented = FALSE`, класс маркера, сколько
  копий), поэтому отчёт видит, что объявленный слой не был проверен. Тест
  `test-silent-drops.R`.
- **`design_system()` не теряет `context$avoid`:** avoid-набор из контекста
  сливается с avoid-набором, выведенным из аллелей (`bind_rows`), и входит в
  цель каждого целевого аллеля; `provenance$avoid_source` говорит
  `alleles + context`. Тест `test-silent-drops.R`.
- **Терминалы спрашивают всю цепочку:** `marker_export()`, `marker_plot()`
  (план), `marker_explain()`, `system_graph()` и `marker_crate()` вызывают
  `chain_require()`; первые два несут цепочку в `solved.rds` и подписи, explain
  и graph — атрибутом `chain`, крейт пишет `dossier.csv` и манифест. Неизвестная
  запись — ошибка `marker_unrepresented_input`, а не тишина; `terminals_judge()`
  больше не объявляет пустую строку `<terminal>::` для терминала без исключений
  (нулевой `paste0()`). Тесты `test-silent-drops.R`, `test-chain.R`.
- **Слои разделены: вид цели, химия и пресет — разные вещи (волна 2026-12-12
  #3):** `snp`, `indel`, `multi` и `lax` больше не химии и не входят в
  `marker_schemes()`/перечисления схем. Вид цели (`kind = "substitution"` или
  `"indel"`) выводится из длин `ref`/`alt`, хранится в `marker_targets()`/плане
  и читается любой химией; `kasp` — химия, `design_system()` — многоаллельный
  случай, `marker_tech(preset = "lax")` — прежняя релаксированная лестница.
  Старые id остались устаревшими алиасами: предупреждают один раз и
  разворачиваются в `(kasp, kind, preset)`. Тест `test-scheme-separation.R`.

- **Семейство `design_*_marker` — deprecated, публичный вход один:** все
  `design_*_marker()` (включая `design_auto_marker()`, `design_marker()` и батч
  `design_kasp_markers()`) помечены `lifecycle::deprecate_warn()` с указанием
  `marker_plan() + marker_tech() + marker_solve()` и переведены в
  `user_facing = FALSE`; вызов по-прежнему проектирует маркер. Внутренние
  вызывающие (`marker_solve()`, `design_markers()`,
  `design_marker_batch()`) ходят в недепрекированные движки
  `design_<scheme>_marker_engine`, поэтому план-грамматика предупреждение не
  печатает. Примеры переведены на план-грамматику или закрыты `\dontrun{}`.
- **Настройки вместо флагов (ADR 0229 §9):** `kasp_options()` собирает и
  проверяет весь грид `assemble_kasp_assay()`, а `kasp_design(genome, snp,
  context, options, ...)` и `kasp_assemble(genome, snp, primers, options)`
  читают его; для AS-дизайна то же делают `as_options()` и `as_design()`.
  Старые `assemble_kasp_assay()` и `design_as_primers()` сохранены и делегируют
  новой паре, поэтому их вызовы и примеры не меняются. Новые записи — швы
  реестра (`user_facing = FALSE`, ADR 0225), у каждой не больше восьми
  формалов.
- **Примеры — часть контракта чистых скриптов:** `dev/examples.yml` и
  `dev/check-examples-clean.R` (шаг `2b2b` в `dev/check.R`) проверяют
  `man/*.Rd` и `vignettes/*.Rmd` теми же правилами, что `dev/scripts.yml`:
  никакого `tidymarkers:::` без строки в реестре, литеральный олиго только как
  объявленная фикстура, никаких subprocess-движков, запись только в
  `tempfile()`/`tempdir()`, а пример-скрипт (20+ строк кода) несёт шапку
  `#  <файл>  --  <цель>` и строку `Run:`. Стейл-исключение — провал.
  Примеры `pick_target_snp()` и `specificity_seed()` читают 8 kb демо-регион
  в память, поэтому больше не требуют BLAST-индекса.
- **Мокрые вызовы KASP импортируются, панель пока не валидирована:**
  `marker_calls_import()` читает `plate/sample/marker/call`, а
  `marker_validation_report()` даёт call rate и concordance на маркер и плату;
  `validated` требует call rate, truth и отсутствия расходящегося вызова;
  `validation` называет состояние. Для 86 спроектированных ассов вызовов нет,
  поэтому 0 validated и назван точный missing input. Артефакт
  `docs/metrics/t-wet-validation-2026-12-10.md`.
- **53-локусная фикстура проверена end to end:** fail-fast, `PRIMER_SANITY`, лестница схем и LD-прокси прогнаны на фикстуре (не программной панели) Wm82.a4.v1: `48 designed / 5 failed / 0 no_sequence` за `1865.8 s` и 50 скринов, 346 вердиктов `(локус, схема)`, 11 отказов физического гейта за 0 скринов; таблицы воспроизводятся байт в байт из трёх CSV. Артефакт `docs/metrics/t-fixture-stress-2026-12-10.md`.
- **Оценка якоря RPA — read-only:** решение оператора (ADR 0227) оставляет `rpa_anchor_score()` отдельным выходом и не добавляет строку в `rpa_variant_gate()`/`marker_criteria()`; 216 строк и десять колонок критериев не тронуты, тест фиксирует поверхность. Артефакт `docs/metrics/t-zv185-readonly-2026-12-10.md`.
- **§Current work под гейтом:** `dev/check-docs.R` сравнивает пулиты `AGENTS.md` §Current work с открытыми строками `ROADMAP.md` и печатает `current-work: <ID> ...` на каждое расхождение, поэтому закрытый id больше не может остаться в разделе; `panel_design_primers()` переведён в `user_facing = FALSE` по ADR 0225. Артефакт `docs/metrics/t-current-work-gate-2026-12-10.md`.
- **Цена панели по реакциям:** `optimize_panel()` возвращает `n_reactions` и `cost_components` (`assays` + `reactions`), а `cost` теперь `sum(selected$cost) + n_reactions * reaction_cost` (`reaction_cost = 1` по умолчанию), поэтому план из 19 лунок не может отчитаться ценой плана из 6; `n_pots` и нумерация pots не тронуты.
- **Одно окно KASP:** `marker_amplicon_window("kasp")` и `specificity_policy("kasp")$amplicon` читают `KASP_SNP_LIMITS$amplicon` (`50–150`), то же окно, что у дефолта `assemble_kasp_assay()`, поэтому продукт `100–150 bp` больше не проходит дизайнер и падает на гейте; `hrm`/`castpcr` сохраняют `50–100`. Артефакт `docs/metrics/nt02-close-f3-2026-12-10.md`.
- **Причина отказа называет предпосылку:** `solve_one()` сохраняет последнее сообщение дизайнера, вернувшего `NULL`, вместо обёртки `it may have errored`; `panel_reason_code()` получил `no_index`, `no_blast_db` и `gate_failed`, поэтому строка ledger различает локус без дизайна и геном без индекса. Артефакт `docs/metrics/f-panel-yield-ledger-2-2026-12-10.md`.
- **Причина отказа локуса как код:** `panel_design_primers()` возвращает `design$reason_code` и `reason_counts` (`no_sequence`, `short_flank`, `no_inner_primer`, `no_tetra_set`, `no_outer_pair`, `budget_exceeded`, `error`), поэтому 27 отказов панели 53 считаются по гейту (23 inner / 3 tetra / 1 outer / 0 no_sequence), а `no_sequence` значит только отсутствие последовательности в фикстуре. Артефакт `docs/metrics/panel-l02-inner-primer-2026-12-10.md`.
- **Бюджет локуса — часы, а не замер:** `design_as_primers(max_seconds_per_locus)` держит дедлайн внутри дизайнера (срезы DECIPHER-батча, проверка перед картой 3'-стабильности) и поднимает `marker_locus_timeout`; `panel_design_primers()` записывает его статусом `timeout` (прежний `budget_exceeded`), отличным от `failed`, а бюджет доходит до дизайнера только там, где объявлен (`design_arms_marker()`, `marker_design_at()`), поэтому `unused argument` не возникает. Артефакт `docs/metrics/f-budget-vocab-2026-12-10.md`.
- **Лестница химий на локус:** `panel_design_primers()` больше не считает локус провальным после ARMS. Каждый локус проходит `plan_schemes()`/`solve_one()` по всем схемам в порядке стоимости, статус `failed` теперь значит «все схемы вернули вердикт и LD-прокси на `ld_min` не найден», а новый статус бюджета отделён от `failed` (`max_seconds_per_locus`, по умолчанию `21600 s`; F-BUDGET-VOCAB переименовал его из `budget_exceeded` в `timeout`). Артефакт `docs/metrics/panel-chemistry-ladder-2026-12-10.md`.
- **Fail-fast по умолчанию:** `select_flanking_pair()` объявляет fail-fast политикой (`max_alternatives` ограничен `KASP_CONFIRM_WALK` = 8, `Inf` не принимается), флаг `skip_on_failure` удалён, четыре вызывающих (`arms`, `caps`, `indel_size`, `sanger`) больше не передают переопределений — новый вызывающий наследует поведение без аргумента.
- **Физический гейт до ПЦР:** `primer_sanity_gate()` (`PRIMER_SANITY`: длина 15–35, Tm 35–75 °C, GC 0.15–0.85, гомополимер ≥ `max_run` при `KASP_LIMITS$max_run`) отклоняет кандидата до `pair_screen_ok()` и до любого экрана генома и называет гейт; кандидат с Tm 99 стоит ноль экранов.
- **Мемоизация экрана пары:** `pair_screen_ok()` кэшируется в `genome$cache` по `(family, forward, reverse, target)`, поэтому повторный проход лестницы не платит за тот же экран.

### `marker_design_checks()` отвечает на `marker_doomed` (2026-12-09)

- **Класс изменения: контракт выхода.** `marker_design_checks()` читает
  `marker_doomed` до выбора схемы и возвращает одну строку
  `criterion = "doomed"`, `status = "fail"`, с `$reason` в `detail` и
  `$stage` в `stage`. Раньше вызов падал с `Unknown marker scheme doomed`:
  схема бралась из имени класса.
- **Инвариант:** `evaluation_verdict(marker_design_checks(x))` для
  `marker_doomed` — `"doomed"`, а не `"unknown"`.
- **Тесты:** `test-criteria.R` — «a doomed target is one explicit row with
  its reason, not an unknown scheme».

### Пустой набор ловушек — «не проверено», а не «чисто» (2026-12-09)

- **Класс изменения: контракт выхода.** `design_kasp_markers()` и отчёт
  `marker_solve()` добавляют `trap_scope` (`unchecked` / `empty` / `target` /
  `plan`), `trap_n` (число копий) и `trap_hits_n`. Объявленный набор из нуля
  копий даёт `trap_scope = "empty"` и переводит `pass`/`warn` в `unknown` с
  `reason_kind = "trap_empty"`; прежний `fail` сохраняется.
- **Инвариант:** при `nrow(traps) == 0` ни один путь не возвращает `target`
  или `plan`. `marker_design_summary()` печатает `trap_scope`, `trap_n` и
  `trap_hits_n`, поэтому «0 попаданий» больше нельзя прочитать как «чисто».
- **Тесты:** `test-trap-empty.R`; обновлены схемы отчёта и пустой ветки
  `test-crate-traps.R`/`test-competitive-homologs.R`.
- **Метрики:** `docs/metrics/t-trap-empty-2026-12-09.md`.

### Вердикт батча называет причину (2026-12-09)

- **Класс изменения: контракт выхода.** `design_kasp_markers()` добавляет две
  колонки в конец отчёта: `reason` (строка) и `reason_kind` (`checks` /
  `unevaluated` / `build_warning` / `trap` / `offtarget`). Предупреждение
  сборки повышает `pass` до `warn`, но остаётся `build_warning` с
  `n_fail = 0`, а не выглядит проваленной проверкой.
- **Инвариант:** `verdict != "pass"` ⇒ непустой `reason`; `checks`/`offtarget`
  ⇒ `n_fail > 0`; `build_warning` ⇒ `n_fail = 0` и текст предупреждения в
  `reason`; `unevaluated` ⇒ `n_unknown > 0`; `trap` ⇒ в `reason` есть
  `homolog trap`.
- **Изменение для `error`/`doomed`:** раньше `n_fail`/`n_unknown` были `NA`,
  теперь `0`/`1` и `reason_kind = "unevaluated"` — это одна невыполненная
  проверка, а не провал.
- **Новое:** `marker_design_summary(report)` — tidy-таблица `marker`, `verdict`,
  `n_fail`, `n_unknown`, `reason_kind`, `reason` для отчётов.
- **Тесты:** `test-verdict-reason.R` — предупреждение сборки, проваленная
  проверка, ловушка, смешанный батч с `error`, `pass` без причины;
  инвариант проверяется на каждой строке.
- **Метрики:** `docs/metrics/t-verdict-reason-2026-12-09.md`.

### Панель без праймеров: one-pot статус и дизайн праймеров (2026-12-09)

- **Класс изменения: контракт и новые данные.** `optimize_panel()` теперь
  возвращает `screen` (`"structural"`/`"cross_dimer"`) и `n_primers`;
  `one_pot_ready` истинно только при `proven && screen == "cross_dimer"`.
  Структурный прогон больше не читается как готовая панель, даже когда
  `proven = TRUE`.
- **Мост к скрину:** `panel_design_primers(panel, genome, flank = 300,
  on_failure = c("stop", "collect"))` проектирует `design_arms_marker()` по
  каждому локусу кандидатной панели и возвращает `assays` с list-column
  `primers`, плюс `design` со статусами `designed`/`failed`/`no_sequence` и их
  счётчики. Локус без хромосомы или фланка — `no_sequence`, а не «чистая
  панель».
- **Fail-fast:** дефолт `on_failure = "stop"` останавливает прогон на первом
  локусе без ассея, с локусом, конкретной причиной и счётчиками; `"collect"`
  продолжает только по явному запросу. Каждый локус печатает строку
  `locus i/n status=... reason=... s=...`, поэтому систематическая
  невозможность видна на первом локусе, а не через 53 × ~35 с.
- **Метрики:** `docs/metrics/t-panel-primers-2026-12-09.md` — прогон
  `optimize_panel()` до (structural) и после (cross_dimer) на панели
  `panel_from_gwas()`; число реакций, цена и пары, которые разводит
  кросс-димер.

### Минимальный one-pot набор и цена (2026-12-08)

- **Класс изменения: новое решение панели.** `optimize_panel()` выбирает по
  одному ассею на локус, раскладывает выбранные ассеи по one-pot группам
  (`max_markers = 4` по умолчанию) и минимизирует число реакций, затем цену,
  затем число ассеев. Критерий совместимости — тот же `one_pot_matrix()`,
  что у `marker_one_pot()`: Tm-размах ≤3 C, зазор ампликонов ≥10 bp,
  уникальный канал; список `primers` добавляет кросс-димерный скрин.
- **Точность:** поиск — ветвление с границей, а не жадный проход. Бюджет
  `max_nodes` детерминирован; при исчерпании возвращается лучший найденный
  набор с `proven = FALSE`, без заявки на оптимум.
- **Выход:** `selected`, `pots`, `alternatives`, `uncovered`, `infeasible`,
  `cost`, `n_pots`, `coverage`, `proven`, `nodes`. Альтернативы показывают
  цену замены и сохранение/рост числа реакций; непокрытые локусы не
  отбрасываются молча.
- **Метрики:** синтетика — 1 реакция, цена 7 (brute-force совпал); Omsk —
  14/51 локусов покрыты (37 без ассеев), 9 реакций, цена 14, `proven=TRUE`.
  `docs/metrics/t-optimize-panel-2026-12-08.md`.
- **Тесты:** `test-optimize-panel.R` — 43 проверки: точный оптимум на
  синтетике, инвариантность к порядку строк, повторная проверка каждой
  группы публичной матрицей, `uncovered`/`infeasible`, кросс-димер,
  `max_nodes`, фикстура Omsk.

### Хвост репетитивного праймера: cap на расширенном скрине (2026-12-08)

- **Класс изменения: поведение отбора (узкий путь).** `pattern_hits_batch()`
  и `in_silico_pcr_pool()` принимают `max_hits`; расширенный скрин
  `assemble_kasp_assay()` (когда верхние `pair_screen` пары не дали чистой)
  сканирует с `PCR_SCREEN_HIT_CAP = 100`. Пара, чей праймер упёрся в cap,
  получает пустую таблицу продуктов и `attr "capped"`, и скрин отвечает
  `"pcr"` до сборки продуктов; из усечённого набора продукты не строятся.
  Конечный cap — `-k`, не `-m`; позиции отчёта настоящие.
- **Не ослаблено:** радиус 2, допуск мисматчей, `-a` только при `Inf`;
  первый проход и финальные сканы выбранной пробы остаются без cap.
- **Метрики:** хвост `SPRING_6D_147714965_C_T` 115.1 → 111.2 с изолированно,
  92.0 с в 4-шардовой раскладке; отчёт расширенного батча 548 670 → 74 632
  попадания; 35/35 примечаний и 51/51 вердиктов совпали; самый длинный шард
  12.1 мин. `docs/metrics/t-pcr-tail-fix-2026-12-08.md`.
- **Тесты:** `test-specificity-pcr-gate.R` — capped-пара и отказ
  неиндексированного пути.
### GWAS handoff читается в панель-кандидат (2026-12-08)

- **Класс изменения: новый ingest-интерфейс.** `panel_from_gwas()` читает
  G-KASP-EXPORT (`tidymarkers/g-kasp-export@1`) из TSV/CSV или data frame,
  проверяет обязательные поля и возвращает `marker_panel_candidates`:
  `candidates`, `excluded`, `filters`, `provenance` (путь, SHA-256, байты,
  счётчики) и `schema`.
- **Схема:** обязательны `locus`, `trait`, `chrom`, `pos`, `ref`, `alt`, `maf`,
  `effect`, `se`, `build`, `provenance`; `index_snp`, `p`, `nearest_gene`,
  `tier` опциональны. Строка с плохой позицией/аллелем, MAF вне `[0, 0.5]`,
  неположительным `se`, дублем локуса или `index_snp`, спорящим с
  `pos`/`ref`/`alt`, отклоняется с номером строки и полем.
- **Фильтры:** `min_maf`, `min_effect` (по модулю), `loci`, `chrom`; ни одна
  отброшенная строка не теряется — она попадает в `excluded` с причиной.
- **Фикстура:** 53 локуса из `GWASILIY/results/tables/gwas-loci.tsv`; тест
  `test-panel-from-gwas.R` (62 проверки). Метрики:
  `docs/metrics/t-panel-gwas-2026-12-08.md`.

### CI-хвост T-PCR-TAIL-FIX: неиндексированный путь и лимит ядер (2026-12-09)

- **Класс изменения: исправление регрессии узкого пути.** Cap расширенного
  скрина применяется только при наличии bowtie-индекса; на
  `Biostrings::DNAStringSet` скрин остаётся `Inf`. Иначе
  `pattern_hits_batch()` падал на конечном cap, `run_screen()` глотал ошибку,
  и каждая пара расширенного прохода читалась как `"clean"`.
- **Лимит ядер:** `bowtie_index_workers()` уважает `_R_CHECK_LIMIT_CORES_`
  (≤2 форка), иначе `R CMD check` падает на `3 simultaneous processes spawned`.
- **Тесты выровнены с pair-level семантикой T-PCR-GATE-PERF:**
  `test-selection.R` — точная копия праймера без продукта считается в строке
  off-target, но не doom-ит пару; M5 invariant пинит измеренный COM `102` bp
  (24-mer), прежний `77` bp был до гейта. На `309f8c13` старые ожидания падали
  так же — это не регрессия cap.
- **Проверки:** invariants 152 pass / 1 skip (13 мин 41 с), selection 376
  pass, genome-index 100 pass под `_R_CHECK_LIMIT_CORES_=TRUE`. CI на
  `2ad409b0` — run 48172618691, `success` (PR #4).

### Ловушки привязаны к цели, linkage fallback их проверяет (2026-12-08)

- **Класс изменения: поведение отбора + схема отчёта.** `marker_traps()`
  принимает прежний общий `homolog_set` (ключ `"*"`) либо named list или
  таблицу с `target_id`; `marker_apply_traps()` выбирает набор по id цели,
  иначе `"*"`, и пишет `trap_scope = target|plan|unchecked`. Цель без набора
  и без `"*"` видима как `unchecked`, а не как чистая.
- **Linkage fallback:** `marker_crate_policy(allow_linked_targets = TRUE)`
  проверяет ловушки именно linked-цели: `reject` блокирует замену с причиной
  `linkage_trap_blocked`, `penalise` оставляет `warn`, `report` только
  записывает попадание. Ловушка lead-цели не reject-ит linked и наоборот.
- **Без нового слоя:** `region` остаётся строками целей и LD-границами
  `marker_crate_policy()`; `design_kasp_markers(traps = ...)` — глобальная
  обёртка, байт-в-байт совпадающая с одноцелевым планом по trap-условию.
- **Метрики:** `docs/metrics/t-target-traps-2026-12-08.md`; тесты
  `test-crate-traps.R` (27), `test-competitive-homologs.R` (55),
  `test-crate*` (483).

### Гейт PCR по мисматчам вместо точного счёта (2026-12-08)

- **Класс изменения: поведение отбора.** Второй проход
  (`pair_screen_ok()`, `run_screen()` в `assemble_kasp_assay()`) больше не
  считает продукты точным сканом. Новый внутренний `pcr_gate()` ищет пару на
  радиусе 1–2 (bowtie1-индекс, если он есть у `marker_genome`), взвешивает
  каждое попадание политикой химии и пропускает ровно один допустимый
  продукт в окне ампликона, накрывающий целевой локус. Второй допустимый
  продукт — провал, даже при лучшем счёте; попадания радиуса 2 вне допуска
  остаются в отчёте как near-off-target.
- **Удалён exact-only фильтр:** предварительный скан отдельных праймеров на
  точные копии и вердикт `"exact"` убраны. Следствие: праймер со вторым
  точным сайтом, который не спаривается в продукт, больше не бракует пару.
  На TAIR10 это меняет вердикт `ENSVATH01332998` с провала на дизайн
  (`tests/testthat/test-plan.R`).
- **Окно продукта:** `pair_screen_ok()` принимает `family`; сборка KASP
  передаёт свои `limits$amplicon` (50–150 bp), HRM и ARMS — свои семейства.
- **Метрики:** `docs/metrics/night-t02-pcr-2026-12-08.md`; гейт — 16 с на
  пару на 14.7 Gb wheat, 51 локус Omsk пере-подобраны.

### Хвост репетитивного праймера: 858 → 354 с, панель не меняется (2026-12-08)

- **Класс изменения: производительность, вердикты не меняются.**
  `pattern_hits_bowtie()` собирал попадания по одному через
  `c(ir, IRanges(pos, width))`, то есть заново валидировал весь S4-объект на
  каждом хите; на репетитивном праймере это 58% времени локуса. Теперь одна
  сборка на ячейку (паттерн × хром) через `split()` и один
  `IRanges(starts, width)`; порядок стартов сохранён. Пустые ячейки делят один
  прототип вместо 1638 объектов. `-k`, `-a` и допуск мисматчей не тронуты.
- **Следствие:** батч `pattern_hits_batch` 20.91 → 6.10 с, хвостовой локус
  `SPRING_6D_147714965_C_T` 858 → 115 с изолированно и 354 с под 4 шардами;
  когорта 51 локуса 3030.7 → 2381.9 с, wall 20.3 → 12.6 мин, вердикты и
  примечания 51/51 идентичны. Хвост в панель не входит: репетитивность, которая
  стоит времени, валит строку off-target (26 из 26 таких локусов — `warn`).
- **Метрики:** `docs/metrics/t-pcr-tail-audit-2026-12-08.md`, CSV когорты и
  агрегат профиля рядом.

### Гейт PCR: ≤60 с/локус на 14.7 Gb (2026-12-08)

- **Класс изменения: производительность, вердикты не меняются.** Скан
  per-chromosome bowtie-индекса (21 файл, ~0.75 Гб каждый) идёт через
  ограниченный fork-пул (`bowtie_index_workers()`, по умолчанию 4, env
  `TIDYMARKERS_BOWTIE_WORKERS`), попадания по `(pattern, radius)` кешируются
  в сессии, а `pcr_gate()` сначала решает по целевой хромосоме: провал на ней
  не спасают остальные 20, поэтому ранний выход; проход по-прежнему сканирует
  весь геном (off-target продукт может быть на любой хромосоме).
- **Следствие:** 51 локус Omsk на 4 шардах укладываются в 30 минут, медиана
  ≤60 с/локус; `n_products`/`n_near_off` раннего провала считают только
  целевую хромосому (диагностика, не вердикт).
- **Метрики:** `docs/metrics/t-pcr-gate-perf-2026-12-08.md` и
  `docs/metrics/t-pcr-gate-perf-2026-12-08.csv`.

### Публичный API — это грамматика плана (2026-12-07)

- **Класс изменения: ломающее сужение аргументов + новые предупреждения
  `lifecycle`.** Публичный дизайн-вход — `marker_plan()` + `marker_solve()`;
  per-scheme `design_*_marker()`, `assemble_kasp_assay()`,
  `assemble_primer_assay()`, `marker_locus_crate()` и `marker_design_panel()`
  остаются экспортированными, но помечены внутренними в
  `docs/user-api-surface.csv`. Политика крейта вынесена из
  `marker_targets()` в новый слой `marker_crate_policy(
  allow_linked_targets, ld_min, maf_min, dossier)`.
- **Удалены аргументы:** `marker_targets(type = )` (тип выводится из аллелей),
  `pick_target_snp(variant_id = )`, `marker_genome_index(verify = )`
  (проверка теперь по умолчанию), `kasp_mix_recipe(as_uM =, com_uM =)` —
  заменены на `working_uM = c(AS1 =, AS2 =, COM =)`;
  `marker_phase_locus(beagle =, java =, threads =)` — заменены на
  `phasing = list(...)`.
- **Мягко устарели с предупреждением:** `design_marker()` →
  `design_auto_marker()`, `write_kasp_results()` → `write_marker_results()`,
  legacy-вызов `marker_crate(gwas, dossier, genome)` → `marker_crate(plan)`.
  Флаги ловушек `design_kasp_markers()` и аргумент `calibrated` внутреннего
  `criterion_tbl()` остаются устаревшими только в документации (ADR 0224:
  предупреждение попало бы в колонку `note` вердикта).
- **Новый гейт:** `dev/check-api-size.R` требует не больше 8 аргументов у
  каждого экспорта с `user_facing = TRUE`; решение — ADR 0225, метрики —
  `docs/metrics/t-api-migration-2026-12-07.md`.
- **Полный гейт:** доля man-страниц с исполняемым примером поднята с 0.786
  до 0.8047 (`primer_thermo()`, `fold_amplicon()`, вход
  `assemble_kasp_assay()`), а соль экспорта outcomes больше не вызывает
  `set.seed()` (рисуется через `withr::with_seed`, поток вызывающего не
  меняется). BiocCheck снова укладывается в allowlist.

### Слои грамматики для ловушек (2026-12-07)

- **Класс изменения: новый интерфейс, по умолчанию выключен; старые флаги
  сохранены.** `traps`, `trap_policy` и `trap_max_mismatch` переехали из
  аргументов `design_kasp_markers()` в два слоя плана:
  `marker_plan(genome) + marker_traps(traps, max_mismatch) +
  marker_trap_policy("reject" | "penalise" | "report")`. Слои построены на
  существующих `marker_layer()` и `+.marker_plan`; имена утверждены ADR 0224.
  `design_kasp_markers(traps = ...)` остаётся обёрткой с прежними восемью
  аргументами, а `marker_solve()` применяет те же слои на plan-native пути.
  `traps = NULL` (по умолчанию) оставляет прежний вердикт.
- Проверка: слой и обёртка дают один вердикт на Omsk 51 и KASP 60;
  `docs/metrics/t-grammar-dsl-2026-12-07.md`.

### Competitive homologs: ловушки для полиплоидного дизайна (2026-12-07)

- **Класс изменения: новый интерфейс, по умолчанию выключен.**
  `competitive_homologs(target, genome, max_homologs = 50, min_identity = 0.9,
  method = c("minimap2", "blast", "kmer"))` ищет гомеологов A/B/D и паралогов,
  возвращает `homolog_set` с последовательностями, координатами, identity,
  `source` и `build`; собственная копия таргета исключена. `design_kasp_markers(
  ..., traps = homologs, trap_policy = c("reject", "penalise", "report"))`
  отбраковывает (`fail`), штрафует (`pass` → `warn`) или только записывает в
  `note` праймер, севший на ловушку с ≤ `trap_max_mismatch` (по умолчанию 1)
  мисматчами. `traps = NULL` оставляет прежний результат без изменений.
- Проверка: синтетический таргет + три гомолога — праймер с попаданием
  отбраковывается, пустой набор ловушек не меняет вердикт;
  `docs/metrics/t-competitive-homologs-2026-12-07.md`.


### Полиплоидные ловушки пшеницы: 51 локус Omsk (2026-12-07)

- **Класс изменения: анализ, API без изменений.** `competitive_homologs()` и
  `homolog_trap_hits()` применены к 51 локусу Omsk в `ASM4025681v2`.
  Bowtie1-префильтр по 31-мерам ограничивает поиск минутами, затем
  `competitive_homologs(method = "kmer")` подтверждает и дедуплицирует
  кандидатов. 7 локусов несут 9 ловушек; 19 локусов экранировано, 13
  попаданий на 3 локусах. Итог: 5 `fail`, 34 `warn`, 8 `unknown`, 4 `pass`,
  **0 `pass` при найденном binding**. Отчёт:
  `docs/metrics/t-polyploid-traps-2026-12-07.md`.


### Точный off-target всех трёх KASP-праймеров — фильтр отбора (2026-12-07)

- **Класс изменения: поведение отбора.** Праймер с более чем одним точным
  (0 мисматчей) совпадением в геноме больше не может войти в проходящий
  ассей. Экран пары проверяет `AS_ref`, `AS_alt` и общий `COM` (раньше —
  только AS), а `ot_obs()` в проверках считает все три, поэтому multi-copy
  `COM` больше не прячется за `pass`. Если ни одна прошедшая гейты пара не
  свободна от такого праймера, локус возвращается `fail` с причиной, а не
  warned-победителем; пара с чистыми праймерами, но вторым ПЦР-продуктом
  остаётся `warn`, никогда `pass`.
- Проверка: повторный дизайн 51 локуса Omsk на ASM4025681v2/bowtie1 —
  **0 pass с >1 exact hit** (16 pass, 1 warn, 5 unknown, 29 fail). Отчёт и
  координаты: `docs/metrics/t-offtarget-filter-2026-12-07.md`.


### Уборка дерева: 57 внутренних помощников больше не экспортируются (2026-12-07)

- **Класс изменения: публичная поверхность, не поведение.** 57 функций с
  `user_facing = FALSE` убраны из `NAMESPACE` (224 → 167 экспортов): read-side
  `marker_chunk()`, слой rprimer без стадии, обвязка движков и индексов,
  провенанс/ингест, рендерер решения, шаблоны данных. Ни одна не названа в
  виньетках, `README.md`, MCP-реестре или сценариях; все остаются внутренними
  и вызываются как прежде.
- `snp_template()` остаётся экспортом: его вызывает документированный
  пример `assemble_primer_assay()`.
- У неэкспортируемых тем снят `@examples` (50 блоков, 49 `man/*.Rd`): примеры
  идут без `:::`, поэтому `R CMD check` их не исполнит. Контракт держат
  тесты; ни один тест не удалён.
- 11 помощников, которые называют только тесты, зарегистрированы в
  `dev/dead.yml` с причиной. Дублирующихся тел >20 строк — 0. Отчёт:
  `docs/metrics/t-housekeeping-2026-12-07.md`.

### HRM для последнего набора, который KASP/CAPS не чинят (2026-12-07)

- **Класс изменения: рецепт волны, не код пакета.** В панели T3 после
  R2-T.13 оставались два набора, где 6-мер сидел в фиксированном
  праймер-каркасе CAPS. `dev/panel-hrm-fallback.R` даёт им HRM: у ассея нет
  аллель-специфичного праймера, генотип читается по кривой плавления
  короткого (50–100 bp) ампликона. Пара обязана пройти
  `primer_set_compatibility()`, ПЦР — дать ровно 1 продукт, off-target
  хитов ≤ 1 на праймер, а `hrm_resolvability()` — быть `resolvable`.
  Дизайн идёт по тем же 4 кб окнам панели; гейты и умолчания не двигались.
- Проверка: покрытие панели **57/59 → 58/59** наборов со screen-clean
  ассеем. Закрыт `all:PC4@intercept:L01` (HRM, 100 bp, A/G, средний dTm
  0.649 °C; дублирующая строка `PC4@slope` — тот же набор). strict-реакции
  exact остаются 21: плавление идёт отдельной пробиркой, полное покрытие —
  21 + 2 CAPS + 1 HRM = 24 пробирки. Остаток — 1 набор
  (`PC2@intercept`): биморфизм C/T resolvable, но HRM-дизайнер не находит
  короткую пару в окне GC/Tm на AT-богатых флангах. Отчёт:
  `docs/metrics/roadmap-2026-12-07-r2t14.md`.

### CAPS/dCAPS для двух наборов, которые KASP не чинит (2026-12-07)

- **Класс изменения: рецепт волны, не код пакета.** В панели T3 после
  R2-T.12 четыре набора не проходили собственный primer screen, а палиндром
  сидел в общей части аллельных AS-праймеров. `dev/panel-caps-fallback.R`
  даёт им другой класс ассея: CAPS/dCAPS без аллель-специфичных праймеров.
  Дизайн идёт по 4 кб окнам панели (акцессия из `index_snp`, а не сборка a2 —
  на a2 основание в `chr:bp` совпало с REF лишь у 1 из 4 локусов), пара
  обязана пройти `primer_set_compatibility()`, ПЦР — дать ровно 1 продукт
  (0 мисматчей для CAPS, 1 для dCAPS), off-target хитов ≤ 1 на праймер.
  Гейты панели и умолчания пакета не двигались.
- Проверка: покрытие панели **55/59 → 57/59** наборов со screen-clean
  ассеем. Закрыты `all:PC2@slope:L01` (CAPS CviBI, 384 bp) и
  `all:PC9@ilr2:L01` (CAPS AccB2I, 1125 bp), оба без ослабления гейтов
  дизайнера и с 1 продуктом. strict-реакции exact остаются 21: рестрикция
  идёт после ПЦР отдельной пробиркой, поэтому полное покрытие — 21 + 2
  пробирки. Остаток — 2 набора (`PC2@intercept`, `PC4@intercept`): 6-мер
  сидит в фиксированном праймер-каркасе CAPS, а не в отсутствии сайта, так
  что нужен другой класс химии. Отчёт:
  `docs/metrics/roadmap-2026-12-07-r2t13.md`.

### Внутренний стабилизирующий мисматч для палиндромного AS-6-мера (2026-12-06)

- **Класс изменения: новый дизайн-приём, только как последний резерв.**
  `marker_as_candidates(stab_ats =)` и
  `assemble_kasp_assay(as_stab_ats = c(NA, 2L, 3L))`: если лучший pick не
  чист по трио, функция один раз перезапускает себя с позициями мисматча
  2..12. Это единственный способ разорвать 6-мер, который является
  собственным обратным комплементом (`GAATTC`): `has_palindrome()` его не
  видит, а политика ARMS `-3/-2` не может поставить мисматч внутрь 6-мера.
  Ретрай принимается, только когда его трио проходит `trio_screen_clean()`;
  грязный ретрай отбрасывается, чтобы не заменить рабочий дизайн на
  структурно сломанный (на когорте он терял `plant_m` chr18:55607067 G>A).
  Дефолтная сетка идёт первой, поэтому уже чистые локусы не меняются.
  Гейты не двигались.
- Проверка: панель T3 после R2-T.8, **47/59 → 52/59** ассеев проходят
  self+cross, strict-реакции **29 → 24** (−5, −17.2 %, greedy = exact,
  минимум доказан), одиночек 12 → 7, 5 наборов починены, ни один не
  потерян. Когорта 60 (`BENCH_LOCAL=1`): **43/120 → 45/120** (`default`
  21 → 22, `plant_m` 22 → 23), потерь нет. Остаток — 7 наборов: COM–COM
  self run у PC14/PC8/PC9, пол дискриминации у PC4, окно Tm у PC6, длины
  35–36 у PC2@intercept:L01 и локус без AS. Отчёт:
  `docs/metrics/roadmap-2026-12-06-r2t9.md`.

### Широкая сетка стабилизирующего мисматча AS (2026-12-06, R2-T.11)

- **Класс изменения: поведение дизайнера.** Ретрай R2-T.9 (шаг R2-T.10 в
  ROADMAP — другой, COM-пул) для грязного трио ограничивал внутренний стабилизирующий мисматч AS-праймера окном 2..12 от
  3'-конца; `design_as_primers()` умеет любую позицию до 5'-предпоследнего
  основания. Теперь `assemble_kasp_assay()` пробует
  `c(NA, 2:(min(as_lengths) - 1L))`. `NA` остаётся первым, поэтому набор,
  чистый без мисматча, не меняется, а ретрай по-прежнему один. Гейты панели
  (а)–(г) не двигались.
- COM-рычаг (внутренний мисматч в выбранном COM-праймере) отвергнут:
  `primer_set_compatibility()` такой набор пропускает, но
  `assay_pcr_products()` сеет ПЦР только с совпадающим COM и даёт 0 продуктов.
- Проверка: панель T3 после R2-T.9, **52/59 → 54/59** ассеев проходят
  self+cross, strict-реакции **24 → 23** (−1, greedy = exact, минимум
  доказан), групп 17 → 18, одиночек 7 → 5, починены
  `all:PC6@intercept:L01` и `all:PC8@intercept:L01`, ни один не потерян.
  Оба новых набора дают 1 продукт на ref и 0 на alt. Остаток — 5 наборов с
  палиндромом, который одиночный мисматч не ломает, и один непроектируемый.
  Отчёт: `docs/metrics/roadmap-2026-12-06-r2t11.md`.

### Шире окно кандидатов волны панели (2026-12-06)

- **Класс изменения: рецепт волны, не код пакета.** `dev/panel-redesign.R`
  пробует профили `default` → `plant_m` → `wide` (`as_lengths`/`com_lengths`
  16:36, `com_gaps` 8:250, `as_beam = 64`) и принимает первый набор,
  проходящий `primer_set_compatibility()` и отличный от исходного; раньше
  скрипт останавливался на `default`, даже если тот давал грязный набор.
  Гейты панели и поведение пакета не менялись.
- Проверка: панель T3 после R2-T.7, **45/59 → 47/59** ассеев проходят
  self+cross, strict-реакции **30 → 29** (−1, greedy = exact), групп
  16 → 17, одиночек 14 → 12, 2 набора починены (`all:PC10@ilr2:L02`,
  `shared:PC10@intercept:L01`), ни один не потерян. Остаток — 12 наборов;
  у 11 палиндром в общей части аллельных AS-праймеров, окно длин его не
  убирает, поэтому следующий шаг — другой класс дизайна. Отчёт:
  `docs/metrics/roadmap-2026-12-06-r2t8.md`.

### Луч AS-размещений доходит до чистого трио (2026-12-06)

- **Класс изменения: исправление дизайна.** `as_beam` документирован как
  «the first clean pairing wins», но `tier0` (мультиплекс-чистота трио) —
  ранг, а не гейт: цикл луча останавливался на первом `pick$best`, который
  бывает и у грязного трио, поэтому `as_beam` 8/32/128 не влияли ни на что.
  Теперь первый pick остаётся запасным, луч идёт до
  `pick$best$tier0 > 0`. Гейты не двигались; где чистого трио в луче нет,
  поведение прежнее. Волна передаёт `as_beam = 32L` только профилю `default`
  в `dev/panel-redesign.R`; default пакета остаётся `8L`.
- Проверка: панель T3 после R2-T.6, **42/59 → 45/59** ассеев проходят
  self+cross, strict-реакции **31 → 30** (−1, точный минимум 30), групп
  14 → 16, одиночек 17 → 14, 3 набора починены, ни один не потерян. Когорта
  60 локусов: итог 43/120 не изменился, но `default` 20 → 21,
  `plant_m` 23 → 22 — два локуса потеряли pass там, где чистый трио требует
  релаксации `gate_tm`, один его получил; вариант «только pick без релаксации
  гейтов» отвергнут (20/21). Отчёт: `docs/metrics/roadmap-2026-12-06-r2t7.md`.

### Мультиплекс-чистая пара AS+COM важнее палиндрома (2026-12-06)

- **Класс изменения: исправление дизайна.** `KASP_TIERS_PAIR` получил
  `tier0 = "multiplex screen (AS + COM self/cross run)"`: трио AS_ref+AS_alt+COM,
  проходящее тот же экран, что `primer_set_compatibility()` (self run ≤ 5,
  cross run < 6), выигрывает у нечистого. Пул остаётся
  палиндром-чистым: инвертированный повтор — жёсткий `fail` приёмки, поэтому
  tier0 ранжирует только внутри него. Гейты не двигались; где чистых трио
  нет, порядок прежний. Вариант «чистое палиндромное трио важнее» отвергнут:
  он давал 33 → 28, но терял один pass когорты (23 → 22).
- Проверка: панель T3 после R2-T.4, **40/59 → 42/59** ассеев проходят
  self+cross, strict-реакции **33 → 31** (−2, −6.1 %, точный минимум 31),
  одиночки 19 → 17, 2 набора починены, ни один не потерян; когорта 60
  локусов без изменений (`default` 20, `plant_m` 23). Отчёт:
  `docs/metrics/roadmap-2026-12-06-r2t6.md`.

### Чистая AS-пара важнее дискриминации (2026-12-05)

- **Класс изменения: исправление дизайна.** В `KASP_TIERS_AS` добавлен
  `tier0 = "self-complementarity (AS pair)"`, в `grade_as_candidates()` —
  `tier0 = .data$m_selfcomp` перед дискриминацией. Если в пуле есть AS-пара с
  self-complementary run ≤ 5 bp, она выигрывает у run 6; если чистой пары нет,
  порядок прежний и мягкий пол −1 по-прежнему допускает 6, поэтому новых
  `doomed` нет. Планка `gate_as_selfcomp` не двигалась — это предпочтение
  внутри уже прошедших гейт кандидатов (Wang 2025, правило ≤ 5 bp).
- Проверка: панель T3 после R2-T.2, **35/59 → 40/59** ассеев проходят
  self+cross, strict-реакции **36 → 33** (−3, −8.3 %), 5 наборов починены,
  ни один не потерян; когорта 60 локусов без изменений (`default` 20,
  `plant_m` 23). Отчёт: `docs/metrics/roadmap-2026-12-05-r2t4.md`.

### AS-стадия гейтит self-complement собственного праймера (2026-12-05)

- **Класс изменения: исправление дизайна.** У AS-стадии не было гейта на
  self-complement: `gate_structure` пары смотрит только COM-праймер, а
  joint-pool проверка `primer_set_compatibility(max_selfcomp = 5)` объявляла
  правило, которое дизайнер не применял при выборе. Выбранный `AS_ref` мог
  иметь run 10 bp, и `design_lax_marker()` возвращал `warn` вместо чистого
  набора (последнее падение `test-lax.R`). Добавлен `gate_as_selfcomp` с планкой
  `DUPLEX_MAX_SELFCOMP` (5 bp, Wang 2025) — тот же констант, что у
  duplex-стадии и joint-pool; unknown считается провалом (ADR 0217). Гейт
  мягкий: лестница может опустить его до run 6 bp, но не дальше, и тратит его
  раньше 3'-wobble; совместный пул по-прежнему требует 5 bp. ADR 0223
  (с поправкой 2026-12-05).
- Проверка: `pass 116 / fail 1` → `pass 117 / fail 0` в `test-lax.R`; когорта
  60 локусов `dev/bench-kasp-success.R` (`BENCH_LOCAL=1`): `default` 21 → 20
  pass, `plant_m` 23 → 23, oracle без изменений. Отчёт:
  `docs/metrics/roadmap-2026-12-05.md`.

### Лестница релаксации больше не поднимает планку по чужой строке (2026-12-05)

- **Класс изменения: исправление дизайна.** `select_with_ladder()` релаксировал
  мягкий гейт до максимального margin по всем строкам, включая отвалившиеся по
  другому гейту. После калибровки COM-длин пара с хорошим Tm, но плохим
  footprint задавала планку, footprint-чистые пары не дотягивали, и stage `pair`
  оставался без кандидата: `design_lax_marker()` отдавал `pool = NULL` и
  `test-lax.R` падал 11 раз. Теперь планка считается по строкам, проходящим
  остальные гейты; если таких нет, мягкий гейт уступает до своего floor.
- Проверка: `pass 106 / fail 11` → `pass 116 / fail 1` в `test-lax.R`; два
  теста на оба правила в `test-selection.R`; наследованная краснота остальных
  файлов не выросла. Отчёт: `docs/metrics/roadmap-2026-12-05.md`.

### Полногеномная приёмка Omsk идёт через bowtie-индекс (2026-12-04)

- **Класс изменения: поведение скана.** `pattern_hits_batch()` при
  `max_mismatch = 0` и прикреплённом `bowtie_index` берёт позиционные
  попадания из индекса, а не читает хромосому целиком: IUPAC-паттерн
  раскрывается в конкретные последовательности (потолок 512), запрос идёт
  без обратной нити, интервалы те же `IRanges`. Без индекса,
  `Rbowtie` или при радиусе > 0 работает прежний Biostrings-путь.
- 51 SNP Omsk на полном геноме: 8 pass / 34 warn / 3 fail / 6 unknown,
  медиана 26.9 с/локус после первого; шесть дизайн-этапных pass понижены до
  warn. Отчёт: `docs/metrics/wave-omsk-2026-12-04.md`.

### Crate стал терминальным шагом плана (2026-12-01)

- **Класс изменения: API.** `marker_crate(plan, run = NULL, dir, created, ...)`
  больше не принимает GWAS/досье/геном и политику: он только решает план и
  экспортирует crate; `write_marker_crate(plan, run, dir)` пишет crate из уже
  решённого прогона. Политика переехала в слои:
  `marker_targets(allow_linked_targets, ld_min, maf_min, dossier)` и
  `marker_tech(schemes)`.
- Старая сигнатура `marker_crate(gwas, dossier, genome, ...)` осталась
  deprecated-обёрткой: строит план с прежними дефолтами (`chemistries =
  "kasp"`, без MAF/LD-порога и linked-ретрая) и предупреждает. Policy-флаги,
  переданные в новый `marker_crate()`, отклоняются с указанием слоя.
- Тесты: `tests/testthat/test-crate-plan.R` — дефолтный KASP/lead, политика
  только через план, opt-in linked-ретрай, отказ конфликтующему `run`, и
  эквивалент Omsk-скрипта (прямой `design_kasp_markers()` против
  plan-native crate). Отчёт: `docs/metrics/crate-api-2026-12-01.md`.

### Гейт примеров без движка зеленеет без таблицы исключений (2026-12-01)

- **Класс изменения: гейт.** Шесть примеров дизайна/QC (`assemble_primer_assay`,
  `design_lamp_marker`, `design_rpa_marker`, `design_snapshot_marker`,
  `marker_tubes`, `primer_set_compatibility`) больше не доходят до
  OligoArrayAux: путь дизайна спрашивает `engine_has("duplex_dg", engines)` и без
  движка берёт `internal_duplex_dg()`/`internal_hairpin_dg()`. Таблица
  `tolerated` в `dev/check-examples-noengine.R` стала пустой; `stale_tolerated()`
  остался, поэтому вернувшееся имя валит гейт по имени (ZV270).
- Замер: `Rscript dev/check-examples-noengine.R` печатает
  `ok all 220 examples run without OligoArrayAux`; примеры отвечают значениями
  (`primer_set_compatibility` даёт `dg` −3.36/−3.09/−1.56), а не `NA`. Закрывает
  ZV262 без `\dontrun{}`.

### Omsk KASP: профиль SNP, честный off-target и QC входа (2026-12-01)

- **Класс изменения: поведение дизайна.** `assemble_kasp_assay()` по умолчанию
  использует `KASP_SNP_LIMITS` — KASP-профиль для AT-rich фланков растений:
  ампликон 50–150 bp, AS Tm 52–64 °C, COM Tm 55–66 °C, GC 0.30–0.70,
  гомополимер ≤ 4. Публичный `KASP_LIMITS` (EasyKASP 50–100 bp, 0.40–0.60)
  не изменён и продолжает обслуживать TaqMan/castPCR/snapshot/plot.
- Кандидаты расширены: AS 18–30 nt, COM 18–30 nt, зазор 18–120 bp, beam 8.
  На 51 SNP Omsk: было 0 pass / 13 warn / 6 error / 31 fail, стало 14 pass /
  26 warn / 8 unknown / 3 fail на мини-геномах; три оставшихся fail —
  действительно AT-rich или 3'-аллельные (`docs/metrics/omsk-kasp-2026-12-01.md`).
- **Специфичность не ослаблена.** Точный off-target теперь считается только по
  AS-праймеру: общий COM, совпавший с гомеологом, не убивает пару. Решает
  виртуальная ПЦР пары (REF = 1 продукт, ALT = 0); `min_disc = 0.5` и класс
  3'-мисматча не менялись.
- **QC входа.** `assemble_kasp_assay()` отказывает строке, чей REF не совпал с
  основанием сборки; комплемент получает отдельную ошибку «reverse strand».
- **Скорость.** Кэш целых хромосом ограничен
  `options(tidymarkers.genome_cache_max = 1.5e8)`: 700 Mb хромосомы пшеницы
  больше не оседают в RAM. Убран отдельный exact-hit проход по COM.
- CAPS/dCAPS для трёх оставшихся локусов — диагностика вне политики:
  `WINTER_6B_29158734` (AhaIII) и `WINTER_5A_520727140` (dCAPS Afa16RI);
  `SPRING_5B_31677522` не имеет сайта. LD-прокси не считались: генотипов нет.

### Pair-стадия KASP перебирает AS-размещения, COM-окно берётся из профиля (2026-12-01)

- **Класс изменения: поведение выбора.** `assemble_kasp_assay()` больше не
  женит единственное «лучшее» AS-размещение с COM-праймером: pair-стадия
  проходит по ранжированным выжившим (`KASP_AS_BEAM = 3L`), пропускает
  размещение, для которого COM-поиск пуст, и берёт первое, чей pair-гейт
  пройден. Гриди-пик на верхней границе Tm-окна делал `COM Tm >= AS Tm`
  неразрешимым, и локус уходил в `doomed` при живом втором размещении.
- `design_common_primers()` получает `min_gc`/`max_gc` профиля, зажатые в
  `limits$gc` (`clamp_gc()`), вместо жёстких 0.40–0.60. AS-поиск оставлен
  широким намеренно: зажим к окну приёмки удаляет единственное pair-able
  размещение at-rich локуса и превращает medium-риск в `doomed`.
- Замер на той же кохорте 60 SNP: `plant_m` 9 → 15 (25.0%), `plant_l` 5 → 10,
  `default` 4 (без изменений: зажим AS дал бы 5-й локус ценой doom'а),
  oracle 23/60 (38.3%), панель отобранных локусов `plant_m` 15/23 (65.2%);
  абляция beam=1 даёт `plant_m` 8. 80–90% на случайных SNP недостижимы —
  контрфакт и причины в `docs/metrics/kasp-optimization-2026-12-01.md`;
  пороги специфичности не двигались.
- Полный локальный набор зеленеет: `inst/extdata/soybean_worked_panel_kasp_gates.csv`
  пересобран генератором (полоса `discrimination` 0.4 при `min_disc` 0.5 и текст
  лимита менялись раньше, фикстура — нет), а сравнение backend'ов в
  `test-batch.R` идёт через `batch_payload()`, а не по адресу графа решения и
  случайному `myid`: с новым pair-узлом решение стало десятым, и прежнее
  `expect_equal()` сравнивало идентификаторы сборки.


> Записи до 2026-12-01 и релизы 0.3.0 и старше перенесены в
> [`docs/news-archive-2026.md`](docs/news-archive-2026.md).

## 0.4.0

### Переименование: `tidykasp` → `tidymarkers`, API `kasp_*` → `marker_*`

- **Ломающее переименование пакета.** Пакет давно шире «просто KASP» (20 химий,
  маркер-агностичный слой §X). Имя пакета `tidykasp` → **`tidymarkers`**; домен
  переводов `R-tidykasp` → `R-tidymarkers` (msgid'ы обновлены синхронно — все переводы
  сохранены); URL/CITATION/бейджи обновлены.
- **Маркер-агностичный API.** Функции без KASP-специфики обобщены `kasp_*` → `marker_*`
  (`kasp_plan()`→`marker_plan()`, `kasp_solve`→`marker_solve`, `kasp_tubes`,
  `kasp_context`, `kasp_criteria`, `kasp_design_checks`, `kasp_schemes`, `kasp_genome`,
  `kasp_chunk`, `kasp_example`, …); S3-классы `kasp_*` → `marker_*`
  (`kasp_assay`→`marker_assay`, …). **KASP-специфичное оставлено:** `assemble_kasp_assay()`,`design_kasp_markers()`, `kasp_mix_recipe()`, константы `KASP_*`. Алиасов старых имён
  нет — пакет < 1.0 и экспериментальный (см. §Y0 роадмапа).
- Файлы схем/инфраструктуры: `R/kasp_*.R` → `R/marker_*.R`.
- Кэш переехал в `tools::R_user_dir("tidymarkers")` (старый кэш осиротел; геном и
  индексы скачаются заново).

### Y3 (начато): специфичность — политика технологии, «нет чистой пары → нет маркера»

- **Политика специфичности** `marker_specificity()` (`KASP_SPECIFICITY_MODES`:
  `unique` | `homeolog-aware` | `multicopy` | `off`); по умолчанию `multicopy`
  (**терпимо**: лишний продукт предупреждается, не фатален — «не действовать с ноги»;
  берётся из `scheme_def_<scheme>()$specificity`, если задана).
- **`assemble_kasp_assay(on_offtarget=)`**: для схем со **строгой** политикой
  (`unique`/`homeolog-aware`, `KASP_SPECIFICITY_STRICT`) маркер, чья ведущая пара не
  проходит геномный скрин (off-target точный хит, второй продукт in-silico PCR,
  инвертированный повтор), больше **не возвращается** — цель **думится с причиной**
  (`marker_doomed`). Терпимые (`multicopy`/`off`) сохраняют предупреждённого лидера
  (qPCR/FISH и легитимно мультикопийные локусы). Остальное из §Y3 — дальше.

### Биологическая корректность и чистка схем

- **LAMP:** B3 строится по минус-цепи, а FIP — как `F1c + F2` (5' плечо —
  обратный комплемент). Раньше B3 и 5' плечо FIP были в плюс-ориентации, поэтому
  внешняя пара не амплифицировала, а F1-петля не могла замкнуться.
  Добавлены регрессионные тесты на ориентацию и 3'-конец FIP.
- **TaqMan / dPCR:** зонд обязан лежать между 3'-концами праймеров (а не просто
  внутри ампликона); уникальность проверяется и для REF-, и для ALT-зонда
  (ALT-специфичный сайт учитывается в контексте ALT-аллеля).
- **SNaPshot:** праймер удлинения ограничен внутренней областью ампликона.
- **RPA:** зонд ограничен внутренней областью; релаксация THF/FQ-геометрии
  честно попадает в `relaxed`.
- **CRISPR-Dx:** специфичность спейсера (нет off-target протоспейсера) — жёсткий
  гейт и больше не релаксируется; преамплификация ограничена RPA (два праймера —
  не LAMP).
- **Классы проверок:** AS/COM Tm и GC перенесены в аллель-специфичный класс;
  не-KASP схемы больше не оцениваются по отсутствующим у них AS/COM олиго.
  castPCR (мутант-специфичный, без REF-праймера) больше не наследует KASP
  `as`-проверки.
- **Тесты сжаты:** общий `snp_fixture()`, `kasp_primers()`, `expect_kasp_core_dag()`;
  удалены копии one-SNP фикстуры, `rand_seq()` и дубль `KASP_UNGATED_STEM`.

### i18n: каталог догнан до источника

- Долг закрыт: `po/R-tidymarkers.pot` перегенерирован (`po_extract`), `.po` синхронизирован
  (`msgmerge`), 51 запись допереведена/исправлена (fuzzy от `msgmerge` переписаны);
  `msgfmt --statistics` = **203**, 0 fuzzy/untranslated; `.mo` перекомпилирован.
