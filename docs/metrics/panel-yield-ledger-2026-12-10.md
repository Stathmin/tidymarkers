# PANEL-YIELD-LEDGER: выход панели из 53 локусов — одна таблица, одна команда, один гейт (2026-12-10)

Задача закрывает цепочку `F-PANEL53-*` и тайминговую цепочку `F2`: каждая из
них измеряла одну грань одного дефекта — полный выход панели не был записан
одним замером, поэтому следующий пункт заново пересказывал предыдущий.
Здесь 53 строки, команда, которая их воспроизводит, и гейт, который не даёт
опубликовать устаревшее число.

Ветка `panel-yield-ledger-2026-12-10` от `main`. Модель детерминированная: R,
без LLM и без внешнего сервиса.

## 1. Замер

Вход — отгружаемая панель `tests/testthat/fixtures/gwas/g-kasp-export.tsv`
(53 локуса),
геном Wm82.a4.v1
(`/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna`),
`flank = 300`, `on_failure = "collect"`, один локус на процесс через
`dev/panel-primers-shard.R`; срезы собраны `dev/panel-primers-collect.R`.
Драйвер печатает `locus i/n <locus> status=<s> reason=<...> s=<...>`, а строка
`screens` — число геномных in-silico ПЦР, выполненных на локус.

Запись замера — `docs/metrics/panel-yield-ledger-2026-12-10.csv`
(колонки `locus,status,reason_code,reason,seconds,screens`).

fixture sha256: 90012c937c2acad0b3d7255f5d620a7e91e654e20771f560ca6130e94aaed8a2
ledger csv sha256: 4eb6916f3765a63dff5420a2e718bea5785b7ef1b995847f5a6be6c9b1de7d59

Команда воспроизведения таблицы на чистом checkout:

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/panel-yield-ledger.R
```

Она читает CSV, сверяет его sha256 с записанным в `dev/panel-yield-ledger.R`,
и перезаписывает регион между маркерами `ledger:start` / `ledger:end`.
Повторный запуск не меняет ни байта (`--check` это проверяет, `--table`
печатает регион).

<!-- ledger:start -->
Measured 53 loci: 48 designed, 5 failed, 0 no_sequence; total locus
wall time 2345.6 s, worst locus 110.2 s.

| locus | status | reason_code | seconds | screens | failure reason (driver) |
|---|---|---|---:|---:|---|
| `all:days_flowering_end_to_ripening_start:L01` | designed | designed | 31.1 | 1 | — |
| `all:days_flowering_end_to_ripening_start:L02` | designed | designed | 28.0 | 2 | — |
| `all:days_flowering_end_to_ripening_start:L03` | designed | designed | 55.9 | 1 | — |
| `all:growing_period_days:L01` | designed | designed | 52.0 | 1 | — |
| `all:growing_period_days:L02` | designed | designed | 55.9 | 1 | — |
| `all:growing_period_days:L03` | designed | designed | 33.4 | 0 | — |
| `all:growing_period_days:L04` | designed | designed | 29.0 | 1 | — |
| `all:growing_period_days:L05` | designed | designed | 31.6 | 0 | — |
| `all:oil_pct:L01` | designed | designed | 48.8 | 1 | — |
| `all:oil_pct:L02` | designed | designed | 29.4 | 0 | — |
| `all:oil_pct:L03` | designed | designed | 24.8 | 1 | — |
| `all:oil_pct:L04` | designed | designed | 35.8 | 1 | — |
| `all:oil_pct:L05` | designed | designed | 44.7 | 1 | — |
| `all:oil_pct:L06` | designed | designed | 47.1 | 1 | — |
| `all:oil_pct:L07` | designed | designed | 54.4 | 1 | — |
| `all:plant_height_cm:L01` | designed | designed | 53.9 | 1 | — |
| `all:plant_height_cm:L02` | designed | designed | 28.1 | 2 | — |
| `all:plant_height_cm:L03` | designed | designed | 49.7 | 1 | — |
| `all:plant_height_cm:L04` | designed | designed | 58.3 | 1 | — |
| `all:plant_height_cm:L05` | failed | no_index | 24.1 | 0 | all 18 schemes exhausted |
| `all:plant_height_cm:L06` | designed | designed | 30.6 | 1 | — |
| `all:plant_height_cm:L07` | designed | designed | 50.2 | 1 | — |
| `all:plant_height_cm:L08` | designed | designed | 51.5 | 1 | — |
| `all:plant_height_cm:L09` | designed | designed | 52.1 | 1 | — |
| `all:plant_height_cm:L10` | designed | designed | 50.5 | 1 | — |
| `all:productivity_g_per_plant:L01` | designed | designed | 52.2 | 1 | — |
| `all:productivity_g_per_plant:L02` | designed | designed | 52.4 | 1 | — |
| `all:productivity_g_per_plant:L03` | designed | designed | 52.0 | 1 | — |
| `all:productivity_g_per_plant:L04` | designed | designed | 47.4 | 1 | — |
| `all:protein_pct:L01` | designed | designed | 43.5 | 0 | — |
| `all:protein_pct:L02` | designed | designed | 47.4 | 1 | — |
| `all:protein_pct:L03` | designed | designed | 49.3 | 1 | — |
| `all:protein_pct:L04` | designed | designed | 37.0 | 0 | — |
| `all:protein_pct:L05` | designed | designed | 54.5 | 1 | — |
| `all:thousand_seed_weight_g:L01` | designed | designed | 44.8 | 1 | — |
| `all:thousand_seed_weight_g:L02` | failed | no_index | 26.6 | 0 | all 18 schemes exhausted |
| `shared:days_flowering_end_to_ripening_start:L01` | designed | designed | 31.2 | 2 | — |
| `shared:days_flowering_end_to_ripening_start:L02` | designed | designed | 27.0 | 1 | — |
| `shared:days_flowering_end_to_ripening_start:L03` | designed | designed | 56.9 | 1 | — |
| `shared:growing_period_days:L01` | designed | designed | 24.4 | 1 | — |
| `shared:growing_period_days:L02` | designed | designed | 53.4 | 1 | — |
| `shared:growing_period_days:L03` | failed | no_index | 110.2 | 3 | all 18 schemes exhausted |
| `shared:oil_pct:L01` | designed | designed | 24.3 | 1 | — |
| `shared:plant_height_cm:L01` | designed | designed | 39.5 | 2 | — |
| `shared:plant_height_cm:L02` | failed | no_index | 27.8 | 0 | all 18 schemes exhausted |
| `shared:plant_height_cm:L03` | designed | designed | 49.8 | 1 | — |
| `shared:plant_height_cm:L04` | designed | designed | 54.0 | 1 | — |
| `shared:productivity_g_per_plant:L01` | designed | designed | 54.5 | 1 | — |
| `shared:productivity_g_per_plant:L02` | designed | designed | 50.5 | 1 | — |
| `shared:protein_pct:L01` | designed | designed | 47.9 | 1 | — |
| `shared:protein_pct:L02` | designed | designed | 52.2 | 1 | — |
| `shared:protein_pct:L03` | designed | designed | 53.7 | 1 | — |
| `shared:thousand_seed_weight_g:L01` | failed | no_index | 30.3 | 0 | all 18 schemes exhausted |

### Appendix A. Failure reasons verbatim

The driver's `reason` for every `failed` locus, unchanged from the ledger CSV.

#### `all:plant_height_cm:L05`

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; arms: No tetra-primer set cleared even the relaxed constraints.; caps: No natural or primer-introduced (dCAPS) restriction marker here.; castpcr: No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; taqman: No short flanking primer pair passed the Tm/GC filters for TaqMan.; indel_size: Not an InDel size polymorphism: `ref` and `alt` are the same length.; ssr: No flanking pair passed the SSR gates (windows, variability, one product).; snapshot: No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; dpcr: No hydrolysis probe passed the composition/Tm filters for dPCR.; lamp: No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; rpa: No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; crispr: No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; sanger: No flanking pair kept the variant clear of both read starts for Sanger.; indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the GC/Tm filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; No candidate passed the physical primer sanity gate (homopolymer).; No tetra-primer set cleared even the relaxed constraints.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No short flanking primer pair passed the Tm/GC filters for TaqMan.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

#### `all:thousand_seed_weight_g:L02`

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; arms: An inner primer is missing on one strand.; caps: No natural or primer-introduced (dCAPS) restriction marker here.; castpcr: No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; taqman: No composition- and position-clean hydrolysis probe passed the filters.; indel_size: Not an InDel size polymorphism: `ref` and `alt` are the same length.; ssr: No flanking pair passed the SSR gates (windows, variability, one product).; snapshot: No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; dpcr: No hydrolysis probe passed the composition/Tm filters for dPCR.; lamp: No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; rpa: No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; crispr: No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; sanger: No flanking pair kept the variant clear of both read starts for Sanger.; indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the homopolymer/SSR filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No composition- and position-clean hydrolysis probe passed the filters.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

#### `shared:growing_period_days:L03`

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; arms: An inner primer is missing on one strand.; caps: No natural or primer-introduced (dCAPS) restriction marker here.; castpcr: No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; taqman: No short flanking primer pair passed the Tm/GC filters for TaqMan.; indel_size: Not an InDel size polymorphism: `ref` and `alt` are the same length.; ssr: No flanking pair passed the SSR gates (windows, variability, one product).; snapshot: The SNaPshot candidate failed a hard gate (extension placement, composition or
uniqueness).; dpcr: No flanking primer pair passed the Tm/GC filters for dPCR.; lamp: No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; rpa: No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; crispr: No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; sanger: No flanking pair kept the variant clear of both read starts for Sanger.; indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the GC/Tm filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No short flanking primer pair passed the Tm/GC filters for TaqMan.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; The SNaPshot candidate failed a hard gate (extension placement, composition or
uniqueness).; No flanking primer pair passed the Tm/GC filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

#### `shared:plant_height_cm:L02`

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; arms: An inner primer is missing on one strand.; caps: No natural or primer-introduced (dCAPS) restriction marker here.; castpcr: No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; taqman: No composition- and position-clean hydrolysis probe passed the filters.; indel_size: Not an InDel size polymorphism: `ref` and `alt` are the same length.; ssr: No flanking pair passed the SSR gates (windows, variability, one product).; snapshot: No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; dpcr: No hydrolysis probe passed the composition/Tm filters for dPCR.; lamp: No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; rpa: No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; crispr: No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; sanger: No flanking pair kept the variant clear of both read starts for Sanger.; indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the GC/Tm filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No composition- and position-clean hydrolysis probe passed the filters.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

#### `shared:thousand_seed_weight_g:L01`

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; arms: An inner primer is missing on one strand.; caps: No natural or primer-introduced (dCAPS) restriction marker here.; castpcr: No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; taqman: No composition- and position-clean hydrolysis probe passed the filters.; indel_size: Not an InDel size polymorphism: `ref` and `alt` are the same length.; ssr: No flanking pair passed the SSR gates (windows, variability, one product).; snapshot: No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; dpcr: No hydrolysis probe passed the composition/Tm filters for dPCR.; lamp: No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; rpa: No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; crispr: No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; sanger: No flanking pair kept the variant clear of both read starts for Sanger.; indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the homopolymer/SSR filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No composition- and position-clean hydrolysis probe passed the filters.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

<!-- ledger:end -->

## 2. Бюджет на локус: честный ответ

**Измерено сейчас.** 53 локуса, суммарное настенное время дизайна 2345.6 s,
медиана 47.9 s, худший локус 110.2 s (`shared:growing_period_days:L03`,
3 геномных скрина, `failed`). Строка 46 (`shared:plant_height_cm:L03`),
которая стоила 12828.5 s, сейчас проектируется за 49.8 s при 1 скрине.

**Что стоило 12828.5 s.** Не зависание: `design_arms_marker()` перебирал
`6 × 8 × 8 = 384` кандидата, и каждый подтверждался геномным скрином ценой
≈33.4 s. 384 × 33.4 ≈ 12828 s. Второй худший вход — 1818.5 s на
`shared:productivity_g_per_plant:L01` — та же сетка без ограничения.
То есть цена определялась числом скринов, а не локусом.

**Какой бюджет нужен.** Два предела, оба на локус:

- **8 геномных скринов** — 2.7× измеренного максимума (3). Это предел,
  который реально режет патологию: до мемоизации строка 46 платила 384
  скрина; теперь внешняя пара подтверждается один раз, и весь локус стоит
  ≤3 скрина.
- **600 s настенного времени** — 5.4× измеренного худшего локуса (110.2 s) и
  в 21 раз меньше исторических 12828.5 s. Действующий дефолт пакета
  `max_seconds_per_locus = 21600` s — не бюджет, а страховка от зависания:
  он пропускает 12828.5 s, потому что это в 1.7 раза меньше 6 ч.

Одного времени недостаточно. 12828.5 s — это конечный корректный расчёт, а не
зависание, поэтому бюджет только по времени либо убивает валидную работу, либо
пропускает повтор той же сетки. Предел по скринам — причина, время — следствие.
Локус, перешедший бюджет, драйвер записывает отдельным статусом
`budget_exceeded` с причиной, а не молча продолжает; в этом замере таких строк
0 (48 designed / 5 failed / 0 no_sequence), и гейт требует `screens <= 8`.
Бюджет 600 s / 8 скринов выполняется на всех 53 локусах этой таблицы.

## 3. Гейт

`dev/check-panel-yield.R` — единственный гейт панельного выхода. Для этой
таблицы он:

1. требует ровно 53 строки и множество локусов, равное фикстуре (пропуск —
   `missing locus <id>`, лишний — `locus outside the fixture panel`);
2. требует `designed`/`failed`/`no_sequence` и числовые `seconds` и `screens`;
3. требует, чтобы `designed + failed + no_sequence = 53`;
4. сверяет sha256 CSV с записанным и регион таблицы — байт в байт с выводом
   `Rscript dev/panel-yield-ledger.R --table`; правка числа руками не проходит;
5. требует, чтобы опубликованный отчёт `docs/metrics/t-panel-primers-2026-12-09.md`
   нёс измеренные `48 designed` и `5 failed`; устаревшее `26 designed`
   (и историческое `22/31/0`) гейт отвергает.

Проверка гейта:

```sh
Rscript dev/check-panel-yield.R
# ok   53 loci: designed=48 failed=5 no_sequence=0
```

## 4. Что закрыто этой записью

| задача | закрытие | причина |
|---|---|---|
| `F-PANEL53-1` / `F-PANEL53-1-PROVENANCE` | `[x]` | 22/31/0 с семью таймаутами драйвера заменён измеренными 48/5/0; провенанс — этот CSV и sha256. |
| `F-PANEL53-2`, `-2-VERDICT-OWED`, `-OWED-1`, `-1-1`, `-1-2`, `-2-1` | `[x]` | 12828.5 s / 384 скрина — историческая цена строки 46; сейчас 49.8 s / 1 скрин, число сохранено в §2 как основание бюджета. |
| `F-PANEL53-3`, `-3-ATTR`, `-3-ATTR-1` | `[x]` | причина `failed` берётся из `reason` драйвера дословно (Appendix A), а не из fallback-строки. |
| `F-PANEL53-5` | `[x]` | отчёт `T-PANEL-PRIMERS` обновлён до 48 designed / 5 failed и ссылается на эту таблицу; гейт отвергает 22/31/0 и 26/27/0. |
| `F-PANEL53-GATE-SCOPE-LIMIT` | `[—]` | метки нет в дереве; ограничение области снято тем же гейтом: 53 строки, точное множество фикстуры, сверка с публикацией. |
| `F-PANEL53-RECONCILE-1-B` | `[—]` | метки нет в дереве; отдельная сверка «B» больше не нужна — одна таблица и один гейт заменяют все три публикации. |
| `T-PANEL-PRIMERS-F2` / F2 timing chain (`F-F2-PREMISE-FALSE`, `-ROADMAP-2000S`, `-TEST-OWED`, `F-F2-MEMOISE`) | `[x]` | бюджет на локус сформулирован в §2 (600 s / 8 скринов) на измеренном максимуме; мемоизация скринов уже в коде, строка 46 платит 1 скрин вместо 384. |
