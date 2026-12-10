# F-PANEL-YIELD-LEDGER-2: причина отказа называет недостающую предпосылку, а не «дизайнер мог упасть»

Дата: 2026-12-10. Задача `F-PANEL-YIELD-LEDGER-2`.

## Дефект

Ledger копировал строку причины драйвера дословно. Для локуса, чей геном не
имел bowtie-индекса и BLAST-базы, дизайнер возвращал `NULL`, а
`attempt_cause()` подставляла обёртку
«the designer returned no marker object (it may have errored)».
В старом CSV это было 13 из 18 пунктов схем на каждый из пяти провальных
локусов (65 вхождений на 5 строк). Четыре-пять пунктов (`snp`, `multi`,
`lax`, `indel`) называли настоящую причину — отсутствие индекса, — но
читатель не мог отличить локус, который нельзя спроектировать, от генома,
у которого индекс никогда не строили.

## Правка

- `solve_one()` (`R/marker_solve.R`) записывает последнее сообщение
  дизайнера, вернувшего `NULL`, и передаёт его в `attempt_cause()` как
  `fallback`; общая обёртка заменена на «gave no reason» и достижима только
  когда дизайнер молча вернул `NULL`.
- `panel_reason_code()` (`R/panel_primers.R`) получил `no_index` (нет
  bowtie-индекса), `no_blast_db` (нет BLAST-базы) и `gate_failed` (лестница
  схем исчерпана вердиктами); проверка предпосылки стоит раньше проверки
  гейта, чтобы непросканированный локус не обвиняли в отказе гейта.
- `panel_reason_counts()` перечисляет новые коды в своём уровне.
- Ledger CSV получил колонку `reason_code`; `dev/panel-yield-ledger.R`
  читает её и печатает в таблице. Схемная деталь (18 пунктов) сохранена в
  Appendix A артефакта `panel-yield-ledger-2026-12-10.md`.

## Замер

Все 53 локуса перезапущены новым драйвером (один локус на процесс, 6
параллельно), затем собраны и опубликованы:

```sh
SHARD=/tmp/opencode/shard2
seq 1 53 | xargs -P 6 -I{} bash -c 'Rscript dev/panel-primers-shard.R {} {} $SHARD/locus-{}.rds > $SHARD/locus-{}.log 2>&1'
Rscript dev/panel-primers-collect.R $SHARD docs/metrics/panel-yield-ledger-2026-12-10.csv
Rscript dev/panel-yield-ledger.R
```

Итог: 53 локуса, 48 designed / 5 failed / 0 no_sequence, суммарно 2345.6 s, худший 110.2 s.
Строк с «it may have errored»: 0.

## До и после по пяти провальным локусам

| локус | было (код) | обёрток «it may have errored» | стало (код) |
|---|---|---:|---|
| `all:plant_height_cm:L05` | error | 13 | no_index |
| `all:thousand_seed_weight_g:L02` | error | 13 | no_index |
| `shared:growing_period_days:L03` | error | 13 | no_index |
| `shared:plant_height_cm:L02` | error | 13 | no_index |
| `shared:thousand_seed_weight_g:L01` | error | 13 | no_index |

«Было» — строка из CSV с sha256 `40a3be57…`; «стало» — из CSV с sha256
`4eb6916f…`. Команда каждого локуса — его срез в общем прогоне выше;
`<i>` — индекс строки в фикстуре панели.

### `all:plant_height_cm:L05` (индекс 20)

```sh
Rscript dev/panel-primers-shard.R 20 20 $SHARD/locus-20.rds > $SHARD/locus-20.log 2>&1
```

Было (26.4 s, screens 0, `reason_code` отсутствовал, при пересчёте — `error`):

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: the designer returned no marker object (it may have errored); arms: the designer returned no marker object (it may have errored); caps: the designer returned no marker object (it may have errored); castpcr: the designer returned no marker object (it may have errored); taqman: the designer returned no marker object (it may have errored); indel_size: the designer returned no marker object (it may have errored); ssr: the designer returned no marker object (it may have errored); snapshot: the designer returned no marker object (it may have errored); dpcr: the designer returned no marker object (it may have errored); lamp: the designer returned no marker object (it may have errored); rpa: the designer returned no marker object (it may have errored); crispr: the designer returned no marker object (it may have errored); sanger: the designer returned no marker object (it may have errored); indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the GC/Tm filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; No candidate passed the physical primer sanity gate (homopolymer).; No tetra-primer set cleared even the relaxed constraints.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No short flanking primer pair passed the Tm/GC filters for TaqMan.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

Стало (24.1 s, screens 0, ``reason_code = no_index``):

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

### `all:thousand_seed_weight_g:L02` (индекс 36)

```sh
Rscript dev/panel-primers-shard.R 36 36 $SHARD/locus-36.rds > $SHARD/locus-36.log 2>&1
```

Было (27.9 s, screens 0, `reason_code` отсутствовал, при пересчёте — `error`):

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: the designer returned no marker object (it may have errored); arms: the designer returned no marker object (it may have errored); caps: the designer returned no marker object (it may have errored); castpcr: the designer returned no marker object (it may have errored); taqman: the designer returned no marker object (it may have errored); indel_size: the designer returned no marker object (it may have errored); ssr: the designer returned no marker object (it may have errored); snapshot: the designer returned no marker object (it may have errored); dpcr: the designer returned no marker object (it may have errored); lamp: the designer returned no marker object (it may have errored); rpa: the designer returned no marker object (it may have errored); crispr: the designer returned no marker object (it may have errored); sanger: the designer returned no marker object (it may have errored); indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the homopolymer/SSR filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No composition- and position-clean hydrolysis probe passed the filters.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

Стало (26.6 s, screens 0, ``reason_code = no_index``):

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

### `shared:growing_period_days:L03` (индекс 42)

```sh
Rscript dev/panel-primers-shard.R 42 42 $SHARD/locus-42.rds > $SHARD/locus-42.log 2>&1
```

Было (106 s, screens 3, `reason_code` отсутствовал, при пересчёте — `error`):

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: the designer returned no marker object (it may have errored); arms: the designer returned no marker object (it may have errored); caps: the designer returned no marker object (it may have errored); castpcr: the designer returned no marker object (it may have errored); taqman: the designer returned no marker object (it may have errored); indel_size: the designer returned no marker object (it may have errored); ssr: the designer returned no marker object (it may have errored); snapshot: the designer returned no marker object (it may have errored); dpcr: the designer returned no marker object (it may have errored); lamp: the designer returned no marker object (it may have errored); rpa: the designer returned no marker object (it may have errored); crispr: the designer returned no marker object (it may have errored); sanger: the designer returned no marker object (it may have errored); indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the GC/Tm filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No short flanking primer pair passed the Tm/GC filters for TaqMan.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; The SNaPshot candidate failed a hard gate (extension placement, composition or
uniqueness).; No flanking primer pair passed the Tm/GC filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

Стало (110.2 s, screens 3, ``reason_code = no_index``):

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

### `shared:plant_height_cm:L02` (индекс 45)

```sh
Rscript dev/panel-primers-shard.R 45 45 $SHARD/locus-45.rds > $SHARD/locus-45.log 2>&1
```

Было (21.8 s, screens 0, `reason_code` отсутствовал, при пересчёте — `error`):

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: the designer returned no marker object (it may have errored); arms: the designer returned no marker object (it may have errored); caps: the designer returned no marker object (it may have errored); castpcr: the designer returned no marker object (it may have errored); taqman: the designer returned no marker object (it may have errored); indel_size: the designer returned no marker object (it may have errored); ssr: the designer returned no marker object (it may have errored); snapshot: the designer returned no marker object (it may have errored); dpcr: the designer returned no marker object (it may have errored); lamp: the designer returned no marker object (it may have errored); rpa: the designer returned no marker object (it may have errored); crispr: the designer returned no marker object (it may have errored); sanger: the designer returned no marker object (it may have errored); indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the GC/Tm filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No composition- and position-clean hydrolysis probe passed the filters.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

Стало (27.8 s, screens 0, ``reason_code = no_index``):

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

### `shared:thousand_seed_weight_g:L01` (индекс 53)

```sh
Rscript dev/panel-primers-shard.R 53 53 $SHARD/locus-53.rds > $SHARD/locus-53.log 2>&1
```

Было (29.1 s, screens 0, `reason_code` отсутствовал, при пересчёте — `error`):

````text
all 18 schemes exhausted: snp: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; multi: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; lax: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; hrm: the designer returned no marker object (it may have errored); arms: the designer returned no marker object (it may have errored); caps: the designer returned no marker object (it may have errored); castpcr: the designer returned no marker object (it may have errored); taqman: the designer returned no marker object (it may have errored); indel_size: the designer returned no marker object (it may have errored); ssr: the designer returned no marker object (it may have errored); snapshot: the designer returned no marker object (it may have errored); dpcr: the designer returned no marker object (it may have errored); lamp: the designer returned no marker object (it may have errored); rpa: the designer returned no marker object (it may have errored); crispr: the designer returned no marker object (it may have errored); sanger: the designer returned no marker object (it may have errored); indel: This indexed genome has neither a bowtie index nor a BLAST database.
ℹ Build marker_bowtie_index(genome) (bowtie_index=) or
  marker_blast_index(genome) (blast_db=).; asq: as: No AS primer passed the homopolymer/SSR filter.; designer said: No short flanking primer pair in the HRM amplicon window passed the Tm/GC
filters.; An inner primer is missing on one strand.; No natural or primer-introduced (dCAPS) restriction marker here.; No mutant allele-specific primer, common mate, probe and WT blocker passed the
castPCR filters.; No composition- and position-clean hydrolysis probe passed the filters.; Not an InDel size polymorphism: `ref` and `alt` are the same length.; No flanking pair passed the SSR gates (windows, variability, one product).; No extension primer ended immediately 5' of the variant within the Tm/GC
filters.; No hydrolysis probe passed the composition/Tm filters for dPCR.; No LAMP primer set passed the variant-placement / inner-Tm / structure /
cross-dimer / amplicon filters.; No RPA primer pair passed the variant-placement / length / structure / amplicon
filters.; No guide spacer passed the PAM/PFS / seed / specificity / GC filters with a
pre-amplification pair.; No flanking pair kept the variant clear of both read starts for Sanger.
````

Стало (30.3 s, screens 0, ``reason_code = no_index``):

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

## Проверка

```sh
Rscript dev/test.R panel-primers   # 83 pass / 0 fail
Rscript dev/check-panel-yield.R    # exit 0
```

Новый тест `tests/testthat/test-panel-primers.R` — «a genome without an
index names the missing index, not an error»: `marker_genome()` без
`bowtie_index`/`blast_db` даёт `status = failed`, `reason_code = no_index`,
причина содержит «neither a bowtie index nor a BLAST database» и не содержит
«it may have errored».

## Остаток

`pair_screen_ok()` намеренно не менялся: он возвращает `NA` = «нет
сканера», и 48 спроектированных локусов без экрана остаются `designed`.
Переброс ошибки превратил бы их в `failed` — это другая задача, не эта.

