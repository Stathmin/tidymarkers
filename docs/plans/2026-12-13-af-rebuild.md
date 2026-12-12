# План A–F: праймер-значение, гейты плана, один скрин, снос, доказательства

Реализует ADR 0232 и 0233. Правила: без deprecated-обёрток и алиасов; удалённый
символ правит все ссылки в том же коммите; каждый шаг — отдельный коммит;
отчёт по шаблону (read / adr_summary / decisions / deviations / gates / tests /
counters). Отклонение от плана — стоп и вопрос.

## A. Праймер как значение

- `primer_record(sequence, conditions)`: GC, Tm, hairpin, homodimer, run,
  palindrome; hit-таблица `(sequence, chrom, params)`. Кэш по content-key.
- Дизайнеры (kasp, caps, hrm, arms, asq, dpcr, taqman, crispr, lamp, rpa,
  sanger, snapshot, ssr, indel_size, duplex, castpcr) читают значения, не зовут
  `primer_thermo()/dimer_thermo()/has_palindrome()/primer_hit_table()`.
- Приёмка: когорта (Omsk 51, KASP 60, rht-system, TAIR10) byte-identical.

## B. Гейты — реестр плана

- `marker_gate(name, cost, predicate)` → pass/fail/unknown; `unknown` ≠ pass.
- `marker_solve()` сортирует по `cost`, short-circuit.
- Химия регистрирует только свои предикаты.
- Удаляются локальные порядки в `assemble_kasp_assay()`, `design_as_primers()`,
  caps/hrm/arms/asq/dpcr/taqman.
- Приёмка: шпион — кандидат, проваливший дешёвый гейт, не доходит до движка.

## C. Один скрин на систему

- `screen_system()`: survivors → `unique(primer)` по всем аллелям и химиям →
  ОДИН blastn → одна hit-таблица → продукты/офтаргеты из неё.
- Приёмка: BLAST = 1 вызов на систему; в наборе нет праймеров, не прошедших
  A/B; дубликат скринится один раз; счётчики в отчёт.

## D. Предикаты по химиям (по одному коммиту на химию)

| химия | предикат | avoid |
|---|---|---|
| kasp | терминальное основание, стабилизатор | эффективность |
| caps | сайт рестрикции, длины фрагментов | другой размер / нет сайта |
| hrm | dTm ампликона | сдвиг кривой |
| arms | размеры внутренних продуктов | иная полоса |
| asq | реальное время, 4-plex | эффективность |
| dpcr, taqman, lamp, rpa | presence | нет сигнала |
| ssr, indel_size | размер | другой размер |
| sanger, snapshot | пик/длина | иной пик |
| crispr | сайт/спейсер | нет сайта |
| duplex, castpcr | две цели / мутант | — |

Каждая: фальсифицируемый тест «игнорирование слоя меняет победителя» + дифф
когорты.

## E. Снос (без шимов)

19 `design_*_marker()`, `design_kasp_markers()`, `avoid_schemes()`,
`scheme_uses_avoid()`, отказ «cannot use avoid», `specificity_candidates`,
`pair_screen`, `as_beam`, `pick_target_snp(specificity_candidates=)`,
`design_common_primers(n=)`, whole-chromosome `genome_seq` (homologs:172,
crispr:287, dpcr:85), цикл «план на (аллель, схема)» в `design_system`,
LOOSE-ветка в `dev/rht-haplotypes.R`, MCP-энумы под удалённые id.
Правка всех ссылок в том же коммите; гейт no-ghost.

## F. Доказательства и приёмка

- Дифференциал когорты byte-identical (вердикты, праймеры, hit-таблицы,
  продукты).
- Счётчики: BLAST/система, праймеры до стадии C, дубликаты.
- Инварианты по всем `marker_schemes()`: fail-fast, avoid/traps/haplotypes,
  unknown ≠ pass, no-ghost.
- Гейты: user-api, formals, api-size, docs, mcp-parity, dev-scripts,
  examples-clean, полный тест-сьют.
- Релизная готовность (дата и момент — решение владельца): 0.5.0, NEWS
  Added/Changed/Removed + «удалено → использовать», артефакты/CSV/DOT/schema
  пересобраны, `R CMD check --as-cran`, тег.

## Риски и откат

1. Порядок гейтов меняет победителя при `unknown` → `unknown` сохраняется,
   tie-break фиксирован, дифф ловит.
2. Кэш hit-таблиц устаревает → инвалидация по стемпу движка и параметрам.
3. Удалённый символ остался в примере/виньетке → no-ghost + examples-clean.
Откат — revert одного коммита; E зависит от A–D, далее всё независимо.
