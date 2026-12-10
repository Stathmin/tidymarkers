# PANEL-L02-INNER-PRIMER: 27 отказов, посчитанных по гейту

Дата: 2026-12-10. Ветка: `f-ladder-status-closure-2026-12-10`.
Спринт 2026-12-10, задача `PANEL-L02-INNER-PRIMER`.

## Дефект

`panel_design_primers(on_failure = "collect")` писал статус `failed` и одну
человеческую строку `reason`. Разделение 27 провалов на классы существовало
только внутри этих 27 строк: 23 локуса падали на внутреннем аллель-специфичном
праймере (L02 — стандартный случай), 3 — на тетра-праймерной сетке, 1 — на
внешней паре, 0 — на отсутствии последовательности. Счётчик, который складывает
их в `failed`, завышает пробел в данных и не говорит, какой гейт держит локус.

## Правка

- `panel_reason_code(status, reason)` — машинный класс вердикта, одна функция на
  всю таблицу; её же вызывает `dev/panel-primers-collect.R`, поэтому собранные
  шарды и живой прогон классифицируются одинаково.
- Коды: `designed`, `no_sequence`, `short_flank`, `no_inner_primer`,
  `no_tetra_set`, `no_outer_pair`, `budget_exceeded`, `error`.
- `design$reason_code` есть у каждой строки; `reason_counts` — счётчик по кодам,
  сумма равна числу строк; человеческий `reason` не тронут.
- `no_sequence` теперь значит ровно «в фикстуре нет последовательности»
  (`unknown sequence <chrom>`). Локус, у которого есть последовательность, но
  фланг выходит за контиг, сохраняет статус `no_sequence`, а код получает
  `short_flank`; поэтому `no_sequence` больше не считает такой локус пробелом.
- `timeout` (F-BUDGET-VOCAB) получает код `budget_exceeded`: это часы, а не
  вердикт химии, и он не попадает ни в один химический гейт.
- `error` — единственный честный остаток: сообщение, которое не называет гейт
  (например, отсутствие bowtie/BLAST индекса), не выдаётся за химию.

Таблица классов на 53 закоммиченных шардах (`dev/panel-primers-collect.R
/root/development/.tmp-panel53-f2`), сумма 53:

| status | reason_code | loci |
|---|---|---|
| designed | designed | 26 |
| failed | no_inner_primer | 23 |
| failed | no_tetra_set | 3 |
| failed | no_outer_pair | 1 |
| failed | no_sequence | 0 |
| failed | error | 0 |

Счёт сходится с приёмкой: 26 designed / 23 inner / 3 tetra / 1 outer / 0
no_sequence, всего 53. `designed` стоят 1318.9 s, 27 отказов — 335.6 s, всего
1654.5 s.

## Стандартный случай L02

`all:days_flowering_end_to_ripening_start:L02` (chr 1, окно 601 bp,
`> days_flowering_to_ripening-L02-flank300.fa`) при `schemes = "arms"`:

```
locus 1/1 L02 status=failed scheme=- \
  reason=all 1 schemes exhausted: arms: the designer returned no marker object
  (it may have errored); designer said: An inner primer is missing on one strand. s=1.2
```

| поле | значение |
|---|---|
| `status` | `failed` |
| `reason_code` | `no_inner_primer` |
| `reason` | `An inner primer is missing on one strand.` (в составе лестничного сообщения) |
| `elapsed` | 1.2 s |
| `counts[["no_sequence"]]` | 0 |
| `reason_counts[["no_inner_primer"]]` | 1 |

## 27 отказов

| locus | status | reason_code | s |
|---|---|---|---|
| `all:oil_pct:L06` | failed | no_inner_primer | 2.2 |
| `all:productivity_g_per_plant:L02` | failed | no_inner_primer | 2.2 |
| `all:protein_pct:L04` | failed | no_inner_primer | 2.2 |
| `shared:productivity_g_per_plant:L02` | failed | no_inner_primer | 2.2 |
| `all:thousand_seed_weight_g:L02` | failed | no_inner_primer | 2.0 |
| `shared:thousand_seed_weight_g:L01` | failed | no_inner_primer | 2.0 |
| `all:protein_pct:L01` | failed | no_inner_primer | 1.9 |
| `all:growing_period_days:L05` | failed | no_inner_primer | 1.8 |
| `all:oil_pct:L04` | failed | no_inner_primer | 1.8 |
| `shared:days_flowering_end_to_ripening_start:L02` | failed | no_inner_primer | 1.8 |
| `all:thousand_seed_weight_g:L01` | failed | no_inner_primer | 1.7 |
| `all:growing_period_days:L03` | failed | no_inner_primer | 1.6 |
| `shared:growing_period_days:L03` | failed | no_inner_primer | 1.6 |
| `all:growing_period_days:L04` | failed | no_inner_primer | 1.5 |
| `all:oil_pct:L02` | failed | no_inner_primer | 1.5 |
| `all:oil_pct:L03` | failed | no_inner_primer | 1.5 |
| `shared:plant_height_cm:L02` | failed | no_inner_primer | 1.5 |
| `all:oil_pct:L05` | failed | no_inner_primer | 1.4 |
| `shared:growing_period_days:L01` | failed | no_inner_primer | 1.4 |
| `shared:oil_pct:L01` | failed | no_inner_primer | 1.4 |
| `all:plant_height_cm:L06` | failed | no_inner_primer | 1.3 |
| `all:days_flowering_end_to_ripening_start:L02` | failed | no_inner_primer | 1.2 |
| `shared:days_flowering_end_to_ripening_start:L01` | failed | no_inner_primer | 1.2 |
| `all:productivity_g_per_plant:L04` | failed | no_outer_pair | 0.5 |
| `shared:plant_height_cm:L03` | failed | no_tetra_set | 206.4 |
| `all:productivity_g_per_plant:L01` | failed | no_tetra_set | 46.8 |
| `shared:productivity_g_per_plant:L01` | failed | no_tetra_set | 43.0 |

23 из 27 отказов стоят 1.2–2.2 s: гейт держит локус рано, а не после долгой
работы. Все 335.6 s отказов — это 3 тетра-праймерных локуса (296.2 s) плюс
0.5 s внешней пары.

## Проверка

- `Rscript dev/test.R panel-primers` — 79 pass / 0 fail (17.5 s).
- Тест «L02 is failed on an inner primer, and that is not a data gap»: живой
  прогон L02 выше, `reason_code == "no_inner_primer"`,
  `counts[["no_sequence"]] == 0`, `reason_counts` суммируется в 1.
- Тест «the 53 collected shards split into reason codes that sum to 53»: читает
  `tests/testthat/fixtures/panel/panel53-reasons.csv` (53 строки, сокращение
  шардов) и утверждает 26/23/3/1/0, `sum == 53` и что `designed` совпадает со
  статусом `designed`.
- Сборка шардов: `Rscript dev/panel-primers-collect.R
  /root/development/.tmp-panel53-f2 /tmp/opencode/collect-53.csv` печатает
  таблицу выше и `total locus seconds 1654.5`.

## Что осталось за рамками

- `reason_code` не участвует в политике (`on_failure = "stop"` останавливается
  на статусе, как раньше): это счётчик и контракт выхода, а не новый фильтр.
- `short_flank` отдельным кодом при том же статусе: менять статус значило бы
  переписать приёмку F-F2-TOTAL; различие видно в коде, не в статусе.
- Классификатор читает текст сообщения дизайнера. Он внутренний и покрыт
  тестами на все три гейта, но новый текст дизайнера без гейта честно уйдёт в
  `error`, а не в выдуманный класс.
