# PANEL-COST-NOT-REACTION-AWARE: цена панели считается по реакциям (2026-12-10)

Задача `PANEL-COST-NOT-REACTION-AWARE`. Defect: `optimize_panel()` суммировал
только цену выбранных ассеев (`sum(selected$cost)`), поэтому план из 6 лунок и
план из 19 лунок на тех же 22 ассеях отдавали одно и то же число `cost = 88`.
Читатель `cost` не видел, что cross-dimer экран утроил число реакций, и дешёвая
на бумаге панель оказывалась дорогой у стола.

## До / после на панели из 22 ассеев

Вход — `tests/testthat/fixtures/panel/panel-22-assays.tsv` (22 ассея, 22 локуса,
собранные ARMS-дизайном 2026-12-09). Structural план — тот же вход без колонки
`primers`; cross-dimer план — с именованными наборами
`outer_forward`/`outer_reverse`/`AS_ref`/`AS_alt`.

| план | pots | n_reactions | assays | reactions | cost до | cost после | screen | proven | узлы | время |
|---|---|---|---|---|---|---|---|---|---|---|
| structural | 6 | 6 | 88 | 6 | 88 | **94** | structural | FALSE (cap 200 000) | 200 001 | 18.9 s |
| cross_dimer | 19 | 19 | 88 | 19 | 88 | **107** | cross_dimer | TRUE | 65 | 51.5 s |

`reaction_cost = 1` (один дешёвый SNP-ассе, `KASP_TECH_COSTS[["snp"]]`).
Разница `107 − 94 = 13` — ровно 13 лишних реакций; синтезный компонент у планов
один и тот же (88), поэтому split теперь виден в `cost`, и план с большим числом
лунок не может отчитаться той же ценой.

Воспроизведение:

```sh
Rscript -e 'pkgload::load_all("."); f <- utils::read.delim("tests/testthat/fixtures/panel/panel-22-assays.tsv", check.names = FALSE); s <- f[, c("label","locus","scheme","tm","amplicon")]; a <- s; a$primers <- lapply(seq_len(nrow(f)), function(i) setNames(as.character(unlist(f[i, c("outer_forward","outer_reverse","AS_ref","AS_alt")])), c("outer_forward","outer_reverse","AS_ref","AS_alt"))); optimize_panel(s); optimize_panel(a)'
```

## Модель цены

```
cost = sum(selected$cost)              # синтез одного набора олиг на ассе
     + n_reactions * reaction_cost     # мастер-микс, лунка, пипетирование
```

`cost_components` называет оба слагаемых (`assays`, `reactions`, `total`),
`n_reactions` равен числу реакций плана (то же, что `n_pots`; `n_pots` не
переименован и pots не перенумерованы). `reaction_cost = 0` возвращает старое
поведение и оставлен только для сверки со старыми числами.

## Какой стандарт взят (SOTA 2026)

Решение не ждало человека; сеть из песочницы недоступна, поэтому стандарт взят
по структуре заказа вендора, а не по живой цене:

- **IDT oPools / oPools Oligo Pools** — олигопулы продаются как пул на заказ:
  цена зависит от суммарного количества олиг (шкала), а не от числа лунок, в
  которые пул потом разливают. Структура каталога: `idtdna.com` (oPools).
- **Thermo Fisher Custom DNA Oligos / Invitrogen** — синтез олига priced per
  oligo (масштаб: 25/50/100/250 нмоль, plate/scale), доставка и плашка —
  фиксированная часть заказа. Каталожная страница `thermofisher.com` отвечает
  200, но цена за аккаунтом: `priceAccess.status = "ContactUs"`.
- **LGC Biosearch Technologies / KASP** — KASP-реагенты (мастер-микс) продаются
  на реакцию, отдельно от синтеза праймеров; каталог `biosearchtech.com`
  (из песочницы — `ECONNREFUSED`), `lgcgroup.com` — 404.

Отсюда модель: **синтез — на ассе (набор олиг), расходники — на реакцию**.
Плашка и доставка — фиксированная цена заказа ниже одной 96-луночной плашки,
поэтому они не различают 6 и 19 лунок и в модель не входят (это не «на
реакцию» и не «на ассе»).

Что отвергнуто:

- **Цена по лункам плашки** (96-луночная плашка одна и та же при 6 и 19 лунках):
  дала бы одинаковую цену обоим планам — ровно тот дефект, который закрывается.
- **Всё-включённая цена пула у вендора** (один прайс за пул независимо от
  раскладки): прячет работу на реакцию, которую лаборатория платит мастер-миксом.
- **Живые листовые цены 2026**: недоступны из песочницы (`ContactUs`,
  редирект-петля, 404); модель от них не зависит, потому что сравнивает две
  раскладки одного заказа, а не абсолютный бюджет.

## Проверка

- `Rscript dev/test.R optimize-panel` — `64 pass / 0 fail`; новый тест
  «a split plan pays per reaction, so 19 pots cost more than 6» утверждает
  `split$cost > one_pot$cost`, `n_reactions == length(unique(selected$pot))` для
  обоих планов, равенство синтезного компонента и
  `cost == assays + reactions`.
- Старые тесты обновлены на новую семантику: `cost = 8` (7 + 1 реакция),
  multi-locus `cost = 3` (2 + 1), Omsk `cost = nrow(fixture) + n_pots`;
  брутфорс-оракул сравнивается с `cost_components[["assays"]]`, потому что он
  считает только синтез.
