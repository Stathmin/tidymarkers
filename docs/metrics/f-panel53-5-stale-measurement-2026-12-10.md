# F-PANEL53-5 — stale measurement in §2 of `T-PANEL-PRIMERS` (pointer)

Задача `F-PANEL53-5-STALE-MEASUREMENT`, спринт 2026-12-10, ветка
`f-panel53-5-2026-12-10` от `main` (`609d4475`).

Полный артефакт, замер и доказательства — `docs/metrics/f-panel53-5-2026-12-10.md`.
Этот файл существует только потому, что постановка задачи называет его как путь
сдачи; содержимое не дублируется.

Коротко: `docs/metrics/t-panel-primers-2026-12-09.md:12-17` и `:110-113`
называют измеренный выход панели **26 designed / 27 failed / 0 no_sequence на
`n = 53`** (сборка `dev/panel-primers-collect.R` по `/root/development/.tmp-panel53`,
`total locus seconds 18616.6`, строка 46 `failed` 12828.5 s, таблица sha256
`003ea476f93f32fec14510f1ddbaa64e2e69957e7e33c0a450fe7d718c77e1f0`). Таблица
22/31/0 прогона 2026-12-09 остаётся в §2 как историческая, с пометкой
`superseded`; разделение `n = 52` 26/26/0 больше не выдаётся за измерение.
ROADMAP: секция `F-PANEL53-5`.
