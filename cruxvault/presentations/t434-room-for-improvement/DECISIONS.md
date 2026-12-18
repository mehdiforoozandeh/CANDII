# Decisions made while building this deck (2026-12-17)

The agent that built the deck made these choices. The PI can reverse any of them.

| # | Choice | Options | Reason |
|---|---|---|---|
| 1 | The deck lives in `cruxvault/presentations/t434-room-for-improvement/` and uses the paper arc (motivation, method, results, discussion). | Paper arc; tree arc. | The deck reports three finished reports, and the paper arc is the default of the deck skill. |
| 2 | The figures are drawn with matplotlib as SVG at build time and embedded in the page. | matplotlib SVG; hand-written inline SVG. | The brief asked for matplotlib figures. The build draws them from the same reduced tables, so they stay tied to the data. |
| 3 | The build runs with the existing `candi-local` Python environment. | `candi-local`; install matplotlib into `candii`. | The `candii` environment has no matplotlib, and no new dependency may be installed without a request. |
| 4 | A number that a report states only in prose comes through `report_values.json`, with the exact quote. The build fails when the quote is no longer in the report. | Quote file; typed numbers. | Every number on a slide must trace to a file. |
| 5 | Bootstrap standard deviations use the sample formula (n - 1). | n; n - 1. | This reproduces the values of the board report. |
| 6 | The per-library statistics use the filter of the calibration report (both bands hold at least 0.5% of the bins). | That filter; the high band only. | This reproduces the values of the calibration report. |
| 7 | In the availability figure, Avocado's rank comes from the field that holds the blended recipe, in both panels. | That field; the field with the model alone. | One field for both panels. The board report mixes the two fields between its two tables. |
| 8 | The deck shows no CRPS value. | Show with its mandatory split; omit. | The split was not in the three reports, and the rule forbids CRPS without it. |
| 9 | Every sentence in the deck was drafted by the agent. The title slide says so. | Mark each sentence; one statement. | The global rule asks that drafted slide text is marked. |
| 10 | The ceiling and shrinkage panels show the mean combined rank on 43 experiments. | That; board mean per ceiling. | No local table holds the board mean per ceiling. No cluster access was used. |
| 11 | The slide on the size-parameter scan says that the best factor lowers the PIT deviation by at most 0.003 below a predicted mean of 0.2. | That wording; the report's wording ("the scan moves it by less than 0.003"). | The table shows a range of up to 0.015 over the whole scan; only the gain from the stored value to the best factor is below 0.003. |

Rebuild: `/Users/mforooz/miniforge3/envs/candi-local/bin/python build_deck.py`, then from `cruxvault/`:
`crux deck --verify presentations/t434-room-for-improvement/index.html --strict` and `crux deck --lint ...`.
