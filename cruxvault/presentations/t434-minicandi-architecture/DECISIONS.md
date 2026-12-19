# Decisions made while building this deck (2026-12-19)

The agent that built the deck made these choices. The PI can reverse any of them.

| # | Choice | Options | Reason |
|---|---|---|---|
| 1 | The deck uses the paper arc of the prezit skill. | Paper arc; tree arc. | The deck explains a method and its results. Its numbers come from result files, which the paper arc proves by a manifest. |
| 2 | Every figure and animation is inline SVG that a script in the page draws from the embedded data. | Script-drawn SVG; matplotlib figures. | The brief asked for animations with Play, Pause and Step. One drawing method serves the static figures and the animations, and the page needs no plotting package. |
| 3 | No numeral is typed into slide text. Each one is filled from the embedded data. | That; typed numerals with an address. | The strict check of the deck verifier accepts no typed numeral. |
| 4 | Files from two lead branches, the leaderboard rows and the run-state files are copied into `sources/` by `snapshot.py`. | Copy; read in place. | The verifier reads only files inside the vault. The run-state files change often, and a changed file makes the manifest stale. |
| 5 | The architecture numbers come from `arch_probe.py`, which builds the model on the laptop and runs one forward pass. | Probe; read the code only. | The brief asked for a second method. The probe checks the parameter count and every tensor shape. |
| 6 | The colors are those of the earlier deck of this run: blue for the model, orange for the ridge and for rivals, purple for the blend and the candidate, teal for the DNA sequence. | Same colors; a new palette. | The palette validator passed them, with one contrast warning for orange. Orange marks always carry a text label. |
| 7 | The subject of every slide is the candidate recipe. One slide ("what changed") names the earlier frozen recipe. | That; a comparison on each slide. | The PI's clarification, relayed by the coordinator. |
| 8 | The two blind boards show "pending" and the steps that produce the final numbers. No blind number of another recipe is shown. | Pending only; pending plus the older rows. | The same clarification: board numbers are the candidate's own. |
| 9 | The slide on the fourth board states the composite rank from the leaderboard tool and also counts the headline measures on which the three-seed mean trails the best rival. | Rank only; rank and the count. | The rank alone hides that the best rival leads on two imputation measures. The count is computed in `build_deck.py` with the board's rule (two times the standard deviation across seeds). |
| 10 | The slide on mean-matched blend and shrinkage comes before the rendering slide. The code order is blend, rendering, shrinkage. | Slide order as built; code order. | The blend and the shrinkage share one animation on one track. The speaker notes and the overview slide give the code order. |
| 11 | Every sentence in the deck was drafted by the agent. The title slide says so. | Mark each sentence; one statement. | The global rule asks that drafted slide text is marked. |

Rebuild, from the repository root, with the `candii` Python environment:
`PYTHONPATH=$PWD/src:$PWD python cruxvault/presentations/t434-minicandi-architecture/arch_probe.py`, then `snapshot.py`, then `build_deck.py` in the same folder.
Then, from `cruxvault/`: `crux deck --verify presentations/t434-minicandi-architecture/index.html --strict` and `crux deck --lint presentations/t434-minicandi-architecture/index.html`.
