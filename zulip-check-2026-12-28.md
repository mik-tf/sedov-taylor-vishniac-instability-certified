# Lean Zulip search

Date of search: 2026-12-28 (initial archive scan) and 2026-12-29 (live separate-term scan, UTC).

## Method

1. Initial scan (2026-12-28 UTC) against the local static public archive (`https://github.com/leanprover-community/archive`, commit `4a4a212b`, up to 2026-10-25).
2. Updated scan (2026-12-29 UTC) against live Lean Zulip (`https://leanprover.zulipchat.com`, public streams via `zulip-search`) using separate mathematical, numerical, and formalization terms.

## Terms and counts (topic files / live topics with a hit)

| Term | Date | Scope | Hits |
|---|---|---|---|
| `Sedov Vishniac blast` | 2026-12-28 | static archive (up to 2026-10-25) | 0 |
| `Sedov` | 2026-12-29 | live Zulip (up to 2026-12-29) | 0 topics (0 messages) |
| `Vishniac` | 2026-12-29 | live Zulip (up to 2026-12-29) | 0 topics (0 messages) |
| `Rankine-Hugoniot` | 2026-12-29 | live Zulip (up to 2026-12-29) | 0 topics (0 messages) |
| `Lohner` | 2026-12-29 | live Zulip (up to 2026-12-29) | 0 topics (0 messages) |
| `Krawczyk` | 2026-12-29 | live Zulip (up to 2026-12-29) | 2 topics (3 messages, newest 2026-12-15) |
| `blast wave` | 2026-12-29 | live Zulip (up to 2026-12-29) | 1 topic (1 message, newest 2025-08-24) |
| `interval shooting` | 2026-12-29 | live Zulip (up to 2026-12-29) | 0 topics (0 messages) |
| `Evans function` | 2026-12-29 | live Zulip (up to 2026-12-29) | 14 topics (56 messages, newest 2026-12-14) |

## Raw topic index from live Zulip queries (2026-12-29 UTC, `https://leanprover.zulipchat.com`)

### `Krawczyk` (2 topics, 3 messages)
- `#Tau Ceti > new results` (channel `610393`, 1 msg, latest 2026-12-15)
- `#Tau Ceti progress reports > Progress logs` (channel `664139`, 2 msg, latest 2026-12-10)
- Inspection: unrelated project; no Sedov-Taylor or hydrodynamic shock content.

### `blast wave` (1 topic, 1 message)
- `#new members > Ryan Dau introduction, and note of thanks` (channel `113489`, 1 msg, latest 2025-08-24)
- Inspection: unrelated member introduction.

### `Evans function` (14 topics, 56 messages)
- `#Tau Ceti > new results` (channel `610393`, 38 msg, latest 2026-12-14)
- `#Tau Ceti progress reports > Progress logs` (channel `664139`, 2 msg, latest 2026-12-09)
- `#mathlib4 > Bessel functions` (channel `287929`, 2 msg, latest 2026-10-20)
- `#PR reviews > #43904 #43905 polar coordinates for lintegral, Morrey's ineq` (channel `144837`, 1 msg, latest 2026-09-17)
- `#mathlib4 > PDE formalization: Sobolev Spaces` (channel `287929`, 1 msg, latest 2026-06-04)
- `#AI authored projects > De Giorgi-Nash-Moser` (channel `583339`, 1 msg, latest 2026-04-09)
- `#mathlib4 > PDE Theory` (channel `287929`, 1 msg, latest 2026-03-10)
- `#Is there code for X? > Measure on affine space` (channel `217875`, 1 msg, latest 2026-02-14)
- `#Lean for PDEs 2025 > Projects` (channel `534314`, 3 msg, latest 2025-10-08)
- `#maths > Roadmap to high school geometry` (channel `116395`, 1 msg, latest 2025-06-29)
- `#general > Introducing Arbitrary Variables in Proofs` (channel `113488`, 2 msg, latest 2025-04-08)
- `#mathlib4 > Rel interface` (channel `287929`, 1 msg, latest 2024-10-23)
- `#Is there code for X? > differential equations` (channel `217875`, 1 msg, latest 2021-08-05)
- `#IMO-grand-challenge > geometry revisited` (channel `208328`, 1 msg, latest 2021-05-11)
- Inspection: none concern Sedov-Taylor blast waves or Vishniac instability.

## Result

Live Lean Zulip through 2026-12-29 shows zero matching topics for `Sedov`, `Vishniac`, `Rankine-Hugoniot`, `Lohner`, and `interval shooting`, and zero fluid-dynamics matches under `Krawczyk`, `blast wave`, or `Evans function`: no prior Lean 4 formalization of the Sedov-Taylor blast wave or Vishniac instability found.
