# OPAL code tests

Tests of the beam-dynamics codes [OPAL](https://github.com/OPALX-project/OPAL) and
[OPALX](https://github.com/OPALX-project/OPALX), on public examples. Each test is in its own
folder, with its own README, input decks, scripts and figures, and can be reproduced on its own.
Field maps are not copied here: each test downloads its own from its public source.

| Test | Code and version | Status |
|---|---|---|
| [`opal_gaussmatched_bug/`](opal_gaussmatched_bug/) | OPAL 2024.1.0 and `master` | `GAUSSMATCHED` swaps the vertical and longitudinal space-charge terms of its linear match; two-line fix included. Not yet reported |

Decks, scripts, figures and text are under the [MIT licence](LICENSE). Field maps and other
files that the tests download keep their own sources' terms.
