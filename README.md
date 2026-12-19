# Directed Weak Coupling and Growth of Regular Logit Equilibria

[Article PDF](Regular-Logit-Equilibria.pdf) · [Verification archive](Logit-Proof-materials.zip) · [DOI](https://doi.org/10.5281/zenodo.25325895)

The six-coordinate construction gives at least 1,805 regular solutions. The paper also gives a certified lower bound of 1,861 equilibria in its explicit rational seven-action game.

Requires Python 3 and only its standard library. Run from an extracted copy.
Run in this order, with the supplied JSON inputs in the same folder:

1. python verify_directed_graph.py
2. python verify_directed_generic.py
3. python verify_directed_subgames.py
4. python verify_directed_boundary_nash.py
5. python verify_directed_boundary_independent.py
6. python verify_directed_boundary_quantitative.py

The JSON contains input hashes and exact arithmetic outcomes. The quantitative certificate section of the [article PDF](Regular-Logit-Equilibria.pdf#page=8) explains the analytic estimates that turn the finite support and contraction tests into the 1861-root lower certificate. Determining the exact entire equilibrium set of the displayed rational game is not a goal of this replay.

Copyright 2026 Timur Bakhodirkhodzhaev. The English article and its proof exposition are CC BY 4.0, and the original verification software is Apache-2.0. Cited works are neither redistributed nor relicensed here.

See the [English reader](Article.en.md) and [licensing](LICENSING.md).

**Initial release**

This work was carried out with substantial assistance from GPT-6.2.
