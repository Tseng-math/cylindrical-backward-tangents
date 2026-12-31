# Ancient four-dimensional metric Ricci flows with cylindrical backward tangents

Tseng

This paper classifies ancient four-dimensional metric Ricci flows with a round cylindrical tangent at minus infinity under the partial regularity hypotheses of Section 2. A single measured tangent at one pole suffices. Smoothness, completeness and nonnegative curvature operator follow. Corollary 1.1 applies the classification to [Haslhofer’s Conjecture 1.7](https://arxiv.org/abs/2308.01448) on the open time interval.

Section 2.2 identifies the properties of the original flow used from [Bamler’s partial regularity theory](https://arxiv.org/abs/2009.03243). Sections 4.3–4.4 recover the entropy at infinity and determine the probability law of a cylindrical tangent. Section 35.2 describes extensions at a terminal time. Section 36 compares the parameters of the ovals and steady solitons with those in [Ancient $\kappa$-solutions of the Ricci flow](https://github.com/Tseng-math/ancient-kappa-solutions/releases/tag/v1.0).

The paper also proves backward rigidity for the Gaussian, the round sphere and the Feldman–Ilmanen–Knopf shrinker, in the last case up to the first singular time of the model or the end of the given interval.

[PDF](Cylindrical-Backward-Tangents.pdf) · [LaTeX source](Cylindrical-Backward-Tangents.tex) · [Verification](verification/README.md)

The bibliography is included in the source. Build with `latexmk -pdf Cylindrical-Backward-Tangents.tex`. Use TeX Live with the recommended and extra LaTeX packages, Latin Modern, the AMS fonts and `mathrsfs`.

Run `bash reproduce.sh` to rebuild the PDF and repeat all finite checks used in the proof, or `bash verification/run.sh` for the calculations alone. See the [verification notes](verification/README.md) for dependencies, memory requirements and results. The full run can take several hours. The optional `--smoke` flag gives a partial installation test. For a separate comparison of the angular matrices, run `python3 -I verification/angular.py`.

AI Disclosure: The author selected the problem. AI developed the proof and wrote the manuscript.
