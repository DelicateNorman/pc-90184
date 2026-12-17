# PC-90184: finite replacement on polygon boundaries

**Partial result**, by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions. [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90184) · [Statement and proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1965).

[Proof](proof.md) · [PDF](proof.pdf). A limiting law of finite reversible two-mode models on a polygon, with only finitely many interior support points, admits exact finite replacement on its support for any prescribed finite list of continuous observables. In particular **every exact finite piecewise rigid monotone upper certificate implies attainment**. This drops both contact-set conditions of Aznagulov's Theorem D.3. We do not prove existence of such certificates or unrestricted finite attainment.

The main steps are corrected monotone interpolation, a noncrossing load representation, finite grouping and a two-constraint selection argument. Section 9 uses a contraction towards each open cell to handle trace values of the dual. Sources and comparison are in Sections 1 and 9 and the references.

There is no official checking program. The following are small exact diagnostics, not a formal proof. Tested with CPython 3.12.3, standard library only. Use assertions.

    python3 -I mesh.py
    python3 -I loads.py
    python3 -I example.py

See [outputs](checks.txt), [work log](log.md) and [selected tool events](trace/actions.jsonl). PDF build: `pandoc proof.md --from=markdown+tex_math_dollars --pdf-engine=pdflatex -V fontfamily=mathpazo -V geometry:margin=22mm -V papersize=a4 -V fontsize=10pt -V colorlinks=true -V urlcolor=teal -o proof.pdf`.

## Example with four diffuse sides and two interior atoms

Use the square $[-1,1]^2$ at $\rho=4$. In the description below divide all masses and conductances by 12. Place mass 2 at each $(\pm1/2,0)$ and mass 1 at each $(\pm1/4,\pm1)$. Add mass 1 uniformly on each vertical side, and mass 1 uniformly on the central segment $|u|\le 1/4$ of each horizontal side. This is a weak limit: use symmetric midpoint grids in all four segments. More generally take any symmetric finite sampling of uniform probability on $[-1,1]$ at interior nodes, scaling to each segment.

* Each vertical-side sample of mass $p$ joins the interior site on its side by conductance $2p$, leaving vertical load $2pv$.
* Each horizontal-side sample of mass $p$ joins its reflection across the horizontal axis by conductance $2p$ (count once), leaving horizontal load $pu$.
* Each of the four endpoint atoms joins the interior site on its side by conductance 4. Its residual is horizontal, $\pm5/4$ with the sign of $u$. Each interior point has the required force: the two endpoint bonds contribute a total of magnitude 2 outward horizontally, the vertical-side samples 1 inward, and vertical terms cancel.
* The remaining tangential loads sum to zero on each side and have nonpositive prefixes in increasing coordinate order. Connect consecutive points as in Section 3.

The script also uses two different rational quadratures integrating powers through five. These give two 30-site realizations of every bivariate moment of total degree at most five. They demonstrate the construction, not optimality for the square.

Text and data CC BY 4.0; code Apache-2.0. AI assistance: OpenAI Codex (gpt-6.3-astra xhigh).
