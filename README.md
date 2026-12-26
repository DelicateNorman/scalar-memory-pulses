# Temporal coherence and scalar-driven null memory

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [TeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

The question on page 1 concerns outgoing axisymmetric massless scalar radiation of fixed energy and momentum. Pages 2–5 derive a weighted primitive formula, the exact unrestricted optimizer and the order of the loss under angular truncation. Pages 6–7 prove the finite comparisons. Page 8 illustrates the obstruction and gives physical sources.

Run from this directory with assertions enabled.

~~~sh
sh run.sh
~~~

The [checker](certify.py) accepts [twenty contact certificates](cases.json) and rejects six altered ones. It uses ball arithmetic to prove existence and disjoint root counts. No optimization package or starting fit is needed. [Independent quadrature](independent.py) checks the energy and first variation by a separate route. See [expected output](output.txt). Last digits may vary across installations.

Tested with Python 3.12.3, python-flint 0.9.0 and mpmath 1.3.0. The optional rebuild below also uses NumPy 2.5.5, Matplotlib 3.11.2 and TeX Live with newtx.

~~~sh
python3 -B figure.py
latexmk -pdf proof.tex
~~~

![Energy densities and zeros of the optimal polynomial](flux.png)
