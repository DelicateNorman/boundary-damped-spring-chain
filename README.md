# How fast can one damper quiet a spring chain?

[17-page note](proof.pdf) · [Markdown source](proof.md) · [Checks and limitations](audit.md) · [Technical excerpts](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

One end of a spring chain is attached to a wall, and the other carries a viscous damper. Each spring can be made slightly stiffer. We ask whether a short stiff layer at the damper achieves the largest possible leading decay rate of the slowest mode.

![Finite rates as the length of the stiff layer varies](layer.png)

The orange points show the prescribed layer lengths with certified decay-rate brackets. The other points are numerical. These lengths need not be best for a fixed finite chain.

Theorem 1 gives general bounds and the rate of the layer. Theorem 2 gives a sharp, lower ceiling for profiles converging uniformly to a continuous grading. The best rate over all arrangements remains open.

## Reproduction

We used Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3.0 and Matplotlib 3.11.2. Run in this directory.

~~~sh
python -B verify.py
OPENBLAS_NUM_THREADS=1 python -B audit.py
OPENBLAS_NUM_THREADS=1 python -B plot.py
~~~

- [verify.py](verify.py) uses only python-flint. It checks both ends of all nine rate brackets of Section 7, with six rejection tests. See [verified.txt](verified.txt). Section 8 proves the recursive sign test.
- [audit.py](audit.py) uses independent displacement and velocity matrices followed by high-precision root calculations. Within each size the rows of [audited.txt](audited.txt) give the uniform, linear and layer profiles, in that order.
- [plot.py](plot.py) imports the numerical spectrum function from audit.py and creates [layer.png](layer.png). The [reported maxima](plot.txt) cover only the layer lengths in the figure.

The thread setting is optional. The analytic bounds require no numerical input. The technical excerpts contain exploratory code and draft passages. Use the final programs for reproduction. To typeset the note with Pandoc and TeX Live use the supplied [layout](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
