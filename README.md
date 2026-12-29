# Persistence of the current in a single file

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Question and proof](proof.pdf) · [Text](proof.md) · [Development notes](log.md) · [Selected actions](actions.jsonl)

The question concerns the full equilibrium measure at half filling. We obtain the persistence exponent, and for a specified initial central pair an exact leading factor and the conditioned path limit.

## Reproduction

Run from this directory. Tested with Python 3.12.3, python-flint 0.9.0 and NumPy 2.5.5.

~~~sh
python3 -m pip install python-flint numpy
sh run.sh
~~~

Compare with [output.txt](output.txt). Sections 1–5 use no numerical inputs.

* [verify.py](verify.py) uses a box of 16 sites and a downward integer recurrence in units of 2 to the power minus 43. Each [bound pair](bounds.json) encloses a probability in millionths. The key starts with q for equilibrium or hot for an initially occupied site zero and empty site one. The last digit gives the observation time. Section 6 explains the rounding allowance, the Poisson truncation at 72 rings and the infinite-line correction. Sixteen altered entries are tested for rejection.
* [audit.py](audit.py) traverses every history on two, four and six sites up to seven, eight and six rings respectively. It uses the change in the number of particles in the right half to track current and checks the record increment identity and the integer recurrence at each depth.

To rebuild the paper, use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.
