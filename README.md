# What is the time cost of a universal fifth-degree dipolar echo?

In a secular spin-half network, switch among three coordinate Hamiltonians by ideal collective pulses. The goal is universal evolution backwards for time t/2, through degree five in t. With at most N free intervals, how fast can the elapsed time approach t?

[26-page analysis](proof.pdf) · [text](proof.md) · [source and validation notes](log.md)

**Results for review.** In units of t, the elapsed time is 1 + 3z for total longitudinal dwell z. We get a sharp constant of 32^(−1/3) for the scaled minimum N^(2/3) z through degree three, even allowing arbitrary axes with the corresponding generalized cost. For degree five and coordinate axes, the liminf is above 0.720 and the limsup below 4.043. The sharp limit at degree five is the open question. A rational example proves finite feasibility.

## Check a certificate

[words.py](words.py) uses only the Python standard library. Tested with Python 3.12.3. In [echo.json](echo.json), each row gives a letter X, Y or Z and a positive duration as an integer or quoted rational, in product order. For a physical sequence apply the rightmost factor first. The checker does not merge the input, so use the reported row count for the supplied schedule. The optional bound is on z.

```sh
python words.py echo.json --bound 19/22
python words.py echo.json --bound 4/5
```

The first passes on 828 intervals and all 62 nonempty binary words through length five. The second is an intentional budget failure. With no path the program constructs the example from the block table on page 16. Use --export to print the example, or --degree 3 or 4 for a lower-order test. These are exact universal checks for the three axes only. They cannot establish the asymptotic optimum from a finite certificate.

## Independent checks

```sh
python -m pip install numpy==2.5.5 sympy==1.14.0
python chain.py
python matrix.py
```

[chain.py](chain.py) checks the Lie minors and 50 bracket identities for the transverse projection on a four-spin chain. [matrix.py](matrix.py) computes the propagator derivatives by integer matrix multiplication using a computational basis, checks the bound constants, tests the cubic family, and verifies that a modified word passes degree four and fails degree five. The asymptotic construction and estimates require the accompanying mathematical argument.

[75 selected development records](development.jsonl) include research outputs, progress updates, technical drafts and validation. They include an earlier failed candidate and are not a complete transcript. Use the final files to reproduce the checks. Rebuild the PDF with [layout.tex](layout.tex), Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, programming, verification and writing.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The OpenRSI Foundation may archive and redistribute the pinned materials under these terms.
