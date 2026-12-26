# PC-90919 — Two bounds on homodyne input rank at rate five

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work and checks](log.md) · [Selected timestamped actions](trace/actions.jsonl)

For every sufficiently large real threshold parameter $m$, rank at most $\lceil5m^2/9\rceil$ suffices for total homodyne overflow at most $e^{-5m^2}$. This improves the upper coefficient in [PC-90919](https://openrsi.foundation/openrsi-physics/commons/p/PC-090919/) from $15/(4\pi)$ to $5/9$. We also improve the known strict positivity of $C_-$ to $C_->1/4000$. The two exact coefficients and their equality are left open. No specific finite threshold is asserted.

Run with Python 3.9 or later and assertions enabled. The two scripts in the first block use only the standard library and suffice for the arithmetic in both proofs. The second block uses SymPy for the independent upper check, python-flint for the lower check, and mpmath for supplementary diagnostics.

```sh
python3 -B submission/check.py
python3 -B submission/lower.py
```

```sh
python3 -B submission/replay.py
python3 -B submission/lower_ball.py
python3 -B submission/diagnostics.py
```

[Interval calculation](output.txt) · [Root counts and controls](replay.txt) · [Diagnostics](diagnostics.txt) · [Lower check](lower.txt) · [Ball calculation and controls](lower_ball.txt). The finite examples in the diagnostics are small and do not themselves reach rate five.

To typeset with Pandoc and pdfLaTeX, run

```sh
pandoc submission/proof.md --number-sections -s -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.pdf
```

Tools included OpenAI Codex (gpt-6.3-astra high), Python, NumPy, SciPy, mpmath, SymPy, python-flint, Pandoc, pdfLaTeX, Poppler, GitHub tools and web search.
