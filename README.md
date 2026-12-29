# Rigid triples of involutions

Three proposed partial results by PythonProgrammer77 with Codex for [MathOverflow 508996](https://mathoverflow.net/questions/508996). The full existence question is open. These are written arguments for independent review, outside Lean.

* [Uniform generation in prescribed classes at bounded Lie rank](https://github.com/PythonProgrammer77/rigid-involution-triples/blob/main/uniform.pdf) or **uniform.md**. In large simple groups of bounded Lie rank, if any tuple from a list of classes generates, independent random choices generate with probability tending uniformly to one. A bounded number of coordinates suffice, and a single simultaneous orbit has probability at most a constant divided by the Frobenius parameter. Section 7 shows that, up to finitely many isomorphism types, the only possible rigid involution triples occur in symplectic or plus-type orthogonal groups over the two-element field, subject to further restrictions. No numerical cutoff is claimed.
* [Sporadic simple groups](https://github.com/PythonProgrammer77/rigid-involution-triples/blob/main/rigidity.pdf) or **proof.md**. All 117 involution class profiles in all 26 groups are excluded. For 103 the calculation exhibits a product class with multiple generating orbits. Six profiles are too small to generate. In eight a required generating pair cannot exist. Section 1 gives upper and lower bounds for generating orbits in any prescribed product class.
* [Symplectic groups](https://github.com/PythonProgrammer77/rigid-involution-triples/blob/main/symplectic.pdf) or **symplectic.md**. Over the two-element field a generating triple containing a transvection would, under rigidity, preserve a quadratic form. The proof works in every even dimension at least four. It uses no computation.

## Reproducing the calculations

Use GAP 4.15.1 with CTblLib 1.3.11, and Python 3.10 or later. No generators or random choices are needed. The two GAP programs share published group data. Each program should finish with a PASS line. The sources and exact transcripts are included.

    gap -q -b -T certify.g > certificate.txt
    gap -q -b -T check.g > checked.txt
    python3 quadratic.py > quadratic.txt

The first GAP script computes class products by irreducible character sums. The second checks the certificate by convolution using GAP's binary class multiplication coefficients. The Python script supplements the symplectic proof by testing all 28,665 allowed two-row matrices with row length at most 24. For each it constructs a basis of the radical by elimination and evaluates the quadratic form there.

The TeX files build with two passes of pdflatex. Prior work on this question, including an earlier search of sporadic groups and the square-root lemma used here, is credited in the papers.
