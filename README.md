# Denominators of Rational Solutions and Ranks of Elliptic Curves

Gabriel Magalhães Nunes Guimarães · Paper 02 · 26 December 2026 · English edition for independent review

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25663056.svg)](https://doi.org/10.5281/zenodo.25663056)

**Preprint on Zenodo (v1.0.0):** [10.5281/zenodo.25663056](https://doi.org/10.5281/zenodo.25663056) ([record](https://zenodo.org/records/25663056)); all versions: [10.5281/zenodo.25663055](https://doi.org/10.5281/zenodo.25663055).

Start with the [29-page preprint](denominators-and-ranks-EN.pdf). Its bookmarks lead to the proofs, four figures, eight rank-three certificates, and references. For the final numerical results, use [data/results.csv](data/results.csv).

The question is which powers of 2 divide the reduced denominator of a rational solution x to z² = (x² − c)((x+1)² − c) with x > √c. The paper relates this question to the rank of V² = U(U+1)(U+4c) in the family c = 20t² − 1.

## Results and limits

The sample comprises the 164 positive integers t up to 500 for which c is prime. The computations determine 123 ranks, including 73 curves of rank 1, 42 of rank 2, and eight of rank 3. The other 41 cases have distinct lower and upper bounds. The set of denominator exponents is determined in 146 cases. In 18 cases the second exponent is known only within bounds.

The construction for rational parameters gives rank at least 3. The construction for integer parameters in every residue class modulo powers of two gives rank at least 2. The study leaves open whether infinitely many positive integers t give rank at least 3.

## Reproduction

In a clean extraction, open a terminal in the directory containing this README. Run either command with Python 3.12. The second also prints the individual program logs.

```sh
python3 verify.py
python3 verify.py --details
```

The verifier uses the Python standard library. It checks SHA-256 digests, runs six programs in a temporary directory, regenerates 16 CSV files, and compares the results byte for byte. Four additional comparisons check that each stage uses the intended earlier data. The verifier checks the manuscript tables, all eight certificates in the appendix and the four figure references.

The calculation uses 312 witnesses, 224 independent representatives counted separately on each curve, 300 nonempty sums and 241 pairs of primitive triples. These checks test the finite data. Independent review of the general mathematical proofs remains necessary. Failure to find a point in a finite search gives no upper bound on the rank.

To check only the contents of the archive on a system with GNU Coreutils, run `sha256sum -c SHA256SUMS`. The manifest detects changes after extraction. It is not a digital signature.

## How to read the data

| File or folder | Contents |
| --- | --- |
| [data/results.csv](data/results.csv) | Final bounds. The pairs r_min, r_max and e_min, e_max refer to the rank and the least exponent above 1, respectively. Equal endpoints give an exact result. The fields r0_min, r0_max and e_previous refer to the intermediate stage. |
| [data/independent.csv](data/independent.csv) | Independent points, original quartic coordinates and the source of each witness |
| [data/combinations.csv](data/combinations.csv) | Sums used in the finite square-class test |
| [data/tangents.csv](data/tangents.csv) | Primitive triples and local square-class tests |
| [data/tangent_bounds.csv](data/tangent_bounds.csv) | Bounds after the tangent test, before the extended point search |
| [data/witnesses.csv](data/witnesses.csv) and [data/new.csv](data/new.csv) | The original 273 witnesses and 39 further ones |
| [data/pell_examples.csv](data/pell_examples.csv) | Four terms from each sequence. Only odd indices in Family I enter Theorem 2. |
| [data/rational.csv](data/rational.csv) | Eight sets of three points before imposing the congruence conditions of Theorem 3 |
| [stages/initial](stages/initial/) and [stages/intermediate](stages/intermediate/) | Earlier data and scripts. The initial and intermediate stages determined 47 and 67 ranks, respectively. |
| [stages/initial/explorer.html](stages/initial/explorer.html) | Offline interactive explorer for the initial search only. Open locally with JavaScript enabled. |

Read long integers and fractions as text or with arbitrary-precision arithmetic. A spreadsheet may round them. A blank e_previous means that the earlier computation left the second exponent open.

## Rebuild the paper

Use a TeX Live installation with pdfLaTeX, Latin Modern, the AMS packages, graphicx, booktabs, xcolor, ragged2e, fancyhdr, geometry and hyperref. From the project root run

```sh
cd manuscript
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
cd ..
```

The new file is `manuscript/main.pdf`. The paper has an embedded reference list. The optional [BibTeX collection](manuscript/references.bib) contains 26 external sources and three earlier research records, with titles in their original languages. BibTeX is unnecessary for the main build. PDF dates and internal identifiers may differ after rebuilding.

## Optional checks and searches

Run these in a separate copy. Regenerating the figures or the tables may replace files listed in the manifest. Numerical verification alone needs no third-party Python modules.

```sh
python3 -m pip install -r requirements-optional.txt
python3 stages/intermediate/identities.py
python3 code/figures.py
python3 stages/initial/dashboard.py
node stages/initial/test-dashboard.cjs
```

The symbolic script checks 16 identities. The figure script generates four PDFs in `manuscript/` and PNG copies in `figures/`. The Node.js test checks the dashboard logic. To regenerate tangent triples with SymPy, use `python3 code/tangents.py --generate`. The initial and intermediate point searches can be rerun with `python3 stages/initial/search.py` and `python3 stages/intermediate/search.py`.

The extended search requires a C++17 compiler with 128-bit integer support. It uses a floating-point estimate to propose integer candidates, followed by exact equality checks. The Python verifier checks the resulting witnesses independently. These commands use the supplied target lists.

```sh
g++ -std=c++17 -O3 code/search.cpp -o search
./search 5300 < data/targets_5300.txt > search1.csv
./search 29000 < data/targets_29000.txt > search2.csv
./search 145000 < data/targets_145000.txt > search3.csv
cat search1.csv search2.csv search3.csv | sort -t, -k1,1n -k5,5n > combined.csv
tail -n +2 data/new.csv > expected.csv
diff -u expected.csv combined.csv
```

## English edition

The current edition consolidates the earlier proofs into a single English manuscript. The package retains the earlier computational stages and omits the superseded Portuguese manuscripts. Section 4 corrects a sign in the expansion of g at the identity. The leading term is −1/(2z) for z = −u/v, which gives τ(𝒪) = 289. The formulas in the verification programs already used this sign convention. No numerical result changes.

See [deposit/metadata.md](deposit/metadata.md) and [deposit/citation.bib](deposit/citation.bib) for draft deposit information. This is an independent review copy.

**Repository:** https://github.com/gabrielguimaraessani/denominators-and-ranks

**Zenodo:** [record 25663056](https://zenodo.org/records/25663056) · Version DOI: [10.5281/zenodo.25663056](https://doi.org/10.5281/zenodo.25663056) · Concept DOI (all versions): [10.5281/zenodo.25663055](https://doi.org/10.5281/zenodo.25663055)

## License

This material is licensed under [Creative Commons Attribution 4.0 International (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE).
