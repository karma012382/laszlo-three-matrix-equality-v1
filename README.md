# Equality in László's inequality for three real matrices

László's inequality bounds how far three matrices are from commuting, through one combined expression D. This package proves which real triples attain equality, a question asked by Hu, Lian and Tian (arXiv:2612.14601, Section 7). When the right-hand side is positive, equality holds exactly when the three matrices are nonzero, have trace zero, are pairwise orthogonal and live on one common plane. The proof covers every order and does not use their computer certificate. The equality cases of the stronger nuclear norm inequality are classified as well.

Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

Version 1.0.0 · 2026-12-27 · MIT

## Reading the proof

Start with [the manuscript](MANUSCRIPT.pdf) or [the Markdown version](MANUSCRIPT.md). Section 2 explains why the stronger nuclear norm inequality has an extra equality case. Sections 3 to 14 give the proof, including a scalar certificate that can be checked by hand. Section 15 discusses prior work and the limits of the checks. The source is [MANUSCRIPT.tex](MANUSCRIPT.tex).

The sharp real bound is due to [Hu, Lian and Tian](https://arxiv.org/abs/2612.14601). The proof follows [Shikunov's analytic method](https://doi.org/10.13140/RG.2.2.27526.00329) and agrees in order two with [Nicolas's classification](https://doi.org/10.5281/zenodo.21511344). Zixuan He stated the classification on December 12, 2026, in the abstract of a Zenodo record that has since been removed ([DOI](https://doi.org/10.5281/zenodo.25123854), [abstract at DataCite](https://api.datacite.org/dois/10.5281/zenodo.25123854)). Section 15 compares the results.

## Reproduce the finite checks

Use Python 3.9 or later in this directory. Only the standard library is needed.

```sh
python -I -B -X utf8 verify.py
python -I -B -X utf8 verify.py --force-fail
```

The first command checks 26 scalar rows, 217 Bernstein coefficients on 31 intervals, the signed plane identities and 4,623 real triples. Expect `FloatOps=0 BAD=0` and exit 0. The second negates a minimum coefficient. Expect `BAD=1` and exit 1. The proof is written, not formalized in a proof assistant. The program checks finite parts of it. The program checks the scalar inequalities by Bernstein coefficients independently of the table in Section 14.

The checksum file covers the eight other files. Run `sha256sum -c SHA256SUMS.txt` where available. Compile the TeX source with Tectonic in a separate copy to preserve the supplied checksums.

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
