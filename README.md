# Commuting families of Hadamard matrices 9: quantum symmetries

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 54 pages)](157.pdf) · [LaTeX source](157.tex) · [Code and reference files](code157/)

[Hexagon 2612.11676](https://hexagonmath.org/2612.11676v1) · [Zenodo 10.5281/zenodo.25772839](https://doi.org/10.5281/zenodo.25772839)

## Can real orthogonal conjugation change quantum symmetry?

In order 16 there are two complex Hadamard matrices as close together as we wish, one obtained from the other by real orthogonal conjugation. The first quantum permutation group is coamenable and the second is not. [Theorem A](157.pdf#page=2) constructs the matrices on two commuting Walsh tori.

The second moment counts the connected components of the [profile graph](157.pdf#page=9). In order 16 the graph of the ordinary Walsh torus has 7 components and that of the switched torus has 5. For the ordinary torus, the graphs of the level 2 grid and the full torus have exactly the same connected components, although the first graph has 4,224 edges and the second has 5,376.

For [Fourier deformations along a chain of subgroups](157.pdf#page=26), the quantum group determines the successive quotients in order. Coamenability holds precisely when there are at most two quotients.

## Reproducing the calculations

Use Python 3.10 or later with the standard library. Keep Python assertions enabled. The directory called `code9-5-16` in the paper is [code157/](code157/) here.

Start in the repository root. The loop compares each run with its reference file and writes new output to `.out` files. A successful comparison produces no differences.

```sh
cd code157
for name in profiles triples binary chains classical spectrum endpoint grids sampling
do
    python3 -B "$name.py" > "$name.out" || exit 1
    diff -u "$name.txt" "$name.out" || exit 1
done
```

[profiles.py](code157/profiles.py) constructs both Walsh families and tabulates edges and components separately in [profiles.txt](code157/profiles.txt). [triples.py](code157/triples.py) checks color triples. The next five programs treat binary chains, free reduction, the classical groups, moments and the spectral bound. [grids.py](code157/grids.py) and [sampling.py](code157/sampling.py) treat the finite grids and their walks.

## Building the paper

Run `pdflatex 157.tex` three times from the repository root to resolve the contents and cross-references. The [computational section](157.pdf#page=53) describes how the programs relate to the proofs.
