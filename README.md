# Total colouring of graphs of large maximum degree with twelve extra colours

**Qian Peng and Peiwei Wu** · Version 2.0.0 · December 8, 2026  
Qian Peng, corresponding author · qianpeng@student.unimelb.edu.au

[Manuscript (PDF)](total-coloring-all-delta-12.pdf) · [LaTeX source](manuscript/total-coloring-all-delta-12.tex) · [Verifier](verification/verify_total_coloring_d12.py) · [Concept DOI, all versions](https://doi.org/10.5281/zenodo.24966689)

Every finite simple graph of sufficiently large maximum degree $\Delta$ satisfies $\chi''(G)\le\Delta+12$. For Class 1 graphs, which admit a proper $\Delta$-edge colouring, the bound improves to $\Delta+11$. The degree threshold is absolute and implicit. The graph may have arbitrary order.

Given any proper edge colouring from a palette of $\Delta+1$ colours, we construct a proper vertex colouring from the same palette such that at most ten neighbours of each vertex take the colour of their edge to it. Colouring the sparse vertices first lets us count incoming conflicts over all provisional rounds using one Poisson tail estimate. The remaining allowance at each vertex determines how many conflicts the dense blocks can contribute. This improves the large-degree offset from 93 to 12. [Earlier preprint, version 1.0.0](https://doi.org/10.5281/zenodo.24966690)

For the XOR seed on $K_{2^m}$, $m\ge2$, the paper gives an explicit vertex assignment and an optimal total colouring using $\Delta+2$ colours. All $2^m-1$ initial conflict edges change. With this vertex assignment fixed, exactly one further change is necessary and sufficient in even dimension. In odd dimension at most 465 previously conflict-free edges change, all within a subspace of at most 32 vertices.

## Reproduce the certificate

Run the verifier from the repository root with Python 3.8 or later. It uses only the standard library.

```sh
python3 -I -B verification/verify_total_coloring_d12.py
```

The program uses exact rational comparisons and outward 64-digit decimal enclosures for logarithms and exponentials. It checks the scalar margins, all sixteen sparse-degree strata, and every edge of the constructed XOR colourings in dimensions 2 through 9. The graph-theoretic construction, the probabilistic existence proof, and the XOR repair in all dimensions appear in the manuscript. A successful run ends with

```text
PASS: scalar certificate inequalities (incoming cap 10, offset 12) and finite XOR checks (d=2..9) verified.
```

## Check the files and build the paper

Check the distributed files from the release root before rebuilding them. The manifest inside the archive covers its payload. The external manifest also covers the archive itself.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

Build the manuscript with Tectonic. The two distributed PDFs have identical contents.

```sh
SOURCE_DATE_EPOCH=1796688000 tectonic -X compile manuscript/total-coloring-all-delta-12.tex
```

## Citation and licensing

The manuscript, LaTeX source, and documentation use CC BY 4.0. The verifier uses the MIT license. [Citation metadata](CITATION.cff) · [License terms](LICENSE)
