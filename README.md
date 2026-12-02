# Strict jamming without hyperuniformity

Dehao Lin · School of Physics, Sun Yat-sen University

These preprints construct sphere packings with strict jamming, complete occupation and super-volume number fluctuations. The companion paper develops the complete-layer construction and exact matching of finite-radius patch laws. The main paper also treats full aperiodicity, mixed square–triangle stacks, four-saturation and a continuous hard-sphere cage ensemble.

| Paper | PDF | LaTeX |
| --- | --- | --- |
| **Main paper** (39 pages), *Strict jamming without hyperuniformity: complete sphere crystals and hard-sphere ensembles* | [PDF](Torquato_Long.pdf) | [TeX](Torquato_Long.tex) |
| **Companion paper** (12 pages), *Strict jamming and structural completeness do not imply hyperuniformity* | [PDF](Torquato_Short.pdf) | [TeX](Torquato_Short.tex) |

[Version 2.0.0 release](https://github.com/LeoLam233/strict-jamming-and-number-fluctuations/releases/tag/v2.0.0) · [Zenodo collection](https://doi.org/10.5281/zenodo.24435323) · [Version history](CHANGELOG.md)

## Citation

Lin, Dehao (2026). *Strict jamming without hyperuniformity: complete sphere crystals and hard-sphere ensembles*, version 2.0.0. Zenodo. [10.5281/zenodo.24739927](https://doi.org/10.5281/zenodo.24739927).

Machine-readable citation metadata are in [CITATION.cff](CITATION.cff).

## Build and reproduce

Run the following commands from the repository root.

~~~sh
sha256sum -c SHA256SUMS
python3 build.py
bash supplement/reproduce.sh
~~~

Building the PDFs requires Python 3 and pdfLaTeX with the packages declared in the TeX sources. The build script writes to the build directory and reruns LaTeX to resolve references. The included TikZ files are ready to use. Run the figure generator with Python 3 and SymPy 1.14 to regenerate them.

~~~sh
python3 draw_geometry.py
~~~

The certificate replay requires Python 3 and a C++17 compiler with signed 128-bit integer support. It checks the algebraic stresses and reproduces the finite-exchange enumeration.

## License

Copyright © 2026 Dehao Lin. The manuscripts and original repository documentation are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
