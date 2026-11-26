### foambryo-2d

> **This repository is frozen (October 2026): it receives no further changes or releases.** Its 2D tension inference now lives in [foambryo](https://github.com/VirtualEmbryo/foambryo) 0.8.0, through the same functions as in 3D: `foambryo.infer_tensions`, `infer_pressures` and `infer_forces` take a 2D mesh made by [delaunay-watershed](https://github.com/VirtualEmbryo/delaunay-watershed) 0.8.0 from a label image, and the `foambryo` command line and viewer take 2D masks and meshes. Install it with `pip install foambryo`, which installs delaunay-watershed too. The 2D interface is provisional until a foambryo release declares it stable.
>
> foambryo's defaults in 2D differ from this repository's: the junction angles are read on circular arcs fitted to the interfaces (`angle_reading="arc"`; `"chord"` reads them as this repository did), the pressures come from Laplace's law on those arcs, and junctions on the image border are left out. For cells compressed by a shell, as in an embryo inside its eggshell, the tensions are read with the chord, as this repository read them, and no pressures are computed; which reading and which pressures to trust is explained in foambryo's documentation, [Two-dimensional tissues](https://virtualembryo.github.io/foambryo/user-guide/two-dimensional-tissues/); the changes are in foambryo's [CHANGELOG](https://github.com/VirtualEmbryo/foambryo/blob/v0.8.0/CHANGELOG.md).
>
> foambryo-2d itself was never published on PyPI. Its code can still be installed from this repository: `pip install git+https://github.com/VirtualEmbryo/foambryo2D`.

[![CC BY-NC-SA 4.0][cc-by-nc-sa-shield]][cc-by-nc-sa]
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19570028.svg)](https://doi.org/10.5281/zenodo.19570028)

**foambryo-2d** is a python package based on Polyscope designed to infer surface tensions in 2D epithelial-cell-clusters. It is the lightweight 2D adaptation of the 3d force-inference software [foambryo](todo), available soon.

We rely on [delaunay-watershed](https://github.com/VirtualEmbryo/delaunay_watershed_2d), a tool we designed to reconstruct efficiently multimaterial meshes from instance segmentations. From these multimaterial meshes, we can efficiently and robustly extract junctional angles and invert **Young-Dupré** laws, to find back the physical parameters involved in the mechanical equilibrium: **surface tensions** $\gamma_{ij}$.

### Example 

Load an instance segmentation, reconstruct its multimaterial mesh, infer and visualize the forces 

<img src="Figures_readme/image_inference.png" alt="drawing" width="600"/>



```py
from dw2d import geometry_reconstruction_2d
from foambryo2d import infer_tension,plot_tension_inference

## Load the labels
import skimage.io as io
Segmentation = io.imread("Segmentation.tif")

## Reconstruct a multimaterial mesh from the labels
DW = geometry_reconstruction_2d(label, min_dist=3)
Mesh = DW.return_dcel()

## Infer and view the forces
_,dict_tensions,_ = infer_tension(Mesh,mean_tension=1,check_topo_changes=False,mode='YD')
plot_tension_inference(Mesh,dict_tensions)
```

### Installation

foambryo-2d was never on PyPI: see the notice at the top of this page.


### API and Documentation

#### 1 - Creating a Mesh object
The first step is to load your multimaterial mesh into a `DCEL_Data` object via the builder `DCEL_Data(Verts, Edges_multimaterial)`:
- `Verts` is an V x 2 numpy array of vertex positions
- `Edges_multimaterial` is an F x 4 numpy array of face and material indices, where at each row the 2 first indices refers to a vertex and the 2 last refer to a given material, 0 being the exterior media

#### 2 - Infer the forces
 Then the second step is to use this `Mesh` object to infer the tensions and pressions
- `infer_tension(Mesh,mean_tension=1,mode='YD')`: 
We infer tensions ratios by inverting junctional equilibrium relations
    - `Mesh` is a `DCEL_Data` object
    - `mean_tension` has to be defined as we only infer ratio between tensions
    - `check-topo-changes` checks if a mechanical equilibrium can be attained or if the resulting configuration will lead to a topology change
    - `mode` is the formula used to infer the tensions. It has to be choosen among: `YD`, `Eq`, `Projection_YD`,  `cotan`, `inv_cotan`, `Lamy`, `inv_Lamy`, `Lamy_Log`, `Variational`

#### 3 - Visualize

- `plot_tension_inference(Mesh,dict_tensions=None,original_image = None,plot_original_image = False)
    - `Mesh` is a `DCEL_Data` object
    - `dict_tensions` is the dictionnary obtained with `infer_tension`, and is computed automatically if unspecified. 
    - `original_image`: the original image is plotted if provided

---


### Credits, contact, citations
If you use this tool, please cite the associated preprint.
Do not hesitate to contact Hervé Turlier for practical questions and applications. 
We hope that **foambryo2d** could help biologists and physicists to shed light on the mechanical aspects of early development.

```
@article {Yamamoto2023.03.07.531437,
	author = {Yamamoto, Kazunori and Ichbiah, Sacha and Perez, Matthieu and Borrego-Pinto, Joana and Delbary, Fabrice and Goehring, Nate and Turlier, Herv{\'e} and Charras, Guillaume},
	title = {Spatiotemporal mapping of the contractile and adhesive forces sculpting early C. elegans embryos},
	elocation-id = {2023.03.07.531437},
	year = {2025},
	doi = {10.1101/2023.03.07.531437},
	publisher = {Cold Spring Harbor Laboratory},
	abstract = {Embryo shape is determined by individual cell mechanics, intercellular interaction strength, and geometrical constraints. Models based on surface tensions at cell interfaces can predict 3D static cellular arrangements within aggregates. However, predicting the dynamics of such arrangements is challenging due to difficulties in measuring temporal changes in tensions. Here, we characterise the spatiotemporal changes in cellular tensions shaping the early nematode embryo using AFM, live microscopy, and tension inference. Using excoriated embryos, we validate a hybrid inference pipeline that calibrates relative inferred tensions temporally using cortical myosin enrichment and absolute tensions using AFM measurements. Applied to embryos within their native shell, we infer a spatiotemporal map of absolute tensions, revealing that ABa, ABp, and EMS compaction is driven by increased tension at free surfaces, while P2{\textquoteright}s initial exclusion is due to high tension at intercellular contacts. We uncover a direct and non-affine contribution of cadherins to cell-cell contact tension, comparable to cadherins{\textquoteright} indirect contribution via actomyosin regulation.HighlightsP lineage cells have lower cortical tensions than AB lineage cellsEnrichment of Myosin-II at the cell cortex is a good predictor of cell-medium tension but is not sufficient to determine tension at cell-cell contacts.Myosin-informed tension inference allows determination of the spatiotemporal evolution of all surface tensions within the embryo.ABa, ABp, and EMS compact due to high tensions at their cell-medium interfaces compared to their cell-cell interfaces, while P2 is initially excluded due to high cell-cell contact tensions.Cadherins contribute directly in a non-linear way by reducing cell-cell contact tension by nearly 50\%.Open Access For the purpose of Open Access, the author has applied a CC BY public copyright license to any Author Accepted Manuscript version arising from this submission.Competing Interest StatementThe authors have declared no competing interest.Grant-in-Aid for JSPS Fellows, 16J09469Uehara Memorial Foundation, https://ror.org/00gc20a07European Research Council, CoG-647186Cancer Research UK, FC001086Medical Research Council, FC001086Wellcome Trust, FC001086European Research Council, Grant agreement No. 949267NIH Office of Research Infrastructure Programs, P40 OD010440},
	issn = {2692-8205},
	URL = {https://www.biorxiv.org/content/early/2025/07/01/2023.03.07.531437},
	eprint = {https://www.biorxiv.org/content/early/2025/07/01/2023.03.07.531437.full.pdf},
	journal = {bioRxiv}
}
```

### License

This work is licensed under a
[Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License][cc-by-nc-sa].

[![CC BY-NC-SA 4.0][cc-by-nc-sa-image]][cc-by-nc-sa]

[cc-by-nc-sa]: http://creativecommons.org/licenses/by-nc-sa/4.0/
[cc-by-nc-sa-image]: https://licensebuttons.net/l/by-nc-sa/4.0/88x31.png
[cc-by-nc-sa-shield]: https://img.shields.io/badge/License-CC%20BY--NC--SA%204.0-lightgrey.svg
