"""Reference strings used by `dft report`.

Every DOI was checked against Crossref when this file was written (December 2026); the strings
are formatted from that record. RDKit, PyMOL and MORFEUS are cited by project address because they
have no single canonical paper. Nothing here is fetched at run time.
"""
from __future__ import annotations

CITATIONS = {
    'orca6': (
        'Neese F (2025) Software Update: The ORCA Program System—Version 6.0. WIREs Computational Molecular Science 15:e70019. https://doi.org/10.1002/wcms.70019'),
    'orca5': (
        'Neese F (2022) Software update: The ORCA program system—Version 5.0. WIREs Computational Molecular Science 12:e1606. https://doi.org/10.1002/wcms.1606'),
    'becke1993': (
        'Becke AD (1993) Density-functional thermochemistry. III. The role of exact exchange. The Journal of Chemical Physics 98:5648-5652. https://doi.org/10.1063/1.464913'),
    'lyp1988': (
        'Lee C, Yang W, Parr RG (1988) Development of the Colle-Salvetti correlation-energy formula into a functional of the electron density. Physical Review B 37:785-789. https://doi.org/10.1103/PhysRevB.37.785'),
    'stephens1994': (
        'Stephens PJ, Devlin FJ, Chabalowski CF, Frisch MJ (1994) Ab Initio Calculation of Vibrational Absorption and Circular Dichroism Spectra Using Density Functional Force Fields. The Journal of Physical Chemistry 98:11623-11627. https://doi.org/10.1021/j100096a001'),
    'grimme2010': (
        'Grimme S, Antony J, Ehrlich S, Krieg H (2010) A consistent and accurate ab initio parametrization of density functional dispersion correction (DFT-D) for the 94 elements H-Pu. The Journal of Chemical Physics 132:154104. https://doi.org/10.1063/1.3382344'),
    'grimme2011': (
        'Grimme S, Ehrlich S, Goerigk L (2011) Effect of the damping function in dispersion corrected density functional theory. Journal of Computational Chemistry 32:1456-1465. https://doi.org/10.1002/jcc.21759'),
    'weigend2005': (
        'Weigend F, Ahlrichs R (2005) Balanced basis sets of split valence, triple zeta valence and quadruple zeta valence quality for H to Rn: Design and assessment of accuracy. Physical Chemistry Chemical Physics 7:3297. https://doi.org/10.1039/b508541a'),
    'neese2009': (
        'Neese F, Wennmohs F, Hansen A, Becker U (2009) Efficient, approximate and parallel Hartree–Fock and hybrid DFT calculations. A ‘chain-of-spheres’ algorithm for the Hartree–Fock exchange. Chemical Physics 356:98-109. https://doi.org/10.1016/j.chemphys.2008.10.036'),
    'marenich2009': (
        'Marenich AV, Cramer CJ, Truhlar DG (2009) Universal Solvation Model Based on Solute Electron Density and on a Continuum Model of the Solvent Defined by the Bulk Dielectric Constant and Atomic Surface Tensions. The Journal of Physical Chemistry B 113:6378-6396. https://doi.org/10.1021/jp810292n'),
    'cpcm': (
        'Barone V, Cossi M (1998) Quantum Calculation of Molecular Energies and Energy Gradients in Solution by a Conductor Solvent Model. The Journal of Physical Chemistry A 102:1995-2001. https://doi.org/10.1021/jp9716997'),
    'najibi2018': (
        'Najibi A, Goerigk L (2018) The Nonlocal Kernel in van der Waals Density Functionals as an Additive Correction: An Extensive Analysis with Special Emphasis on the B97M-V and ωB97M-V Approaches. Journal of Chemical Theory and Computation 14:5725-5738. https://doi.org/10.1021/acs.jctc.8b00842'),
    'najibi2020': (
        'Najibi A, Goerigk L (2020) DFT-D4 Counterparts of Leading Meta-Generalized-Gradient Approximation and Hybrid Density Functionals for Energetics and Geometries. Journal of Computational Chemistry 41:2562-2576. https://doi.org/10.1002/jcc.26411'),
    'caldeweyher2019': (
        'Caldeweyher E, Ehlert S, Hansen A, Neugebauer H, Spicher S, Bannwarth C, et al. (2019) A generally applicable atomic-charge dependent London dispersion correction. The Journal of Chemical Physics 150:154122. https://doi.org/10.1063/1.5090222'),
    'wildman1999': (
        'Wildman SA, Crippen GM (1999) Prediction of Physicochemical Parameters by Atomic Contributions. Journal of Chemical Information and Computer Sciences 39:868-873. https://doi.org/10.1021/ci990307l'),
    'hirshfeld1977': (
        'Hirshfeld FL (1977) Bonded-atom fragments for describing molecular charge densities. Theoretica Chimica Acta 44:129-138. https://doi.org/10.1007/BF00549096'),
    'yang1986': (
        'Yang W, Mortier WJ (1986) The use of global and local molecular parameters for the analysis of the gas-phase basicity of amines. Journal of the American Chemical Society 108:5708-5711. https://doi.org/10.1021/ja00279a008'),
    'wager2010': (
        'Wager TT, Hou X, Verhoest PR, Villalobos A (2010) Moving beyond Rules: The Development of a Central Nervous System Multiparameter Optimization (CNS MPO) Approach To Enable Alignment of Druglike Properties. ACS Chemical Neuroscience 1:435-449. https://doi.org/10.1021/cn100008c'),
    'unipka': (
        'Luo W, Zhou G, Zhu Z, Yuan Y, Ke G, Wei Z, et al. (2024) Bridging Machine Learning and Thermodynamics for Accurate pKa Prediction. JACS Au 4:3451-3465. https://doi.org/10.1021/jacsau.4c00271'),
    'molgpka': (
        'Pan X, Wang H, Li C, Zhang JZH, Ji C (2021) MolGpka: A Web Server for Small Molecule pKa Prediction Using a Graph-Convolutional Neural Network. Journal of Chemical Information and Modeling 61:3159-3165. https://doi.org/10.1021/acs.jcim.1c00075'),
    'pkasso': (
        'von Bülow S, Champion C, Karunanithy G, Heller GT, Löhr T (2026) pKasso: Accurate and accessible prediction of small-molecule protonation states. ChemRxiv (preprint). https://doi.org/10.26434/chemrxiv.15011954/v1'),
    'koopmans1934': (
        'Koopmans T (1934) Über die Zuordnung von Wellenfunktionen und Eigenwerten zu den Einzelnen Elektronen Eines Atoms. Physica 1:104-113. https://doi.org/10.1016/S0031-8914(34)90011-2'),
    'etkdg': (
        'Wang S, Witek J, Landrum GA, Riniker S (2020) Improving Conformer Generation for Small Rings and Macrocycles Based on Distance Geometry and Experimental Torsional-Angle Preferences. Journal of Chemical Information and Modeling 60:2044-2058. https://doi.org/10.1021/acs.jcim.0c00025'),
    'mmff94': (
        'Halgren TA (1996) Merck molecular force field. I. Basis, form, scope, parameterization, and performance of MMFF94. Journal of Computational Chemistry 17:490-519. https://doi.org/10.1002/(SICI)1096-987X(199604)17:5/6<490::AID-JCC1>3.0.CO;2-P'),
    'goat': (
        'de Souza B (2025) GOAT: A Global Optimization Algorithm for Molecules and Atomic Clusters. Angewandte Chemie International Edition 64:e202500393. https://doi.org/10.1002/anie.202500393'),
    'gfn2': (
        'Bannwarth C, Ehlert S, Grimme S (2019) GFN2-xTB\u2014An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions. Journal of Chemical Theory and Computation 15:1652-1671. https://doi.org/10.1021/acs.jctc.8b01176'),
    'alpb': (
        'Ehlert S, Stahn M, Spicher S, Grimme S (2021) Robust and Efficient Implicit Solvation Model for Fast Semiempirical Methods. Journal of Chemical Theory and Computation 17:4250-4261. https://doi.org/10.1021/acs.jctc.1c00471'),
    'tda1999': (
        'Hirata S, Head-Gordon M (1999) Time-dependent density functional theory within the Tamm\u2013Dancoff approximation. Chemical Physics Letters 314:291-299. https://doi.org/10.1016/S0009-2614(99)01149-5'),
    'ditchfield1974': (
        'Ditchfield R (1974) Self-consistent perturbation theory of diamagnetism. Molecular Physics 27:789-807. https://doi.org/10.1080/00268977400100711'),
    'wolinski1990': (
        'Wolinski K, Hinton JF, Pulay P (1990) Efficient implementation of the gauge-independent atomic orbital method for NMR chemical shift calculations. Journal of the American Chemical Society 112:8251-8260. https://doi.org/10.1021/ja00179a005'),
    'rdkit': (
        'RDKit: open-source cheminformatics. https://www.rdkit.org'),
    'pymol': (
        'The PyMOL Molecular Graphics System, open-source build. Schrödinger, LLC. https://github.com/schrodinger/pymol-open-source'),
    'morfeus': (
        'Jorner K, et al. MORFEUS: a Python package for calculating molecular features. https://github.com/digital-chemistry-laboratory/morfeus'),
}
