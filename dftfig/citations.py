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
    'chai2008': (
        'Chai J-D, Head-Gordon M (2008) Long-range corrected hybrid density functionals with damped atom-atom dispersion corrections. Physical Chemistry Chemical Physics 10:6615-6620. https://doi.org/10.1039/b810189b'),
    'mardirossian2016': (
        'Mardirossian N, Head-Gordon M (2016) ωB97M-V: A combinatorially optimized, range-separated hybrid, meta-GGA density functional with VV10 nonlocal correlation. The Journal of Chemical Physics 144:214110. https://doi.org/10.1063/1.4952647'),
    'yanai2004': (
        'Yanai T, Tew DP, Handy NC (2004) A new hybrid exchange-correlation functional using the Coulomb-attenuating method (CAM-B3LYP). Chemical Physics Letters 393:51-57. https://doi.org/10.1016/j.cplett.2004.06.011'),
    'adamo1999': (
        'Adamo C, Barone V (1999) Toward reliable density functional methods without adjustable parameters: The PBE0 model. The Journal of Chemical Physics 110:6158-6170. https://doi.org/10.1063/1.478522'),
    'zhao2008': (
        'Zhao Y, Truhlar DG (2008) The M06 suite of density functionals for main group thermochemistry, thermochemical kinetics, noncovalent interactions, excited states, and transition elements: two new functionals and systematic testing of four M06-class functionals and 12 other functionals. Theoretical Chemistry Accounts 120:215-241. https://doi.org/10.1007/s00214-007-0310-x'),
    'tao2003': (
        'Tao J, Perdew JP, Staroverov VN, Scuseria GE (2003) Climbing the Density Functional Ladder: Nonempirical Meta-Generalized Gradient Approximation Designed for Molecules and Solids. Physical Review Letters 91:146401. https://doi.org/10.1103/PhysRevLett.91.146401'),
    'furness2020': (
        'Furness JW, Kaplan AD, Ning J, Perdew JP, Sun J (2020) Accurate and Numerically Efficient r2SCAN Meta-Generalized Gradient Approximation. The Journal of Physical Chemistry Letters 11:8208-8215. https://doi.org/10.1021/acs.jpclett.0c02405'),
    'perdew1996': (
        'Perdew JP, Burke K, Ernzerhof M (1996) Generalized Gradient Approximation Made Simple. Physical Review Letters 77:3865-3868. https://doi.org/10.1103/PhysRevLett.77.3865'),
    'becke1988': (
        'Becke AD (1988) Density-functional exchange-energy approximation with correct asymptotic behavior. Physical Review A 38:3098-3100. https://doi.org/10.1103/PhysRevA.38.3098'),
    'r2scan3c': (
        'Grimme S, Hansen A, Ehlert S, Mewes J-M (2021) r2SCAN-3c: A "Swiss army knife" composite electronic-structure method. The Journal of Chemical Physics 154:064103. https://doi.org/10.1063/5.0040021'),
    'pbeh3c': (
        'Grimme S, Brandenburg JG, Bannwarth C, Hansen A (2015) Consistent structures and interactions by density functional theory with small atomic orbital basis sets. The Journal of Chemical Physics 143:054107. https://doi.org/10.1063/1.4927476'),
    'b973c': (
        'Brandenburg JG, Bannwarth C, Hansen A, Grimme S (2018) B97-3c: A revised low-cost variant of the B97-D density functional method. The Journal of Chemical Physics 148:064104. https://doi.org/10.1063/1.5012601'),
    'hf3c': (
        'Sure R, Grimme S (2013) Corrected small basis set Hartree-Fock method for large systems. Journal of Computational Chemistry 34:1672-1685. https://doi.org/10.1002/jcc.23317'),
    'grimme2006': (
        'Grimme S (2006) Semiempirical hybrid density functional with perturbative second-order correlation. The Journal of Chemical Physics 124:034108. https://doi.org/10.1063/1.2148954'),
    'santra2019': (
        'Santra G, Sylvetsky N, Martin JML (2019) Minimally Empirical Double-Hybrid Functionals Trained against the GMTKN55 Database: revDSD-PBEP86-D4, revDOD-PBE-D4, and DOD-SCAN-D4. The Journal of Physical Chemistry A 123:5129-5143. https://doi.org/10.1021/acs.jpca.9b03157'),
    'zheng2011': (
        'Zheng J, Xu X, Truhlar DG (2011) Minimally augmented Karlsruhe basis sets. Theoretical Chemistry Accounts 128:295-305. https://doi.org/10.1007/s00214-010-0846-z'),
    'jensen2014': (
        'Jensen F (2014) Unifying General and Segmented Contracted Basis Sets. Segmented Polarization Consistent Basis Sets. Journal of Chemical Theory and Computation 10:1074-1085. https://doi.org/10.1021/ct401026a'),
    'jensen2015': (
        'Jensen F (2015) Segmented Contracted Basis Sets Optimized for Nuclear Magnetic Shielding. Journal of Chemical Theory and Computation 11:132-138. https://doi.org/10.1021/ct5009526'),
    'dunning1989': (
        'Dunning TH Jr (1989) Gaussian basis sets for use in correlated molecular calculations. I. The atoms boron through neon and hydrogen. The Journal of Chemical Physics 90:1007-1023. https://doi.org/10.1063/1.456153'),
    'hariharan1973': (
        'Hariharan PC, Pople JA (1973) The influence of polarization functions on molecular orbital hydrogenation energies. Theoretica Chimica Acta 28:213-222. https://doi.org/10.1007/BF00533485'),
    'krishnan1980': (
        'Krishnan R, Binkley JS, Seeger R, Pople JA (1980) Self-consistent molecular orbital methods. XX. A basis set for correlated wave functions. The Journal of Chemical Physics 72:650-654. https://doi.org/10.1063/1.438955'),
    'verstraelen2016': (
        'Verstraelen T, Vandenbrande S, Heidar-Zadeh F, Vanduyfhuys L, Van Speybroeck V, Waroquier M, et al. (2016) Minimal Basis Iterative Stockholder: Atoms in Molecules for Force-Field Development. Journal of Chemical Theory and Computation 12:3894-3912. https://doi.org/10.1021/acs.jctc.6b00456'),
    'breneman1990': (
        'Breneman CM, Wiberg KB (1990) Determining atom-centered monopoles from molecular electrostatic potentials. The need for high sampling density in formamide conformational analysis. Journal of Computational Chemistry 11:361-373. https://doi.org/10.1002/jcc.540110311'),
    'bayly1993': (
        'Bayly CI, Cieplak P, Cornell W, Kollman PA (1993) A well-behaved electrostatic potential based method using charge restraints for deriving atomic charges: the RESP model. The Journal of Physical Chemistry 97:10269-10280. https://doi.org/10.1021/j100142a004'),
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
    'andrae1990': (
        'Andrae D, Häußermann U, Dolg M, Stoll H, Preuß H (1990) Energy-adjusted ab initio pseudopotentials for the second and third row transition elements. Theoretica Chimica Acta 77:123-141. https://doi.org/10.1007/BF01114537'),
    'metz2000': (
        'Metz B, Stoll H, Dolg M (2000) Small-core multiconfiguration-Dirac–Hartree–Fock-adjusted pseudopotentials for post-d main group elements: Application to PbH and PbO. The Journal of Chemical Physics 113:2563-2569. https://doi.org/10.1063/1.1305880'),
    'peterson2003': (
        'Peterson KA, Figgen D, Goll E, Stoll H, Dolg M (2003) Systematically convergent basis sets with relativistic pseudopotentials. II. Small-core pseudopotentials and correlation consistent basis sets for the post-d group 16–18 elements. The Journal of Chemical Physics 119:11113-11123. https://doi.org/10.1063/1.1622924'),
    'perola2004': (
        'Perola E, Charifson PS (2004) Conformational Analysis of Drug-Like Molecules Bound to Proteins: An Extensive Study of Ligand Reorganization upon Binding. Journal of Medicinal Chemistry 47:2499-2510. https://doi.org/10.1021/jm030563w'),
    'politzer2001': (
        'Politzer P, Murray JS, Peralta-Inga Z (2001) Molecular surface electrostatic potentials in relation to noncovalent interactions in biological systems. International Journal of Quantum Chemistry 85:676-684. https://doi.org/10.1002/qua.1706'),
    'murray2011': (
        'Murray JS, Politzer P (2011) The electrostatic potential: an overview. WIREs Computational Molecular Science 1:153-163. https://doi.org/10.1002/wcms.19'),
    'parr1999': (
        'Parr RG, v. Szentpály L, Liu S (1999) Electrophilicity Index. Journal of the American Chemical Society 121:1922-1924. https://doi.org/10.1021/ja983494x'),
    'chattaraj2003': (
        'Chattaraj PK, Maiti B, Sarkar U (2003) Philicity: A Unified Treatment of Chemical Reactivity and Selectivity. The Journal of Physical Chemistry A 107:4973-4975. https://doi.org/10.1021/jp034707u'),
    'morell2005': (
        'Morell C, Grand A, Toro-Labbé A (2005) New Dual Descriptor for Chemical Reactivity. The Journal of Physical Chemistry A 109:205-212. https://doi.org/10.1021/jp046577a'),
    'rdkit': (
        'RDKit: open-source cheminformatics. https://www.rdkit.org'),
    'pymol': (
        'The PyMOL Molecular Graphics System, open-source build. Schrödinger, LLC. https://github.com/schrodinger/pymol-open-source'),
    'morfeus': (
        'Jorner K, et al. MORFEUS: a Python package for calculating molecular features. https://github.com/digital-chemistry-laboratory/morfeus'),
}
