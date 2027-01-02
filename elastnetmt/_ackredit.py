"""Optional scientific attribution with offline method bibliography."""

from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy
from importlib import import_module

from depdigest import is_installed

from ._private.smonitor import emit_catalog

_ENABLED = ContextVar("elastnetmt_attribution", default=False)

_EXECUTED_SOFTWARE = {
    "cooler": ("Cooler", "https://github.com/open2c/cooler"),
    "mrcfile": ("mrcfile", "https://github.com/ccpem/mrcfile"),
    "lindelint": ("LinDelInt", "https://github.com/uibcdf/lindelint"),
    "mdtraj": ("MDTraj", "https://mdtraj.org"),
    "molsysmt": ("MolSysMT", "https://github.com/uibcdf/molsysmt"),
    "openmm": ("OpenMM", "https://openmm.org"),
    "pymbar": ("PyMBAR", "https://github.com/choderalab/pymbar"),
    "pdbfixer": ("PDBFixer", "https://github.com/openmm/pdbfixer"),
    "scipy": ("SciPy", "https://scipy.org"),
}

# Roles belong to a use. The bibliography is available offline in every result.
_REFERENCES = {
    "mbar": (
        "doi:10.1063/1.2978177",
        "Statistically optimal analysis of samples from multiple equilibrium states",
        "10.1063/1.2978177",
        ["Shirts, Michael R.", "Chodera, John D."],
        2008,
    ),
    "umbrella_sampling": (
        "doi:10.1016/0021-9991(77)90121-8",
        "Nonphysical sampling distributions in Monte Carlo free-energy estimation: Umbrella sampling",
        "10.1016/0021-9991(77)90121-8",
        ["Torrie, Glenn M.", "Valleau, John P."],
        1977,
    ),
    "normal_mode_guided_md": (
        "doi:10.1529/biophysj.107.120691",
        "Mechanism of signal propagation upon retinal isomerization: insights from molecular dynamics simulations of rhodopsin restrained by normal modes",
        "10.1529/biophysj.107.120691",
        ["Isin, Basak", "Schulten, Klaus", "Tajkhorshid, Emad", "Bahar, Ivet"],
        2008,
    ),
    "collective_md": (
        "doi:10.1016/j.bpj.2013.07.058",
        "Global transitions of proteins explored by a multiscale hybrid methodology: application to adenylate kinase",
        "10.1016/j.bpj.2013.07.058",
        ["Gur, Mert", "Madura, Jeffry D.", "Bahar, Ivet"],
        2013,
    ),
    "openmm8": (
        "doi:10.1021/acs.jpcb.3c06662",
        "OpenMM 8: Molecular Dynamics Simulation with Machine Learning Potentials",
        "10.1021/acs.jpcb.3c06662",
        [
            "Eastman, Peter",
            "Galvelis, Raimondas",
            "Peláez, Raúl P.",
            "Abreu, Charlles R. A.",
            "Farr, Stephen E.",
            "Gallicchio, Emilio",
            "Gorenko, Anton",
            "Henry, Michael M.",
            "Hu, Frank",
            "Huang, Jing",
            "Krämer, Andreas",
            "Michel, Julien",
            "Mitchell, Joshua A.",
            "Pande, Vijay S.",
            "Rodrigues, João P. G. L. M.",
            "Rodriguez-Guerra, Jaime",
            "Simmonett, Andrew C.",
            "Singh, Sukrit",
            "Swails, Jason",
            "Turner, Philip",
            "Wang, Yuanqing",
            "Zhang, Ivy",
            "Chodera, John D.",
            "De Fabritiis, Gianni",
            "Markland, Thomas E.",
        ],
        2024,
    ),
    "lbfgs": (
        "doi:10.1007/BF01589116",
        "On the limited memory BFGS method for large scale optimization",
        "10.1007/BF01589116",
        ["Liu, Dong C.", "Nocedal, Jorge"],
        1989,
    ),
    "subspace_iteration": (
        "doi:10.1007/BF02219773",
        "Simultaneous iteration method for symmetric matrices",
        "10.1007/BF02219773",
        ["Rutishauser, Heinz"],
        1970,
    ),
    "shift_invert": (
        "doi:10.1137/S0895479888151111",
        "A Shifted Block Lanczos Algorithm for Solving Sparse Symmetric Generalized Eigenproblems",
        "10.1137/S0895479888151111",
        ["Grimes, Roger G.", "Lewis, John G.", "Simon, Horst D."],
        1994,
    ),
    "thick_restart_lanczos": (
        "doi:10.1137/S0895479898334605",
        "Thick-Restart Lanczos Method for Large Symmetric Eigenvalue Problems",
        "10.1137/S0895479898334605",
        ["Wu, Kesheng", "Simon, Horst"],
        2000,
    ),
    "schur_inertia": (
        "doi:10.1016/0024-3795(68)90050-5",
        "Determination of the inertia of a partitioned Hermitian matrix",
        "10.1016/0024-3795(68)90050-5",
        ["Haynsworth, Emilie V."],
        1968,
    ),
    "generalized_schur": (
        "doi:10.1137/0126013",
        "A Generalization of the Schur Complement by Means of the Moore–Penrose Inverse",
        "10.1137/0126013",
        ["Carlson, David", "Haynsworth, Emilie", "Markham, Thomas"],
        1974,
    ),
    "amd": (
        "doi:10.1137/S0895479894278952",
        "An Approximate Minimum Degree Ordering Algorithm",
        "10.1137/S0895479894278952",
        ["Amestoy, Patrick R.", "Davis, Timothy A.", "Duff, Iain S."],
        1996,
    ),
    "nested_dissection": (
        "doi:10.1137/0710032",
        "Nested Dissection of a Regular Finite Element Mesh",
        "10.1137/0710032",
        ["George, Alan"],
        1973,
    ),
    "GNM": (
        "doi:10.1016/S1359-0278(97)00024-2",
        "Direct evaluation of thermal fluctuations in proteins using a single-parameter harmonic potential",
        "10.1016/S1359-0278(97)00024-2",
        ["Bahar, Ivet", "Atilgan, Ali Rana", "Erman, Burak"],
        1997,
    ),
    "ANM": (
        "doi:10.1016/S0006-3495(01)76033-X",
        "Anisotropy of fluctuation dynamics of proteins with an elastic network model",
        "10.1016/S0006-3495(01)76033-X",
        [
            "Atilgan, Ali Rana",
            "Durell, Stewart R.",
            "Jernigan, Robert L.",
            "Demirel, Melik C.",
            "Keskin, Ozlem",
            "Bahar, Ivet",
        ],
        2001,
    ),
    "power": (
        "doi:10.1073/pnas.0902159106",
        "Protein elastic network models and the ranges of cooperativity",
        "10.1073/pnas.0902159106",
        ["Yang, Lei", "Song, Guang", "Jernigan, Robert L."],
        2009,
    ),
    "internal_coordinates": (
        "doi:10.1093/bioinformatics/btr497",
        "iMod: multipurpose normal mode analysis in internal coordinates",
        "10.1093/bioinformatics/btr497",
        ["López-Blanco, José Ramón", "Garzón, José Ignacio", "Chacón, Pablo"],
        2011,
    ),
    "ENCoM": (
        "doi:10.1371/journal.pcbi.1003569",
        "A coarse-grained elastic network atom contact model and its use in the simulation of protein dynamics and the prediction of the effect of mutations",
        "10.1371/journal.pcbi.1003569",
        ["Frappier, Vincent", "Najmanovich, Rafael J."],
        2014,
    ),
    "atomic_contacts": (
        "doi:10.1088/1478-3975/ac50ba",
        "Gaussian network model revisited: effects of mutation and ligand binding on protein behavior",
        "10.1088/1478-3975/ac50ba",
        ["Erman, Burak"],
        2022,
    ),
    "laplacian_minors": (
        "doi:10.1002/prot.70188",
        "The Geometry of Allostery: Quantifying Pathway Organization in Protein Networks",
        "10.1002/prot.70188",
        ["Senguler Ciftci, Fatma", "Erman, Burak"],
        2026,
    ),
    "ligand_mobility": (
        "doi:10.3389/fmolb.2021.733148",
        "Ligand Binding Introduces Significant Allosteric Shifts in the Locations of Protein Fluctuations",
        "10.3389/fmolb.2021.733148",
        ["Kumar, Ambuj", "Jernigan, Robert L."],
        2021,
    ),
    "packing_background": (
        "doi:10.1073/pnas.032522499",
        "Flexibility and packing in proteins",
        "10.1073/pnas.032522499",
        ["Halle, Bertil"],
        2002,
    ),
    "uanm_background": (
        "doi:10.1021/acs.jcim.2c00138",
        "Quantitative Analysis of Dynamic Allostery",
        "10.1021/acs.jcim.2c00138",
        ["Huang, Qiaojing", "Lai, Luhua", "Liu, Zhirong"],
        2022,
    ),
    "respec_background": (
        "doi:10.1021/acs.jpcb.7b10325",
        "RESPEC Incorporates Residue Specificity and the Ligand Effect into the Elastic Network Model",
        "10.1021/acs.jpcb.7b10325",
        ["Kaynak, Burak T.", "Findik, Doga", "Doruker, Pemra"],
        2018,
    ),
    "hinsen_spring": (
        "doi:10.1016/S0301-0104(00)00222-6",
        "Harmonicity in slow protein dynamics",
        "10.1016/S0301-0104(00)00222-6",
        [
            "Hinsen, Konrad",
            "Petrescu, Andrei J.",
            "Dellerue, Stéphane",
            "Bellissent-Funel, Marie-Claire",
            "Kneller, Gerald R.",
        ],
        2000,
    ),
    "configurational_work": (
        "doi:10.1371/journal.pcbi.1004678",
        "Structure-Based Statistical Mechanical Model Accounts for the Causality and Energetics of Allosteric Communication",
        "10.1371/journal.pcbi.1004678",
        ["Guarnera, Enrico", "Berezovsky, Igor N."],
        2016,
    ),
    "ed_enm": (
        "doi:10.1021/ct100208e",
        "Approaching elastic network models to molecular dynamics flexibility",
        "10.1021/ct100208e",
        [
            "Orellana, Laura",
            "Rueda, Manuel",
            "Ferrer-Costa, Carles",
            "López-Blanco, José R.",
            "Chacón, Pablo",
            "Orozco, Modesto",
        ],
        2010,
    ),
    "heterogeneous_enm": (
        "doi:10.1529/biophysj.108.139733",
        "Systematic multiscale parameterization of heterogeneous elastic network models of proteins",
        "10.1529/biophysj.108.139733",
        ["Lyman, Edward", "Pfaendtner, Jim", "Voth, Gregory A."],
        2008,
    ),
    "typed_radius": (
        "ref:prody:gamma:variable_cutoff:cfbbacc6",
        "ProDy GammaVariableCutoff spring law",
        None,
        [],
        None,
    ),
    "multiscale_springs": (
        "doi:10.1063/1.4936132",
        "Multiscale Gaussian network model (mGNM) and multiscale anisotropic network model (mANM)",
        "10.1063/1.4936132",
        ["Xia, Kelin", "Opron, Kristopher", "Wei, Guo-Wei"],
        2015,
    ),
    "eyal_bahar_stiffness": (
        "doi:10.1529/biophysj.107.120733",
        "Toward a molecular understanding of the anisotropic response of proteins to external forces: insights from elastic network models",
        "10.1529/biophysj.107.120733",
        ["Eyal, Eran", "Bahar, Ivet"],
        2008,
    ),
    "replicate_bootstrap": (
        "doi:10.1214/aos/1176344552",
        "Bootstrap Methods: Another Look at the Jackknife",
        "10.1214/aos/1176344552",
        ["Efron, Bradley"],
        1979,
    ),
    "empirical_dynamics": (
        "doi:10.1186/s12859-014-0399-6",
        "Integrating protein structural dynamics and evolutionary analysis with Bio3D",
        "10.1186/s12859-014-0399-6",
        ["Skjærven, Lars", "Yao, Xin-Qiu", "Scarabelli, Guido", "Grant, Barry J."],
        2014,
    ),
    "spectrus": (
        "doi:10.1016/j.str.2015.05.022",
        "SPECTRUS: a dimensionality reduction approach for identifying dynamical domains in protein complexes from limited structural datasets",
        "10.1016/j.str.2015.05.022",
        [
            "Ponzoni, Luca",
            "Polles, Guido",
            "Carnevale, Vincenzo",
            "Micheletti, Cristian",
        ],
        2015,
    ),
    "mechanical_bridging": (
        "doi:10.1371/journal.pcbi.1005381",
        "Unifying view of mechanical and functional hotspots across class A GPCRs",
        "10.1371/journal.pcbi.1005381",
        [
            "Ponzoni, Luca",
            "Rossetti, Giulia",
            "Maggi, Luca",
            "Giorgetti, Alejandro",
            "Carloni, Paolo",
            "Micheletti, Cristian",
        ],
        2017,
    ),
    "directional_prs": (
        "doi:10.1016/j.bpj.2010.05.020",
        "Manipulation of conformational change in proteins by single-residue perturbations",
        "10.1016/j.bpj.2010.05.020",
        ["Atılgan, Canan", "Gerek, Z. Nevin", "Özkan, S. Banu", "Atılgan, Ali Rana"],
        2010,
    ),
    "PRS": (
        "doi:10.1371/journal.pcbi.1000544",
        "Perturbation-response scanning reveals ligand entry-exit mechanisms of ferric binding protein",
        "10.1371/journal.pcbi.1000544",
        ["Atilgan, Canan", "Atilgan, Ali Rana"],
        2009,
    ),
    "DFI": (
        "doi:10.1111/eva.12052",
        "Structural dynamics flexibility informs function and evolution at a proteome scale",
        "10.1111/eva.12052",
        ["Gerek, Zeynep Nevin", "Kumar, Sudhir", "Ozkan, Sefika Banu"],
        2013,
    ),
    "DCI": (
        "doi:10.1016/j.bpj.2015.06.060",
        "The Role of Conformational Dynamics and Allostery in the Disease Development of Human Ferritin",
        "10.1016/j.bpj.2015.06.060",
        ["Kumar, Avishek", "Glembo, Tyler J.", "Ozkan, S. Banu"],
        2015,
    ),
    "ESSA": (
        "doi:10.1016/j.csbj.2020.06.020",
        "Essential site scanning analysis: A new approach for detecting sites that modulate the dispersion of protein global motions",
        "10.1016/j.csbj.2020.06.020",
        ["Kaynak, Burak T.", "Bahar, Ivet", "Doruker, Pemra"],
        2020,
    ),
    "fpocket": (
        "doi:10.1186/1471-2105-10-168",
        "Fpocket: an open source platform for ligand pocket detection",
        "10.1186/1471-2105-10-168",
        ["Le Guilloux, Vincent", "Schmidtke, Peter", "Tufféry, Pierre"],
        2009,
    ),
    "hess_overlap": (
        "doi:10.1103/PhysRevE.65.031910",
        "Convergence of sampling in protein simulations",
        "10.1103/PhysRevE.65.031910",
        ["Hess, Berk"],
        2002,
    ),
    "matrix_tree": (
        "doi:10.1002/andp.18471481202",
        "Ueber die Auflösung der Gleichungen, auf welche man bei der Untersuchung der linearen Vertheilung galvanischer Ströme geführt wird",
        "10.1002/andp.18471481202",
        ["Kirchhoff, Gustav"],
        1847,
    ),
    "transfer_current": (
        "doi:10.1214/aop/1176989121",
        "Local Characteristics, Entropy and Limit Theorems for Spanning Trees and Domino Tilings Via Transfer-Impedances",
        "10.1214/aop/1176989121",
        ["Burton, Robert", "Pemantle, Robin"],
        1993,
    ),
    "tree_ensemble": (
        "doi:10.1088/1478-3975/ae9e79",
        "Spanning-tree thermostatistics of protein allostery: an exact Kirchhoff framework with application to oncogenic KRAS",
        "10.1088/1478-3975/ae9e79",
        ["Senguler Ciftci, Fatma", "Erman, Burak"],
        2026,
    ),
    "tree_paths": (
        "doi:10.1103/wsf9-5b8b",
        "Intrinsic noise suppression in protein allostery: Quantifying pathway redundancy via spanning tree statistics",
        "10.1103/wsf9-5b8b",
        ["Erman, Burak"],
        2026,
    ),
    "GNM_passage_times": (
        "doi:10.1371/journal.pcbi.0030172",
        "Signal propagation in proteins and relation to equilibrium fluctuations",
        "10.1371/journal.pcbi.0030172",
        ["Chennubhotla, Chakra", "Bahar, Ivet"],
        2007,
    ),
    "GNM_entropy_transfer": (
        "doi:10.1002/prot.25272",
        "Causality, transfer entropy, and allosteric communication landscapes in proteins with harmonic interactions",
        "10.1002/prot.25272",
        ["Hacısuleyman, Aysima", "Erman, Burak"],
        2017,
    ),
    "ESSA2": (
        "ref:prody:essa2:cfbbacc6",
        "ProDy ESSA2 reference implementation",
        None,
        [],
        2026,
    ),
    "chromatin_gnm": (
        "doi:10.1093/nar/gkx172",
        "Chromosomal dynamics predicted by an elastic network model explains genome-wide accessibility and long-range couplings",
        "10.1093/nar/gkx172",
        ["Sauerwald, Natalie", "Zhang, She", "Kingsford, Carl", "Bahar, Ivet"],
        2017,
    ),
    "explicit_membrane": (
        "doi:10.1016/j.bpj.2012.02.028",
        "Constraints imposed by the membrane selectively guide the alternating access dynamics of the glutamate transporter GltPh",
        "10.1016/j.bpj.2012.02.028",
        ["Lezon, Timothy R.", "Bahar, Ivet"],
        2012,
    ),
    "APOP": (
        "doi:10.1093/bioinformatics/btad275",
        "Predicting allosteric pockets in protein biological assemblages",
        "10.1093/bioinformatics/btad275",
        [
            "Kumar, Ambuj",
            "Kaynak, Burak T.",
            "Dorman, Karin S.",
            "Doruker, Pemra",
            "Jernigan, Robert L.",
        ],
        2023,
    ),
    "RTB": (
        "pmid:10944387",
        "Normal modes for large molecules with arbitrary block partitions",
        None,
        [],
        2000,
    ),
    "VSA": (
        "doi:10.1063/1.3013558",
        "Vibrational subsystem analysis: A method for probing free energies and correlations in the harmonic limit",
        "10.1063/1.3013558",
        [
            "Woodcock, H. Lee",
            "Zheng, Wenjun",
            "Ghysels, An",
            "Shao, Yihan",
            "Kong, Jing",
            "Brooks, Bernard R.",
        ],
        2008,
    ),
    "collectivity": (
        "doi:10.1063/1.469213",
        "Collective protein dynamics and nuclear spin relaxation",
        "10.1063/1.469213",
        ["Brüschweiler, Rafael"],
        1995,
    ),
    "membrane": (
        "pmid:22455916",
        "Anisotropic network models in a membrane environment",
        None,
        [],
        2012,
    ),
    "generalized": (
        "ref:prody:genanm:cfbbacc6",
        "ProDy generalized ANM reference implementation",
        None,
        [],
        2026,
    ),
    "tensorial": (
        "doi:10.1002/prot.24153",
        "Tensorial elastic network model for protein dynamics: Integration of the anisotropic network model with bond-bending and twist elasticities",
        "10.1002/prot.24153",
        ["Srivastava, Amit", "Ben Halevi, Roee", "Veksler, Alexander", "Granek, Rony"],
        2012,
    ),
    "sequence": (
        "ref:prody:gamma:cfbbacc6",
        "ProDy structure-based spring laws reference",
        None,
        [],
        2026,
    ),
    "residue_extension": (
        "ref:prody:editing:cfbbacc6",
        "ProDy per-residue mode extension reference",
        None,
        [],
        2026,
    ),
    "radial_mode_interpolation": (
        "doi:10.1063/1.3167410",
        "Bend-twist-stretch model for coarse elastic network simulation of biomolecular motion",
        "10.1063/1.3167410",
        ["Stember, Joseph N.", "Wriggers, Willy"],
        2009,
    ),
    "modehunter": (
        "doi:10.1021/acs.jpcb.4c05077",
        "ModeHunter: A Package for the Reductionist Analysis, Animation, and Application of Elastic Biomolecular Motion",
        "10.1021/acs.jpcb.4c05077",
        [
            "Wriggers, Willy",
            "Alshammari, Maytha",
            "Stember, Joseph N.",
            "Stolzenberg, Sebastian",
            "Metwally, Essam",
            "Auer, Manfred",
            "He, Jing",
            "Weinstein, Harel",
        ],
        2025,
    ),
    "gaussian_mode_sampling": (
        "ref:prody:sampling:cfbbacc6",
        "ProDy sampleModes",
        None,
        None,
        None,
    ),
    "secondary_structure_background": (
        "doi:10.1371/journal.pcbi.1000816",
        "Using Entropy Maximization to Understand the Determinants of Structural Dynamics beyond Native Contact Topology",
        "10.1371/journal.pcbi.1000816",
        ["Lezon, Timothy R.", "Bahar, Ivet"],
        2010,
    ),
    "signdy": (
        "doi:10.1093/molbev/msz102",
        "Shared Signature Dynamics Tempered by Local Fluctuations Enables Fold Adaptability and Specificity",
        "10.1093/molbev/msz102",
        [],
        2019,
    ),
    "adaptive": (
        "doi:10.1371/journal.pcbi.1000360",
        "Allosteric transitions of supramolecular systems explored by network models: application to chaperonin GroEL",
        "10.1371/journal.pcbi.1000360",
        ["Yang, Zheng", "Májek, Peter", "Bahar, Ivet"],
        2009,
    ),
    "adaptive_reference": (
        "ref:prody:adaptive:cfbbacc6",
        "ProDy adaptive ANM reference implementation",
        None,
        [],
        2026,
    ),
    "clustenm": (
        "pmcid:PMC5088496",
        "ClustENM: ENM-Based Sampling of Essential Conformational Space at Full Atomic Resolution",
        "10.1021/acs.jctc.6b00319",
        ["Kurkcuoglu, Zeynep", "Bahar, Ivet", "Doruker, Pemra"],
        2016,
    ),
    "clustenmd": (
        "doi:10.1093/bioinformatics/btab496",
        "ClustENMD: efficient sampling of biomolecular conformational space at atomic resolution",
        "10.1093/bioinformatics/btab496",
        ["Kaynak, Burak T.", "Zhang, She", "Bahar, Ivet", "Doruker, Pemra"],
        2021,
    ),
    "anmd": (
        "doi:10.1016/j.isci.2022.103939",
        "Impact of new variants on SARS-CoV-2 infectivity and neutralization: A molecular assessment of the alterations in the spike-host protein interactions",
        "10.1016/j.isci.2022.103939",
        [
            "Cheng, Mary Hongying",
            "Krieger, James M.",
            "Banerjee, Anupam",
            "Xiang, Yufei",
            "Kaynak, Burak",
            "Shi, Yi",
            "Arditi, Moshe",
            "Bahar, Ivet",
        ],
        2022,
    ),
    "anmd_reference": (
        "ref:prody:anmd:cfbbacc6",
        "ProDy runANMD reference implementation",
        None,
        [],
        2026,
    ),
    "clustrtb_reference": (
        "ref:prody:clustenm:cfbbacc6",
        "ProDy ClustENM and ClustRTB reference implementation",
        None,
        [],
        2026,
    ),
}

# Store the provider bibliography offline. Use the same records as MolSysMT so
# the assignment and later ENM analyses can share an application capture.
_ASSIGNMENT_REFERENCES = {
    "DSSP": {
        "id": "doi:10.1002/bip.360221211",
        "type": "article",
        "doi": "10.1002/bip.360221211",
        "url": "https://doi.org/10.1002/bip.360221211",
        "title": "Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features",
        "authors": ["Kabsch, W.", "Sander, C."],
        "year": 1983,
        "journal": "Biopolymers",
        "volume": "22",
        "pages": "2577-2637",
    },
    "mdtraj": {
        "id": "doi:10.1016/j.bpj.2015.08.015",
        "type": "article",
        "doi": "10.1016/j.bpj.2015.08.015",
        "url": "https://doi.org/10.1016/j.bpj.2015.08.015",
        "title": "MDTraj: A Modern Open Library for the Analysis of Molecular Dynamics Trajectories",
        "authors": [
            "McGibbon, Robert T.",
            "Beauchamp, Kyle A.",
            "Harrigan, Matthew P.",
            "Klein, Christoph",
            "Swails, Jason M.",
            "Hernández, Carlos X.",
            "Schwantes, Christian R.",
            "Wang, Lee-Ping",
            "Lane, Thomas J.",
            "Pande, Vijay S.",
        ],
        "year": 2015,
        "journal": "Biophysical Journal",
        "volume": "109",
        "pages": "1528-1532",
    },
}


@contextmanager
def attribution():
    """Enable Ackredit for completed operations in the current application session."""
    token = _ENABLED.set(True)
    try:
        yield
    finally:
        _ENABLED.reset(token)


@contextmanager
def _without_tracking():
    """Defer optional tracking to the enclosing scientific operation."""
    token = _ENABLED.set(False)
    try:
        yield
    finally:
        _ENABLED.reset(token)


def _entry(key):
    if key == "clustenmd_selection":
        key = "clustenmd"
    if key in _ASSIGNMENT_REFERENCES:
        return deepcopy(_ASSIGNMENT_REFERENCES[key])
    if key == "footprint":
        # Identify the local partner comparison by the content of its source file.
        version = "899ab943a377e3dc36deac47300df6efd78dc6a83ad27312f6927c72bef65c50"
        return {
            "id": f"ref:allomt:partner_mechanics:{version}",
            "type": "software",
            "title": "AlloMT partner mechanics comparison (examples/_partner_mechanics.py)",
            "version": f"sha256:{version}",
            "url": "https://git.uibcdf.org/MolI/allomt/issues/41",
        }
    if key == "nrgten_reference":
        version = "b7d33db846e1bfbaa2b790f341ee442eaf84889d"
        return {
            "id": f"ref:nrgten:encom:{version}",
            "type": "software",
            "title": "NRGTEN reference ENCoM implementation",
            "version": version,
            "url": f"https://github.com/gregorpatof/nrgten_package/blob/{version}/src/nrgten/encom.py",
            "doi": "10.1093/bioinformatics/btab189",
        }
    software, separator, version = key.partition(":")
    if separator and software in _EXECUTED_SOFTWARE:
        title, url = _EXECUTED_SOFTWARE[software]
        item = dict(
            id=f"software:{key}",
            type="software",
            title=title,
            url=url,
            version=version,
        )
        if software == "molsysmt":
            item.update(
                doi="10.5281/zenodo.1298752",
                authors=["Prada-Gracia, Diego", "Moreno-Vargas, Liliana M."],
            )
        return item
    item_id, title, doi, authors, year = _REFERENCES[key]
    if item_id.startswith("ref:prody:"):
        module = item_id.split(":")[2]
        modules = {
            "adaptive": "adaptive",
            "anmd": "anmd",
            "gamma": "gamma",
            "essa2": "essa2",
            "genanm": "generalized_anm",
            "editing": "editing",
            "sampling": "sampling",
            "clustenm": "clustenm",
        }
        url = f"https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/{modules[module]}.py"
        return dict(
            id=item_id,
            type="software",
            title=title,
            authors=["ProDy developers"],
            version="cfbbacc60722074c9e91f802f04dba0caee2f1f9",
            url=url,
        )
    record = dict(id=item_id, type="article", title=title, year=year)
    if doi is not None:
        record["doi"] = doi
    if authors:
        record["authors"] = list(authors)
    return record


def _usage(key, item):
    if key == "laplacian_minors":
        return "scientific_criterion", {
            "method": "normalized anchored Gram determinant",
        }
    if key == "ligand_mobility":
        return "scientific_background", {
            "method": "GNM fluctuation changes on ligand addition",
            "implementation": "adaptation",
            "stage": "raw comparison",
        }
    if key == "packing_background":
        return "scientific_background", {
            "method": "inverse local contact density",
            "implementation": "reciprocal sum of incident ENM spring weights",
        }
    if key == "uanm_background":
        return "scientific_background", {
            "method": "ordered log frequency shifts on ligand binding",
            "implementation": "equal-mass central ANM comparison",
        }
    if key == "respec_background":
        return "scientific_background", {
            "method": "atomic contributions to reduced spring weights",
            "implementation": "exponential atomic distance spring",
        }
    if key == "tree_ensemble":
        return "scientific_criterion", {
            "method": "weighted spanning trees on the supplied GNM",
        }
    if key == "tree_paths":
        return "scientific_criterion", {
            "method": "probabilities conditional on supplied simple paths",
        }
    if key == "footprint":
        return "reference_implementation", {
            "software": "AlloMT",
            "method": "uniform reinforcement of internal footprint contacts",
            "implementation": "adaptation",
        }
    if key == "atomic_contacts":
        return "scientific_background", {
            "method": "atomic contact projection",
            "implementation": "adaptation",
        }
    if key == "clustenm":
        return "scientific_background", {
            "method": "ClustENM",
            "stage": "generational_sampling",
            "implementation": "adaptation",
        }
    if key == "clustenmd_selection":
        return "scientific_background", {
            "method": "ClustENMD",
            "stage": "representative_selection",
        }
    if key == "clustenmd":
        return "scientific_criterion", {
            "method": "ClustENMD",
            "stage": "representative_dynamics",
            "implementation": "adaptation",
        }
    if key in (
        "secondary_structure_background",
        "normal_mode_guided_md",
        "collective_md",
    ):
        return "scientific_background", {}
    if item["id"].startswith("ref:prody:"):
        return "reference_implementation", {
            "software": "ProDy",
            "version": item["version"],
        }
    if key == "nrgten_reference":
        return "reference_implementation", {
            "software": "NRGTEN",
            "version": item["version"],
        }
    software, separator, _ = key.partition(":")
    if separator and software in _EXECUTED_SOFTWARE:
        return "executed_software", {"software": software, "version": item["version"]}
    if key == "mdtraj":
        return "reference_implementation", {"software": "mdtraj"}
    return "scientific_criterion", {}


def record(operation, methods):
    """Return detached bibliography and optionally record real provider usage."""
    from . import __version__

    methods = tuple(dict.fromkeys(methods))
    entries = [_entry(method) for method in methods]
    data = {
        "operation": operation,
        "producer": "ElastNetMT",
        "version": __version__,
        "references": entries,
    }
    enabled = _ENABLED.get()
    portable_uses = operation in (
        "anchored_fluctuations",
        "compare_partner_mobility",
        "compare_b_factors",
        "predict_b_factors",
        "compare_partner_frequencies",
        "scan_interface_stiffness",
        "sample_conformations",
        "inspect_sampled_motion",
        "screen_sampled_geometry",
        "spanning_tree_statistics",
        "find_spanning_tree_paths",
        "compare_configurational_work",
        "site_restraint_work",
    )
    if portable_uses or enabled:
        uses = []
        for method, item in zip(methods, entries, strict=True):
            role, context = _usage(method, item)
            uses.append({"item_id": item["id"], "roles": [role], "context": context})
        if portable_uses:
            data["uses"] = uses
    if enabled:
        try:
            if is_installed("ackredit"):
                provider = import_module("ackredit")
                with provider.capture(
                    operation,
                    context={"producer": "ElastNetMT", "version": __version__},
                ) as capture:
                    with provider.scope(operation):
                        for item, use in zip(entries, uses, strict=True):
                            provider.register_item(**item)
                            provider.track_item(**use)
                data["ackredit"] = capture.attribution.to_dict()
        except Exception as exc:
            emit_catalog(
                "ENM-W020",
                exception_type=type(exc).__name__,
                source="elastnetmt.attribution",
            )
    return data
