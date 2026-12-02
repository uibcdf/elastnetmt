# DepDigest configuration for ElastNetMT

LIBRARIES = {
    "ackredit": {
        "type": "soft",
        "pypi": None,
        "conda": "ackredit",
        "conda_channel": "uibcdf",
    },
    "numpy": {"type": "hard", "pypi": "numpy"},
    "scipy": {"type": "hard", "pypi": "scipy", "conda": "scipy"},
    "pyunitwizard": {"type": "hard", "pypi": "pyunitwizard"},
    "molsysmt": {"type": "hard", "pypi": "molsysmt"},
    "openmm": {
        "type": "soft",
        "pypi": "openmm",
        "conda": "openmm",
        "conda_channel": "conda-forge",
    },
    "pdbfixer": {"type": "soft", "pypi": None, "conda": "pdbfixer"},
    "tqdm": {"type": "hard", "pypi": "tqdm"},
    "sklearn": {"type": "soft", "pypi": "scikit-learn", "conda": "scikit-learn"},
    "lindelint": {"type": "soft", "pypi": "lindelint"},
    "membranemt": {"type": "soft", "pypi": None, "conda": None},
    "nglview": {"type": "soft", "pypi": "nglview"},
    "matplotlib": {"type": "hard", "pypi": "matplotlib"},
    "cupy": {"type": "soft", "pypi": "cupy"},
    "numba": {"type": "soft", "pypi": "numba", "conda": "numba"},
    "cooler": {
        "type": "soft",
        "pypi": "cooler",
        "conda": "cooler",
        "conda_channel": "bioconda",
    },
    "mrcfile": {
        "type": "soft",
        "pypi": "mrcfile",
        "conda": "mrcfile",
        "conda_channel": "conda-forge",
    },
}

MAPPING = {
    "Trajectory": "molsysmt",
    "MolecularSystem": "molsysmt",
    "Interpolator": "lindelint",
    "LinearRegression": "sklearn",
    "NGLWidget": "nglview",
    "cupy_array": "cupy",
}
