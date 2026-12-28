# DepDigest configuration for ElastNetMT

LIBRARIES = {
    "ackredit": {
        "type": "soft",
        "pypi": None,
        "conda": "ackredit",
        "channel": "uibcdf",
    },
    "numpy": {"type": "hard", "pypi": "numpy"},
    "scipy": {"type": "hard", "pypi": "scipy", "conda": "scipy"},
    "pyunitwizard": {
        "type": "hard",
        "pypi": None,
        "conda": "pyunitwizard",
        "channel": "uibcdf",
    },
    "molsysmt": {
        "type": "hard",
        "pypi": None,
        "conda": "molsysmt",
        "channel": "uibcdf",
    },
    "openmm": {
        "type": "soft",
        "pypi": "openmm",
        "conda": "openmm",
        "channel": "conda-forge",
    },
    "pdbfixer": {"type": "soft", "pypi": None, "conda": "pdbfixer"},
    "tqdm": {"type": "hard", "pypi": "tqdm"},
    "sklearn": {"type": "soft", "pypi": "scikit-learn", "conda": "scikit-learn"},
    "lindelint": {
        "type": "soft",
        "pypi": None,
        "conda": "lindelint",
        "channel": "uibcdf",
    },
    "membranemt": {"type": "soft", "pypi": None, "conda": None},
    "nglview": {"type": "soft", "pypi": "nglview"},
    "matplotlib": {"type": "hard", "pypi": "matplotlib"},
    "cupy": {"type": "soft", "pypi": "cupy"},
    "numba": {"type": "soft", "pypi": "numba", "conda": "numba"},
    "cooler": {
        "type": "soft",
        "pypi": "cooler",
        "conda": "cooler",
        "channel": "bioconda",
    },
    "mrcfile": {
        "type": "soft",
        "pypi": "mrcfile",
        "conda": "mrcfile",
        "channel": "conda-forge",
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
