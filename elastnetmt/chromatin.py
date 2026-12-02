"""Scalar Gaussian networks whose axis consists of genomic contact bins."""

from dataclasses import dataclass

import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from scipy.sparse import csr_matrix, issparse, triu
from smonitor import signal

from ._ackredit import record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import integer, invalid
from ._private.engines import diagonalize_rust
from ._private.network_analysis import divide, positions, write_result_archive


def _bin_table(bins):
    try:
        table = tuple(
            (chromosome, integer(start, "bins"), integer(stop, "bins", 1))
            for chromosome, start, stop in bins
        )
    except (TypeError, ValueError):
        invalid("bins", "ordered (chromosome, start, stop) intervals")
    if (
        not table
        or len(table) != len(set(table))
        or any(
            not isinstance(chromosome, str) or not chromosome or stop <= start
            for chromosome, start, stop in table
        )
    ):
        invalid("bins", "distinct, nonempty, zero-based half-open genomic intervals")
    previous = {}
    for chromosome, start, stop in sorted(table):
        if start < previous.get(chromosome, 0):
            invalid("bins", "nonoverlapping bins within each chromosome")
        previous[chromosome] = stop
    return table


def _axis(values, size, name):
    if values is None:
        return np.arange(size, dtype=np.int64)
    axis = positions(values, name)
    if (
        not isinstance(axis, np.ndarray)
        or not axis.size
        or (axis < 0).any()
        or (axis >= size).any()
        or np.unique(axis).size != axis.size
    ):
        invalid(name, "distinct positions on the original genomic bin axis")
    return axis


@dataclass(frozen=True)
class HiCAnalysis:
    """Fluctuations, correlation and walk times on a recorded genomic bin table."""

    available: np.ndarray
    source_bins: np.ndarray
    receiver_bins: np.ndarray
    components: np.ndarray
    eigenvalues: np.ndarray
    fluctuations: np.ndarray
    correlations: np.ndarray
    first_passage: np.ndarray
    commute: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.hic_gnm@1"
    _arrays = (
        "available",
        "source_bins",
        "receiver_bins",
        "components",
        "eigenvalues",
        "fluctuations",
        "correlations",
        "first_passage",
        "commute",
    )
    _units = {
        "eigenvalues": "input contact weights",
        "fluctuations": "inverse input contact weights",
        "correlations": "dimensionless",
        "first_passage": "steps",
        "commute": "steps",
    }

    @property
    def bins(self):
        return tuple(tuple(row) for row in self.parameters["bins"])

    def save(self, path):
        """Save the original genomic bin intervals and selected numerical axes."""
        write_result_archive(
            path,
            {
                "schema": self._schema,
                "units": self._units,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in self._arrays},
        )

    @classmethod
    def load(cls, path):
        """Reopen a Hi-C analysis without a molecular structure or the original map."""
        arrays, meta = read_numeric_archive(path, cls._schema, cls._arrays)
        parameters, attribution = meta.get("parameters"), meta.get("attribution")
        if (
            meta.get("units") != cls._units
            or not isinstance(parameters, dict)
            or not isinstance(attribution, dict)
            or not isinstance(parameters.get("assembly"), str)
        ):
            invalid("path", "Hi-C units, genomic metadata and original attribution")
        size = len(_bin_table(parameters.get("bins")))
        source = atom_axis(arrays["source_bins"], size)
        receiver = atom_axis(arrays["receiver_bins"], size)
        available = arrays["available"]
        components = arrays["components"]
        fluctuations = arrays["fluctuations"]
        eig = arrays["eigenvalues"]
        if (
            available.shape != (size,)
            or available.dtype.kind != "b"
            or components.shape != (size,)
            or components.dtype.kind != "i"
            or not np.array_equal(components == -1, ~available)
            or np.any(components < -1)
            or fluctuations.shape != (size,)
            or fluctuations.dtype.kind != "f"
            or not np.array_equal(np.isnan(fluctuations), ~available)
            or np.any(fluctuations[available] < 0)
            or np.isinf(fluctuations).any()
            or eig.ndim != 1
            or eig.dtype.kind != "f"
            or not np.isfinite(eig).all()
            or np.any(eig <= 0)
            or np.any(np.diff(eig) < 0)
        ):
            invalid("path", "masked scalar profiles on the original genomic bins")
        shape = (len(source), len(receiver))
        considered = available[source, None] & available[receiver]
        unreachable = considered & (components[source, None] != components[receiver])
        corr = arrays["correlations"]
        if (
            corr.shape != shape
            or corr.dtype.kind != "f"
            or not np.isnan(corr[~considered]).all()
            or np.isinf(corr).any()
        ):
            invalid("path", "genomic correlations on available bin pairs")
        for key in ("first_passage", "commute"):
            values = arrays[key]
            if (
                values.shape != shape
                or values.dtype.kind != "f"
                or not np.array_equal(np.isnan(values), ~considered)
                or not np.array_equal(np.isposinf(values), unreachable)
                or np.any(values[considered] < 0)
            ):
                invalid("path", "masked, source-by-receiver genomic step counts")
        return cls(**arrays, parameters=parameters, attribution=attribution)


@dataclass(frozen=True)
class GenomicContactGNM:
    """Weighted contact graph on an original, explicitly masked genomic axis."""

    bins: tuple
    available: np.ndarray
    contact_matrix: csr_matrix
    parameters: dict

    @property
    def kirchhoff(self):
        """Return the sparse weighted Laplacian on the original bin order."""
        from scipy.sparse import diags

        return (
            diags(np.asarray(self.contact_matrix.sum(axis=1)).ravel())
            - self.contact_matrix
        ).tocsr()

    @signal(tags=["enm", "gnm", "chromatin"])
    @arg_digest()
    def analyze(self, sources=None, receivers=None, *, n_modes="all"):
        """Compute scalar profiles and selected responses without remapping bin labels.

        Low modes are the smallest positive eigenvalues across measured
        components. Spectral analysis diagonalizes the requested region;
        select a bounded genomic interval when importing a large contact map.
        """
        from . import _rust

        n = len(self.bins)
        source = _axis(sources, n, "sources")
        receiver = _axis(receivers, n, "receivers")
        upper = triu(self.contact_matrix, k=1, format="coo")
        edges = np.column_stack((upper.row, upper.col)).astype(np.int64)
        hit, commute, labels = _rust.passage_times(
            n, edges, upper.data, source, receiver
        )
        valid_pairs = self.available[source, None] & self.available[receiver]
        hit[~valid_pairs] = np.nan
        commute[~valid_pairs] = np.nan
        labels[~self.available] = -1
        keep = np.flatnonzero(self.available)
        values, vectors = diagonalize_rust(self.kirchhoff[keep][:, keep].toarray())
        tolerance = (
            32
            * np.finfo(float).eps
            * len(values)
            * max(abs(values[0]), abs(values[-1]))
        )
        positive = np.flatnonzero(values > tolerance)
        if len(values) - len(positive) != len(np.unique(labels[keep])):
            invalid(
                "contacts", "resolvable positive modes in each measured graph component"
            )
        if n_modes != "all":
            if n_modes > len(positive):
                invalid(
                    "n_modes", f"at most {len(positive)} positive modes in this region"
                )
            if (
                n_modes < len(positive)
                and values[positive[n_modes]] - values[positive[n_modes - 1]]
                <= tolerance
            ):
                invalid(
                    "n_modes", "a window including the complete boundary eigenspace"
                )
            positive = positive[:n_modes]
        eig = values[positive]
        factors = np.zeros((n, len(eig)))
        factors[keep] = vectors[:, positive] / np.sqrt(eig)
        fluctuation = np.square(factors).sum(axis=1)
        fluctuation[~self.available] = np.nan
        corr = (
            divide(
                _rust.covariance(factors[source], factors[receiver]),
                np.sqrt(fluctuation[source, None] * fluctuation[receiver]),
            )
            if len(eig)
            else np.full(hit.shape, np.nan)
        )
        return HiCAnalysis(
            self.available.copy(),
            source,
            receiver,
            labels,
            eig,
            fluctuation,
            corr,
            hit,
            commute,
            {
                **self.parameters,
                "bins": [list(row) for row in self.bins],
                "n_zero_modes": len(values) - int(np.count_nonzero(values > tolerance)),
                "n_modes": len(eig),
                "null_tolerance": tolerance,
            },
            record(
                "hic_gnm",
                [
                    "GNM",
                    "chromatin_gnm",
                    "GNM_passage_times",
                    *self.parameters.get("provider_references", []),
                ],
            ),
        )


@arg_digest()
def hic_gnm(
    contacts,
    bins,
    *,
    assembly,
    available_bins=None,
    balancing="none",
    map_source=None,
    skip_digestion=False,
):
    """Build a GNM from nonnegative symmetric Hi-C contact weights.

    Bins are ordered (chromosome, start, end) tuples with zero-based half-open
    coordinates. available_bins is a boolean mask in the same order. Zeros
    in available rows are measured zero contact. Ignore self contacts.
    """
    table = _bin_table(bins)
    size = len(table)
    if not issparse(contacts):
        contacts = np.asarray(contacts)
    if contacts.shape != (size, size) or contacts.dtype.kind not in "iuf":
        invalid("contacts", "square numerical contact weights on the declared bins")
    matrix = csr_matrix(contacts, dtype=np.float64, copy=True)
    matrix.sum_duplicates()
    if not np.isfinite(matrix.data).all() or np.any(matrix.data < 0):
        invalid(
            "contacts", "finite nonnegative weights; mark unavailable bins separately"
        )
    difference = matrix - matrix.T
    if difference.nnz and np.max(np.abs(difference.data)) > 1e-12 * np.max(matrix.data):
        invalid("contacts", "symmetric contact weights")
    matrix = (matrix * 0.5 + matrix.T * 0.5).tocsr()
    matrix.setdiag(0)
    available = (
        np.ones(size, dtype=bool)
        if available_bins is None
        else np.asarray(available_bins)
    )
    if available.shape != (size,) or available.dtype.kind != "b" or not available.any():
        invalid("available_bins", "a boolean mask with at least one available bin")
    matrix = matrix.multiply(available[:, None]).multiply(available[None, :]).tocsr()
    matrix.eliminate_zeros()
    bin_sizes = {stop - start for _, start, stop in table}
    return GenomicContactGNM(
        table,
        available.copy(),
        matrix,
        {
            "assembly": assembly,
            "coordinate_origin": "zero-based half-open",
            "bin_size_bp": bin_sizes.pop() if len(bin_sizes) == 1 else None,
            "balancing": balancing,
            "map_source": map_source,
            "contact_diagonal": "excluded",
        },
    )


@arg_digest()
@dep_digest("cooler")
def read_cooler_gnm(path, region, *, assembly, balancing="none"):
    """Read a region from .cool or a resolution-specific .mcool URI."""
    from importlib.metadata import version

    from cooler import Cooler

    dataset = Cooler(str(path))
    table = dataset.bins().fetch(region)
    column = False if balancing == "none" else balancing
    pixels = dataset.matrix(sparse=True, balance=column).fetch(region).tocsr()
    keep = None
    if column:
        keep = np.isfinite(table[column].to_numpy())
        coo = pixels.tocoo()
        usable = keep[coo.row] & keep[coo.col]
        pixels = csr_matrix(
            (coo.data[usable], (coo.row[usable], coo.col[usable])), shape=pixels.shape
        )
    network = hic_gnm(
        pixels,
        table[["chrom", "start", "end"]].itertuples(index=False, name=None),
        assembly=assembly,
        available_bins=keep,
        balancing=balancing,
        map_source=f"{path} ({region})",
        skip_digestion=True,
    )
    network.parameters["provider_references"] = [f"cooler:{version('cooler')}"]
    return network
