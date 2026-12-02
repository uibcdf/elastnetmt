"""Portable metadata for the MolSysMT mechanics used by ElastNetMT."""

import hashlib

from .._pyunitwizard import puw


def mechanical_fingerprint(system):
    from openmm import XmlSerializer

    return hashlib.sha256(XmlSerializer.serialize(system).encode("utf-8")).hexdigest()


def minimization_report_record(report):
    """Copy a provider report and encode its force quantities with units."""
    report = dict(report)
    for name in ("force_tolerance", "force_rms"):
        value = report[name]
        if value is not None:
            report[name] = {
                "value": float(puw.get_value(value, to_unit="kJ/mol/nm")),
                "unit": "kJ/mol/nm",
            }
    return report
