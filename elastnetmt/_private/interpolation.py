"""Numerical interpolation of ENM displacements between MolSysMT atom sets."""

from depdigest import dep_digest


@dep_digest("lindelint")
def interpolate_displacements(nodes, displacements, targets, engine):
    """Evaluate LinDelINT's interpolator on explicitly prepared coordinates."""
    from lindelint import Interpolator

    interpolator = Interpolator(nodes, displacements, engine=engine)
    return interpolator.do_your_thing(targets), interpolator.engine_type
