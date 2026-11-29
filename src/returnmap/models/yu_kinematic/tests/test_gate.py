"""The stagnation gate does not depend on the size of the increment.

The gate reads ``g`` -- how far beta ends the step outside the stagnation
surface of the start of the step -- in units of the step beta takes.  While
beta pushes the surface out, ``g`` is the whole of that step however small the
increment is, so the gate is 1 and ``R`` advances by its law.  (Read in stress
units, as it used to be, ``g`` falls inside the smoothing band once the
increment is small, the gate tends to 1/2 and ``R`` grows at half its rate.)
"""

import numpy as np
import pytest

from returnmap.models import YUKinematic1D, YUKinematic3D, YUKinematicPS
from returnmap.simulation import FieldHistory, FieldType, PythonIntegrator, StrainDriver

#: The size of the small increments, and how many of them.
SMALL = 1.0e-8
N_SMALL = 5


def small_outward_steps(ntens):
    """The first strain component alone, 0 -> 0.02 in 20 steps and then five
    increments of 1e-8: a strain-controlled run that keeps pushing the
    stagnation surface out."""
    axial = np.concatenate([
        np.linspace(0.0, 0.02, 20 + 1)[1:], 0.02 + SMALL * np.arange(1, N_SMALL + 1),
    ])
    strain = np.zeros((len(axial), ntens))
    strain[:, 0] = axial
    return FieldHistory(FieldType.STRAIN, strain)


def previous(history):
    """The value at the start of each step; the run starts from zero."""
    return np.concatenate([np.zeros_like(history[:1]), history[:-1]])


@pytest.mark.parametrize("cls", [YUKinematic3D, YUKinematicPS, YUKinematic1D])
def test_gate_is_open_on_small_steps_that_push_the_surface_out(cls):
    model = cls.at_defaults()
    result = StrainDriver(PythonIntegrator(model)).run(small_outward_steps(model.ntens))
    assert result.converged
    small = slice(-N_SMALL, None)
    assert all(r.is_plastic for r in result.step_results[small])

    R, r = result.history("R"), result.history("r")
    # The plastic multiplier of the step, in the measure R's law is written in
    # (the plane-stress class takes its own multiplier, of another size).
    dp = result.history("eps_eq") - previous(result.history("eps_eq"))
    assert np.all(dp[small] > 0.0) and np.all(dp[small] < 2.0 * SMALL)

    # R advances by its law, with no gate in front ...
    R_n = previous(R)
    ungated = (R_n + model.k * model.Rsat * dp) / (1.0 + model.k * dp) - R_n
    error = np.max(np.abs((R - R_n)[small] - ungated[small])) / np.max(np.abs(ungated[small]))
    assert error <= 1e-3, error
    # ... and the stagnation surface grows on every one of the steps.
    assert np.all((r - previous(r))[small] > 0.0)
