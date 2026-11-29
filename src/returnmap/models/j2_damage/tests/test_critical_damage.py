"""The critical damage D_c: D stops there, and the computation goes on.

The damage law has no bound of its own: with a small damage strength, or a
large strain, ``D`` passes 1, where the effective stress ``σ / (1 − D)`` has no
meaning.  ``D_c`` holds it.  What these tests pin down, for the nine classes:

* ``0 <= D <= D_c`` on every step, ``D`` never decreases, and it reaches
  ``D_c`` exactly and stays;
* below ``D_c`` nothing changes (the same run with the cut-off out of reach is
  identical, bit for bit);
* past ``D_c`` the plasticity still does not see the damage (weak coupling);
* ``D_c = 0`` switches the damage off;
* the common checks pass on a run that reaches ``D_c``.
"""

import numpy as np
import pytest

from returnmap import models
from returnmap.models import J2Isotropic
from returnmap.simulation import FieldHistory, PythonIntegrator, StrainDriver
from returnmap.verification import check_model, standard_histories

FAMILY = ["J2IsotropicDamage", "J2IsotropicDamageCrackClosure", "J2IsotropicDamageUnilateral"]
CLASSES = [getattr(models, name + dim) for name in FAMILY for dim in ("3D", "PS", "1D")]

#: A damage strength that takes D to the cut-off within a few per cent of strain.
STRONG = dict(S=0.05, D_c=0.3)


def cyclic(model, amplitude=0.03, n=15):
    """First strain component 0 → +a → −a → +a, the others zero."""
    return FieldHistory.cyclic_strain(
        [amplitude, -amplitude, amplitude], n_per_segment=n, ntens=model.ntens)


def run(model, load=None):
    result = StrainDriver(PythonIntegrator(model)).run(load or cyclic(model))
    assert result.converged
    return result


@pytest.mark.parametrize("cls", CLASSES, ids=lambda cls: cls.__name__)
def test_damage_stays_between_zero_and_the_critical_damage(cls):
    model = cls.at_defaults(**STRONG)
    D = run(model).history("D")
    assert np.all(D >= 0.0) and np.all(D <= model.D_c)
    assert np.all(np.diff(D) >= 0.0)
    reached = np.nonzero(D == model.D_c)[0]
    assert len(reached) > 5, "the run does not reach the critical damage"
    assert np.all(D[reached[0]:] == model.D_c)          # and stays there


@pytest.mark.parametrize("cls", CLASSES, ids=lambda cls: cls.__name__)
def test_below_the_critical_damage_nothing_changes(cls):
    load = cyclic(cls.at_defaults(), amplitude=0.01)
    near = run(cls.at_defaults(D_c=0.5), load)
    far = run(cls.at_defaults(D_c=0.99), load)
    assert 0.0 < near.history("D").max() < 0.4
    np.testing.assert_array_equal(near.stress, far.stress)
    np.testing.assert_array_equal(near.history("D"), far.history("D"))


@pytest.mark.parametrize("cls", CLASSES, ids=lambda cls: cls.__name__)
def test_the_plasticity_does_not_see_the_damage_past_the_cut_off(cls):
    """Effective stress and plastic strain are those of the undamaged J2."""
    model = cls.at_defaults(**STRONG)
    undamaged = J2Isotropic(
        dimension=model.dimension,
        **{name: getattr(model, name) for name in J2Isotropic.param_names})
    load = cyclic(model)
    damaged, reference = run(model, load), run(undamaged, load)
    D = damaged.history("D")
    assert D[-1] == model.D_c

    np.testing.assert_allclose(
        damaged.history("ep"), reference.history("ep"), rtol=1e-9, atol=1e-14)
    if "stress_eff" in model.state_names:           # the unilateral model carries it
        effective = damaged.history("stress_eff")
    else:
        effective = damaged.stress / (1.0 - D)[:, None]
    scale = np.max(np.abs(reference.stress))
    np.testing.assert_allclose(effective, reference.stress, rtol=0.0, atol=1e-8 * scale)


@pytest.mark.parametrize("cls", CLASSES, ids=lambda cls: cls.__name__)
def test_a_critical_damage_of_zero_switches_the_damage_off(cls):
    model = cls.at_defaults(S=STRONG["S"], D_c=0.0)
    undamaged = J2Isotropic(
        dimension=model.dimension,
        **{name: getattr(model, name) for name in J2Isotropic.param_names})
    load = cyclic(model)
    damaged, reference = run(model, load), run(undamaged, load)
    assert np.all(damaged.history("D") == 0.0)
    scale = np.max(np.abs(reference.stress))
    np.testing.assert_allclose(damaged.stress, reference.stress, rtol=0.0, atol=1e-8 * scale)


@pytest.mark.parametrize(
    "cls", [getattr(models, name + "1D") for name in FAMILY], ids=lambda cls: cls.__name__)
def test_uniaxial_stress_past_the_cut_off(cls):
    """In tension σ = (1 − D_c)(σ_y0 + H p) once D has stopped."""
    model = cls.at_defaults(S=STRONG["S"], D_c=0.1)
    load = FieldHistory.cyclic_strain([0.06], n_per_segment=30, ntens=1)
    result = run(model, load)
    D, p = result.history("D"), result.history("ep")
    held = D == model.D_c
    assert held.sum() > 5
    expected = (1.0 - model.D_c) * (model.sigma_y0 + model.H * p)
    np.testing.assert_allclose(np.ravel(result.stress)[held], expected[held], rtol=1e-9)


@pytest.mark.slow
@pytest.mark.parametrize("cls", CLASSES, ids=lambda cls: cls.__name__)
def test_common_checks_pass_on_a_run_that_reaches_the_critical_damage(cls):
    """Convergence and the consistent tangent, on the step that reaches D_c
    and on those after it."""
    model = cls.at_defaults(S=0.002, D_c=0.2)
    for name, load in standard_histories(model).items():
        assert run(model, load).history("D")[-1] == model.D_c, name
    report = check_model(model)
    assert report.passed, report.summary()
