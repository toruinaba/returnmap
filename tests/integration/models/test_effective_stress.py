"""``EffectiveStress`` — how a scalar damage acts on the stress.

The mix-in holds expressions on arrays and no row of a residual, so that a
return mapping written in the effective space can be used as it is.  The
expressions are tested here on their own, and then in the way such a model
uses them: the step of an undamaged model, with the damage put around it, is
compared with ``J2IsotropicDamage``, which solves for the nominal stress and
takes its tangent from autodiff.
"""

import autograd
import numpy as np
import pytest

from returnmap.core import MaterialModel, PLANE_STRESS, SOLID_3D, UNIAXIAL_1D
from returnmap.models import (
    EffectiveStress, J2Isotropic1D, J2Isotropic3D, J2IsotropicDamage,
    J2IsotropicDamage1D, J2IsotropicDamage3D, J2IsotropicDamageCrackClosure,
    J2IsotropicDamagePS, J2IsotropicDamageUnilateral, J2IsotropicPS,
)
from returnmap.simulation import FieldHistory, FieldType, PythonIntegrator, StrainDriver

DIMENSIONS = [SOLID_3D, PLANE_STRESS, UNIAXIAL_1D]


# ---------------------------------------------------------------------------
# The expressions on their own
# ---------------------------------------------------------------------------

class _Elastic(EffectiveStress, MaterialModel):
    """The mix-in on a model that has nothing but its elastic constants."""

    param_names = ["E", "nu"]

    def yield_function(self, state):
        return -1.0


@pytest.fixture
def rng():
    return np.random.default_rng(170)


def _model(dimension):
    return _Elastic(E=200_000.0, nu=0.3, dimension=dimension)


def test_the_shipped_models_take_the_map_from_the_mixin():
    assert issubclass(J2IsotropicDamage, EffectiveStress)
    assert issubclass(J2IsotropicDamageCrackClosure, EffectiveStress)
    for name in ("undamaged_stiffness", "effective_stress", "nominal_stress",
                 "damaged_stiffness", "nominal_tangent", "energy_release_rate"):
        assert name not in vars(J2IsotropicDamage), name
    # The crack-closure variant keeps its own Y; the unilateral model has
    # another map between σ and σ̃ and does not use the mix-in.
    assert "energy_release_rate" in vars(J2IsotropicDamageCrackClosure)
    assert not issubclass(J2IsotropicDamageUnilateral, EffectiveStress)


@pytest.mark.parametrize("dimension", DIMENSIONS, ids=lambda d: d.name)
def test_effective_and_nominal_stress_are_inverse(dimension, rng):
    model = _model(dimension)
    stress, D = 300.0 * rng.standard_normal(model.ntens), 0.3
    stress_eff = model.effective_stress(stress, D)
    np.testing.assert_array_equal(stress_eff, stress / 0.7)
    np.testing.assert_allclose(model.nominal_stress(stress_eff, D), stress, rtol=1e-15)
    np.testing.assert_array_equal(model.effective_stress(stress, 0.0), stress)


@pytest.mark.parametrize("dimension", DIMENSIONS, ids=lambda d: d.name)
def test_damaged_stiffness_scales_the_undamaged_one(dimension):
    model = _model(dimension)
    C0 = np.asarray(model.undamaged_stiffness())
    np.testing.assert_array_equal(C0, np.asarray(model.isotropic_stiffness()))
    np.testing.assert_array_equal(np.asarray(model.damaged_stiffness(0.25)), 0.75 * C0)


@pytest.mark.parametrize("dimension", DIMENSIONS, ids=lambda d: d.name)
def test_energy_release_rate_is_the_elastic_energy_of_the_effective_stress(dimension, rng):
    model = _model(dimension)
    stress_eff = 300.0 * rng.standard_normal(model.ntens)
    C0 = np.asarray(model.undamaged_stiffness())
    expected = 0.5 * stress_eff @ np.linalg.solve(C0, stress_eff)
    assert float(model.energy_release_rate(stress_eff)) == pytest.approx(expected, rel=1e-12)
    # Smooth at zero deviatoric stress: no triaxiality ratio in the expression.
    gradient = autograd.grad(model.energy_release_rate)(np.zeros(model.ntens))
    np.testing.assert_array_equal(gradient, np.zeros(model.ntens))


@pytest.mark.parametrize("dimension", DIMENSIONS, ids=lambda d: d.name)
def test_nominal_tangent_is_the_derivative_of_the_nominal_stress(dimension, rng):
    """σ(Δε) = (1 − D(Δε)) σ̃(Δε), for a σ̃ and a D that are not linear in Δε."""
    model = _model(dimension)
    n = model.ntens
    C0 = np.asarray(model.undamaged_stiffness())
    A = rng.standard_normal((n, n))
    b = rng.standard_normal(n)

    def stress_eff(strain_inc):
        return C0 @ strain_inc + 1e3 * (A @ strain_inc) ** 2

    def damage(strain_inc):
        return 0.1 + 0.2 * (b @ strain_inc) + (b @ strain_inc) ** 2

    def stress(strain_inc):
        return model.nominal_stress(stress_eff(strain_inc), damage(strain_inc))

    strain_inc = 1e-2 * rng.standard_normal(n)
    tangent = model.nominal_tangent(
        autograd.jacobian(stress_eff)(strain_inc), stress_eff(strain_inc),
        damage(strain_inc), autograd.grad(damage)(strain_inc),
    )
    expected = autograd.jacobian(stress)(strain_inc)
    np.testing.assert_allclose(tangent, expected, rtol=0.0, atol=1e-12 * np.max(np.abs(C0)))


# ---------------------------------------------------------------------------
# Around the step of an undamaged model
# ---------------------------------------------------------------------------

P = dict(E=200_000.0, nu=0.3, sigma_y0=250.0, H=2000.0)
DAMAGE = {
    "below": dict(S=0.5, s=1.5, p_D=0.01, D_c=0.9),     # stays below the critical damage
    "held": dict(S=0.2, s=1.5, p_D=0.01, D_c=0.1),      # reaches it
}
# The 3D direction has a (small) volumetric part: on an isochoric radial path
# dD/dΔε is parallel to σ̃, the damage term of the tangent, σ̃ ⊗ dD/dΔε, is
# symmetric, and the test would not tell it from its transpose.
CASES = [
    (J2IsotropicDamage3D, J2Isotropic3D, [1.0, -0.48, -0.5, 0.6, 0.0, 0.3]),
    (J2IsotropicDamagePS, J2IsotropicPS, [1.0, 0.3, 0.4]),
    (J2IsotropicDamage1D, J2Isotropic1D, [1.0]),
]


def _load(direction):
    """Load, partial unload, reload in a fixed direction."""
    amplitude = np.concatenate([
        np.linspace(0.0, 0.06, 31)[1:],
        np.linspace(0.06, 0.055, 4)[1:],
        np.linspace(0.055, 0.09, 16)[1:],
    ])
    return FieldHistory(FieldType.STRAIN, np.outer(amplitude, direction))


@pytest.mark.parametrize("damage", list(DAMAGE.values()), ids=list(DAMAGE))
@pytest.mark.parametrize("damaged_cls,undamaged_cls,direction", CASES,
                         ids=[case[0].__name__ for case in CASES])
def test_a_damaged_step_is_the_undamaged_step_and_three_expressions(
        damaged_cls, undamaged_cls, direction, damage):
    """What a return mapping written in the effective space has to add.

    The undamaged model gives σ̃, p and dσ̃/dΔε of each step.  The trial
    stress, the stress and the tangent of the damaged model follow from
    ``effective_stress``, ``nominal_stress`` and ``nominal_tangent``.
    """
    damaged, undamaged = damaged_cls(**P, **damage), undamaged_cls(**P)
    load = _load(direction)
    steps_d = StrainDriver(PythonIntegrator(damaged)).run(load).step_results
    steps_u = StrainDriver(PythonIntegrator(undamaged)).run(load).step_results
    assert len(steps_d) == len(steps_u) == load.data.shape[0]

    scale = max(np.max(np.abs(step.stress)) for step in steps_u)
    stiffness = np.max(np.abs(np.asarray(undamaged.isotropic_stiffness())))
    D_n, p_n = 0.0, 0.0
    n_growing = n_elastic_damaged = n_held = 0
    for step_d, step_u in zip(steps_d, steps_u):
        stress_eff = np.asarray(step_u.stress)
        tangent_eff = np.asarray(step_u.ddsdde)
        p = float(step_u.state["ep"])

        def law(stress_eff, p):
            return damaged.damage_update(D_n, damaged.energy_release_rate(stress_eff), p, p_n)

        D = float(law(stress_eff, p))
        if step_u.is_plastic:
            # f = 0 along the step: σ̃_vm = σ_y0 + H p, so H dp = ∂σ̃_vm/∂σ̃ · dσ̃.
            dp_dstrain = autograd.grad(undamaged.vonmises)(stress_eff) @ tangent_eff / P["H"]
            dD_dstrain = (autograd.grad(law, 0)(stress_eff, p) @ tangent_eff
                          + float(autograd.grad(law, 1)(stress_eff, p)) * dp_dstrain)
        else:
            dD_dstrain = np.zeros(damaged.ntens)

        # 1. the trial stress
        np.testing.assert_allclose(
            damaged.effective_stress(step_d.increment.trial["stress"], D_n),
            step_u.increment.trial["stress"], rtol=0.0, atol=1e-9 * scale)
        # 2. the stress
        assert float(step_d.state["D"]) == pytest.approx(D, rel=1e-8, abs=1e-12)
        np.testing.assert_allclose(
            step_d.stress, damaged.nominal_stress(stress_eff, D), rtol=0.0, atol=1e-9 * scale)
        # 3. the tangent
        np.testing.assert_allclose(
            np.asarray(step_d.ddsdde),
            damaged.nominal_tangent(tangent_eff, stress_eff, D, dD_dstrain),
            rtol=0.0, atol=1e-8 * stiffness)

        n_growing += bool(np.any(dD_dstrain != 0.0))
        n_elastic_damaged += (not step_u.is_plastic) and D > 1e-3
        n_held += D == damage["D_c"]
        D_n, p_n = D, p

    # The path has every kind of step the three expressions are meant for.
    assert n_growing > 5 and n_elastic_damaged > 0
    assert (n_held > 5) == (damage["D_c"] == 0.1)
