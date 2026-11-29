"""``LemaitreDamage`` — the damage law a model is coupled to, whatever its plasticity.

The law is shared so that every damage-coupled model has the same parameters
and the same cut-off.  It is tested here on its own, and on a plasticity other
than the one the shipped damage models use: Armstrong-Frederick kinematic
hardening in the effective stress space, written in this file with the
mix-in.
"""

import autograd
import autograd.numpy as anp
import numpy as np
import pytest

from returnmap.core import Explicit, Implicit, MaterialModel, NTENS, SCALAR, SOLID_3D
from returnmap.models import AFKinematic3D, J2IsotropicDamage, LemaitreDamage
from returnmap.simulation import FieldHistory, PythonIntegrator, StrainDriver
from returnmap.utils import smooth_macaulay
from returnmap.verification import check_model


# ---------------------------------------------------------------------------
# The law on its own
# ---------------------------------------------------------------------------

class _Law(LemaitreDamage):
    """The mix-in with its four parameters, and nothing else."""

    def __init__(self, S, s, p_D, D_c):
        self.S, self.s, self.p_D, self.D_c = S, s, p_D, D_c


LAW = _Law(S=0.5, s=1.5, p_D=0.01, D_c=0.3)


def test_the_parameters_are_declared_once_for_every_model():
    assert LemaitreDamage.damage_param_names == ["S", "s", "p_D", "D_c"]
    assert list(LemaitreDamage.damage_param_meta) == LemaitreDamage.damage_param_names
    for name, meta in LemaitreDamage.damage_param_meta.items():
        lower, upper = meta.bounds
        assert meta.doc and lower <= meta.default <= upper, name
    assert LemaitreDamage.damage_param_meta["D_c"].bounds[1] < 1.0
    # The shipped damage models take them from here.
    assert J2IsotropicDamage.param_names[-4:] == LemaitreDamage.damage_param_names
    for name in LemaitreDamage.damage_param_names:
        assert J2IsotropicDamage.param_meta[name] is LemaitreDamage.damage_param_meta[name]


def test_no_growth_below_the_threshold():
    assert float(LAW.damage_update(0.0, 2.0, 0.008, 0.002)) == pytest.approx(0.0, abs=1e-12)


def test_growth_is_the_lemaitre_law():
    Y, p_new, p_n, D_n = 0.3, 0.05, 0.03, 0.1
    expected = D_n + (Y / LAW.S) ** LAW.s * (
        float(smooth_macaulay(p_new - LAW.p_D)) - float(smooth_macaulay(p_n - LAW.p_D)))
    assert expected < LAW.D_c
    assert float(LAW.damage_update(D_n, Y, p_new, p_n)) == expected       # bit for bit


def test_only_the_strain_past_the_threshold_counts():
    Y = 0.3
    crossing = float(LAW.damage_update(0.0, Y, 0.03, 0.0))
    beyond = float(LAW.damage_update(0.0, Y, 0.03, LAW.p_D))
    assert crossing == pytest.approx(beyond, rel=1e-9)
    assert crossing == pytest.approx((Y / LAW.S) ** LAW.s * 0.02, rel=1e-9)


@pytest.mark.parametrize("D_n", [0.0, 0.29, 0.3])
def test_it_is_held_at_the_critical_damage(D_n):
    assert float(LAW.damage_update(D_n, 50.0, 0.5, 0.02)) == LAW.D_c


def test_at_the_critical_damage_the_derivative_is_zero():
    """Also at the tie: a step that starts at D_c, evaluated at Δλ = 0."""
    for p_new in (0.02, 0.5):
        grad = autograd.grad(lambda Y: LAW.damage_update(LAW.D_c, Y, p_new, 0.02))(50.0)
        assert float(grad) == 0.0
    below = autograd.grad(lambda Y: LAW.damage_update(0.0, Y, 0.03, 0.02))(0.3)
    assert float(below) > 0.0


# ---------------------------------------------------------------------------
# Coupled to another plasticity
# ---------------------------------------------------------------------------

class _AFDamage3D(LemaitreDamage, MaterialModel):
    """Armstrong-Frederick kinematic hardening with weakly coupled Lemaitre damage.

    The plasticity of ``AFKinematic3D``, written in the effective stress
    ``σ̃ = σ / (1 − D)``; the damage is the mix-in's.
    """

    dimension = SOLID_3D
    param_names = ["E", "nu", "sigma_y0", "C_k", "gamma", *LemaitreDamage.damage_param_names]
    param_meta = {**AFKinematic3D.param_meta, **LemaitreDamage.damage_param_meta}

    stress = Implicit(shape=NTENS, doc="nominal stress")
    alpha = Explicit(shape=NTENS, doc="backstress (effective space)")
    ep = Explicit(shape=SCALAR, doc="equivalent plastic strain")
    D = Implicit(shape=SCALAR, doc="damage")

    def effective_stress(self, state):
        return state["stress"] / (1.0 - state["D"])

    def elastic_stiffness(self, state):
        return (1.0 - state["D"]) * self.isotropic_stiffness()

    def _f(self, stress_eff, alpha):
        return self.vonmises_norm(self.dev(stress_eff) - alpha) - self.sigma_y0

    def yield_function(self, state):
        return self._f(self.effective_stress(state), state["alpha"])

    def flow(self, state):
        normal = autograd.grad(self._f)(self.effective_stress(state), state["alpha"])
        return self.strain_flow(normal)

    def update_state(self, new, dlambda, inc):
        alpha_new = (
            inc.state_n["alpha"] + (2.0 / 3.0) * self.C_k * dlambda * self.flow(new).stress_like
        ) / (1.0 + self.gamma * dlambda)
        return [self.alpha(alpha_new), self.ep(inc.state_n["ep"] + dlambda)]

    def state_residual(self, new, dlambda, inc):
        state_n = inc.state_n
        D_n, D_1 = state_n["D"], new["D"]
        C0 = self.isotropic_stiffness()
        R_stress = ((1.0 - D_n) / (1.0 - D_1)) * new["stress"] - inc.trial["stress"] \
            + dlambda * (1.0 - D_n) * (C0 @ self.flow(new).strain_like)
        stress_eff = self.effective_stress(new)
        Y = ((2.0 / 3.0) * (1.0 + self.nu) * self.vonmises(stress_eff) ** 2
             + 3.0 * (1.0 - 2.0 * self.nu) * self.hydrostatic(stress_eff) ** 2) / (2.0 * self.E)
        D_law = self.damage_update(D_n, Y, new["ep"], state_n["ep"])
        return [self.stress(R_stress), self.D(self.E * (D_1 - D_law))]


AF = dict(E=210_000.0, nu=0.3, sigma_y0=250.0, C_k=20_000.0, gamma=100.0)
#: First strain component ±1.5 %, the others zero.
LOAD = FieldHistory.cyclic_strain([0.015, -0.015, 0.015], n_per_segment=15, ntens=6)


def _run(model):
    result = StrainDriver(PythonIntegrator(model)).run(LOAD)
    assert result.converged
    return result


def test_another_plasticity_takes_the_same_parameters():
    model = _AFDamage3D.at_defaults()
    assert (model.S, model.s, model.p_D, model.D_c) == (1.0, 1.0, 0.0, 0.5)


@pytest.mark.parametrize("damage", [
    dict(S=1.0, s=1.0, p_D=0.002, D_c=0.5),       # stays below the critical damage
    dict(S=0.02, s=1.0, p_D=0.002, D_c=0.25),     # reaches it
], ids=["below", "held"])
def test_another_plasticity_coupled_to_the_law(damage):
    """The effective stress, the backstress and the plastic strain are those
    of the undamaged model; D follows the law and stops at D_c."""
    model = _AFDamage3D(**AF, **damage)
    damaged, reference = _run(model), _run(AFKinematic3D(**AF))
    D = damaged.history("D")

    # Below the threshold the smooth bracket leaves D at the rounding of 1e-24.
    assert np.all(np.diff(D) >= -1e-20) and np.all(D <= model.D_c)
    assert (D[-1] == model.D_c) == (damage["D_c"] == 0.25)
    scale = np.max(np.abs(reference.stress))
    np.testing.assert_allclose(
        damaged.stress / (1.0 - D)[:, None], reference.stress, rtol=0.0, atol=1e-8 * scale)
    np.testing.assert_allclose(
        damaged.history("alpha"), reference.history("alpha"), rtol=0.0, atol=1e-8 * scale)
    np.testing.assert_allclose(
        damaged.history("ep"), reference.history("ep"), rtol=1e-9, atol=1e-14)

    # The law, integrated outside the model on the undamaged history.
    p = reference.history("ep")
    expected, D_n = [], 0.0
    for i, stress_eff in enumerate(reference.stress):
        Y = ((2.0 / 3.0) * (1.0 + model.nu) * float(model.vonmises(stress_eff)) ** 2
             + 3.0 * (1.0 - 2.0 * model.nu) * float(model.hydrostatic(stress_eff)) ** 2
             ) / (2.0 * model.E)
        D_n = float(model.damage_update(D_n, Y, p[i], p[i - 1] if i else 0.0))
        expected.append(D_n)
    np.testing.assert_allclose(D, expected, rtol=1e-7, atol=1e-12)


@pytest.mark.slow
def test_another_plasticity_passes_the_common_checks():
    report = check_model(_AFDamage3D(**AF, S=0.02, s=1.0, p_D=0.002, D_c=0.25))
    assert report.passed, report.summary()
