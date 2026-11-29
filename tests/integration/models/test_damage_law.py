"""``CriticalDamage`` and ``LemaitreDamage`` — the damage law a model is coupled to.

The law is shared so that every damage-coupled model has the same parameters
and the same cut-off, whatever its plasticity.  The cut-off is tested on its
own and under a law other than Lemaitre's; Lemaitre's law on its own, and on
a plasticity other than the one the shipped damage models use:
Armstrong-Frederick kinematic hardening in the effective stress space,
written in this file with the mix-ins (the law, and ``EffectiveStress`` for
the way the damage acts on the stress).
"""

import autograd
import autograd.numpy as anp
import numpy as np
import pytest

from returnmap.core import (
    Explicit, Implicit, MaterialModel, NTENS, ParamMeta, SCALAR, SOLID_3D,
)
from returnmap.models import (
    AFKinematic3D, CriticalDamage, EffectiveStress, J2IsotropicDamage, LemaitreDamage,
)
from returnmap.simulation import FieldHistory, PythonIntegrator, StrainDriver
from returnmap.utils import smooth_macaulay
from returnmap.verification import check_model


# ---------------------------------------------------------------------------
# The cut-off, under a law other than Lemaitre's
# ---------------------------------------------------------------------------

class _StrainLaw(CriticalDamage):
    """``dD = dp / p_f``: the damage grows with the plastic strain alone."""

    damage_param_names = ["p_f", *CriticalDamage.damage_param_names]
    damage_param_meta = {
        "p_f": ParamMeta(doc="Plastic strain at D = 1", default=1.0, bounds=(1e-3, 10.0)),
        **CriticalDamage.damage_param_meta,
    }

    def __init__(self, p_f, D_c):
        self.p_f, self.D_c = p_f, D_c

    def damage_update(self, D_n, p_new, p_n):
        return self.hold(D_n, (p_new - p_n) / self.p_f)


STRAIN_LAW = _StrainLaw(p_f=0.5, D_c=0.3)


def test_the_critical_damage_is_declared_once_for_every_law():
    assert CriticalDamage.damage_param_names == ["D_c"]
    meta = CriticalDamage.damage_param_meta["D_c"]
    assert meta.doc and meta.bounds == (0.0, 0.99) and meta.default == 0.5
    for law in (LemaitreDamage, _StrainLaw):
        assert issubclass(law, CriticalDamage)
        assert law.damage_param_names[-1] == "D_c"                  # the law's own in front
        assert law.damage_param_meta["D_c"] is meta


def test_hold_is_the_plain_minimum():
    law = STRAIN_LAW
    assert float(law.hold(0.1, 0.05)) == 0.1 + 0.05                 # bit for bit below D_c
    assert float(law.hold(0.1, 0.0)) == 0.1                         # no growth, no change
    assert float(law.hold(0.29, 0.05)) == law.D_c
    assert float(law.hold(0.25, 0.05)) == law.D_c                   # the tie
    assert float(law.hold(law.D_c, 0.0)) == law.D_c
    assert float(law.hold(law.D_c, 7.0)) == law.D_c


def test_hold_has_no_derivative_at_the_critical_damage():
    """Also at the tie: a step that starts at D_c, evaluated at Δλ = 0."""
    law = STRAIN_LAW
    for dD in (0.0, 0.2):
        assert float(autograd.grad(lambda dD: law.hold(law.D_c, dD))(dD)) == 0.0
        assert float(autograd.grad(lambda D_n: law.hold(D_n, dD))(law.D_c)) == 0.0
    assert float(autograd.grad(lambda dD: law.hold(0.1, dD))(0.05)) == 1.0
    assert float(autograd.grad(lambda D_n: law.hold(D_n, 0.05))(0.1)) == 1.0


def test_another_law_is_held_at_the_critical_damage():
    law, D, history = STRAIN_LAW, 0.0, []
    p = np.linspace(0.0, 0.3, 31)
    for p_n, p_new in zip(p[:-1], p[1:]):
        D = float(law.damage_update(D, p_new, p_n))
        history.append(D)
    history = np.array(history)
    below = history < law.D_c
    np.testing.assert_allclose(history[below], p[1:][below] / law.p_f, rtol=1e-12)
    assert np.all(np.diff(history) >= 0.0)
    assert 5 < below.sum() < 25 and np.all(history[~below] == law.D_c)


# ---------------------------------------------------------------------------
# Lemaitre's law on its own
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
    growth = (Y / LAW.S) ** LAW.s * (
        float(smooth_macaulay(p_new - LAW.p_D)) - float(smooth_macaulay(p_n - LAW.p_D)))
    expected = D_n + growth
    assert expected < LAW.D_c
    assert float(LAW.damage_increment(Y, p_new, p_n)) == growth           # bit for bit
    assert float(LAW.damage_update(D_n, Y, p_new, p_n)) == expected


def test_the_increment_is_not_cut_off():
    """``damage_update`` is ``hold`` of ``damage_increment``; the increment alone has no bound."""
    Y, p_new, p_n = 50.0, 0.5, 0.02
    growth = float(LAW.damage_increment(Y, p_new, p_n))
    assert growth > 1.0
    assert float(LAW.damage_update(0.1, Y, p_new, p_n)) == float(LAW.hold(0.1, growth)) == LAW.D_c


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

class _AFDamage3D(LemaitreDamage, EffectiveStress, MaterialModel):
    """Armstrong-Frederick kinematic hardening with weakly coupled Lemaitre damage.

    The plasticity of ``AFKinematic3D``, written in the effective stress
    ``σ̃ = σ / (1 − D)``.  The damage law, the map between σ and σ̃ and the
    energy release rate are the mix-ins'; the model writes its plasticity and
    the two rows of the residual.
    """

    dimension = SOLID_3D
    param_names = ["E", "nu", "sigma_y0", "C_k", "gamma", *LemaitreDamage.damage_param_names]
    param_meta = {**AFKinematic3D.param_meta, **LemaitreDamage.damage_param_meta}

    stress = Implicit(shape=NTENS, doc="nominal stress")
    alpha = Explicit(shape=NTENS, doc="backstress (effective space)")
    ep = Explicit(shape=SCALAR, doc="equivalent plastic strain")
    D = Implicit(shape=SCALAR, doc="damage")

    def elastic_stiffness(self, state):
        return self.damaged_stiffness(state["D"])

    def _f(self, stress_eff, alpha):
        return self.vonmises_norm(self.dev(stress_eff) - alpha) - self.sigma_y0

    def yield_function(self, state):
        return self._f(self.effective_stress(state["stress"], state["D"]), state["alpha"])

    def flow(self, state):
        stress_eff = self.effective_stress(state["stress"], state["D"])
        return self.strain_flow(autograd.grad(self._f)(stress_eff, state["alpha"]))

    def update_state(self, new, dlambda, inc):
        alpha_new = (
            inc.state_n["alpha"] + (2.0 / 3.0) * self.C_k * dlambda * self.flow(new).stress_like
        ) / (1.0 + self.gamma * dlambda)
        return [self.alpha(alpha_new), self.ep(inc.state_n["ep"] + dlambda)]

    def state_residual(self, new, dlambda, inc):
        state_n = inc.state_n
        D_n, D_1 = state_n["D"], new["D"]
        stress_eff = self.effective_stress(new["stress"], D_1)
        # The return in the effective space, σ̃ − σ̃_trial + Δλ C0 ñ, times (1 − D_n).
        R_stress = self.nominal_stress(stress_eff, D_n) - inc.trial["stress"] \
            + dlambda * (self.damaged_stiffness(D_n) @ self.flow(new).strain_like)
        Y = self.energy_release_rate(stress_eff)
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
        damaged.stress, model.nominal_stress(reference.stress, D[:, None]),
        rtol=0.0, atol=1e-8 * scale)
    np.testing.assert_allclose(
        damaged.history("alpha"), reference.history("alpha"), rtol=0.0, atol=1e-8 * scale)
    np.testing.assert_allclose(
        damaged.history("ep"), reference.history("ep"), rtol=1e-9, atol=1e-14)

    # The law, integrated outside the model on the undamaged history.
    p = reference.history("ep")
    C0 = np.asarray(model.undamaged_stiffness())
    expected, D_n = [], 0.0
    for i, stress_eff in enumerate(reference.stress):
        Y = float(stress_eff @ np.linalg.solve(C0, stress_eff)) / 2.0
        D_n = float(model.damage_update(D_n, Y, p[i], p[i - 1] if i else 0.0))
        expected.append(D_n)
    np.testing.assert_allclose(D, expected, rtol=1e-7, atol=1e-12)


@pytest.mark.slow
def test_another_plasticity_passes_the_common_checks():
    report = check_model(_AFDamage3D(**AF, S=0.02, s=1.0, p_D=0.002, D_c=0.25))
    assert report.passed, report.summary()
