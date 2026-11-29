"""The map between the effective and the nominal stress of a damaged material.

The other part of a damage-coupled model that does not depend on its
plasticity (the first is the damage law,
:class:`~returnmap.models.CriticalDamage`): how a scalar damage ``D`` acts on
the stress.  It is written as expressions on arrays, not as rows of a
residual, so that a model can use them whichever way it solves its step —
with the nominal stress as the unknown, with the effective stress as the
unknown, or around a return mapping written by hand in the effective space.
"""

import autograd.numpy as anp

from returnmap._typing import Scalar, Stiffness, StressVec


class EffectiveStress:
    """Mix-in: the effective-stress concept, ``σ = (1 − D) σ̃``.

    The damage ``D`` reduces the cross-section that carries the load.  The
    effective stress ``σ̃`` is the stress on what is left, and the plasticity
    is written in it::

        σ̃ = σ / (1 − D)            C(D) = (1 − D) C0

    When the plasticity does not see ``D`` (weak coupling), a step of the
    damaged model is the step of the undamaged model in the effective space,
    with three expressions around it::

        σ̃_trial = σ_trial / (1 − D_n)                             effective_stress
        σ_{n+1}  = (1 − D_{n+1}) σ̃_{n+1}                          nominal_stress
        dσ/dΔε   = (1 − D_{n+1}) dσ̃/dΔε − σ̃_{n+1} ⊗ dD_{n+1}/dΔε   nominal_tangent

    The class holds these expressions and the energy release rate ``Y``, and
    nothing else: no yield function, no flow rule, no state and no row of a
    residual.  A model mixes it in and declares its states and its rows
    itself (:class:`~returnmap.models.J2IsotropicDamage` takes the nominal
    stress as the unknown, and its stress row is the return in the effective
    space written in ``σ``).  The class does not override
    ``elastic_stiffness``: whether that hook returns ``(1 − D) C0`` or ``C0``
    depends on which stress the model's predictor works in.

    The undamaged stiffness ``C0`` is the isotropic stiffness of ``E`` and
    ``nu``, constant over the step.  A model with another ``C0`` overrides
    :meth:`undamaged_stiffness` and :meth:`energy_release_rate` together.

    The expressions do not hold for a model in which the damage acts on
    tension and compression differently
    (:class:`~returnmap.models.J2IsotropicDamageUnilateral`): there the map
    between ``σ`` and ``σ̃`` is implicit.
    """

    def undamaged_stiffness(self) -> Stiffness:
        """Elastic stiffness ``C0`` of the undamaged material, from ``E`` and ``nu``."""
        return self.isotropic_stiffness()

    def effective_stress(self, stress: StressVec, D: Scalar) -> StressVec:
        """``σ̃ = σ / (1 − D)``.

        Parameters
        ----------
        stress
            Nominal stress.
        D
            Damage, ``D < 1``.
        """
        return stress / (1.0 - D)

    def nominal_stress(self, stress_eff: StressVec, D: Scalar) -> StressVec:
        """``σ = (1 − D) σ̃`` — the inverse of :meth:`effective_stress`."""
        return (1.0 - D) * stress_eff

    def damaged_stiffness(self, D: Scalar) -> Stiffness:
        """Elastic stiffness ``(1 − D) C0`` of the damaged material."""
        return (1.0 - D) * self.undamaged_stiffness()

    def nominal_tangent(
        self, tangent_eff: Stiffness, stress_eff: StressVec, D: Scalar, dD_dstrain,
    ) -> Stiffness:
        """Consistent tangent of the nominal stress, from that of the effective stress.

        The derivative of ``σ_{n+1} = (1 − D_{n+1}) σ̃_{n+1}`` with respect to
        the strain increment.

        Parameters
        ----------
        tangent_eff : array, shape (ntens, ntens)
            ``dσ̃_{n+1}/dΔε`` — the consistent tangent of the step in the
            effective space.
        stress_eff : array, shape (ntens,)
            ``σ̃_{n+1}``.
        D
            ``D_{n+1}``.
        dD_dstrain : array, shape (ntens,)
            ``dD_{n+1}/dΔε``, with engineering shear like ``Δε``.  Zero on a
            step in which the damage does not grow (an elastic step, a step
            held at the critical damage).

        Returns
        -------
        ``(1 − D) dσ̃/dΔε − σ̃ ⊗ dD/dΔε``.  Not symmetric where the damage
        grows.
        """
        return (1.0 - D) * tangent_eff - anp.outer(stress_eff, dD_dstrain)

    def energy_release_rate(self, stress_eff: StressVec) -> Scalar:
        """``Y = σ̃ : C0⁻¹ : σ̃ / 2`` — the elastic energy density of the effective stress.

        Written for the isotropic ``C0`` without the triaxiality ratio
        ``σ̃_H / σ̃_vm``, so that it stays smooth at ``σ̃_vm → 0``::

            Y = [ (2/3)(1 + ν) σ̃_vm² + 3(1 − 2ν) σ̃_H² ] / (2E)
        """
        vm = self.vonmises(stress_eff)
        sh = self.hydrostatic(stress_eff)
        return ((2.0 / 3.0) * (1.0 + self.nu) * vm ** 2
                + 3.0 * (1.0 - 2.0 * self.nu) * sh ** 2) / (2.0 * self.E)
