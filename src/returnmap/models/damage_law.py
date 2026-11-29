"""Lemaitre's ductile damage law, held at a critical damage.

The part of a damage-coupled model that does not depend on its plasticity:
how the damage ``D`` grows with the plastic strain, and where it stops.  It is
kept here, outside any one family, so that every model that couples damage to
its plasticity has the same parameters with the same meaning and the same
cut-off.
"""

import autograd.numpy as anp

from returnmap.core.material import ParamMeta
from returnmap.utils.smooth import smooth_macaulay


class LemaitreDamage:
    """Mix-in: the Lemaitre damage law with a threshold and a critical damage.

    Damage grows with the equivalent plastic strain ``p`` once ``p`` has
    passed the threshold ``p_D``, driven by the energy release rate ``Y``, and
    is held at the critical damage ``D_c``::

        dD = (Y / S)^s dp        (p > p_D,  D < D_c)

    Over one step (backward Euler)::

        D_{n+1} = min(D_n + (Y_{n+1} / S)^s Δp_D,  D_c)
        Δp_D    = ⟨p_{n+1} − p_D⟩ − ⟨p_n − p_D⟩

    ``Y`` and ``p`` belong to the model: which stress the energy release rate
    is taken from, and which state counts the plastic strain, differ from one
    plasticity to another.  The law, the threshold and the cut-off do not.

    A model mixes the class in, appends the damage parameters to its own, and
    writes the row of ``D`` with :meth:`damage_update`::

        from returnmap.core import Implicit, MaterialModel, SCALAR
        from returnmap.models import LemaitreDamage

        class MyDamageModel(LemaitreDamage, MaterialModel):
            param_names = ["E", "nu", "sigma_y0", *LemaitreDamage.damage_param_names]
            param_meta = {..., **LemaitreDamage.damage_param_meta}
            D = Implicit(shape=SCALAR, doc="damage")

            def state_residual(self, new, dlambda, inc):
                state_n = inc.state_n
                Y = ...                                   # the model's own
                D_law = self.damage_update(state_n["D"], Y, new["ep"], state_n["ep"])
                return [..., self.D(self.E * (new["D"] - D_law))]

    The critical damage
        ``0 <= D_c < 1``.  ``D`` stops at ``D_c`` and the computation goes
        on: the material keeps the fraction ``1 − D_c`` of its stiffness and
        goes on yielding.  ``D_c`` is a cut-off, not a failure criterion — nothing is
        removed and no step is refused.  Without it the law has no bound, and
        ``D`` passes 1, where the effective stress ``σ / (1 − D)`` has no
        meaning.  ``D_c = 0`` switches the damage off.

    The cut-off is the plain minimum, not a smooth one: ``D`` never exceeds
    ``D_c``, never decreases, and a step that stays below ``D_c`` is computed
    exactly as it would be without a cut-off.  The derivative of the law
    jumps where ``D`` reaches ``D_c``; from there on it is zero.

    Attributes
    ----------
    damage_param_names : list[str]
        ``["S", "s", "p_D", "D_c"]`` — to be appended to the model's
        ``param_names``, in this order.
    damage_param_meta : dict[str, ParamMeta]
        Their description, unit, typical value and range.
    """

    damage_param_names = ["S", "s", "p_D", "D_c"]
    damage_param_meta = {
        "S": ParamMeta(doc="Lemaitre damage strength", unit="MPa",
                       default=1.0, bounds=(1e-3, 1e3)),
        "s": ParamMeta(doc="Lemaitre damage exponent", default=1.0, bounds=(0.1, 10.0)),
        "p_D": ParamMeta(doc="Damage threshold on equivalent plastic strain",
                         default=0.0, bounds=(0.0, 1.0)),
        "D_c": ParamMeta(doc="Critical damage (the damage is held at this value)",
                         default=0.5, bounds=(0.0, 0.99)),
    }

    def damage_update(self, D_n, Y, p_new, p_n):
        """``D_{n+1}`` the law gives for one step.

        Parameters
        ----------
        D_n
            Damage at the start of the step.
        Y
            Energy release rate at the end of the step (stress units, like
            ``S``).
        p_new, p_n
            Equivalent plastic strain at the end and at the start of the step.

        Returns
        -------
        ``min(D_n + (Y/S)^s Δp_D, D_c)``.  The bracket of ``Δp_D`` is
        :func:`~returnmap.utils.smooth_macaulay`, which leaves no kink at
        ``p = p_D`` in the tangent.
        """
        dp_D = smooth_macaulay(p_new - self.p_D) - smooth_macaulay(p_n - self.p_D)
        grown = D_n + (Y / self.S) ** self.s * dp_D
        # Not anp.minimum: at grown == D_c -- every iterate with Δλ = 0 of a
        # step that starts at D_c, the trial point among them -- it hands half
        # of the derivative to each branch.  The growth is never negative, so
        # at D_c the law is the constant D_c, and its derivative is zero.
        return anp.where(grown < self.D_c, grown, self.D_c)
