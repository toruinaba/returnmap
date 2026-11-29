"""The exception a model raises to say "this step cannot be completed here"."""

from __future__ import annotations


class StepFailure(RuntimeError):
    """Raised by a model that cannot complete the step it was asked for.

    A hook may reach a point it has no answer for: an inner iteration of its
    own that does not converge, an argument that left the domain of a formula
    (a square root, a logarithm), a state that is no longer admissible.
    Returning a made-up value would hide it, and an unrelated exception type
    would read as a mistake in the call.  Raising ``StepFailure`` says what
    happened: the model could not evaluate this iterate, so the step has no
    solution here — the same outcome as a Newton-Raphson that did not
    converge, and the framework treats it as one::

        from returnmap.core import StepFailure

        def update_state(self, new, dlambda, inc):
            ...
            if not inner_converged:
                raise StepFailure("the inner iteration for mu did not converge")

    Where it may be raised
        In any hook that receives the :class:`~returnmap.core.Increment` —
        ``update_state``, ``state_residual``, ``yield_function`` and ``flow``
        as they are evaluated inside the residual, ``elastic_check``,
        ``elastic_update_state``, ``user_defined_return_mapping``,
        ``user_defined_tangent`` — and in whatever those call.  Not in
        ``elastic_predictor``: there is no trial state yet to report the step
        with, and the exception propagates.

    What the integrator does with it
        The step is not converged, and ``raise_on_nonconverged`` decides how
        that is told, as for any other non-convergence:

        - ``True`` (the default): the exception propagates, unchanged.  It is
          a ``RuntimeError``, which is what every layer that takes "these
          parameters cannot be integrated here" for an answer already catches
          (:class:`~returnmap.simulation.SubSteppingIntegrator`,
          :func:`~returnmap.fitting.fit_params`,
          :func:`~returnmap.simulation.compare_models`,
          :func:`~returnmap.verification.check_range`).
        - ``False``: the result has ``converged=False``.  With no iterate the
          model accepted, it carries the trial state, ``Δλ = 0`` and the
          elastic tangent.

        Inside the autodiff Newton-Raphson an iterate the model refuses ends
        the attempt, and the step is solved once more from the plastic
        estimate of Δλ (``nr_restart``) before it is reported — a refusal
        often belongs to an iterate far from the solution, not to the step.
        A hand-written return mapping is the model's own solver; its refusal
        is final.

    Subclass it to tell one cause from another; the framework only looks for
    the base class.  Anything else a hook raises (``ValueError``,
    ``TypeError``, ...) is a mistake in the model or in the call and
    propagates whatever ``raise_on_nonconverged`` says.
    """
