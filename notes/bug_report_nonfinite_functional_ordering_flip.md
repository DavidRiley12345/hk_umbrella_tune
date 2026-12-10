# Bug report: non-finite ordering flip accepted by MCMC

**Status:** Reproduced in a no-event-sample fixture; not fixed. Real HK fit
occurrence and impact are not established. This is separate from the deferred
question about the flip kernel's Hastings correction.

## Summary

An out-of-domain proposal for `sin2th_23` can produce NaN in the functional
flip of `delm2_23`. A subsequent reflection can bring `sin2th_23` back inside
its bounds, while the NaN `delm2_23` passes the existing bounds check. In the
fixture, the proposal was accepted and the resulting posterior could not be
used to start a continuation.

Expected behavior: non-finite or otherwise invalid proposed parameter states
must not be accepted or saved as the current chain state. Invalid likelihoods
must not lead to an accepted step.

## Reproduction and observations

The [fixture](../high_statistics_umbrella_test/validation/check_systematics_handoff.cpp)
uses the real xsec and SK detector parameter handlers but **no HK event
samples**. The failing run used the exclude-triggered-flips policy, seed
95300, 3,601 steps, covariance collection starting at step 3,000, and
adaptive throws starting at step 3,500. The failure occurred at step 2,473,
before either starts; it is not shown to be caused by adaptation.

In the recorded posterior:

| Entry | sin2th_23 | delm2_23 | Flip mask | Accepted | Acceptance probability |
|---|---:|---:|---:|---:|---:|
| 2472 | 0.9598307383 | -0.0026650816 | 0 | no | 0 |
| 2473 | 0.0201452395 | NaN | 3 | yes | 1 |

Both ordering and theta23 flip gates fired at entry 2473. The reflection point
is 0.5112, so the proposed pre-reflection `sin2th_23` is inferred to have
been approximately `2 * 0.5112 - 0.0201452395 = 1.0022547605`. This is
outside the `[0, 1]` domain of `asin(sqrt(sin2th_23))` used in the ordering
flip. The intermediate pre-reflection value was inferred, not directly logged.
The stored target-ordering diagnostic was `-1`, indicating an invalid ordering.

The recorded current likelihood at the accepted entry was finite
(`LogL = 1320.359137`), as was the xsec systematic likelihood
(`1299.551279`). The continuation failed with `Trying to set parameter value
to a nan for parameter delm2_23`. See the
[fixture log](../high_statistics_umbrella_test/validation/systematics_handoff.log)
and [burn-in output](../high_statistics_umbrella_test/validation/systematics_exclude_burnin.root).
The fixture writes fixed output names; rerunning it in the same directory
would overwrite existing evidence.

## Failure path

1. The [covariance configuration](../high_statistics_umbrella_test/HK10_stat_only_reference_covariance_pilot_osc_scales.yaml)
   defines `sin2th_23` bounds `[0, 1]`, a reflection about 0.5112, and the
   `delm2_23` functional flip containing
   `tan(asin(sqrt(sin2th_23)))`. `delm2_23` has a flat prior.
2. [SpecialStepProposal](../mach3-core/Parameters/ParameterHandlerBase.cpp)
   applies the flip groups before the bounds check. The groups are stored in
   a `std::map`: the ordering group precedes the `sin2th_23` group. The
   functional flip therefore reads the out-of-range value, and the later
   reflection maps that value back inside bounds.
3. [CheckBounds](../mach3-core/Parameters/ParameterHandlerBase.cpp) uses
   comparisons against lower and upper bounds. Both comparisons are false for
   NaN, so the non-finite ordering is not counted as out of bounds.
4. [CalcLikelihood](../mach3-core/Parameters/ParameterHandlerBase.cpp) skips
   flat-prior parameters. In this no-sample case, NaN `delm2_23` therefore did
   not make the prior likelihood non-finite. The configured umbrella bias
   also left the total likelihood finite. The
   [MR2T2 acceptance path](../mach3-core/Fitters/Algorithms/MR2T2.cpp)
   accepted the proposal.

Rejecting non-finite parameter values independently of likelihood finiteness
is important here: a finite likelihood alone did not imply a valid state.
The appropriate fix and its interaction with the proposal kernel have not
been designed or validated.

## Scope and limitations

- The 101-step no-sample fixture previously verified two-matrix and posterior
  handoff for both policy settings; that does not establish safety over longer
  chains. The 3,601-step reproduction failed during the exclude-policy run
  before the include-policy run was exercised.
- On 2026-12-10, read-only snapshots of all six running stat-only burn-ins
  contained no non-finite values in the six oscillation branches through their
  last saved steps, between 20,000 and 40,000. Their saved `sin2th_23` values
  ranged from approximately 0.4705 to 0.5542. This was a partial historical
  check, not a guarantee about later steps or unsaved proposals.
- The fixture lacks event-sample likelihoods; a real HK fit could encounter or
  handle such a proposal differently. No real-fit occurrence rate was measured.
- The systematics-enabled runners were prepared and the user chose to launch
  them after being informed of the issue. Their runtime and 12 GiB memory
  request were not validated with a systematics-enabled worker test.
- No source fix or shared-library rebuild was made during this investigation.
