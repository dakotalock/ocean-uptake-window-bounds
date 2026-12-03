# How much ocean carbon uptake happens inside the monitoring window?

**An exact screening bound for a simplified model, using synthetic moments.** In ocean alkalinity enhancement, an increase in the water's capacity to hold dissolved carbon and the eventual transfer of atmospheric CO₂ are not simultaneous. This note asks a narrower question: if marine dispersion data give only a mean and variance of effective exposure time, what can a fixed-rate model say about uptake **inside a specified boundary and time window**?

## A synthetic example

Assume mean exposure 10 days, standard deviation 7 days, a 40-day monitoring horizon, and an effective gas-exchange rate of 0.06/day. Given only the mean and horizon, the modeled uptake fraction is bounded by **22.73–45.12%** of the initial modeled uptake potential. With the variance added, the exact range tightens to **39.66–42.13%**. Both bounds are attained by explicit two-point exposure distributions with the same input moments. Under these assumptions a claimed 44% inside the window is incompatible with the moments. This does not establish that less CO₂ is eventually taken up outside the window or retained durably.

## Model and bounds

For each parcel, let T in [0,M] be the time available for the modeled exchange (days), capped at the monitoring horizon M. It can represent time from entry until first exit from a connected monitored surface compartment if subsequent exchange is deliberately not counted. This setup does not credit re-entry. It makes no assumption that the actual ocean residence time is capped at M. Hold the effective first-order exchange rate k (per day) constant across parcels, with no later change of equilibrium target, no feedback from the exchanged carbon, and no other sink. The fraction of initial modeled uptake potential transferred by time t is f(t)=1−exp(−kt). Any mean or variance used below must weight parcels by that initial potential, not by parcel count or volume unless proportionality is established. The fractional result translates to gross mass only after independently bounding initial uptake potential.

Write μ=E[T] and v=Var(T). Feasible moments satisfy 0≤μ≤M and 0≤v≤μ(M−μ). For nondegenerate μ define

    b = μ + v/μ,
    a = μ − v/(M−μ).

The sharp bounds on E[f(T)] are the two expectations

    lower: (1−μ/b) f(0) + (μ/b) f(b),
    upper: ((M−μ)/(M−a)) f(a) + ((μ−a)/(M−a)) f(M).

The {0,b} and {a,M} laws have the required mean and variance by direct substitution. At v=0 both reduce to deterministic T=μ. For μ=0 or μ=M the support already forces a constant. At maximal variance both endpoint laws coincide. If only μ and M are known, concavity gives the chord lower bound (μ/M) f(M) and Jensen's upper f(μ), both sharp.

### Proof of sharpness

For k>0, f'''(t)=k³ exp(−kt)>0. Interpolate f by a quadratic at 0 and b, matching the derivative at b. The Hermite remainder has the sign of t(t−b)², hence is nonnegative on the interval. That quadratic is everywhere below f. Its expectation depends only on the first two moments and is the same under any admissible distribution as under the {0,b} law, where equality holds. For the upper bound interpolate at a (value and derivative) and at M; the remainder has the sign of (t−a)²(t−M), which is nonpositive. The {a,M} law attains that bound. For k=0 the uptake fraction is identically zero. This is a classical moment-envelope argument, not a novelty claim about moment theory.

## What to measure next

- Predeclare spatial and time boundaries, potential weights, and a no-project comparison. Use independently validated tracer or circulation data to check that the exposure moments represent the capacity-bearing water. Estimate k from separate evidence rather than calibrating it to the expected answer. If physical exchange is heterogeneous, consider using moments of integrated exchange exposure K=∫k(t)dt and support bounds on K instead of residence time.
- Account for finite sensor coverage, model disagreement, and correlations between potential, residence and exchange. The exact-moment formulas are not confidence bounds and do not propagate joint parameter uncertainty by themselves.
- Compare the interval with a stated success threshold. If the upper bound is below it, the specified in-window target is ruled out **within this model**. If the range crosses the threshold, say it is unresolved. The calculation does not measure carbon, establish atmospheric additionality, determine downstream leakage, or authorize altering a marine environment.

## Reproduce

    python bounds.py
    python -m unittest -v

Standard library only, Python 3.10+. Exposure witness support and moments use exact rational numbers. Evaluation of exponentials uses floating point, so reported decimal uptake values are approximate. Five tests include 500 seeded mixtures: both certificate distributions must match moments exactly, and each original mixture must lie within the computed range.

## Prior work

- [He and Tyka, Limits and equilibration dynamics of near-coast alkalinity enhancement](https://bg.copernicus.org/articles/20/27/2023/): primary ocean-modeling research on regional dispersion and uptake timescales. It does not provide the synthetic parameters used here.
- [Denuit, Lefèvre and Shaked, The s-convex orders among real random variables, with applications](https://files.ele-math.com/articles/mia-01-56.pdf): the established moment-order setting for this calculation.
