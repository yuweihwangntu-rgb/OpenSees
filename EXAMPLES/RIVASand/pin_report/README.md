# RIVASand: the cyclic response under static shear bias depends on *when* the bias was applied

**Type:** defect report, no code change proposed here
**Scope:** `riva_initialize_material()` in `SRC/material/nD/RIVASand/RIVASandKernel.h`
**Repro:** `pin_repro.tcl` + `score_pin.py` in this directory
**Affects:** any boundary-value problem where the initial stress contains
deviatoric shear in the same component that is subsequently cycled — i.e.
every sloping-ground analysis

---

## Summary

Two loading orders that arrive at an **identical stress state** produce
completely different cyclic responses. The difference is entirely in the state
the material carries into cycling, and that state is written once by
`riva_initialize_material()` at `updateMaterialStage -> 1`.

When the static shear is already present at activation, the kernel anchors its
reversal memory *on the current stress* and sets the bounding-surface distance
`beta` to its cap. Cycling then oscillates around that anchor, never travels
far enough from it for `beta` to fall, and the response stays effectively
elastic. When the same shear is instead applied after activation, the material
loads plastically into the biased state, the reversal machinery is populated
by a real loading event, and the response is plastic — in that case
excessively so.

Neither branch matches the laboratory. The measured behaviour sits between
them.

## Reproduction

```
cd EXAMPLES/RIVASand/pin_report
OpenSees.exe pin_repro.tcl 40 0.663 0.27 0.375 80 pre  PIN_pre
OpenSees.exe pin_repro.tcl 40 0.663 0.27 0.375 80 post PIN_post
python score_pin.py
```

One RIVASand element (frozen Ottawa F-65 row, production `geo` options:
`-reversalLatch -pResidual 1.013 -geostaticAdmission`), undrained cyclic DSS
at sigma'v = 40 kPa, Dr = 0.663, alpha = tau_static/sigma'v = 0.375,
CSR = 0.27. Consolidation and the bias step are drained (high permeability),
which is then dropped to 1e-9 before cycling.

`pre` installs the bias in stage 0 and then activates; `post` activates first
and installs the bias with plasticity live. Everything else is identical.

## What happens

Reference: GWU / LEAP-2022 CDSS, same Dr, sigma'v, alpha and CSR
(Lbibb & Manzari 2022).

| | N to gamma = 3 % | r_u max | within-cycle r_u amplitude | gamma reached |
|---|---|---|---|---|
| **laboratory** | **5.2** | **0.39** | **0.28** | 10 % |
| bias BEFORE activation (`pre`) | never in 80 cycles | 0.178 | **0.016** | 2.8 % |
| bias AFTER activation (`post`) | **1.07** | 0.717 | 0.428 | 12 % |

`pre` is roughly 15x too strong and shows essentially no cyclic mobility —
the within-cycle pore-pressure oscillation is 0.016 against a measured 0.28,
a factor of 17. `post` is about 5x too weak.

## Where it comes from

`score_pin.py` diffs the full state vector at the instant cycling begins.
Both runs sit at sigma'v = 40.000 kPa and tau = 15.000 kPa. The states are not
comparable:

| state variable | `pre` | `post` |
|---|---|---|
| `beta` (bounding-surface image-point distance) | **1000** (= `beta0`, the cap) | 0.313 |
| `n` (mapped bounding-surface normal) | **all zero** | populated |
| `reversals` | **0** | 2 |
| `lambda_total` (cumulative plastic multiplier) | **0** | 3.2e-4 |
| `eps_v_*` | **all zero** | non-zero |
| `last_host_deviatoric_strain_direction` | **all zero** | populated |
| `alpha0` (projection origin) | equals `alpha` | ~0 |

That is exactly what `riva_initialize_material()` writes
(`RIVASandKernel.h`, ~line 894):

```c
state->D = state->D_ir;  state->beta = p->beta0;
...
state->last_reversal_deviator = dev;      // anchor ON the current stress
state->geostatic_deviator = dev;          // correct - the static-bias reference
// n and the direction memories are left zero by the value-initialised state
```

`beta0` is `1.0e3`, and the kernel's own comment says what that means:

> *"Scale: beta0 = 1e3 at each reversal ... distance beta is huge
> (beta0 = 1e3 at re-registration), so the plastic [modulus is huge]"*

So activation puts the material in the "a reversal just happened here" state.
That is right after a genuine reversal. It is not right at initialisation,
where the material simply *started* at that stress without reversing.

## Why unbiased loading is unaffected

At a K0 state the deviator lives in xx/yy/zz while shaking cycles xz. The
stress leaves the anchor on the first increment, `beta` drops, and plasticity
engages normally. On sloping ground the initial shear is **in the same
component that will be cycled**, so cycling stays near the anchor and `beta`
never falls.

This is why the model's unbiased cyclic strength is good — against the same
laboratory series it reproduces CRR15 to within 3-5 % and the b-value to
within 8-21 % across Dr 0.552-0.667 and both confining stresses, with no
tuning — while the biased branch fails.

## Two things that are *not* the cause

**Not the sustained-load hold.** Following the OpenSees PDMY03 element driver,
`pre` holds the specimen under the sustained vertical + bias load for 210,000 s
of pseudo-time after activation. Over that entire hold `lambda_total` stays
exactly 0: the load is constant, the material is already in equilibrium, and
nothing evolves. The state at the start of cycling is bit-for-bit the
initialisation.

**Not something an external load path can undo.** A 10 % unload-reload of the
bias applied before cycling (drained, so the stress state returns to the same
point) populates `n` but leaves `beta` at 1000 and `reversals` at 0, and the
cyclic response is unchanged (r_u max 0.178 either way). The reversal
machinery has a threshold this excursion does not cross, so the configuration
cannot be reset from the model script.

## Suggested direction (not implemented here)

At initialisation the material should be treated as having loaded
monotonically *to* the current stress, not as having just reversed *at* it:

* compute `beta` from the actual image-point distance instead of assigning
  `beta0`;
* place `last_reversal_deviator` somewhere the current stress is a finite
  distance from — the isotropic point is the natural choice;
* initialise `n` from the current stress direction.

Both CycLiqCPSP and SANISAND-FM key the plastic modulus to the distance from
the last reversal point in exactly this way
(`CycLiqCPSP.cpp` sets `alpha_nplus1 = r` only on detected unloading;
`ManzariDafaliasFM.cpp` uses `h = b0/((alpha - alpha_in):n)` with the huge-h
branch reserved for the degenerate case), and neither starts a simulation in
the degenerate state.

**This change moves the initial state of every analysis, including the
unbiased response that currently works, and would require re-freezing the
golden traces.** The suggestion here is to land it **behind a flag**
(e.g. `-reversalInit`, default off) so the goldens are untouched and the two
behaviours can be compared directly; validate the unbiased element response
first, and only then consider making it the default.

## Files

| file | purpose |
|---|---|
| `pin_repro.tcl` | self-contained reproduction, both loading orders |
| `score_pin.py` | scores both runs and diffs the two state vectors |

`score_pin.py` reads `EXAMPLES/RIVASand/golden_data/state_schema.json` to name
the state entries; without it the diff still prints, by index.
