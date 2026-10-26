# Graph-directed continued-fraction pressure engine

Repair the Python package in `/app` so `python /app/cfdim.py` solves valid graph-directed continued-fraction systems supplied as JSON.

A case has the form

```json
{
  "states": 3,
  "edges": [
    {"src": 0, "dst": 1, "family": {"kind": "finite", "values": [1, 4, 9]}},
    {"src": 1, "dst": 2, "family": {"kind": "ap", "first": 3, "step": 7}},
    {"src": 2, "dst": 0, "family": {"kind": "square", "m0": 1, "mstep": 2, "offset": 1}}
  ]
}
```

`states` is between 1 and 5. `edges` is an ordered list with at most 14 entries. Every edge has integer `src` and `dst` in range and one digit family. Inputs used for grading are valid and the directed multigraph is strongly connected.

A `finite` family contains a strictly increasing list of positive integer digits. An `ap` family is the infinite set `first + step*j` for integers `j >= 0`, with positive `first` and `step`. A `square` family is the infinite set `(m0 + mstep*j)^2 + offset` for integers `j >= 0`; all resulting digits are positive. Different edges are distinct branches even when their digit sets overlap.

For a digit `n`, let `phi_n(x) = 1/(n+x)`. For real `s` and a vector of functions `f=(f_0,...,f_{q-1})`, define the graph-directed transfer operator

`(L_s f)_i(x) = sum over edges e with src=i, dst=j, and n in family(e) of (n+x)^(-2s) f_j(phi_n(x))`.

The Hausdorff dimension is the unique `s` in `(0,1)` for which the spectral radius `rho(L_s)` is 1.

For that value of `s`, let `r` and `l` be positive right and left eigenfunctions for eigenvalue 1, normalized by `<l,r>=1`. For edge `e : i -> j`, define its equilibrium flux by

`flux_e = <l_i, L_e r_j>`.

The fluxes are nonnegative and sum to 1. Also report

`lyapunov = -0.5 * d/ds log(rho(L_s))`

evaluated at the dimension. These quantities are intrinsic to the system; the implementation may use any convergent numerical method.

The program reads one JSON value from standard input. It may be a single request or a list of requests.
A pressure query is also supported. It has exactly `{"case": CASE, "pressure_at": [s1, ...]}`, where each `s` is a decimal string in the convergence domain of the case. Return exactly `{"log_rho": [v1, ...]}` with one decimal-string value `log(rho(L_s))` per requested point. Lists may mix solve cases and pressure queries; outputs must preserve request order.
 For a single case, write one result object. For a list, write a result list in the same order. Each result is exactly

```json
{
  "dimension": "0.123456789012345",
  "lyapunov": "2.345678901234567",
  "edge_flux": ["0.123456789012345", "..."]
}
```

All numbers are decimal strings with at least 12 digits after the decimal point and no exponent. `edge_flux` follows the input edge order. The returned fluxes must sum to 1 within numerical accuracy.

Grading includes finite and infinite alphabets, arithmetic progressions with slow tails, square-progressions, graphs with several states and cycles, parallel edges, and cases where different families contribute at very different scales. Direct truncation of an infinite alphabet is not guaranteed to meet the requested accuracy.

The graded artifacts are `/app/cfdim.py` and `/app/cfengine`.

You have 14400 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
