# [Free initial and final times](@id tutorial-free-times)

```@raw html
<TutorialFacts id="free-times" />
```

The initial time, the final time, or both, may be unknowns of the problem: they are then
part of the **variable** of the problem, declared with `variable`, and the time interval is
written with them. This page solves the same transfer three times — final time free,
initial time free, both free — checks each solution against the exact one, and solves the
first one again by indirect shooting.

```@example free-times
using OptimalControl   # model, direct and indirect methods
using NLPModelsIpopt   # NLP solver
using OrdinaryDiffEq   # ODE integrators of the flows
using NonlinearSolve   # to solve the shooting equation
using LinearAlgebra: norm
using Plots
using Printf
nothing # hide
```

## The problem

A wagon on a rail, with position $x_1$ and speed $x_2$, is driven by a bounded force $u$.
It must go from rest at $0$ to rest at $1$ in minimum time:

```math
\dot x_1 = x_2, \quad \dot x_2 = u, \quad |u(t)| \le 1, \qquad
x(t_0) = (0, 0), \quad x(t_f) = (1, 0).
```

The maximum principle gives a bang–bang control, $u = \operatorname{sign}(p_2)$, and the
solution accelerates fully for half of the time, then brakes fully. With $t_0 = 0$:

```math
u(t) = \begin{cases} +1 & \text{on } [0, 1), \\ -1 & \text{on } [1, 2], \end{cases}
```

```math
x_1(t) = \begin{cases} \tfrac12 t^2 & \text{on } [0, 1), \\ 1 - \tfrac12 (2 - t)^2 & \text{on } [1, 2], \end{cases}
\qquad
x_2(t) = \begin{cases} t & \text{on } [0, 1), \\ 2 - t & \text{on } [1, 2], \end{cases}
```

with the switching time $t_1 = 1$, the final time $t_f = 2$, and, in the normal case
$p^0 = -1$, the costate $p(t) = (1, 1 - t)$.

```@example free-times
xa, xb = [0, 0], [1, 0]   # initial and final states
x_exact(t) = t < 1 ? [t^2 / 2, t] : [1 - (2 - t)^2 / 2, 2 - t]
u_exact(t) = t < 1 ? 1 : -1
nothing # hide
```

## The three cases

The three formulations differ only by the variable and the criterion; each section
declares one, solves it by direct transcription and checks it against the exact solution.
The sections run in order: the second one compares its solution with the first.

### [Free final time](@id tutorial-free-times-final)

The final time is the variable `tf`, used in the declaration of the time interval, and
minimised. A positive lower bound on `tf` keeps the direct method away from the degenerate
interval of length 0 while it iterates.

```@example free-times
t0 = 0
ocp_f = @def begin
    tf ∈ R, variable           # the final time is free
    t ∈ [t0, tf], time         # the interval depends on it
    x ∈ R², state
    u ∈ R, control
    -1 ≤ u(t) ≤ 1
    0.05 ≤ tf ≤ Inf
    x(t0) == xa
    x(tf) == xb
    ẋ(t) == [x₂(t), u(t)]
    tf → min
end

sol_f = solve(ocp_f; grid_size=100, display=false)
tf = variable(sol_f)
@printf("tf = %.6f (exact: 2)\n", tf)
```

The state is compared with the exact one on the grid, and the costate at the initial time
with $p(0) = (1, 1)$:

```@example free-times
T = time_grid(sol_f)
err_x = maximum(norm(state(sol_f)(t) - x_exact(t)) for t in T)
@printf("max |x - x_exact| on the grid: %.2e\n", err_x)
println("p(0) = ", costate(sol_f)(0), " (exact: [1, 1])")
```

```@example free-times
@assert abs(tf - 2) < 1e-3                                         # hide
@assert err_x < 2e-2                                               # hide
nothing                                                            # hide
```

```@example free-times
plt_f = plot(sol_f; label="direct", size=(800, 800))
Main.gallery_thumbnail(plot(sol_f, :control; label="direct", size=(480, 300)), "free-times") # hide
plt_f # hide
```

### [Free initial time](@id tutorial-free-times-initial)

Now the final time is fixed, $t_f = 0$, and the latest initial time is sought: $t_0$ is
the variable, and it is maximised, that is $-t_0$ is minimised.

```@example free-times
tf0 = 0
ocp_i = @def begin
    t0 ∈ R, variable           # the initial time is free
    t ∈ [t0, tf0], time
    x ∈ R², state
    u ∈ R, control
    -1 ≤ u(t) ≤ 1
    0.05 ≤ -t0 ≤ Inf
    x(t0) == xa
    x(tf0) == xb
    ẋ(t) == [x₂(t), u(t)]
    -t0 → min
end

sol_i = solve(ocp_i; grid_size=100, display=false)
@printf("t0 = %.6f (exact: -2)\n", variable(sol_i))
```

No new computation is needed to know the answer. The dynamics does not depend on time:
if $t \mapsto (x(t), u(t))$ is a solution on $[0, 2]$, then $t \mapsto (x(t+2), u(t+2))$
is a solution on $[-2, 0]$, with the same duration. Both problems ask for the shortest
transfer; only the place of the interval on the time axis differs. The direct solutions
agree, up to the shift:

```@example free-times
Ti = time_grid(sol_i)
shift = maximum(norm(state(sol_i)(t) - state(sol_f)(t + 2)) for t in Ti)
@printf("max |x_i(t) - x_f(t + 2)| = %.2e\n", shift)
```

```@example free-times
@assert abs(variable(sol_i) + 2) < 1e-3   # hide
@assert shift < 2e-2                      # hide
nothing                                   # hide
```

The condition of a free time moves with it: here it is on the Hamiltonian at the
**initial** time, $H(t_0) = 1$; the shooting function [below](@ref "Indirect shooting with a free final time")
is otherwise unchanged.

### [Free initial and final times](@id tutorial-free-times-final-initial)

With both times free, the variable has two components. The duration $t_f - t_0$ is still
2 at the optimum, but the criterion must now decide where the interval lies. Here the
initial time is maximised, with both times in $[0.05, 10]$:

```@example free-times
ocp_b = @def begin
    v = (s0, sf) ∈ R², variable   # both times are free
    t ∈ [s0, sf], time
    x ∈ R², state
    u ∈ R, control
    -1 ≤ u(t) ≤ 1
    0.05 ≤ s0 ≤ 10
    0.05 ≤ sf ≤ 10
    0.01 ≤ sf - s0 ≤ Inf
    x(s0) == xa
    x(sf) == xb
    ẋ(t) == [x₂(t), u(t)]
    s0 → max
end

sol_b = solve(ocp_b; grid_size=100, display=false)
s0, sf = variable(sol_b)
@printf("t0 = %.6f   tf = %.6f   tf - t0 = %.6f\n", s0, sf, sf - s0)
```

```@example free-times
@assert abs(sf - 10) < 1e-3 && abs(sf - s0 - 2) < 1e-3   # hide
nothing                                                  # hide
```

To start as late as possible, the transfer ends at the latest allowed time, $t_f = 10$,
and starts 2 time units before. Without the bound on $t_f$ the problem would have no
solution: the interval could slide to infinity.

## The three solutions on one clock

The three wagons below follow the three solutions, on a common clock: the same motion,
at three places on the time axis.

```@example free-times
function wagon(label, sol)
    T = time_grid(sol)
    return (label=label, t=T, x=[state(sol)(t)[1] for t in T],
            u=control(sol).(T))
end
Main.animation("wagons"; thumbnail="free-times",  # hide
    alt="Three wagons on parallel rails, on a common clock from t = -2 to t = 10. " * # hide
        "Each one accelerates then brakes over 2 time units: the free initial time " * # hide
        "one on [-2, 0], the free final time one on [0, 2], the one with both " * # hide
        "times free on [8, 10].", # hide
    tlim=[-2.5, 10.5], xlim=[-0.05, 1.1], target=1, # hide
    wagons=[wagon("free t0", sol_i), wagon("free tf", sol_f), # hide
            wagon("free t0, tf", sol_b)]) # hide
```

## Indirect shooting with a free final time

We come back to the first case. The control is $+1$ then $-1$: the extremal is the concatenation of the two flows of
these controls. The flows are built from the problem; since it has a variable, they take
its value through the keyword `variable`.

```@example free-times
f_pos = Flow(ocp_f, (x, p, tf) -> +1)
f_neg = Flow(ocp_f, (x, p, tf) -> -1)
nothing # hide
```

The unknowns are the initial costate $p(0)$, the switching time $t_1$ and the final time
$t_f$: four unknowns, for four equations. The final state is fixed (two equations); at the
switching time, $p_2(t_1) = 0$; and since $t_f$ is free, the Hamiltonian
$H = p_1 x_2 + p_2 u + p^0$ vanishes at the final time, which with $p^0 = -1$ reads
$p_1 x_2 + p_2 u = 1$.

```@example free-times
H(x, p, u) = p[1] * x[2] + p[2] * u   # without the p⁰ term
H1 = Lift(x -> [0, 1])                # switching function p₂

function shoot!(s, p0, t1, tf)
    x1, p1 = f_pos(t0, xa, p0, t1; variable=tf)
    xf, pf = f_neg(t1, x1, p1, tf; variable=tf)
    s[1:2] = xf - xb              # final state
    s[3] = H(xf, pf, -1) - 1      # free final time: H(tf) = -p⁰ = 1
    s[4] = H1(x1, p1)             # switching: p₂(t₁) = 0
end
nothing # hide
```

The initial guess is read off the direct solution: $p(0)$, the zero of $p_2$, and $t_f$.

```@example free-times
p = costate(sol_f)
ξ0 = [p(0)..., T[argmin(abs.(H1.(state(sol_f).(T), p.(T))))], tf]

prob = NonlinearProblem((s, ξ, _) -> shoot!(s, ξ[1:2], ξ[3], ξ[4]), ξ0)
ξ = solve(prob; abstol=1e-10, reltol=1e-10).u
@printf("p(0) = [%.6f, %.6f]   t1 = %.6f   tf = %.6f\n", ξ...)
```

```@example free-times
@assert norm(ξ - [1, 1, 1, 2]) < 1e-6   # hide
nothing                                 # hide
```

The shooting recovers the exact values. The extremal, drawn over the direct solution:

```@example free-times
p0, t1, tf_s = ξ[1:2], ξ[3], ξ[4]
extremal = (f_pos * (t1, f_neg))((t0, tf_s), xa, p0; variable=tf_s)
plot!(plt_f, extremal; label="indirect", color=2, linestyle=:dash)
```

## See also

- [Variable](@extref OptimalControl modelling-abstract-syntax-variable) in the description
  of `@def`, and [tips for a free final time](@extref OptimalControl solve-tips-free-final-time),
  in the OptimalControl documentation.
- [Time minimisation](@extref OptimalControl examples-double-integrator-time): the same
  transfer worked end to end, with the switching time read off the direct solution.
