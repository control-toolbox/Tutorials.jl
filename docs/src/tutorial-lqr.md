# [Linear–quadratic regulator](@id tutorial-lqr)

```@raw html
<TutorialFacts id="lqr" />
```

A linear system with a quadratic cost is the one optimal control problem whose solution is
known in closed form, through a Riccati equation. This makes it the right problem to see
how a family of problems is written, and to check the direct method against the exact
answer.

## Problem statement

The state $x = (x_1, x_2)$ of a harmonic oscillator, started at $x(0) = (0, 1)$, is driven
by a force $u$; the final state is free. We minimise

```math
J = \frac12 \int_0^{t_f} \bigl( x_1^2(t) + x_2^2(t) + u^2(t) \bigr)\, \mathrm{d}t
\quad \text{subject to} \quad
\dot x_1 = x_2, \quad \dot x_2 = -x_1 + u,
```

for several horizons $t_f$. In matrix form, $\dot x = A x + B u$ and the integrand is
$x^\top Q x + u^\top R u$, with

```math
A = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}, \quad
B = \begin{pmatrix} 0 \\ 1 \end{pmatrix}, \quad
Q = I_2, \quad R = 1.
```

## A family of problems

A problem that depends on a parameter is a function that returns it. Here the parameter
is the final time:

```@example lqr
using OptimalControl   # model and solve
using NLPModelsIpopt   # NLP solver
using OrdinaryDiffEq   # the integrator of the Riccati flow
using Plots
using Printf

x0 = [0, 1]

function lqr(tf)
    ocp = @def begin
        t ∈ [0, tf], time
        x ∈ R², state
        u ∈ R, control
        x(0) == x0
        ẋ(t) == [x₂(t), -x₁(t) + u(t)]
        0.5∫(x₁(t)^2 + x₂(t)^2 + u(t)^2) → min
    end
    return ocp
end
nothing # hide
```

The matrices can be used directly in `@def`, which then reads like the formula:

```@example lqr
A = [0 1; -1 0]
B = [0, 1]
Q = [1 0; 0 1]
R = 1

function lqr_matrix(tf)
    ocp = @def begin
        t ∈ [0, tf], time
        x ∈ R², state
        u ∈ R, control
        x(0) == x0
        ẋ(t) == A * x(t) + B * u(t)
        0.5∫(x(t)' * Q * x(t) + u(t)' * R * u(t)) → min
    end
    return ocp
end

J1 = objective(solve(lqr(3); display=false))
J2 = objective(solve(lqr_matrix(3); display=false))
@printf("componentwise: %.10f    matrix form: %.10f\n", J1, J2)
```

```@example lqr
@assert isapprox(J1, J2; rtol=1e-8)   # hide
nothing                               # hide
```

## Solving for several horizons

```@example lqr
tfs = [3, 5, 30]
solutions = [solve(lqr(tf); display=false) for tf in tfs]

for (tf, sol) in zip(tfs, solutions)
    xf = state(sol)(tf)
    @printf("tf = %2d   J = %.6f   |x(tf)| = %.2e\n", tf, objective(sol),
            hypot(xf...))
end
```

## Checking against the Riccati equation

For this problem the optimal control is a linear feedback, $u(t) = -R^{-1} B^\top S(t)\, x(t)$,
where the symmetric matrix $S$ solves the Riccati equation backward from the final time,

```math
-\dot S = A^\top S + S A - S B R^{-1} B^\top S + Q, \qquad S(t_f) = 0,
```

and the optimal cost is $J = \frac12\, x_0^\top S(0)\, x_0$. Integrating this matrix ODE with
a tight tolerance gives the exact cost, to compare with the cost of the direct method.

A matrix ODE is a vector field like any other, so `Flow` integrates it: the same constructor
that builds the Hamiltonian flow of an optimal control problem (see the
[Flows overview](@extref OptimalControl flows-overview)) accepts a `VectorField`. It is
what one would otherwise hand to `ODEProblem` and `solve` from OrdinaryDiffEq. The flow is
called like a function. At a point, `riccati_flow(tf, S, 0.0)` returns the matrix at time
zero from `S` at time `tf`; on a time span, `riccati_flow((tf, 0.0), S)` returns a
trajectory that can be read at any time, `Spath(t)`. The final condition is a zero matrix,
and a flow integrates backward as readily as forward:

```@example lqr
rhs(t, S) = -(A' * S + S * A - S * B * B' * S / R + Q)
riccati_flow = Flow(VectorField(rhs; is_autonomous=false);
                    alg=Tsit5(), abstol=1e-12, reltol=1e-12)

riccati(tf) = riccati_flow(tf, zeros(2, 2), 0.0)                # S(0)
riccati_path(tf) = riccati_flow((tf, 0.0), zeros(2, 2))         # S(t) on [0, tf]
nothing # hide
```

```@example lqr
for (tf, sol) in zip(tfs, solutions)
    S0 = riccati(tf)
    J★ = x0' * S0 * x0 / 2
    @printf("tf = %2d   direct: %.8f   Riccati: %.8f   error: %.1e\n",
            tf, objective(sol), J★, abs(objective(sol) - J★))
end
```

```@example lqr
for (tf, sol) in zip(tfs, solutions)                              # hide
    S0 = riccati(tf)                                       # hide
    @assert isapprox(objective(sol), x0' * S0 * x0 / 2; rtol=1e-4) # hide
end                                                               # hide
nothing                                                           # hide
```

The direct method, with its default scheme on 250 steps, gets the cost to five digits or
more; the error is that of the discretisation, measured in
[Discretisation schemes and their order](@ref tutorial-discretisation-methods). The control
itself matches the feedback law along the computed trajectory:

```@example lqr
tf = 5
sol = solutions[2]
S = riccati_path(tf)
T = time_grid(sol)
u_feedback = [-(B' * S(t) * state(sol)(t)) / R for t in T]

plot(T, control(sol).(T); label="direct", xlabel="t", ylabel="u",
     linewidth=2, size=(700, 300))
plot!(T, u_feedback; label="Riccati feedback", linestyle=:dash,
      linewidth=2)
```

## The infinite horizon

As $t_f$ grows, $S(0)$ converges to the solution $S_\infty$ of the algebraic Riccati
equation $A^\top S + S A - S B R^{-1} B^\top S + Q = 0$, and the feedback becomes constant:
this is the LQ regulator of the infinite horizon, which drives the state to the origin.

```@example lqr
for tf in tfs
    S0 = riccati(tf)
    @printf("tf = %2d   S(0) = [%.6f %.6f; %.6f %.6f]\n", tf, S0...)
end
```

For this system the off-diagonal entry of $S_\infty$ is $\sqrt 2 - 1 \approx 0.414214$. In
normalised time $s = t / t_f$, the trajectories show the same convergence: the longer the
horizon, the longer the state stays close to the origin.

```@example lqr
p = plot()
for (tf, sol) in zip(tfs, solutions)
    plot!(p, sol, :state, :control; time=:normalize, label="tf = $tf")
end
plt = plot(plot(p[1]; legend=false, xlabel="s", ylabel="x₁"),
           plot(p[2]; legend=true, xlabel="s", ylabel="x₂"),
           plot(p[3]; legend=false, xlabel="s", ylabel="u");
           layout=(1, 3), size=(900, 300), margin=4Plots.mm)
Main.gallery_thumbnail(plot(plt[1]; legend=:topright, size=(480, 300)), "lqr") # hide
plt # hide
```

## See also

- [Discrete continuation](@ref tutorial-continuation): a family of problems solved one
  after the other, each from the previous solution.
- [Solve overview](@extref OptimalControl solve-overview), in the OptimalControl
  documentation.
