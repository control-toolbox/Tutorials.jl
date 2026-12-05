```@meta
Draft = false
```

# [Discretisation schemes and their order](@id tutorial-discretisation-methods)

```@raw html
<TutorialFacts id="discretisation" />
```

A direct method replaces the dynamics $\dot x = f(t, x, u)$ by the equations of an
integration scheme on a grid $t_0 < t_1 < \dots < t_N = t_f$, and the cost by the same
quadrature. The option `scheme` of `solve` chooses the scheme; its **order** $k$ says how
fast the discrete solution approaches the true one when the grid is refined:

```math
\text{error} \approx C\, h^k, \qquad h = \frac{t_f - t_0}{N}.
```

Halve the step and the error is divided by $2^k$: by 2 for Euler, by 64 for the
Gauss–Legendre scheme of order 6. This page **measures** these orders instead of quoting
them, and answers three practical questions:

1. Which quantities converge at the order of the scheme — and which do not?
2. What does a digit of accuracy cost, in unknowns of the nonlinear program (NLP)?
3. What is left of the order when the solution is not smooth?

## The schemes

On a step $[t_i, t_{i+1}]$ of length $h$, with $x_i \approx x(t_i)$:

| `scheme` | Equation of a step | Stages | Order |
| :--- | :--- | :-: | :-: |
| `:euler` | $x_{i+1} = x_i + h\, f(t_i, x_i, u_i)$ | 1 | 1 |
| `:euler_implicit` | $x_{i+1} = x_i + h\, f(t_{i+1}, x_{i+1}, u_{i+1})$ | 1 | 1 |
| `:trapeze` | $x_{i+1} = x_i + \frac{h}{2} \bigl( f(t_i, x_i, u_i) + f(t_{i+1}, x_{i+1}, u_{i+1}) \bigr)$ | 2 | 2 |
| `:midpoint` (default) | $x_{i+1} = x_i + h\, f\bigl(t_i + \frac{h}{2}, \frac{x_i + x_{i+1}}{2}, u_{i+1/2}\bigr)$ | 1 | 2 |
| `:gauss_legendre_2` | collocation at the 2 Gauss points of the step | 2 | 4 |
| `:gauss_legendre_3` | collocation at the 3 Gauss points of the step | 3 | 6 |

The Gauss–Legendre schemes are implicit Runge–Kutta methods: on each step they add the
stage values of the state derivative, and a control at each stage, as unknowns of the NLP.
The orders are the classical ones, for an ODE with a smooth solution. The table of the
schemes in the OptimalControl documentation also says which ones the `:exa` modeler
supports: see [Discretisation schemes](@extref OptimalControl solve-choosing-a-method-schemes).

## A problem with a reference solution

To measure an error we need the exact solution, or one accurate to many more digits than
the schemes reach. We take the scalar problem of the
[indirect simple shooting](@ref tutorial-indirect-simple-shooting) tutorial,

```math
\min\ \frac12 \int_0^1 u^2(t)\, \mathrm{d}t, \qquad
\dot x = -x + \alpha x^2 + u, \qquad x(0) = -1,\quad x(1) = 0,
```

with $\alpha = 1.5$. Its extremals are smooth, and the maximum principle gives $u = p$.

```@example disc
using OptimalControl   # model, direct and indirect methods
using NLPModelsIpopt   # NLP solver
using OrdinaryDiffEq   # ODE integrators of the flows
using NonlinearSolve   # to solve the shooting equation
using Plots
using Printf

t0, tf, x0, xf, α = 0, 1, -1, 0, 1.5

ocp = @def begin
    t ∈ [t0, tf], time
    x ∈ R, state
    u ∈ R, control
    x(t0) == x0
    x(tf) == xf
    ẋ(t) == -x(t) + α * x(t)^2 + u(t)
    ∫(0.5u(t)^2) → min
end
nothing # hide
```

The reference is computed by the indirect method: the Hamiltonian flow is integrated with
a 9th-order integrator at a tolerance of $10^{-14}$, and the shooting equation
$x(t_f; p_0) = x_f$ is solved for the initial costate $p_0$.

```@example disc
φ = Flow(ocp, (x, p) -> p; alg=Vern9(), abstol=1e-14, reltol=1e-14)
shoot!(s, ξ, _) = (s[1] = φ(t0, x0, ξ[1], tf)[1] - xf)
p0 = solve(NonlinearProblem(shoot!, [0.1]); abstol=1e-14, reltol=1e-14).u[1]

ref = φ((t0, tf), x0, p0)   # the reference solution
J★ = objective(ref)
@printf("p0 = %.15f    J★ = %.15f\n", p0, J★)
```

## Convergence on a smooth problem

Each scheme solves the problem on grids of $N = 10, 20, \dots, 160$ steps, with a tight
tolerance for Ipopt so that the error of the solver does not hide the error of the
scheme. Two errors are recorded: on the **cost**, $|J_N - J^\star|$, and on the **state**,
the largest error at the points of the grid.

```@example disc
schemes = [:euler, :euler_implicit, :trapeze, :midpoint,
           :gauss_legendre_2, :gauss_legendre_3]
expected = Dict(:euler => 1, :euler_implicit => 1, :trapeze => 2,
                :midpoint => 2, :gauss_legendre_2 => 4, :gauss_legendre_3 => 6)
Ns = [10, 20, 40, 80, 160]

xref = state(ref)
function errors(scheme, N)
    sol = solve(ocp; scheme=scheme, grid_size=N, tol=1e-14, display=false)
    @assert successful(sol)
    T = time_grid(sol)
    x, p, u = state(sol), costate(sol), control(sol)
    M = (T[1:end-1] + T[2:end]) / 2      # middles of the steps
    return (
        cost    = abs(objective(sol) - J★),
        state   = maximum(abs(x(t) - xref(t)) for t in T),
        costate = maximum(abs(p(t) - costate(ref)(t)) for t in M),
        control = maximum(abs(u(t) - control(ref)(t)) for t in M),
    )
end

E = Dict(s => [errors(s, N) for N in Ns] for s in schemes)
nothing # hide
```

Doubling $N$ divides the error by $2^k$, so $\log_2(e_N / e_{2N})$ estimates the order $k$.
On coarse grids the estimate is not yet settled, and below about $10^{-13}$ the rounding
errors and the tolerance of the solver take over and the curve flattens: the observed
order is taken on the finest pair of grids whose two errors are above that floor.

```@example disc
function observed_order(e; floor=1e-13)
    i = findlast(j -> e[j] > floor && e[j+1] > floor, 1:length(e)-1)
    return isnothing(i) ? NaN : log2(e[i] / e[i+1])
end
order(s, q) = observed_order([getfield(e, q) for e in E[s]])

println(rpad("scheme", 18), "expected   cost   state")
for s in schemes
    @printf("%-18s %5d   %6.2f  %6.2f\n",
            s, expected[s], order(s, :cost), order(s, :state))
end
```

```@example disc
for s in schemes                                                      # hide
    @assert abs(order(s, :cost) - expected[s]) < 0.5 "cost, $s"     # hide
    @assert abs(order(s, :state) - expected[s]) < 0.5 "state, $s"   # hide
end                                                                   # hide
nothing                                                               # hide
```

::: details Code of the convergence plot

```@example disc
function convergence_plot(q; title="", guides=true, legend=false)
    plt = plot(; xscale=:log10, yscale=:log10, xlabel="N (steps)",
               ylabel="error", title=title, legend=legend,
               xticks=(Ns, string.(Ns)), yticks=10.0 .^ (-16:2:0))
    for (i, s) in enumerate(schemes)
        e = [getfield(err, q) for err in E[s]]
        plot!(plt, Ns, e; marker=:circle, color=i, label=string(s))
    end
    if guides   # slopes −1, −2, −4, −6, from the first point of a scheme
        for (k, s) in ((1, :euler), (2, :midpoint),
                       (4, :gauss_legendre_2), (6, :gauss_legendre_3))
            e1 = getfield(E[s][1], q)
            plot!(plt, Ns[1:3], e1 .* (Ns[1:3] ./ Ns[1]) .^ (-k);
                  color=:gray, linestyle=:dash, label=false)
            annotate!(plt, Ns[3] * 1.1, e1 * 4.0^(-k),
                      text("slope −$k", 8, :gray, :left))
        end
    end
    return plt
end
nothing # hide
```

:::

```@example disc
p_cost  = convergence_plot(:cost;  title="cost |J_N − J★|")
p_state = convergence_plot(:state; title="state, max on the grid",
                           guides=false, legend=:outerright)
plt = plot(p_cost, p_state; layout=grid(1, 2, widths=[0.42, 0.58]),
           size=(1000, 430), ylims=(1e-16, 1), margin=4Plots.mm)
Main.gallery_thumbnail(p_cost, "discretisation") # hide
plt # hide
```

Every scheme reaches its order, on the cost and on the state. The two Gauss–Legendre
schemes hit the floor of the floating-point arithmetic early: on 40 steps, the order-6
scheme already gives the cost to 13 digits.

### The control and the costate, as returned

The control and the costate returned by `control(sol)` and `costate(sol)` are another
matter. The costate is built from the multipliers of the discretised dynamics, one per
step; the control from the values of the NLP, at the grid points or at the stages. Here
they are measured as a user would use them: evaluated at a time, against the reference.

```@example disc
println(rpad("scheme", 18), "expected   control   costate")
for s in schemes
    @printf("%-18s %5d   %7.2f   %7.2f\n",
            s, expected[s], order(s, :control), order(s, :costate))
end
```

```@example disc
plot(convergence_plot(:control; title="control, max at mid-steps",
                      guides=false),
     convergence_plot(:costate; title="costate, max at mid-steps",
                      guides=false, legend=:outerright);
     layout=grid(1, 2, widths=[0.42, 0.58]), size=(1000, 430),
     ylims=(1e-7, 1), yticks=10.0 .^ (-7:0), margin=4Plots.mm)
```

Measured this way, the costate converges at order 1 and the control at order 2 at best,
whatever the scheme. This says more about *where* the values are placed in time than
about their accuracy: a multiplier of a step approximates the costate inside the step
(at $t_i + h/2$, or at $t_{i+1}$ for the Gauss–Legendre schemes), while `costate(sol)`
reports it at $t_i$, an offset of order $h$. Placing the costate and the control where
each scheme defines them is open work:
[CTDirect.jl#640](https://github.com/control-toolbox/CTDirect.jl/issues/640) for the time
stamps of the costate,
[CTDirect.jl#659](https://github.com/control-toolbox/CTDirect.jl/issues/659) for the
reconstruction of the control, and
[CTModels.jl#518](https://github.com/control-toolbox/CTModels.jl/issues/518) for an
evaluation that keeps the order of the scheme. The table above will change with them.
Until then, use the direct solution for the state and the cost, and as the initial guess
of an indirect method when the costate is needed to many digits, as in the
[Goddard](@ref tutorial-goddard) tutorial.

## What a digit costs

A higher order is paid for with more unknowns per step: the Gauss–Legendre schemes add
their stages to the NLP. The fair comparison is therefore the error against the **size of
the NLP**, here its number of unknowns, for the same grids.

```@example disc
init = build_initial_guess(ocp, nothing)
function nlp_size(scheme, N)
    disc = OptimalControl.Collocation(grid_size=N, scheme=scheme)
    docp = OptimalControl.discretize(ocp, disc)
    return nlp_model(docp, init, OptimalControl.ADNLP()).meta.nvar
end

plt = plot(; xscale=:log10, yscale=:log10, legend=:outerright,
           xlabel="unknowns of the NLP", ylabel="error on the cost",
           title="Work–precision", yticks=10.0 .^ (-16:2:0),
           size=(800, 450), margin=4Plots.mm)
for (i, s) in enumerate(schemes)
    n = [nlp_size(s, N) for N in Ns]
    plot!(plt, n, [e.cost for e in E[s]]; marker=:circle, color=i,
          label=string(s))
end
plt
```

`OptimalControl.discretize` is written in full: `OrdinaryDiffEq`, loaded for the flows,
exports a function of the same name.

For an error of $10^{-6}$ on the cost, Euler needs tens of thousands of unknowns, the
schemes of order 2 a few hundred, and the Gauss–Legendre schemes a few dozen: on a smooth
problem, the higher order wins by far, extra unknowns included.

## When the solution is not smooth

The order of a scheme assumes a smooth solution. The optimal control of the
[Goddard problem](@ref tutorial-goddard) is bang, then singular, then on a state
constraint, then off: it jumps, and the state is only piecewise smooth. Let us redo the
measurement there, against a solution on a fine grid.

```@example disc
const Cd, Tmax, β, b = 310, 3.5, 500, 2
r0, v0, m0, vmax, mf = 1, 0, 1, 0.1, 0.6

function F0(x)                     # drift: gravity and drag
    r, v, m = x
    D = Cd * v^2 * exp(-β * (r - 1))
    return [v, -D / m - 1 / r^2, 0]
end
F1(x) = [0, Tmax / x[3], -b * Tmax]   # thrust

goddard = @def begin
    tf ∈ R, variable
    t ∈ [0, tf], time
    x = (r, v, m) ∈ R³, state
    u ∈ R, control
    x(0) == [r0, v0, m0]
    m(tf) == mf
    0 ≤ u(t) ≤ 1
    r(t) ≥ r0
    0 ≤ v(t) ≤ vmax
    ẋ(t) == F0(x(t)) + u(t) * F1(x(t))
    r(tf) → max
end

fine = solve(goddard; scheme=:gauss_legendre_3, grid_size=1000,
             tol=1e-12, display=false)
J_fine = objective(fine)

Ng = [25, 50, 100]
Eg = Dict(s => Float64[] for s in schemes)
Sg = Dict{Symbol,Any}()
for s in schemes, N in Ng
    sol = solve(goddard; scheme=s, grid_size=N, tol=1e-10, display=false)
    @assert successful(sol) "Goddard, $s, N = $N"
    push!(Eg[s], abs(objective(sol) - J_fine))
    N == 100 && (Sg[s] = sol)
end

println(rpad("error on r(tf)", 18), join(lpad.("N = " .* string.(Ng), 11)))
for s in schemes
    @printf("%-18s%s\n", s, join(map(e -> @sprintf("%11.1e", e), Eg[s])))
end
```

```@example disc
for s in (:euler, :gauss_legendre_2, :gauss_legendre_3)                # hide
    @assert log2(Eg[s][2] / Eg[s][3]) < 1.5 "Goddard order, $s"         # hide
end                                                                    # hide
nothing                                                                # hide
```

The orders collapse. Doubling the grid only halves the error of the Gauss–Legendre schemes,
as for Euler: they converge at order 1, and on these grids they are less accurate than the
schemes of order 2. The errors of the trapezoidal and midpoint rules are irregular, a mix
of order 1 and of cancellations, and should not be read as an order. The singular arc and
the junctions with the boundary arc limit the accuracy, not the scheme. The schemes still
differ in how their control looks:

```@example disc
plt = plot(; layout=(1, 3), size=(950, 320), legend=false, margin=4Plots.mm)
for (j, s) in enumerate((:trapeze, :midpoint, :gauss_legendre_2))
    sol = Sg[s]
    T = time_grid(sol)
    plot!(plt[j], T, control(sol).(T); seriestype=:steppost,
          title=string(s), xlabel="t", ylabel=j == 1 ? "u" : "",
          ylims=(-0.1, 1.1), color=j)
end
plt
```

```@example disc
tv(s) = (T = time_grid(Sg[s]); sum(abs, diff(control(Sg[s]).(T))))   # hide
@assert tv(:trapeze) > 2 * tv(:gauss_legendre_2)                       # hide
nothing                                                                # hide
```

On the singular arc, the control of the trapezoidal scheme oscillates from one step to the
next: the scheme sees the control only at the grid points, and the singular arc leaves it
free to alternate. The midpoint and Gauss–Legendre schemes evaluate the control inside the
step and give a smooth singular arc. This is the main reason why `:midpoint` is the
default.

::: tip Choosing a scheme

- **Smooth solution, accuracy wanted**: `:gauss_legendre_2` or `:gauss_legendre_3`, on a
  coarse grid.
- **Bang–bang or singular arcs, state constraints**: `:midpoint`, on a finer grid; a higher
  order buys nothing, and the trapezoidal rule may make the control oscillate.
- **Costate or control to many digits**: for now, an indirect method started from the
  direct solution (see the issues cited above).

:::

## Large problems and the AD backend

On a large grid, the solver can spend a long time before its first iteration: this is the
computation of the sparsity patterns of the Jacobian of the constraints and of the Hessian
of the Lagrangian, by automatic differentiation. The option `backend=:manual` of the
`ADNLP` modeler uses simpler patterns: faster to compute, but less sparse, which can make
the iterations of the solver more expensive. The preparation of the NLP and the solve are
timed separately, with the steps of the [NLP tutorial](@ref tutorial-nlp):

```@example disc
disc = OptimalControl.Collocation(grid_size=1000, scheme=:gauss_legendre_3)
docp = OptimalControl.discretize(goddard, disc)
init_g = build_initial_guess(goddard, nothing)
ipopt_solver = OptimalControl.Ipopt(print_level=0)
warm_up = OptimalControl.Ipopt(print_level=0, max_iter=1)

println("backend      nnz(jac)  nnz(hess)  prepare (s)  solve (s)")
for backend in (:optimized, :manual)
    modeler = OptimalControl.ADNLP(backend=backend)
    nlp_model(docp, init_g, modeler)                  # compile
    prep = @elapsed nlp = nlp_model(docp, init_g, modeler)
    solve(nlp, warm_up; display=false)                # compile
    run = @elapsed stats = solve(nlp, ipopt_solver; display=false)
    @printf("%-10s %10d %10d %12.2f %10.2f\n", backend,
            nlp.meta.nnzj, nlp.meta.nnzh, prep, run)
end
```

The manual patterns have more nonzeros, twice as many in the Jacobian. On this problem they still win
on both counts; on another one, the cost of the less sparse derivatives can dominate the
solve. The balance depends on the problem and on the size of the grid: time both on yours.

## A non-uniform grid

The option `time_grid` gives the whole grid, for instance to refine it where the solution
varies quickly. With a free final time, as here, the grid is normalised to $[0, 1]$. It
takes precedence over `grid_size`.

```@example disc
τ = [range(0, 0.2, 30); range(0.2, 0.6, 60)[2:end]; range(0.6, 1, 10)[2:end]]
sol = solve(goddard; time_grid=τ, display=false)
@printf("%d steps, r(tf) = %.6f (fine grid: %.6f)\n",
        length(time_grid(sol)) - 1, objective(sol), J_fine)
```

## See also

- [The NLP, step by step](@ref tutorial-nlp): the discretised problem and its NLP, by hand.
- [Discretisation](@extref OptimalControl modelling-discretisation) in the OptimalControl
  documentation: the direct method and the four steps of `solve`.
- [Explicit mode](@extref OptimalControl solve-explicit-mode): the discretizer, modeler
  and solver components and their options.
