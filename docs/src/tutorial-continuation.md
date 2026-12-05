# [Discrete continuation](@id tutorial-continuation)

```@raw html
<TutorialFacts id="continuation" />
```

By using the warm start option, it is easy to implement a basic discrete continuation method, in which a sequence of problems is solved by using each solution as the initial guess for the next problem. This approach typically leads to faster and more reliable convergence than solving each problem with the same initial guess and is particularly useful for problems that require a good initial guess to converge.

## Continuation on parametric OCP

The most concise way to perform discrete continuation is to define a function that returns the optimal control problem for a given value of the continuation parameter, and then solve a sequence of such problems.
We illustrate this using a simple double integrator problem, where the fixed final time is gradually increased.

First we load the required packages:

```@example main-cont
using DataFrames
using OptimalControl
using NLPModelsIpopt
using Printf
using Plots
```

The `init` parameter of the `solve` function allows providing an initial guess. See the [initial guess documentation](@extref OptimalControl solve-initial-guess) for more details.

We write a function that returns the OCP for a given final time:

```@example main-cont
function problem(T)

    ocp = @def begin

        t ∈ [0, T], time
        x ∈ R², state
        u ∈ R, control

        q = x₁
        v = x₂

        q(0) == 0
        v(0) == 0
        q(T) == 1
        v(T) == 0
        ẋ(t) == [v(t), u(t)]

        ∫(u(t)^2) → min

    end

    return ocp
end
nothing # hide
```

Then we perform the continuation with a simple *for* loop, using each solution to initialize the next problem. We wrap the continuation in a function to avoid global variables.

```@example main-cont
function continuation_parametric(T_range; init=nothing, scheme=:midpoint, grid_size=200)
    data = DataFrame(T=Float64[], Objective=Float64[], Iterations=Int[])
    for T ∈ T_range
        ocp = problem(T)
        sol = solve(ocp; init=init, display=false, scheme=scheme, grid_size=grid_size)
        @assert successful(sol) "Solution failed for T=$T"
        init = sol
        push!(data, (T=T, Objective=objective(sol), Iterations=iterations(sol)))
    end
    return data
end

data = continuation_parametric(range(1, 2, length=5))
println(data)
```

We can visualize the evolution of the objective and the number of iterations with respect to the final time.

```@example main-cont
plt_obj = plot(data.T, data.Objective;
    seriestype=:scatter,
    title="Double integrator",
    label="Objective",
    xlabel="Final time T",
    ylabel="∫u(t)² dt")

plt_iter = plot(data.T, data.Iterations;
    seriestype=:scatter,
    label="Iterations",
    xlabel="Final time T",
    ylabel="Number of iterations")

layout = grid(2, 1, heights=[0.5, 0.5])
plot(plt_obj, plt_iter; layout=layout, size=(800, 600))
```

## Continuation on parameter

As a second example, we solve a Goddard problem with a decreasing maximum thrust. We define a function that returns the optimal control problem for a given value of `Tmax`, similar to the first example.

Let us first define the Goddard problem. Note that the formulation below illustrates all types of constraints, and the problem could be written more compactly.

```@example main-cont
# Parameters
r0 = 1
v0 = 0
m0 = 1
mf = 0.6
x0 = [r0, v0, m0]
vmax = 0.1

# Dynamics
function F0(x)
    # Uncontrolled dynamics: gravity and drag
    r, v, m = x
    D = Cd * v^2 * exp(-β*(r - 1))  # Aerodynamic drag
    return [ v, -D/m - 1/r^2, 0 ]   # [dr/dt, dv/dt, dm/dt]
end
function F1(x, Tmax)
    # Control dynamics: thrust contribution
    r, v, m = x
    return [ 0, Tmax/m, -b*Tmax ]   # [dr/dt, dv/dt, dm/dt] due to thrust
end

# Parameters for the dynamics
Cd = 310
β = 500
b = 2
Tmax_0 = 3
Tmax_f = 1

# Goddard problem function that takes Tmax as parameter
function goddard_problem(Tmax)
    ocp = @def begin

        tf ∈ R, variable
        t ∈ [0, tf], time
        x = (r, v, m) ∈ R^3, state
        u ∈ R, control

        0.01 ≤ tf ≤ Inf

        x(0) == x0
        m(tf) == mf
        r0 ≤ r(t) ≤ r0 + 0.1
        v0 ≤ v(t) ≤ vmax
        mf ≤ m(t) ≤ m0
        0 ≤ u(t) ≤ 1

        ẋ(t) == F0(x(t)) + u(t) * F1(x(t), Tmax)

        r(tf) → max

    end
    return ocp
end

# Solve the problem with a reference value of Tmax
sol0 = solve(goddard_problem(Tmax_0); display=false, scheme=:midpoint, grid_size=200)
@printf("Objective for reference solution: %.6f\n", objective(sol0))
```

Then, we perform the continuation on the maximal thrust. We wrap the continuation in a function that redefines the OCP at each step with the new `Tmax` value.

```@example main-cont
function continuation_goddard(Tmax_range; init=nothing, scheme=:midpoint, grid_size=200, options...)
    data = DataFrame(Tmax=Float64[], Objective=Float64[], Iterations=Int[])
    sols = Vector{Any}()
    sol = init
    for Tmax_local ∈ Tmax_range
        ocp = goddard_problem(Tmax_local)
        sol = solve(ocp; init=sol, display=false, scheme=scheme, grid_size=grid_size, options...)
        @assert successful(sol) "Solution failed for Tmax=$Tmax_local"
        push!(data, (Tmax=Tmax_local, Objective=objective(sol), Iterations=iterations(sol)))
        push!(sols, sol)
    end
    return data, sols
end

data, sols = continuation_goddard(range(Tmax_0, Tmax_f, length=9); init=sol0)
println(data)
```

We plot now the objective with respect to the maximal thrust, as well as the solutions for `Tmax=3`, `Tmax=2`, and `Tmax=1`. The time is normalized for the solution plots to compare trajectories with different final times.

```@example main-cont
using Plots.PlotMeasures # for leftmargin

plt_obj = plot(data.Tmax, data.Objective;
    seriestype=:scatter,
    title="Goddard problem",
    label="r(tf)",
    xlabel="Maximal thrust (Tmax)",
    ylabel="Maximal altitude r(tf)")

plt_iter = plot(data.Tmax, data.Iterations;
    seriestype=:scatter,
    label="Iterations",
    xlabel="Maximal thrust (Tmax)",
    ylabel="Number of iterations")

# Find indices closest to desired Tmax values
Tmax_values = [1.0, 2.0, 3.0]
indices = [argmin(abs.(data.Tmax .- T)) for T in Tmax_values]

layout_metrics = grid(2, 1, heights=[0.5, 0.5])
plot(plt_obj, plt_iter; layout=layout_metrics, size=(800, 600), leftmargin=5mm)
```

We now plot the solutions for the selected `Tmax` values, using normalized time to compare trajectories with different final times.

```@example main-cont
plt_sol = plot()
for (i, idx) in enumerate(indices)
    plot!(plt_sol, sols[idx], :state, :costate, :control; label="Tmax=$(round(data.Tmax[idx], digits=2))", time=:normalize, color=i)
end
plt_sol = plot(plt_sol; size=(800, 900), leftmargin=5mm)
thumb = plot(; xlabel="normalised time", ylabel="u", size=(480, 300)) # hide
for (i, idx) in enumerate(indices) # hide
    plot!(thumb, sols[idx], :control; time=:normalize, color=i, # hide
          label="Tmax = $(round(data.Tmax[idx], digits=1))") # hide
end # hide
Main.gallery_thumbnail(thumb, "continuation") # hide
plt_sol # hide
```

### Animation

The three rockets below take off together, with the optimal strategies for
$T_{\max} = 3$, $2$ and $1$. Each shows its altitude, its remaining fuel and its speed, and
a flame while it thrusts. With less thrust, the rocket burns longer and ends lower.

```@example main-cont
function rocket(sol, label)
    T = time_grid(sol)
    X = state(sol).(T)
    return (label=label, t=T, r=getindex.(X, 1), v=getindex.(X, 2),
            m=getindex.(X, 3), u=control(sol).(T))
end
Main.animation("rockets"; thumbnail="continuation",  # hide
    alt="Three Goddard rockets launched together, for a maximal thrust of 3, 2 " * # hide
        "and 1: the less thrust, the longer the burn and the lower the final altitude.", # hide
    r0=r0, m0=m0, mf=mf, # hide
    rockets=[rocket(sols[i], "Tmax = $(round(data.Tmax[i], digits=2))") # hide
             for i in reverse(indices)]) # hide
```

## [Keeping the warm start: Ipopt options](@id tutorial-continuation-warm-start)

`init=sol` hands Ipopt a good starting point, but the defaults of an interior-point method
are tuned for a cold start: the first barrier parameter `mu_init` is large (0.1), which
pulls the iterate towards the centre of the feasible set, and `bound_push` and `bound_frac`
(both 1e-2) move the initial point away from its bounds before the first iteration. A
warm start can therefore be partly undone by the solver. The usual remedy is to make Ipopt
trust the point: a small `mu_init` and small `bound_push`, `bound_frac`.

Two of these are not simple switches, and `describe(:ipopt)` shows why (see
[Choosing a method](@extref OptimalControl solve-choosing-a-method)):

- `mu_init` is declared by the Ipopt strategy, but Ipopt only reads it with the
  `monotone` barrier update, while OptimalControl defaults to `mu_strategy="adaptive"`. A
  small `mu_init` alone changes nothing; `mu_strategy="monotone"` has to come with it.
- `bound_push` and `bound_frac` are not declared by the strategy (only the
  `warm_start_*` variants are, and they need `warm_start_init_point="yes"`, which also
  expects dual values that are not passed yet). To set them anyway, they are forced with
  `route_to(:ipopt, bypass(value))`, as explained in
  [Options and routing](@extref OptimalControl solve-options).

The Goddard continuation above accepts these options and passes them to every `solve`:

```@example main-cont
warm_options = (mu_strategy="monotone", mu_init=1e-6,
                bound_push=route_to(:ipopt, bypass(1e-8)),
                bound_frac=route_to(:ipopt, bypass(1e-8)))
settings = [
    "default"                     => (;),
    "small mu_init, monotone"     => (mu_strategy="monotone", mu_init=1e-6),
    "small bound_push/bound_frac" => (bound_push=route_to(:ipopt, bypass(1e-8)),
                                      bound_frac=route_to(:ipopt, bypass(1e-8))),
    "all three"                   => warm_options,
]
Tmaxs = range(Tmax_0, Tmax_f, length=9)
results = DataFrame(Options=String[], Total=Int[], Min=Int[], Max=Int[])
for (name, options) in settings
    d, _ = continuation_goddard(Tmaxs; init=sol0, options...)
    push!(results, (name, sum(d.Iterations), minimum(d.Iterations), maximum(d.Iterations)))
end
println(results)
```

```@example main-cont
@assert all(r -> r.Total > 0, eachrow(results))   # hide
nothing                                           # hide
```

Here the warm settings do **not** help: the solution of one step is already close to the
next, and the default barrier parameter handles it in 15 to 20 iterations; forcing Ipopt
to stay close costs more iterations, not fewer. The settings are made for another
situation, a path that passes near a change of structure, where the default options let
the iterate jump to another branch of local minima; there, keeping the warm start is what
keeps the path on its branch. They are also meant only for an initial guess that comes from
a previous solve: from a crude guess, a small `mu_init` can slow Ipopt down or make it
fail. Measure, as above, before changing them.

## Best practices and limitations

The examples above illustrate a basic discrete continuation method. Here are some important considerations:

- **Step size**: The continuation step size should be chosen carefully. Too large a step may lead to convergence issues, while too small a step may be inefficient. Adaptive step size strategies can improve robustness but are not covered in this tutorial.

- **Convergence monitoring**: Always check that each solution converges successfully using `successful(sol)`. If a solution fails, consider reducing the step size or providing a better initial guess.

- **Advanced methods**: For more challenging problems, homotopic continuation methods with path following algorithms can be used. These methods adapt the continuation parameter automatically and can handle bifurcations. Such advanced techniques are beyond the scope of this tutorial.

- **Alternative approaches**: In some cases, it may be more efficient to directly parameterize the continuation parameter within the optimal control problem rather than solving a sequence of problems.
