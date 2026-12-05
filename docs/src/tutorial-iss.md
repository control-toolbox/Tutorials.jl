```@meta
Draft = false
```

# [Indirect simple shooting](@id tutorial-indirect-simple-shooting)

```@raw html
<TutorialFacts id="iss" />
```

In this tutorial we present the indirect simple shooting method on a simple example.

Let us start by importing the necessary packages. We import the [OptimalControl.jl](https://control-toolbox.org/OptimalControl.jl) package to define the optimal control problem.  We import the [Plots.jl](https://docs.juliaplots.org) package to plot the solution.  The [OrdinaryDiffEq.jl](https://docs.sciml.ai/OrdinaryDiffEq) package is used as the ODE solver backend by the Flow function from OptimalControl.jl and the [MINPACK.jl](https://github.com/sglyon/MINPACK.jl) package permits to solve the shooting equation.

```@example main-iss
using BenchmarkTools    # to benchmark the methods
using OptimalControl    # to define the optimal control problem and its flow
using OrdinaryDiffEq    # ODE solver backend for Flow from OptimalControl
using MINPACK           # NLE solver: use to solve the shooting equation
using NonlinearSolve    # interface to NLE solvers
using Plots             # to plot the solution
```

## Optimal control problem

Let us consider the following optimal control problem:

```math
\left\{ 
    \begin{array}{l}
        \min \displaystyle \frac{1}{2} \int_{t_0}^{t_f} u^2(t) \, \mathrm{d} t\\[1.0em]
        \dot{x}(t)  =  \displaystyle -x(t)+\alpha x^2(t)+u(t), \quad  u(t) \in \mathbb{R}, 
        \quad t \in [t_0, t_f] \text{ a.e.}, \\[0.5em]
        x(t_0) = x_0, \quad x(t_f) = x_f,
    \end{array}
\right.%
```

with $t_0 = 0$, $t_f = 1$, $x_0 = -1$, $x_f = 0$, $\alpha=1.5$ and $\forall\, t \in [t_0, t_f]$, $x(t) \in \mathbb{R}$.

```@example main-iss
const t0 = 0
const tf = 1
const x0 = -1
const xf = 0
const α  = 1.5

ocp = @def begin

    t ∈ [t0, tf], time
    x ∈ R, state
    u ∈ R, control

    x(t0) == x0
    x(tf) == xf

    ẋ(t) == -x(t) + α * x(t)^2 + u(t)

    ∫( 0.5u(t)^2 ) → min
    
end
nothing # hide
```

## Boundary value problem

The **pseudo-Hamiltonian** of this problem is

```math
    H(x,p,u) = p \, (-x+\alpha x^2+u) + p^0 u^2 /2,
```

where $p^0 = -1$ since we are in the normal case. From the Pontryagin Maximum Principle, the maximising control is given by

```math
u(x, p) = p
```

since $\partial^2_{uu} H = p^0 = - 1 < 0$. Plugging this control in feedback form into the pseudo-Hamiltonian, and considering the limit conditions, we obtain the following two-points boundary value problem (BVP).

```math
    \left\{ 
        \begin{array}{l}
            \dot{x}(t)  = \phantom{-} \nabla_p H[t] = -x(t) + \alpha x^2(t) + u(x(t), p(t)) 
            = -x(t) + \alpha x^2(t) + p(t), \\[0.5em]
            \dot{p}(t)  = -           \nabla_x H[t] = (1 - 2 \alpha x(t))\, p(t),    \\[0.5em]
            x(t_0)        = x_0, \quad x(t_f) = x_f,
        \end{array}
    \right.
```

where $[t]~=  (x(t),p(t),u(x(t), p(t)))$.

!!! note "Our goal"

    Our goal is to solve this boundary value problem (BVP), which is equivalent to solving the Pontryagin Maximum Principle (PMP), which provides necessary conditions for optimality.

## Shooting function

To achieve our goal, let us first introduce the pseudo-Hamiltonian vector field

```math
    \vec{H}(z,u) = \left( \nabla_p H(z,u), -\nabla_x H(z,u) \right), \quad z = (x,p),
```

and then denote by $\varphi_{t_0, x_0, p_0}(\cdot)$ the solution of the following Cauchy problem

```math
\dot{z}(t) = \vec{H}(z(t), u(z(t))), \quad z(t_0) = (x_0, p_0).
```

Our goal becomes to solve

```math
\pi( \varphi_{t_0, x_0, p_0}(t_f) ) = x_f,
```

where $\pi(x, p) = x$. To compute $\varphi$ with [OptimalControl.jl](https://control-toolbox.org/OptimalControl.jl) package, we define the flow of the associated Hamiltonian vector field by:

```@example main-iss
u(x, p) = p
φ = Flow(ocp, u)
nothing # hide
```

We define also the projection function on the state space.

```@example main-iss
π((x, p)) = x
nothing # hide
```

!!! note "Nota bene"

    Actually, $\varphi_{t_0, x_0, p_0}(\cdot)$ is also solution of
    
    ```math
        \dot{z}(t) = \vec{\mathbf{H}}(z(t)), \quad z(t_0) = (x_0, p_0),
    ```
    where $\mathbf{H}(z) = H(z, u(z))$ and $\vec{\mathbf{H}} = (\nabla_p \mathbf{H}, -\nabla_x \mathbf{H})$. This is what is actually computed by `Flow`.

Now, to solve the (BVP) we introduce the **shooting function**:

```math
    \begin{array}{rlll}
        S \colon    & \mathbb{R}    & \longrightarrow   & \mathbb{R} \\
                    & p_0    & \longmapsto     & S(p_0) = \pi( \varphi_{t_0, x_0, p_0}(t_f) ) - x_f.
    \end{array}
```

```@example main-iss
S(p0) = π( φ(t0, x0, p0, tf) ) - xf    # shooting function
nothing # hide
```

## Resolution of the shooting equation

At the end, solving (BVP) is equivalent to solve $S(p_0) = 0$. This is what we call the **indirect simple shooting method**. We define an initial guess.

!!! note "Initial guess"

    In practice, the initial guess for the shooting method can be obtained from the solution of the direct method. See for instance the examples [Double integrator: energy minimisation](@extref OptimalControl examples-double-integrator-energy) and [Double integrator: time minimisation](@extref OptimalControl examples-double-integrator-time).

```@example main-iss
ξ = [0.1]    # initial guess
nothing # hide
```

### NonlinearSolve.jl

We solve the shooting equation with [NonlinearSolve.jl](https://docs.sciml.ai/NonlinearSolve).
The problem is the function, written in place, and the initial guess:

```@example main-iss
nle!(s, ξ, _) = s[1] = S(ξ[1])    # S(ξ) = 0, in place
prob = NonlinearProblem(nle!, ξ)  # with the initial guess
nothing # hide
```

Now, let us solve the problem and retrieve the initial costate solution.

```@example main-iss
sol = solve(prob; show_trace=Val(true)) # resolution of S(p0) = 0
p0_sol = sol.u[1] # costate solution
println("\ncostate:    p0 = ", p0_sol)
println("shoot: |S(p0)| = ", abs(S(p0_sol)), "\n")
```

NonlinearSolve offers several algorithms; its default and a plain Newton method, timed
with BenchmarkTools:

```@example main-iss
tol = (abstol=1e-8, reltol=1e-8)
t_default = @belapsed solve(prob; tol...)
t_newton = @belapsed solve(prob, SimpleNewtonRaphson(); tol...)
println("default algorithm  ", round(1e6 * t_default; digits=1), " μs")
println("Newton–Raphson     ", round(1e6 * t_newton; digits=1), " μs")
```

They cost about the same here. The shooting function integrates an ODE at each call: the
solvers spend most of their time there, and what differs between them is the number of
calls they make.

### MINPACK.jl

[MINPACK.jl](https://github.com/sglyon/MINPACK.jl) wraps the Fortran solver `hybrj`, a
Powell hybrid method, which takes the Jacobian of the shooting function. We compute it by
automatic differentiation, with
[DifferentiationInterface.jl](https://juliadiff.org/DifferentiationInterface.jl/DifferentiationInterface)
and the [ForwardDiff.jl](https://juliadiff.org/ForwardDiff.jl) backend.

!!! warning "MINPACK on Apple silicon"

    `fsolve` with a Jacobian passes Julia closures to C, which Julia does not support on
    the `aarch64` architecture: on an Apple silicon Mac, the call below throws
    `cfunction: closures are not supported on this platform`. Use NonlinearSolve there.

```@example main-iss
using DifferentiationInterface
import ForwardDiff
backend = AutoForwardDiff()

nle!(s, ξ) = s[1] = S(ξ[1])                                 # S(ξ) = 0
jnle!(js, ξ) = jacobian!(nle!, similar(ξ), js, backend, ξ)  # its Jacobian
nothing # hide
```

```@example main-iss
sol_minpack = fsolve(nle!, jnle!, ξ; show_trace=true)   # resolution of S(p0) = 0
println("\ncostate:    p0 = ", sol_minpack.x[1])
println("shoot: |S(p0)| = ", abs(S(sol_minpack.x[1])), "\n")
t_minpack = @belapsed fsolve(nle!, jnle!, ξ; tol=1e-8, show_trace=false)
println("MINPACK (hybrj)    ", round(1e6 * t_minpack; digits=1), " μs")
```

## Newton's method at work

With a poor initial guess, Newton's method still converges here, in a few iterations.
Each iterate integrates the extremal from $(x_0, p_0)$, reads the miss $S(p_0)$ at the
final time, and follows the tangent of $S$ to its zero to get the next $p_0$. The
animation shows the three views of the same iteration: the state against time, the
extremal in the phase space $(x, p)$, where the target is the vertical line $x = x_f$, and
the shooting function.

```@example main-iss
import ForwardDiff
dS(p0) = ForwardDiff.derivative(S, p0)
iterates = [1.5]
while abs(S(iterates[end])) > 1e-10 && length(iterates) < 15
    push!(iterates, iterates[end] - S(iterates[end]) / dS(iterates[end]))
end
for (k, q) in enumerate(iterates)
    println("iterate ", k - 1, ":  p0 = ", q, "   S(p0) = ", S(q))
end
```

```@example main-iss
@assert abs(iterates[end] - p0_sol) < 1e-8   # hide
tt = range(t0, tf, 120)
frames = map(iterates) do q
    sol_q = φ((t0, tf), x0, q)
    (p0=q, S=S(q), dS=dS(q), t=collect(tt), x=state(sol_q).(tt), p=costate(sol_q).(tt))
end
pp = range(-0.2, 1.6, 150)
Main.animation("shooting";  # hide
    alt="Newton's method on the shooting function: from p0 = 1.5, each " * # hide
        "extremal is integrated up to the final time, shown as the state against " * # hide
        "time and in the phase space (x, p), misses the target, and the tangent of " * # hide
        "the shooting function gives a better p0, until the extremal hits x(tf) = 0.", # hide
    t0=t0, tf=tf, x0=x0, xf=xf, iterates=frames, # hide
    curve=(p=collect(pp), S=clamp.(S.(pp), -2, 4))) # hide
```

## Plot of the solution

The solution can be plot calling first the flow.

```@example main-iss
sol = φ((t0, tf), x0, p0_sol)
plot(sol)
```

We can verify that the solution satisfies the PMP by checking that the Hamiltonian is constant along the extremal. Let us define the Hamiltonian and compute its value along the solution.

```@example main-iss
H(x, p, u) = p * (-x + α * x^2 + u) - 0.5 * u^2  # pseudo-Hamiltonian with p^0 = -1

t = time_grid(sol)
x(t) = state(sol)(t)
p(t) = costate(sol)(t)
u(t) = control(sol)(t)

H_vals = [H(x(t), p(t), u(t)) for t in t]
println("Hamiltonian: H = ", H_vals[1], " (should be constant)")
println("Hamiltonian variation: max|H(t) - H(0)| = ", maximum(abs.(H_vals .- H_vals[1])))
```

In the indirect shooting method, the search for the optimal control is replaced by the computation of its associated extremal. This computation is equivalent to finding the initial costate (or covector) that solves the shooting function. Let us now plot the extremal trajectory in the phase space, along with the shooting function and its solution.

::: details Code of the plot function in the phase space.

```@example main-iss
using Plots.PlotMeasures 
function plot_shooting(S::Function, p0::Float64; Np0=20, kwargs...)
 
    # times for wavefronts (flow at specific times)
    times = range(t0, tf, length=3)

    # times for trajectories (high resolution)
    tspan = range(t0, tf, length=100)

    # interval of initial covector
    p0_min = -0.5 
    p0_max = 2 

    # covector solution (the one that solves the shooting equation)
    p0_sol = p0 
 
    # LEFT PLOT: flow in phase space (x, p)
    # Plot extremals (trajectories) for different initial costates
    plt_flow = plot() 
    p0s = range(p0_min, p0_max, length=Np0) 
    for i ∈ eachindex(p0s) 
        sol = φ((t0, tf), x0, p0s[i])
        x = state(sol).(tspan)
        p = costate(sol).(tspan)
        label = i==1 ? "extremals" : false 
        plot!(plt_flow, x, p, color="#1f6feb", alpha=0.6, label=label) 
    end 
 
    # Plot wavefronts: set of points reached by the flow at given times
    # Wavefronts help visualize how the flow evolves in phase space
    p0s = range(p0_min, p0_max, length=200) 
    xs  = zeros(length(p0s), length(times)) 
    ps  = zeros(length(p0s), length(times)) 
    for i ∈ eachindex(p0s) 
        sol = φ(times, x0, p0s[i])
        xs[i, :] .= state(sol).(times) 
        ps[i, :] .= costate(sol).(times) 
    end 
    for j ∈ eachindex(times) 
        label = j==1 ? "flow at times" : false 
        plot!(plt_flow, xs[:, j], ps[:, j], color="#8957e5", linewidth=2, label=label) 
    end 
 
    # Add boundary condition x = xf (vertical line)
    plot!(plt_flow, xlims=(-1.1, 1), ylims=(p0_min, p0_max)) 
    plot!(plt_flow, [0, 0], [p0_min, p0_max], color="#2e9e5b", linestyle=:dash, linewidth=1.5, xlabel="x", ylabel="p", label="x=xf") 
     
    # Plot the extremal solution (in red) that satisfies the boundary condition
    sol = φ((t0, tf), x0, p0_sol)
    x = state(sol).(tspan)
    p = costate(sol).(tspan)
    plot!(plt_flow, x, p, color="#2e9e5b", linewidth=2.5, label="extremal solution") 
    plot!(plt_flow, [x[end]], [p[end]], seriestype=:scatter, color="#2e9e5b", label=false) 
 
    # RIGHT PLOT: shooting function S(p₀)
    # The shooting function maps initial costate p₀ to the final state error
    # The zero of this function gives the correct initial costate
    p0s = range(p0_min, p0_max, length=200) 
    plt_shoot = plot(xlims=(p0_min, p0_max), ylims=(-2, 4), xlabel="p₀", ylabel="y") 
    plot!(plt_shoot, p0s, S, linewidth=2, label="S(p₀)", color="#1f6feb") 
    plot!(plt_shoot, [p0_min, p0_max], [0, 0], color=:gray, label="y=0") 
    plot!(plt_shoot, [p0_sol, p0_sol], [-2, 0], color="#2e9e5b", label="p₀ solution", linestyle=:dash) 
    plot!(plt_shoot, [p0_sol], [0], seriestype=:scatter, color="#2e9e5b", label=false) 
 
    # Combine both plots: left shows phase space, right shows shooting function
    plot(plt_flow, plt_shoot; layout=(1,2), leftmargin=15px, bottommargin=15px, kwargs...) 
 
end
nothing # hide
```

:::

```@example main-iss
plt = plot_shooting(S, p0_sol; size=(800, 450))
Main.gallery_thumbnail(plt, "iss") # hide
plt # hide
```
