# [Model predictive control: a ship in a current](@id tutorial-mpc)

```@raw html
<TutorialFacts id="mpc" />
```

We consider a ship in a constant current $w=(w_x,w_y)$, where $\|w\|<1$. The [heading angle](https://en.wikipedia.org/wiki/Heading) is controlled, leading to the following differential equations:

```math
\begin{array}{rcl}
    \dot{x}(t) &=& w_x + \cos\theta(t), \quad t \in [0, t_f] \\
    \dot{y}(t) &=& w_y + \sin\theta(t), \\
    \dot{\theta}(t) &=& u(t). 
\end{array}
```

The state and control variables represent:

- the ship's position in the plane $(x, y)$
- the heading angle $\theta$ (direction of the ship's velocity relative to the x-axis)
- the angular velocity $u$ (rate of change of the heading angle)

The angular velocity is limited and normalized: $\|u(t)\| \leq 1$. There are boundary conditions at the initial time $t=0$ and at the final time $t=t_f$, on the position $(x,y)$ and on the angle $\theta$. The objective is to minimize the final time.

The condition $\|w\| \lt 1$ ensures that the ship can always make progress against the current, since the ship's own velocity has unit magnitude.

This topic stems from a collaboration between the University Côte d'Azur and the French company [CGG](https://www.cgg.com), which is interested in optimal maneuvers of very large ships for marine exploration.

```@raw html
<figure>
  <img src="./assets/ship.jpg" alt="A seismic exploration ship" width="50%"/>
</figure>
```

## Data

```@example main-mpc
using LinearAlgebra
using NLPModelsIpopt
using OptimalControl
using OrdinaryDiffEq
using Plots
using Plots.PlotMeasures
using Printf

t0 = 0.
x0 = 0. 
y0 = 0.
θ0 = π/7
xf = 4.
yf = 7.
θf = -π/2

# Current model: the mean current (0.6, 0.4), perturbed by a small rotating term
function current(x, y) # current as a function of position
    ε = 1e-1
    w = [ 0.6, 0.4 ]
    δw = ε * [ y, -x ] / sqrt(1+x^2+y^2)
    w = w + δw
    if (w[1]^2 + w[2]^2 >= 1)
        error("|w| >= 1")
    end
    return w
end
nothing # hide
```

::: details Plotting utility functions (click to unfold)

```@example main-mpc
function plot_state!(plt, x, y, θ; color=1)
    plot!(plt, [x], [y], marker=:circle, legend=false, color=color, markerstrokecolor=color, markersize=5, z_order=:front)
    quiver!(plt, [x], [y], quiver=([cos(θ)], [sin(θ)]), color=color, linewidth=2, z_order=:front)
    return plt
end

function plot_current!(plt; current=current, N=10, scaling=1)
    for x ∈ range(xlims(plt)..., N)
        for y ∈ range(ylims(plt)..., N)
            w = scaling*current(x, y)
            quiver!(plt, [x], [y], quiver=([w[1]], [w[2]]), color=:black, linewidth=0.5, z_order=:back)
        end
    end
    return plt
end

function plot_trajectory!(plt, t, x, y, θ; N=5) # N: number of points where we will display θ

    # trajectory
    plot!(plt, x.(t), y.(t), legend=false, color=1, linewidth=2, z_order=:front)

    if N > 0

        # length of the path
        s = 0
        for i ∈ 2:length(t)
            s += norm([x(t[i]), y(t[i])] - [x(t[i-1]), y(t[i-1])])
        end

        # interval of length
        Δs = s/(N+1)
        tis = []
        s = 0
        for i ∈ 2:length(t)
            s += norm([x(t[i]), y(t[i])] - [x(t[i-1]), y(t[i-1])])
            if s > Δs && length(tis) < N
                push!(tis, t[i])
                s = 0
            end
        end

        # display intermediate points
        for ti ∈ tis
            plot_state!(plt, x(ti), y(ti), θ(ti); color=1)
        end

    end

    return plt
    
end
nothing # hide
```

:::

```@example main-mpc
# Display the boundary conditions and the current in the augmented phase plane
plt = plot(
    xlims=(-2, 6), 
    ylims=(-1, 8), 
    size=(400, 400), 
    aspect_ratio=1, 
    xlabel="x", 
    ylabel="y", 
    title="Boundary Conditions",
    leftmargin=5mm, 
    bottommargin=5mm,
)

plot_state!(plt, x0, y0, θ0; color=2)
plot_state!(plt, xf, yf, θf; color=2)
annotate!([(x0, y0, ("q₀", 12, :top)), (xf, yf, ("qf", 12, :bottom))])
plot_current!(plt)
```

## OptimalControl solver

```@example main-mpc
function solve_navigation(t0, x0, y0, θ0, xf, yf, θf, w;
    plan=nothing, grid_size=300, tol=1e-8, max_iter=500, print_level=4, display=true,
    scheme=:euler, options...)

    # Definition of the problem
    ocp = @def begin

        tf ∈ R, variable
        t ∈ [t0, tf], time
        q = (x, y, θ) ∈ R³, state
        u ∈ R, control

        tf ≥ t0 + 1e-2   # a positive duration, also near the target
        -1 ≤ u(t) ≤ 1
        -2 ≤ x(t) ≤ 4.25
        -2 ≤ y(t) ≤ 8
        -2π ≤ θ(t) ≤ 2π

        q(t0) == [x0, y0, θ0]
        q(tf) == [xf, yf, θf]

        q̇(t) == [ w[1]+cos(θ(t)), 
                  w[2]+sin(θ(t)), 
                  u(t)]

        tf → min

    end

    # Initialization: the previous plan if there is one (warm start), otherwise a straight
    # line from the initial to the final state
    if isnothing(plan)
        tf_init = t0 + 1.5*norm([xf, yf]-[x0, y0])
        init = @init ocp begin
            tf := tf_init
            q(t) := [ x0, y0, θ0 ] * (tf_init-t)/(tf_init-t0) + [xf, yf, θf] * (t-t0)/(tf_init-t0)
            u(t) := (θf - θ0) / (tf_init-t0)
        end
    else
        init = @init ocp begin
            tf := plan.tf
            q(t) := [plan.x(t), plan.y(t), plan.θ(t)]
            u(t) := plan.u(t)
        end
    end

    # Resolution
    sol = solve(ocp; 
        init=init,
        grid_size=grid_size, 
        tol=tol, 
        max_iter=max_iter, 
        print_level=print_level, 
        display=display, 
        scheme=scheme,
        options...,
    )

    # Retrieval of useful data
    t = time_grid(sol)
    q = state(sol)
    x = t -> q(t)[1]
    y = t -> q(t)[2]
    θ = t -> q(t)[3]
    u = control(sol)
    tf = variable(sol)
    
    return t, x, y, θ, u, tf, iterations(sol), constraints_violation(sol), successful(sol)

end
nothing # hide
```

## First resolution

We consider a constant current, and we solve a first time the problem. The current is evaluated at the initial position and assumed to remain constant throughout the trajectory.

```@example main-mpc
# Resolution
t, x, y, θ, u, tf, iter, cons, ok = solve_navigation(t0, x0, y0, θ0, xf, yf, θf,
                                                    current(x0, y0); display=false)
@assert ok # hide

println("Iterations: ", iter)
println("Constraints violation: ", cons)
println("tf: ", tf)
```

The solution provides:

- The optimal final time `tf`: the minimum time needed to reach the target
- The optimal state trajectory $(x(t), y(t), \theta(t))$
- The optimal control $u(t)$: the angular velocity profile

```@example main-mpc
# Displaying the trajectory
plt_q = plot(xlims=(-2, 6), ylims=(-1, 8), aspect_ratio=1, xlabel="x", ylabel="y")
plot_state!(plt_q, x0, y0, θ0; color=2)
plot_state!(plt_q, xf, yf, θf; color=2)
plot_current!(plt_q; current=(x, y) -> current(x0, y0))
plot_trajectory!(plt_q, t, x, y, θ)

# Displaying the control
plt_u = plot(t, u; color=1, legend=false, linewidth=2, xlabel="t", ylabel="u")

# Final display
plot(plt_q, plt_u; 
    layout=(1, 2), 
    size=(1200, 600),
    leftmargin=5mm, 
    bottommargin=5mm,
    plot_title="Constant Current Simulation"
)
```

The trajectory shows the ship's path when assuming the current is constant and equal to its value at the initial position.

## Simulation of the Real System

In the previous simulation, we assumed that the current is constant. However, from a practical standpoint, the current depends on the position $(x, y)$. Given a current model, provided by the function `current`, we can simulate the actual trajectory of the ship, as long as we have the initial condition and the control over time. This is a simulation, not an optimisation: `Flow` integrates the controlled vector field under an open-loop law, the control as a function of time (see [Simulation](@extref OptimalControl flows-simulation)), exactly as the Riccati equation is integrated in the [LQR tutorial](@ref tutorial-lqr).

::: details Realistic trajectory simulation function (click to unfold)

```@example main-mpc
function realistic_trajectory(tf, t0, x0, y0, θ0, u, current; abstol=1e-12, reltol=1e-12)

    # the ship in the actual current, driven by the control u(t): a controlled vector field
    # and an open-loop law, integrated by Flow
    function ship(q, ω)
        x, y, θ = q
        w = current(x, y)
        return [w[1] + cos(θ), w[2] + sin(θ), ω]
    end
    flow = Flow(ControlledVectorField(ship), OpenLoop(u); abstol=abstol, reltol=reltol)
    traj = flow((t0, tf), [x0, y0, θ0])

    x = t -> traj(t)[1]
    y = t -> traj(t)[2]
    θ = t -> traj(t)[3]

    return time_grid(traj), x, y, θ

end
nothing # hide
```

:::

```@example main-mpc
# Realistic trajectory
tf_open, u_open = tf, u   # the first plan, kept for the animation below
t, x, y, θ = realistic_trajectory(tf, t0, x0, y0, θ0, u, current)

# Displaying the trajectory
plt_q = plot(xlims=(-2, 6), ylims=(-1, 8), aspect_ratio=1, xlabel="x", ylabel="y")
plot_state!(plt_q, x0, y0, θ0; color=2)
plot_state!(plt_q, xf, yf, θf; color=2)
plot_current!(plt_q; current=current)
plot_trajectory!(plt_q, t, x, y, θ)
plot_state!(plt_q, x(tf), y(tf), θ(tf); color=3)

# Displaying the control
plt_u = plot(t, u; color=1, legend=false, linewidth=2, xlabel="t", ylabel="u")

# Final display
plot(plt_q, plt_u; 
    layout=(1, 2), 
    size=(1200, 600),
    leftmargin=5mm, 
    bottommargin=5mm,
    plot_title="Simulation with Current Model"
)
```

Note that the final position (shown in red) differs from the target position (shown in orange). This discrepancy occurs because the control was computed assuming a constant current, but the actual current varies with position. The ship drifts due to the unmodeled spatial variation of the current.

## MPC Approach

In practice, we do not have the actual current data for the entire trajectory in advance, which is why we will regularly recalculate the optimal control. The idea is to update the optimal control at regular time intervals, taking into account the current at the position where the ship is located. We are therefore led to solve a number of problems with constant current, with this being updated regularly. This is an introduction to the so-called Model Predictive Control (MPC) methods.

Each plan goes all the way to the target, with a free final time: the horizon of the
prediction is the whole remaining interval $[t, t_f]$, and it shrinks as the ship gets
closer (a *shrinking-horizon* MPC). What is fixed is the time $\Delta t$ during which a plan
is applied before the next one is computed. The algorithm, with the current model
$w(x, y)$, the state $z = (x, y, \theta)$ and the position $(x, y)$:

```math
\begin{array}{rl}
\hline
& \textbf{Input: } z_0,\ z_f,\ w,\ \Delta t,\ \varepsilon,\ N_{\max} \\
\hline
1: & t \gets t_0, \quad z \gets z_0, \quad N \gets 1 \\
2: & \textbf{repeat} \\
3: & \quad w_N \gets w(x, y) \quad \triangleright \text{ measure the current at the position of the ship} \\
4: & \quad (t_f, u) \gets \text{optimal control problem from } (t, z), \text{ constant current } w_N
     \quad \triangleright \text{ previous plan kept if the solve fails} \\
5: & \quad \delta \gets \min(\Delta t,\ t_f - t) \\
6: & \quad z \gets \text{state at } t + \delta \text{ of the real system, driven by } u \\
7: & \quad t \gets t + \delta, \quad N \gets N + 1 \\
8: & \textbf{until } \|(x, y) - (x_f, y_f)\| \le \varepsilon \text{ or } t = t_f \text{ or } N > N_{\max} \\
\hline
\end{array}
```

The solve at line 4 is the optimal control problem of the first sections, restarted from the
measured state; line 6 is the simulation of the real system of the previous section.

The parameters are:

- `Nmax`: maximum number of MPC iterations (safety limit)
- `ε`: tolerance on the position: the algorithm stops when the ship is within this distance
  of the target
- `Δt`: replanning period, the longest time a plan is applied before the next one is
  computed (not the horizon of the prediction, which is the whole remaining interval)
- `P`: number of discretization points for the optimal control solver

```@example main-mpc
function MPC(t0, x0, y0, θ0, xf, yf, θf, current)

    Nmax = 20   # maximum number of iterations for the MPC method
    ε = 1e-1    # radius on the final position to stop calculations
    Δt = 1.0    # replanning period
    P = 300     # number of discretization points for the solver

    t1, x1, y1, θ1 = t0, x0, y0, θ0
    data = []
    plan = nothing

    N = 1
    stop = false
    println("     N    Position       Angle  Iterations       tf  solved")
    println("------------------------------------------------------------")

    while !stop

        # Retrieve the current at the current position
        w = current(x1, y1)

        # Solve the problem; keep the previous plan if the solve fails
        t, x, y, θ, u, tf, iter, cons, ok = solve_navigation(t1, x1, y1, θ1, xf, yf, θf, w;
                                                            grid_size=P, display=false)
        if ok
            plan = (x=x, y=y, u=u, tf=tf)
        elseif isnothing(plan)
            error("the first solve failed")
        else
            x, y, u, tf = plan.x, plan.y, plan.u, plan.tf
        end

        # Calculate the next time
        if t1 + Δt < tf
            t2 = t1 + Δt
        else
            t2 = tf
            stop = true
        end

        # Store the data: the next time, the current initial time and state, the control,
        # and the plan computed at t1 (for the animation below)
        τ = range(t1, tf, 100)
        push!(data, (t2, t1, x1, y1, θ1, u, tf, x.(τ), y.(τ)))

        # Update the parameters of the MPC method: simulate reality
        t, x, y, θ = realistic_trajectory(t2, t1, x1, y1, θ1, u, current)
        t1 = t2
        x1, y1, θ1 = x(t1), y(t1), θ(t1)

        # Distance to the target: the position, and the angle apart
        distance = hypot(x1 - xf, y1 - yf)
        angle = abs(θ1 - θf)
        @printf("%6d%12.2e%12.2e%12d%9.4f%8s\n", N, distance, angle, iter, tf, ok ? "yes" : "no")
        if distance ≤ ε || N ≥ Nmax
            stop = true
        end

        N += 1

    end

    return data
end

data = MPC(t0, x0, y0, θ0, xf, yf, θf, current)
nothing # hide
```

## Display

The final plot shows:

- The complete MPC trajectory (blue) composed of segments from each iteration
- The plan computed at each replanning point (dashed grey), of which only the first part
  is applied before the next one corrects it
- Starting points of each segment (orange) where re-planning occurs
- The final position reached (red) - note that it is much closer to the target than in the constant-current simulation
- The control profile (right): at each replanning time a short bang appears, the
  correction brought by the new plan

The MPC approach successfully compensates for the spatial variation of the current by continuously updating the control based on local current measurements.

```@example main-mpc
# Trajectory
plt_q = plot(xlims=(-2, 6), ylims=(-1, 8), aspect_ratio=1, xlabel="x", ylabel="y")

# Final condition
plot_state!(plt_q, xf, yf, θf; color=2)

# Current
plot_current!(plt_q; current=current)

# Control, on the whole time interval of the closed loop
t_end = data[end][1]
plt_u = plot(xlabel="t", ylabel="u", xlims=(t0, t_end), ylims=(-1.1, 1.1), legend=false)

for d ∈ data

    t2, t1, x1, y1, θ1, u, tf, px, py = d

    # The plan computed at t1, and the actual trajectory over [t1, t2]
    plot!(plt_q, px, py; color=:grey, linestyle=:dash, linewidth=1)
    t, x, y, θ = realistic_trajectory(t2, t1, x1, y1, θ1, u, current)
    plot_state!(plt_q, x1, y1, θ1; color=2)
    plot_trajectory!(plt_q, t, x, y, θ; N=0)

    # The control applied over [t1, t2]
    τ = range(t1, t2, 100)
    plot!(plt_u, τ, u.(τ); color=1, linewidth=2)

end

# last point
t2, t1, x1, y1, θ1, u = data[end][1:6]
t, x, y, θ = realistic_trajectory(t2, t1, x1, y1, θ1, u, current)
plot_state!(plt_q, x(t2), y(t2), θ(t2); color=3)

#
plt_mpc = plot(plt_q, plt_u;
    layout=(1, 2),
    size=(1200, 600),
    leftmargin=5mm,
    bottommargin=5mm,
    plot_title="MPC with the current model",
)
Main.gallery_thumbnail(plt_q, "mpc") # hide
plt_mpc # hide
```

## Possible improvements

This MPC is deliberately simple. Some directions to go further:

- **Warm start.** Each solve starts from a straight line. The previous plan is already close
  to the new solution: `solve_navigation(...; plan=(x=x, y=y, θ=θ, u=u, tf=tf))` starts
  from it, and fewer iterations are needed. Ipopt can also be told to stay close to that
  starting point, with the options of
  [Keeping the warm start](@ref tutorial-continuation-warm-start) in the continuation
  tutorial.
- **A shorter step near the target.** The drift during the last step is never corrected.
  Replanning more often at the end, for instance every half of the remaining time, makes
  that last step short and the final error smaller.
- **Failed solves.** From some states the solver does not converge (the `solved` column
  above), and the previous plan is applied. Since each problem is an approximation (the
  current is assumed constant), a looser tolerance, another initial guess, or a penalty
  on the final condition instead of an equality are worth trying.
- **A model of the current.** Each plan assumes the current measured at the position of
  the ship, constant. Using the measurements already made, for instance a linear model of
  the current fitted on them, would make each plan closer to reality and the corrections
  smaller.
- **A receding horizon.** Each plan goes to the target, so each solve is a full problem.
  On a long route, a plan over a fixed horizon, with a terminal cost, is cheaper and is
  the usual setting of MPC.
- **The time of the solve.** The solve is taken as instantaneous: the new control applies
  at the very time the state is measured. In practice it is computed while the ship moves,
  from a predicted state.

## Animation

The animation replays the closed loop. At each replanning point, the ship computes a new
plan (dashed) with the current it measures there, assumed constant; it follows that plan
for $\Delta t$, while the real current pushes it off; then it plans again. The dotted path
is the open loop of the previous section: the first plan, followed to the end.

```@example main-mpc
steps = map(data) do d
    t2, t1, x1, y1, θ1, u, tf, px, py = d
    t, x, y, θ = realistic_trajectory(t2, t1, x1, y1, θ1, u, current)
    τ = range(t1, t2, 40)
    (t1=t1, t2=t2, t=collect(τ), x=x.(τ), y=y.(τ), th=θ.(τ), px=px, py=py)
end
pts = [(a, b) for a in range(-1.5, 5.5, 8) for b in range(-0.5, 7.5, 9)]
w = [current(a, b) for (a, b) in pts]
t_ol, x_ol, y_ol, _ = realistic_trajectory(tf_open, t0, x0, y0, θ0,
                                          u_open, current)
τ_ol = range(t0, tf_open, 200)
Main.animation("ship"; thumbnail="mpc",  # hide
    alt="A ship steered by model predictive control from the origin to the target " * # hide
        "in a current that depends on the position: at each replanning point it " * # hide
        "computes a new plan, follows it for one time unit, drifts, and plans " * # hide
        "again, ending close to the target, unlike the open loop.", # hide
    xlim=[-2, 6], ylim=[-1, 8], start=[x0, y0, θ0], target=[xf, yf, θf], # hide
    current=(x=first.(pts), y=last.(pts), wx=first.(w), wy=last.(w)), # hide
    open=(x=x_ol.(τ_ol), y=y_ol.(τ_ol)), steps=steps) # hide
```
