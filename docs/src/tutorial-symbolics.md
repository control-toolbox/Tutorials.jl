# [Lagrangian mechanics with Symbolics: a cart-pole periodic orbit](@id tutorial-symbolics)

```@raw html
<TutorialFacts id="symbolics" />
```

This tutorial demonstrates how to combine **symbolic derivation of equations of motion** (via
[`Symbolics.jl`](https://symbolics.juliasymbolics.org/)) with **direct optimal control**
(via [OptimalControl.jl](https://control-toolbox.org/OptimalControl.jl/)) to find a
**periodic orbit** for a [cart-pole](https://en.wikipedia.org/wiki/Inverted_pendulum) system.

The first step is to obtain an explicit state-space model

```math
\dot X = f(X,u),
```

from the Lagrangian description of the system. This is done automatically using `Symbolics.jl`, avoiding manual derivations.
We then formulate an optimal control problem: find a control input ``u(t)`` such that the system returns to its initial state after a fixed time ``t_f`` (periodicity constraint), while minimizing the quadratic cost

```math
\int_0^{t_f} u(t)^2 \,\mathrm d t.
```

For reference, we first outline how the dynamics ``f(X,u)`` can be derived by hand from the Euler–Lagrange equations.
We then show how to obtain the same model automatically using `Symbolics.jl`. This second approach is the one used in practice in this tutorial, as it scales to more complex systems and avoids lengthy manual computations.

## The cart-pole system

The system consists of a cart of mass ``m_c`` sliding on a frictionless horizontal rail, with
a rigid pendulum of mass ``m_p`` and length ``l`` attached to it. A horizontal force ``u`` (the control input) acts on the cart.

```@raw html
<figure>
  <img src="./assets/cartpole_sketch.svg" alt="Cart-pole diagram" width="350"/>
  <figcaption>Fig. 1 — Cart-pole system. The angle θ is measured from the upright position.</figcaption>
</figure>
```

The configuration vector is ``q = (x,\, \theta)``, where ``x`` is the cart position and
``\theta = 0`` corresponds to the **upright** (unstable) equilibrium of the pendulum.

### Positions

The Cartesian positions of the two bodies are:

```math
p_c = \begin{pmatrix} x \\ 0 \end{pmatrix}, \qquad
p_p = \begin{pmatrix} x + l\sin\theta \\ l\cos\theta \end{pmatrix}.
```

### Lagrangian

The kinetic and potential energies are:

```math
T = \tfrac{1}{2}m_c\,\|\dot{p}_c\|^2 + \tfrac{1}{2}m_p\,\|\dot{p}_p\|^2
  = \tfrac{1}{2}(m_c+m_p)\dot{x}^2
    + m_p l\,\dot{x}\dot{\theta}\cos\theta
    + \tfrac{1}{2}m_p l^2\dot{\theta}^2,
```

```math
V = m_p\,g\,l\cos\theta.
```

The Lagrangian is ``\mathcal{L} = T - V``. The virtual power ``P_{nc}`` of the non-conservative force (control) ``F = (u, 0)`` acting on the cart gives the generalised force vector:

```math
P_{nc} = F \cdot \dot{p}_c = u\,\dot{x},
\quad\Longrightarrow\quad
Q = \frac{\partial P_{nc}}{\partial \dot{q}} = \begin{pmatrix} u \\ 0 \end{pmatrix}.
```

### Euler–Lagrange equations

The equations of motion follow from:

```math
\frac{d}{dt}\frac{\partial \mathcal{L}}{\partial \dot{q}}
- \frac{\partial \mathcal{L}}{\partial q} = Q.
```

They can be written in the form (cf. [the manipulator equations](https://underactuated.mit.edu/multibody.html#manipulator))

```math
M(q)\,\ddot{q} + b(q, \dot q, u) = 0,
```

where $M$ is the (symmetric positive-definite) **mass matrix** :

```math
M(q) =
\begin{pmatrix}
  m_c + m_p & m_p l \cos\theta \\
  m_p l \cos\theta & m_p l^2
\end{pmatrix},
```

and the $b$ the bias, which collects Coriolis/gravity terms and the control torque. Instead of deriving these by hand, we rely on `Symbolics.jl` to compute and **analytically invert** ``M(q)`` for us to solve the equations of motion for $\ddot q$.

### State-space form

Defining the state $X = (x,\,\theta,\,\dot{x},\,\dot{\theta})$, the equations of motion become the first-order system:

```math
\dot{X}(t) = f\!\left(X(t),\, u(t)\right) =
\begin{pmatrix}
  \dot{x} \\ \dot{\theta} \\ M^{-1}(q) \bigl(-b(q, \dot q, u)\bigr)
\end{pmatrix}.
```

## Deriving the model with Symbolics.jl

### Packages

```@example main
using OptimalControl
using NLPModelsIpopt
using Symbolics
using LinearAlgebra: dot
using Plots
```

### Physical parameters and symbolic variables

We declare all parameters both as numerical constants (for the final function evaluation) and as symbolic variables (for the Lagrangian computation). We define the configuration vector ``q = (x, \theta)``.

```@example main
# Physical constants
const m_c_val = 5.0
const m_p_val = 1.0
const l_val   = 2.0
const g_val   = 9.81
const tf_val  = 2.0

# Symbolic variables
@variables t
D = Differential(t)
@variables m_c m_p l g u
@variables x(t) θ(t)

q = [x, θ]
nothing # hide
```

### Kinematics and Lagrangian, automatically

The primary advantage of this approach is that the user is solely required to define the fundamental physical quantities. Once the Cartesian positions and the applied forces are specified, the kinetic energy ``T``, potential energy ``V``, and non-conservative power ``P_{nc}`` are formulated directly.

The necessary kinematic and dynamic definitions are:

```math
\begin{align*}
p_c &= (x,\,0) \\
p_p &= (x + l \sin\theta,\,l \cos\theta) \\
F &= (u,\,0) \\
\\
T &= \tfrac{1}{2}m_c\,\|\dot{p}_c\|^2 + \tfrac{1}{2}m_p\,\|\dot{p}_p\|^2 \\
V &= m_p\,g\,p_{p,y} \\
P_{nc} &= F \cdot \dot{p}_c
\end{align*}
```

All subsequent heavy lifting, including the computation of the time velocities ``\dot{p}_c`` and ``\dot{p}_p``, is executed automatically.

```@example main
p_c = [x, 0.0]
p_p =[x + l * sin(θ), l * cos(θ)]
F = [u, 0.0]

squared_norm(x) = sum(abs2, x)
T = 0.5 * m_c * squared_norm(D.(p_c)) + 0.5 * m_p * squared_norm(D.(p_p))
V = g * (m_p * p_p[2])
P_non_conservative = dot(F, D.(p_c))

nothing # hide
```

### Euler–Lagrange equations and mass-matrix inversion

Starting from ``\mathcal{L} = T - V``, `Symbolics.jl` computes the terms of the Euler–Lagrange equations. To isolate the accelerations, we substitute the symbolic time derivatives with algebraic variables. This allows us to identify the **standard manipulator form** components: the mass matrix is the Jacobian of the residual with respect to the accelerations ``\ddot{q}``, and the bias vector contains the remaining terms.

```@example main
L = T - V

dq = D.(q)
ddq = D.(dq)

A = D.(Symbolics.gradient(L, dq))  # d/dt(∂L/∂q̇)
B = Symbolics.gradient(L, q)          # ∂L/∂q
Q = Symbolics.gradient(P_non_conservative, dq)

# Euler-Lagrange residual: d/dt(∂L/∂q̇) - ∂L/∂q - Q = 0
el_res = expand_derivatives.(A - B - Q)

# Identify mass matrix M and bias vector b such that M·ddq + b = 0
mass = Symbolics.jacobian(el_res, ddq)
bias = Symbolics.substitute.(el_res, (Dict(ddq .=> 0.0),))

# Solve for accelerations analytically: ddq = M⁻¹(-b)
ddq_solution = Symbolics.simplify_fractions.(mass \ (-bias))

# Fully explicit state derivative: Ẋ = [dq, accel]
X = [q; dq]
dX = [dq; ddq_solution]
nothing # hide
```

### Code generation

`Symbolics.build_function` compiles the symbolic expression `dX` into a native Julia function with arguments `X`, `u`, and parameter values. The `force_SA=true` flag generates a **StaticArrays** kernel, which avoids heap allocations inside the ODE right-hand side — crucial for solver performance because dimension is small. For larger problems (``X \in \mathrm{R}^n``, ``n > 100``), we would use a mutating dynamics function instead, cf. [Julia Performance Tips](https://docs.julialang.org/en/v1/manual/performance-tips/#Consider-StaticArrays.jl-for-small-fixed-size-vector/matrix-operations).

```@example main
# out-of-place variant: (state, u, params) → SVector
cartpole_dynamics = build_function(dX, X, u, [m_c, m_p, l, g];
    expression=Val{false}, force_SA=true)[1]

const p_vals  = [m_c_val, m_p_val, l_val, g_val]

f(X, u) = cartpole_dynamics(X, u, p_vals)  # Function used by OptimalControl.jl
nothing # hide
```

## The optimal control problem

We now formulate the optimal control problem using the `@def` macro from `OptimalControl.jl`. The initial state is not at rest because ``ω(0) = 0.2``, while the boundary condition ``X(0) - X(tf) = 0`` encodes the periodicity of the orbit.

```@example main
@def cartpole begin
    t ∈ [0, tf_val], time
    X = (x, θ, v, ω) ∈ R⁴, state
    u ∈ R, control

    x(0) == 0
    θ(0) == 0
    v(0) == 0
    ω(0) == 0.2
    X(tf_val) - X(0) == [0, 0, 0, 0]  # Periodic orbit, remove `- X(0)` for finishing at the equilibrium

    Ẋ(t) == f(X(t), u(t))

    ∫(u(t)^2) → min
end
```

### Solving it

The problem is transcribed into a nonlinear program using direct collocation on a uniform grid of 100 intervals, then handed to `Ipopt` via `NLPModelsIpopt.jl`. We provide a simple initial guess for the state and control trajectories. See [the documentation](@extref OptimalControl solve-overview) for more information.

```@example main
initial_guess = @init cartpole begin
    X(t) := [0.0, 0.0, 0.0, 0.2]
    u(t) := 0.0
end

sol = solve(cartpole; display=false, grid_size=100, init=initial_guess)
```

### Results

```@example main
tsol = time_grid(sol)
Xsol = state(sol).(tsol)
usol = control(sol).(tsol)

X_mat = reduce(hcat, Xsol)
q_sol = X_mat[1:2, :]'
dq_sol = X_mat[3:4, :]'

p1 = plot(tsol, q_sol, label=["x" "θ"], title="Configuration")
p2 = plot(tsol, dq_sol, label=["v" "ω"], title="Velocities")
p3 = plot(tsol, usol, label="u", title="Control", linetype=:steppost)

plt = plot(p1, p2, p3, layout=(3, 1), size=(800, 700))
Main.gallery_thumbnail(plot(p3; size=(480, 300)), "symbolics") # hide
plt # hide
```

The plots show the cart position ``x`` and pendulum angle ``\theta``, the corresponding velocities, and the optimal control force ``u`` required to stabilize the system back to its initial state within 2 seconds.

### Animation

The animation below shows the cart-pole evolving along the optimal periodic trajectory. The cart slides on the horizontal rail while the pendulum swings around the upright equilibrium.

```@example main
Main.animation("cartpole"; thumbnail="symbolics",  # hide
    alt="A cart-pole along the optimal periodic orbit: the cart slides back and " * # hide
        "forth while the pole swings around the upright position, then both " * # hide
        "return to their initial state.", # hide
    t=tsol, x=X_mat[1, :], theta=X_mat[2, :], u=usol, l=l_val, # hide
    periodic=true) # hide
```
