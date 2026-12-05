```@raw html
---
layout: home

hero:
  name: Tutorials
  text: Optimal control, worked out
  tagline: Problems and techniques for OptimalControl.jl, each page run at build time — from the discretisation of a problem to a ship steered in a current.
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: OptimalControl.jl logo
  actions:
    - theme: brand
      text: Browse the tutorials
      link: /#home-gallery
    - theme: alt
      text: OptimalControl.jl
      link: https://control-toolbox.org/OptimalControl.jl/dev/
    - theme: alt
      text: GitHub
      link: https://github.com/control-toolbox/Tutorials.jl

features:
  - title: Modelling
    details: A family of problems, free initial and final times, constraints at intermediate times, dynamics derived with Symbolics.
    link: /tutorial-lqr
  - title: Direct methods
    details: The order of the discretisation schemes, measured; the NLP built and solved by hand; discrete continuation.
    link: /tutorial-discretisation
  - title: Indirect methods
    details: From the maximum principle to a shooting function solved by Newton, up to the singular and boundary arcs of Goddard.
    link: /tutorial-iss
  - title: Applications
    details: The most likely transition path of a stochastic system, and model predictive control of a ship.
    link: /tutorial-mam
---
```

```@meta
Draft = false
```

## Before you start

These tutorials assume you have met `@def`, `solve` and `plot`. If not, start with
[Your first problem](@extref OptimalControl getting-started-first-problem) and the
[guided tour](@extref OptimalControl getting-started-guided-tour) of the OptimalControl
documentation. Its [example gallery](@extref OptimalControl examples-gallery) works small
problems end to end; the pages here go further on one technique each. Every page runs at
build time: what you read is what the code produced, with the environment given at the
[bottom of this page](@ref home-reproducibility).

::: tip How to read the pages

- Each page stands alone: it loads its packages and defines its problem.
- The sections follow a progression — **Modelling**, then what happens inside `solve`
  (**Direct methods**), then the maximum principle (**Indirect methods**), and finally
  **Applications** that use all three.
- Animations have a play/pause button and a slider: drag it to look at any instant.

:::

## [The tutorials](@id home-gallery)

```@raw html
<TutorialsGallery />
```

To go further with concrete applications built with the control-toolbox ecosystem (MRI,
orbital mechanics, epidemiology, calculus of variations, …), visit
[control-toolbox.org/applications](https://control-toolbox.org/applications/).

## [Reproducibility](@id home-reproducibility)

```@setup main
using Pkg
using InteractiveUtils
```

Every page on this site executes its code when the documentation is built, against a
single pinned environment. You can inspect that environment below, or download it and
rebuild it locally.

```@example main
using Markdown # hide
Markdown.parse(join([ # hide
    "| Download | Contents |", # hide
    "| :--- | :--- |", # hide
    "| [`Project.toml`](assets/Project.toml) | the packages this documentation depends on directly |", # hide
    "| [`Manifest.toml`](assets/Manifest.toml) | the exact version of every package in the resolved dependency tree |", # hide
], "\n")) # hide
```

::: details Environment used to build this documentation

**Julia version and operating system**

```@example main
versioninfo() # hide
```

**Direct dependencies**

```@example main
Pkg.status() # hide
```

**Full dependency tree**

```@example main
Pkg.status(; mode = PKGMODE_MANIFEST) # hide
```

:::
