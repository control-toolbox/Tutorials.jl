```@meta
Draft = false
```

# Tutorials

Worked problems and techniques for [OptimalControl.jl](https://control-toolbox.org/OptimalControl.jl/dev/),
the package of the [control-toolbox ecosystem](https://control-toolbox.org) to model and
solve optimal control problems by direct and indirect methods. Every page runs at build
time: what you read is what the code produced, with the environment given at the
[bottom of this page](#Reproducibility).

These tutorials assume you have met `@def`, `solve` and `plot`. If not, start with
[Your first problem](@extref OptimalControl getting-started-first-problem) and the
[guided tour](@extref OptimalControl getting-started-guided-tour) of the OptimalControl
documentation. Its [example gallery](@extref OptimalControl examples-gallery) works small
problems end to end; the pages here go further on one technique each.

::: tip How to read the pages

- Each page stands alone: it loads its packages and defines its problem.
- The sections follow a progression — **Modelling**, then what happens inside `solve`
  (**Direct methods**), then the maximum principle (**Indirect methods**), and finally
  **Applications** that use all three.
- Animations have a play/pause button and a slider: drag it to look at any instant.

:::

```@raw html
<TutorialsGallery />
```

To go further with concrete applications built with the control-toolbox ecosystem (MRI,
orbital mechanics, epidemiology, calculus of variations, …), visit
[control-toolbox.org/applications](https://control-toolbox.org/applications/).

## Reproducibility

```@setup main
using Pkg
using InteractiveUtils
using Markdown

# Download links for the benchmark environment
function _downloads_toml(DIR)
    link_manifest = joinpath("assets", DIR, "Manifest.toml")
    link_project = joinpath("assets", DIR, "Project.toml")
    return Markdown.parse("""
    You can download the exact environment used to build this documentation:
    - 📦 [Project.toml]($link_project) - Package dependencies
    - 📋 [Manifest.toml]($link_manifest) - Complete dependency tree with versions
    """)
end
```

```@example main
_downloads_toml(".") # hide
```

::: details ℹ️ Version info

```@example main
versioninfo() # hide
```

:::

::: details 📦 Package status

```@example main
Pkg.status() # hide
```

:::

::: details 📚 Complete manifest

```@example main
Pkg.status(; mode = PKGMODE_MANIFEST) # hide
```

:::
