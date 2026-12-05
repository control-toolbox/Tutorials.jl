# Tutorials.jl is a documentation site: its deliverable is docs/, and there is no package
# code. This empty module exists only because the shared Documentation workflow of
# CTActions develops the repository root as a package (`Pkg.develop(path=pwd())`), which
# needs `src/Tutorials.jl`. The version of Project.toml is the version of the site
# (README, release.yml) and of the inventory Documenter publishes.
module Tutorials end
