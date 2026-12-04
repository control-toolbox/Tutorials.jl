# to run the documentation generation:
# julia --project=docs docs/make.jl
# to preview the documentation while it is rebuilt:
#   docs/preview.sh build   then   docs/preview.sh serve
# Append (not prepend): docs/Manifest.toml must win for shared deps; the repo root is only
# needed to find the local environment (SITE18).
push!(LOAD_PATH, joinpath(@__DIR__))
push!(LOAD_PATH, joinpath(@__DIR__, ".."))

using CTBase
using Documenter
using DocumenterInterLinks
using DocumenterVitepress
using OptimalControl
using Plots

# DocumenterVitepress picks the highest-priority MIME type a plot object responds to
# (image/png: 4.0 over image/svg+xml: 3.0) — the opposite of Documenter.HTML, which
# prefers SVG. Plots responds to `image/png`, so PNG would win for every figure unless
# it is disabled. Set once here, before any @example block runs, so it covers every page
# present or future. See ct-conventions SITE12.
Base.showable(::MIME"image/png", ::Plots.Plot) = false

# ═══════════════════════════════════════════════════════════════════════════════
# InterLinks
# ═══════════════════════════════════════════════════════════════════════════════
links = InterLinks(
    "CTDirect" => (
        "https://control-toolbox.org/CTDirect.jl/stable/",
        "https://control-toolbox.org/CTDirect.jl/stable/objects.inv",
        joinpath(@__DIR__, "inventories", "CTDirect.toml"),
    ),
    "OptimalControl" => (
        "https://control-toolbox.org/OptimalControl.jl/stable/",
        "https://control-toolbox.org/OptimalControl.jl/stable/objects.inv",
        joinpath(@__DIR__, "inventories", "OptimalControl.toml"),
    ),
)

# ═══════════════════════════════════════════════════════════════════════════════
# Assets for reproducibility
# ═══════════════════════════════════════════════════════════════════════════════
# VitePress only emits assets it recognises — a `.toml` referenced from a Markdown link is
# silently dropped from `build/1/` and the link 404s. Serve the files from
# `docs/src/public/` (copied verbatim to the site root), and keep the copy in
# `docs/src/assets/` so Documenter's link checker resolves the `assets/…` links.
mkpath(joinpath(@__DIR__, "src", "assets"))
mkpath(joinpath(@__DIR__, "src", "public", "assets"))
for f in ("Manifest.toml", "Project.toml")
    cp(joinpath(@__DIR__, f), joinpath(@__DIR__, "src", "assets", f); force=true)
    cp(joinpath(@__DIR__, f), joinpath(@__DIR__, "src", "public", "assets", f); force=true)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Paths
# ═══════════════════════════════════════════════════════════════════════════════
repo_url = "github.com/control-toolbox/Tutorials.jl"

# ═══════════════════════════════════════════════════════════════════════════════
# Configuration
# ═══════════════════════════════════════════════════════════════════════════════
# if draft is true, then the julia code from .md is not executed
# to disable the draft mode in a specific markdown file, use the following:
#=
```@meta
Draft = false
```
=#
draft = true  # Draft mode: if true, @example blocks in markdown are not executed

# ═══════════════════════════════════════════════════════════════════════════════
# Deploy decision (SITE13)
# ═══════════════════════════════════════════════════════════════════════════════
# Where the site is deployed, decided once. DocumenterVitepress builds the site for the
# base of this decision; without it, it decides with `push_preview=true` and builds a pull
# request for `previews/PR<n>`, announcing a deployment that `deploydocs` then refuses.
# A pull request deploys its preview only with the label `documentation push preview`,
# which sets `DOCUMENTER_PUSH_PREVIEW` (CTActions).
push_preview = get(ENV, "DOCUMENTER_PUSH_PREVIEW", "false") == "true"
deploy_decision = Documenter.deploy_folder(
    Documenter.auto_detect_deploy_system();
    repo=repo_url,
    devbranch="main",
    devurl="dev",
    push_preview=push_preview,
)

# ═══════════════════════════════════════════════════════════════════════════════
# Build progress
# ═══════════════════════════════════════════════════════════════════════════════
# While Documenter expands the pages, print which page is running, its `k/N` counter, its
# time and whether it is a draft, then a report of where the time went (concentration,
# critical pages with their compile share, light pages). The generated site is unchanged.
# The page times are also written to a TSV file, kept out of `build/` (DocumenterVitepress
# moves its content) and git-ignored.
CTBase.DevTools.track_documentation_build(;
    critical_share=0.5,
    max_critical=12,
    show_sections=true,
    tsv_path=joinpath(@__DIR__, ".page-times.tsv"),
)

# ═══════════════════════════════════════════════════════════════════════════════
# Build documentation
# ═══════════════════════════════════════════════════════════════════════════════
makedocs(;
    draft=draft,
    warnonly=true,
    sitename="Tutorials",
    format=DocumenterVitepress.MarkdownVitepress(;
        repo=repo_url,
        devbranch="main",
        devurl="dev",
        sidebar_drawer=true,
        deploy_decision=deploy_decision,
    ),
    pages=[
        # index.md is the VitePress root — not listed here
        "Fundamentals" => [
            "Linear–quadratic regulator" => "tutorial-lqr.md",
            "Free times" => [
                "Final time" => "tutorial-free-times-final.md",
                "Initial time" => "tutorial-free-times-initial.md",
                "Final and initial times" => "tutorial-free-times-final-initial.md",
            ],
        ],
        "Direct methods" => [
            "Discretisation methods" => "tutorial-discretisation.md",
            "NLP manipulations" => "tutorial-nlp.md",
            "Discrete continuation" => "tutorial-continuation.md",
        ],
        "Indirect methods" => ["Indirect simple shooting" => "tutorial-iss.md"],
        "Combined approaches" => [
            "Goddard: direct, indirect" => "tutorial-goddard.md",
            "Constraints at intermediate times" => "tutorial-cit.md",
        ],
        "Applications" => [
            "Minimal action" => "tutorial-mam.md",
            "Model Predictive Control" => "tutorial-mpc.md",
            "Symbolic Lagrangian Mechanics" => "tutorial-symbolics.md",
        ],
    ],
    plugins=[links],
)

# ═══════════════════════════════════════════════════════════════════════════════
# Deploy documentation to GitHub Pages
# ═══════════════════════════════════════════════════════════════════════════════
bases_file = joinpath(@__DIR__, "build", "bases.txt")
if !deploy_decision.all_ok
    reason = if get(ENV, "GITHUB_EVENT_NAME", "") == "pull_request" && !push_preview
        "no preview requested (label `documentation push preview` absent)"
    else
        "the deployment criteria above are not met"
    end
    @info "Skipping deployment: $(reason)."
elseif !isfile(bases_file)
    @info "Skipping deployment: no bases were built (prerelease with existing higher stable release)."
else
    DocumenterVitepress.deploydocs(;
        repo=repo_url * ".git", devbranch="main", push_preview=push_preview
    )
end
