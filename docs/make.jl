# to run the documentation generation:
# julia --project=docs docs/make.jl
# to preview the documentation while it is rebuilt:
#   docs/preview.sh build   then   docs/preview.sh serve
# to run each page alone, the others in draft mode (find a failing page, time a page):
#   docs/build-pages.sh [page.md ...]
# Append (not prepend): docs/Manifest.toml must win for shared deps; the repo root is only
# needed to find the local environment (SITE18).
push!(LOAD_PATH, joinpath(@__DIR__))
push!(LOAD_PATH, joinpath(@__DIR__, ".."))

# GR without a display. A figure saved with `savefig` before any figure has been shown
# (a gallery thumbnail, see below) otherwise makes GR start its `gksqt` viewer and wait
# for it: on a machine with a display, the build hangs at 0 % CPU, with no message.
ENV["GKSwstype"] = "100"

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
# The pages run OptimalControl v3 (docs/Project.toml), whose documentation is published
# under `dev/` while v3 is a beta: `stable/` is still v2, with other page ids and another
# API. Link to the documentation of the code the pages run; switch back to `stable/` once
# OptimalControl v3.0.0 is released.
const OC_DOCS = "https://control-toolbox.org/OptimalControl.jl/dev/"
links = InterLinks(
    "OptimalControl" => (
        OC_DOCS,
        OC_DOCS * "objects.inv",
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

# Logo (the OptimalControl.jl one): `logo.svg` is tracked; `logo-dark.svg` is the same file
# with the white backdrop swapped for the VitePress dark surface (#1b1b1f), generated here
# and git-ignored. Both are staged into `src/public/`, since creating that folder makes
# DocumenterVitepress skip its own copy of the logo: the hero of the home page reads them
# from there, and the navbar uses `/logo.svg` (recoloured in dark mode by style.css).
write(
    joinpath(@__DIR__, "src", "assets", "logo-dark.svg"),
    replace(read(joinpath(@__DIR__, "src", "assets", "logo.svg"), String), "#ffffff" => "#1b1b1f"),
)
for f in ("logo.svg", "logo-dark.svg")
    cp(joinpath(@__DIR__, "src", "assets", f), joinpath(@__DIR__, "src", "public", f); force=true)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Gallery thumbnails
# ═══════════════════════════════════════════════════════════════════════════════
# The home page shows the tutorials as cards (src/components/TutorialsGallery.vue, data in
# src/components/tutorials.ts). Each tutorial page calls `Main.gallery_thumbnail(fig, id)`
# in a hidden block: the figure is saved to a staging folder (not under `build/`, whose
# content DocumenterVitepress moves before rendering) that the `GalleryThumbnails` plugin
# hands to DocumenterVitepress, which copies it into the VitePress `public/` folder: the
# figure is served at `/gallery/<id>.svg`. A page built in draft mode saves nothing, and
# its card then shows no image. Same mechanism as the OptimalControl.jl example gallery.
const GALLERY_STAGING = mktempdir()
function gallery_thumbnail(fig, id::AbstractString)
    dir = mkpath(joinpath(GALLERY_STAGING, "gallery"))
    Plots.savefig(fig, joinpath(dir, id * ".svg"))
    return nothing
end
struct GalleryThumbnails <: Documenter.Plugin end
DocumenterVitepress.vitepress_assets(::GalleryThumbnails) = [GALLERY_STAGING]

# ═══════════════════════════════════════════════════════════════════════════════
# Animations
# ═══════════════════════════════════════════════════════════════════════════════
# An animation is a scene, `docs/animations/<scene>.js`, played by a common player,
# `docs/animations/player.html` (canvas, play/pause, time slider, light/dark colours,
# paused while off screen or when the reader prefers reduced motion). A page computes the
# data of the scene and shows `Main.animation(scene; alt, data...)` as its last value:
#
#     Main.animation("rockets"; alt="Three rockets…", t=…, r=…)   # hide
#
# The data is written as a JavaScript object literal; the result displays as `text/html`,
# whose scripts the theme runs (`v-exec-scripts`, src/.vitepress/theme/index.ts). The
# scene files are kept out of `src/`: JavaScript does not belong in a Markdown page.
const ANIMATIONS = joinpath(@__DIR__, "animations")

struct RawHTML
    raw::String
end
Base.show(io::IO, ::MIME"text/html", h::RawHTML) = print(io, h.raw)

_js(x::Nothing) = "null"
_js(x::Bool) = string(x)
_js(x::Integer) = string(x)
_js(x::Real) = isfinite(x) ? string(round(Float64(x); sigdigits=7)) : "null"
_js(x::Union{AbstractString,Symbol}) = repr(string(x))
_js(x::Plots.Colorant) = repr("#" * Plots.Colors.hex(x))
_js(x::Union{AbstractVector,Tuple}) = "[" * join((_js(v) for v in x), ",") * "]"
_js(x::Union{NamedTuple,AbstractDict}) = "{" * join(("$(repr(string(k))):$(_js(v))" for (k, v) in pairs(x)), ",") * "}"

const _ANIMATION_COUNT = Ref(0)
function animation(scene::AbstractString; alt::AbstractString, thumbnail=nothing, data...)
    id = "tuto-anim-$(scene)-$(_ANIMATION_COUNT[] += 1)"
    html = read(joinpath(ANIMATIONS, "player.html"), String)
    html = replace(
        html,
        "@@id@@" => id,
        "@@alt@@" => replace(alt, "\"" => "&quot;"),
        "@@scene@@" => read(joinpath(ANIMATIONS, scene * ".js"), String),
        "@@data@@" => _js(NamedTuple(data)),
    )
    isnothing(thumbnail) || gallery_animation(html, thumbnail)
    return RawHTML(html)
end

# The card of a tutorial with an animation plays it, in an <iframe>: the player alone, in a
# page of its own, `/gallery/<id>.html`, without its controls and filling the card. The
# card falls back on the figure `/gallery/<id>.svg` when the page is missing (a draft build).
function gallery_animation(player::AbstractString, id::AbstractString)
    dir = mkpath(joinpath(GALLERY_STAGING, "gallery"))
    write(joinpath(dir, id * ".html"), """
        <!doctype html>
        <html lang="en">
        <head>
        <meta charset="utf-8">
        <meta name="viewport" content="width=device-width, initial-scale=1">
        <style>
          html, body { margin: 0; height: 100%; overflow: hidden; background: #ffffff; }
          .tuto-anim { margin: 0; height: 100%; }
          .tuto-anim canvas { display: block; width: 100% !important; height: 100% !important;
                              max-width: none !important; object-fit: contain; }
          .tuto-anim-controls { display: none; }
        </style>
        </head>
        <body>
        $(player)
        </body>
        </html>
        """)
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════════════
# Paths
# ═══════════════════════════════════════════════════════════════════════════════
repo_url = "github.com/control-toolbox/Tutorials.jl"

# ═══════════════════════════════════════════════════════════════════════════════
# Configuration
# ═══════════════════════════════════════════════════════════════════════════════
# draft = true: the Julia code of the pages is not executed (the pages are only rendered).
# The documentation is built with every page live; `DOCS_DRAFT=true` builds it in draft
# mode, for the check of CI.yml and for `docs/build-pages.sh`, which puts the other pages
# in draft with a `Draft = true` `@meta` block.
draft = get(ENV, "DOCS_DRAFT", "false") == "true"

# The check of CI.yml (`docs/build-pages.sh --check`, which builds in draft mode):
# nothing is deployed, and a problem Documenter only warns about on a normal build — a
# broken `@ref` or `@extref`, a malformed block — fails the build.
docs_check = get(ENV, "DOCS_CHECK", "false") == "true"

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
    warnonly=!docs_check,
    sitename="Tutorials",
    format=DocumenterVitepress.MarkdownVitepress(;
        repo=repo_url,
        devbranch="main",
        devurl="dev",
        sidebar_drawer=true,
        deploy_decision=deploy_decision,
    ),
    pages=[
        # index.md is the VitePress root, with the gallery of the tutorials: not listed here
        "Modelling" => [
            "Linear–quadratic regulator" => "tutorial-lqr.md",
            "Free initial and final times" => "tutorial-free-times.md",
            "Constraints at intermediate times" => "tutorial-cit.md",
            "Lagrangian mechanics with Symbolics" => "tutorial-symbolics.md",
        ],
        "Direct methods" => [
            "Discretisation schemes and order" => "tutorial-discretisation.md",
            "The NLP, step by step" => "tutorial-nlp.md",
            "Discrete continuation" => "tutorial-continuation.md",
        ],
        "Indirect methods" => [
            "Indirect simple shooting" => "tutorial-iss.md",
            "Goddard: direct, then indirect" => "tutorial-goddard.md",
        ],
        "Applications" => [
            "Minimal action method" => "tutorial-mam.md",
            "Model predictive control" => "tutorial-mpc.md",
        ],
    ],
    plugins=[links, GalleryThumbnails()],
)

# ═══════════════════════════════════════════════════════════════════════════════
# Deploy documentation to GitHub Pages
# ═══════════════════════════════════════════════════════════════════════════════
bases_file = joinpath(@__DIR__, "build", "bases.txt")
if docs_check
    @info "Skipping deployment: DOCS_CHECK=true (the draft check of CI.yml)."
elseif !deploy_decision.all_ok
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
