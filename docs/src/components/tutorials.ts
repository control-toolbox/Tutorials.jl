// The tutorials, by section, in the order of the sidebar: one source for the cards of the
// home page (TutorialsGallery.vue) and for the line of facts under the title of each
// tutorial (TutorialFacts.vue). `id` is the file name of the page without `tutorial-` and
// `.md`, and the name of its thumbnail, saved by the page at build time in
// `public/gallery/<id>.svg` (see `gallery_thumbnail` in docs/make.jl).
// Keep the sections and the order in step with `pages` in docs/make.jl.

export interface Tutorial {
  id: string
  title: string
  story: string
  learn: string
  facts: string[]
}

export interface Section {
  title: string
  blurb: string
  tutorials: Tutorial[]
}

export const sections: Section[] = [
  {
    title: 'Modelling',
    blurb: 'Write a problem the way it is stated: a parametric family, free times, constraints at given times, dynamics derived symbolically.',
    tutorials: [
      {
        id: 'lqr',
        title: 'Linear–quadratic regulator',
        story: 'A harmonic oscillator brought to rest at the least quadratic cost, for growing horizons.',
        learn: 'a problem as a function of a parameter, matrix notation in @def, normalised time in plots',
        facts: ['direct', '2 states', 'Lagrange cost'],
      },
      {
        id: 'free-times',
        title: 'Free initial and final times',
        story: 'A wagon transferred in minimum time, with the final time, the initial time, or both, free.',
        learn: 'times as optimisation variables, checks against the exact solution, shooting with a free time',
        facts: ['direct', 'indirect', 'bang–bang', 'animation'],
      },
      {
        id: 'cit',
        title: 'Constraints at intermediate times',
        story: 'A tram that must be at each station on time, and a hovercraft through waypoints.',
        learn: 'multi-arc augmentation, time normalisation, costate jumps',
        facts: ['direct', 'indirect', 'multi-arc'],
      },
      {
        id: 'symbolics',
        title: 'Lagrangian mechanics with Symbolics',
        story: 'A cart-pole whose equations of motion are derived symbolically, then a periodic orbit.',
        learn: 'Symbolics.jl for the dynamics, generated code in @def, periodic boundary conditions',
        facts: ['direct', '4 states', 'periodic', 'animation'],
      },
    ],
  },
  {
    title: 'Direct methods',
    blurb: 'What happens inside solve: the discretisation and its order, the NLP, and warm starts.',
    tutorials: [
      {
        id: 'discretisation',
        title: 'Discretisation schemes and order',
        story: 'Six schemes measured against a reference solution: error, order, cost of a digit.',
        learn: 'scheme=, the observed order of convergence, work–precision, AD backends, non-uniform grids',
        facts: ['direct', 'convergence', 'benchmark'],
      },
      {
        id: 'nlp',
        title: 'The NLP, step by step',
        story: 'solve taken apart: discretise, build the NLP, solve it with any solver, read it back.',
        learn: 'discretize, build_model, ocp_solution, Ipopt and MadNLP called directly',
        facts: ['direct', 'NLPModels', 'low level'],
      },
      {
        id: 'continuation',
        title: 'Discrete continuation',
        story: 'A family of problems solved one after the other, each from the previous solution.',
        learn: 'init= with a solution, continuation on a final time and on a thrust',
        facts: ['direct', 'warm start', 'animation'],
      },
    ],
  },
  {
    title: 'Indirect methods',
    blurb: 'From the maximum principle to a shooting function, solved by Newton’s method.',
    tutorials: [
      {
        id: 'iss',
        title: 'Indirect simple shooting',
        story: 'A scalar problem solved by shooting: the flow, the shooting function, Newton.',
        learn: 'Flow, the shooting function, MINPACK and NonlinearSolve, the geometry of the extremals',
        facts: ['indirect', '1 state', 'animation'],
      },
      {
        id: 'goddard',
        title: 'Goddard: direct, then indirect',
        story: 'A rocket climbing as high as it can: bang, singular and boundary arcs.',
        learn: 'the structure read off the direct solution, Lie brackets, multiple shooting from it',
        facts: ['direct', 'indirect', 'singular arc', 'state constraint'],
      },
    ],
  },
  {
    title: 'Applications',
    blurb: 'Optimal control as a tool for another question.',
    tutorials: [
      {
        id: 'mam',
        title: 'Minimal action method',
        story: 'The most likely transition path between two stable states of a stochastic system.',
        learn: 'an action as a cost, a grid refinement, an optimisation over the horizon',
        facts: ['direct', 'stochastic', 'continuation'],
      },
      {
        id: 'mpc',
        title: 'Model predictive control',
        story: 'A ship in a current it only knows where it is, replanning as it goes.',
        learn: 'solving in a loop, simulation of the real system, open loop vs closed loop',
        facts: ['direct', 'minimum time', 'closed loop', 'animation'],
      },
    ],
  },
]

export const tutorials: Tutorial[] = sections.flatMap((s) => s.tutorials)
