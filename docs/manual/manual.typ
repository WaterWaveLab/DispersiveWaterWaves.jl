// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show outline: set text(size:9.5pt)
#show: manual.with(subtitle:"Dispersive, variable-bed, deep-water and multi-discretisation long-wave solvers",opening:[
  A wave half a metre high runs over one metre of water and meets a wall. Doubling the height gives one metre. How much higher will the water rise? The answer depends on the equation we ask. Two of them stand in the right panel. They differ in a number $β$ that sets the speed of short waves.

  #drawing("wall",placement:none,width:95%,caption:[The left panel follows the wave up to the wall at 40 m and back. The returning crest is still changing. Water spreads out behind it and the crest rises from 0.472 m at 6.5 s to 0.481 m at 8 s. The right panel follows the level at the wall. The dotted line marks twice the incident height.]) <fig-wall>

  DispersiveWaterWaves spans the hierarchy of dispersive and shallow-water wave equations in one and two horizontal dimensions, from unidirectional KdV, BBM, Kawahara and Whitham equations through Boussinesq, Whitham–Boussinesq and coastal Hamiltonian families to fully nonlinear Serre–Green–Naghdi (#cite(<Serre1953a>); #cite(<Green1976>); #cite(<Clamond2015c>); #cite(<Clamond2024>)), deep-water and arbitrary-depth variational (#cite(<Dutykh2017>)), uneven-bed, hyperbolic-relaxation and multilayer non-hydrostatic models (#cite(<Dutykh2013>); #cite(<Khakimzyanov2019>); #cite(<Popinet2020>)), across six spatial discretisations with Bloch-wave analysis and open boundaries.

  Which equation and discretisation should you trust? We benchmark the flat-bed ladder against two independent full-Euler solvers, prove the universal third-order wall-climb theorem, derive discrete dispersion and conservation properties across all six spatial backends, and record verified corrections to twelve published water-wave formulas.
],guide:[
  *Where to begin.* Choose a flat-bed equation in @choice and a grid in @points; @ladder relates the periodic models and @models catalogues every family with its equations and conservation laws. See @law and @climb-theorem for wall reflection, @losses for random wind, and @highest-waves for limiting crests. @extended-models treats two-dimensional Serre–Green–Naghdi, extended Whitham, community, deep-water, arbitrary-depth, uneven-bed, multilayer and breaking models; @discretizations compares all six spatial discretisations, Bloch-wave dispersion and open boundaries. The seven decision-driven case studies in @tutorials include a shoaling wave in @tutorial-breaking. The #link("https://waterwavelab.org/docs/DispersiveWaterWaves/")[web pages] give a runnable example for every public name.
])
#include "wall.typ"
#include "water.typ"
#include "ladder.typ"
#include "models.typ"
#include "shapes.typ"
#include "numbers.typ"
#include "trust.typ"
#include "meetings.typ"
#include "extended_models.typ"
#include "discretizations.typ"
#include "tutorials.typ"
#pagebreak()
= Calls and sources <names>
#reference()
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
