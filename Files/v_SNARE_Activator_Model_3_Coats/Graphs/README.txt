README.txt
==========

This repository contains data files and scripts for enumerating vesicle
transport graphs under SNARE-based fusion constraints, and for analyzing
their molecular affordances and evolutionary transitions.

------------------------------------------------------------
1. Dictionary files
------------------------------------------------------------

Files whose names contain the word "dictionary" store graph-level molecular
constraint information.

Each such file contains a dictionary with:

  key   : graph_edge_list
          (a tuple/list of directed edges between compartments)

  value : a dictionary indexed by (coat label, ER-label permutation)
          for that graph

The corresponding values are tuples containing:
  - required (V, A, T) cargo-type triplets
  - required (C–R) coat–recruiter pairs

These represent the minimal molecular requirements needed for the graph
to satisfy fusion and budding constraints.

Separate dictionary files are provided for:
  - 2-compartment graphs
  - 3-compartment graphs
  - 4-compartment graphs


------------------------------------------------------------
2. Composition files
------------------------------------------------------------

Files whose names contain the word "compositions" store molecular
composition data for compartments and vesicles.

Each composition file contains a dictionary with:

  key   : graph_edge_list

  value : a dictionary indexed by (coat label, ER-label permutation)
          for that graph

The corresponding values are:
  - compartment compositions
  - vesicle compositions

Each composition is encoded as an 8-bit binary string:
  - 1 indicates that the cargo type is present
  - 0 indicates that the cargo type is absent

Cargo types are indexed consistently across all files.


------------------------------------------------------------
3. new_list
------------------------------------------------------------

`new_list` is a master list of all allowed graph states in the
3-coat v-SNARE–activator model.

It contains 7,393 graphs.

Each element of `new_list` has the form:

  (
    graph_edge_list,
    (ER_label, coat_label),
    affordance labels on compartments,
    PM–IC compartment identity labels
  )

This list represents the full state space of admissible graphs under
the regulated v-SNARE–activator fusion model and serves as the basis
for transition analysis, island structure, and Monte Carlo simulations.

------------------------------------------------------------
End of README
------------------------------------------------------------
