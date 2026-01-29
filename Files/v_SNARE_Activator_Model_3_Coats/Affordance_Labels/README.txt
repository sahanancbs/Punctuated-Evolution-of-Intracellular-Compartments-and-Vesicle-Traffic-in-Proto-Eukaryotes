README.txt
==========

This file contains a dictionary encoding compartment-level affordance labels
for each admissible graph.

------------------------------------------------------------
File contents
------------------------------------------------------------

The file stores a single Python dictionary with:

  key   : graph_edge_list
          (a tuple/list of directed edges between compartments)

  value : a dictionary indexed by (coat label, ER-label permutation)
          for the corresponding graph

The values associated with each (coat, ER) key are:

  - compartments
  - affordance labels on compartments


Each affordance label is represented as a cargo-type index (or list of
indices), indicating which cargo types act as resident proteins on that
compartment.
