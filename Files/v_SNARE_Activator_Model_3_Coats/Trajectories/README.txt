README.txt
==========

This file contains simulated evolutionary trajectories over graph space.

------------------------------------------------------------
Trajectories
------------------------------------------------------------

Trajectories are generated via stochastic (Monte Carlo) simulations
starting from a specified set of initial graph states.

Each trajectory is represented as an ordered list of integers.

  - Each integer corresponds to the index of a graph in `new_list`.
  - Thus, a trajectory encodes a path through graph space, where each
    step represents a valid molecular transition between graphs.

Initial points:
  - Trajectories are initialized from a predefined subset of graph
    indices (typically simple graphs with minimal affordances).

Termination:
  - Trajectories terminate upon reaching a designated set of final
    states (e.g. terminal islands with no outgoing transitions), or
    after a maximum number of steps.

