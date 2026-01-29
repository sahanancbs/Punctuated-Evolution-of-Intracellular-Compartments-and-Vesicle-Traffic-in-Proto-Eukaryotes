README.txt
==========

This directory contains files encoding molecular transitions between
graph states in the 3-coat v-SNARE activator model.

------------------------------------------------------------
Transition lists
------------------------------------------------------------

All files with names containing "transitions" store a list of tuples.
Each tuple represents a molecular transition between two graph states:

  tuple[0] = (graph_1_edge_list, (coat_label, ER_label))
  tuple[1] = (graph_2_edge_list, (coat_label, ER_label))
  tuple[2] = transition_type

where:
  - transition_type ∈ { "recruiter", "VAT" }
    indicating whether the transition corresponds to a change in
    recruiter modules or in V–A–T (v-SNARE / activator / t-SNARE) modules.

Bistable transitions do not carry a recruiter/VAT label, since no
molecular module changes across the transition.

------------------------------------------------------------
Ratchet transitions
------------------------------------------------------------

Ratchet transitions correspond to **affordance-selected transitions**:
only transitions compatible with existing compartmental and molecular
affordances are retained.

These transitions encode irreversible or directionally biased
evolutionary moves in graph space.

------------------------------------------------------------
Transition matrix representation
------------------------------------------------------------

The transition matrix is stored as a NumPy array with dimensions:

  (N_graphs × N_graphs)

where:
  - N_graphs = total number of admissible 3-coat v-SNARE activator graphs
  - Rows and columns follow the same ordering as `new_list`

Matrix entries:
  - A[i, j] = 1  → a transition exists from graph i to graph j
  - A[i, j] = 0  → no transition exists

------------------------------------------------------------
Derived edge lists
------------------------------------------------------------

edges_all:
  A list of (i, j) index pairs extracted from the transition matrix
  wherever A[i, j] = 1.

labeled_edges_all:
  Each transition is annotated with its island identity:

    (
      (graph_index_1, n_affordance_labeled_compartments, n_affordance_labeled_flows),
      (graph_index_2, n_affordance_labeled_compartments, n_affordance_labeled_flows)
    )

This representation allows transitions to be analyzed at the level of
connected components ("islands") defined by affordance-labeled
compartments and flows.

------------------------------------------------------------
End of README
------------------------------------------------------------
