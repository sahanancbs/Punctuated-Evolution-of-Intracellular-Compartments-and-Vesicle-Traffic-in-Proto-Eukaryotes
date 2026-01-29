# -*- coding: utf-8 -*-
"""


This script identifies *resident proteins* (affordance labels) on compartments.

A resident protein is defined here as a cargo that:
- is present in a compartment (value = 1), and
- appears in exactly one compartment across the entire graph.


"""

import pickle
import os

path = # enter_path


# ------------------------------------------------------------------
# Load final compartment / vesicle compositions
# ------------------------------------------------------------------

filename = 'final_compositions_after_removing_redundant_comps_15_06.pkl'
infile = open(os.path.join(path, filename), 'rb')
final_compositions = pickle.load(infile)
infile.close()

all_keys = list(final_compositions.keys())


# ------------------------------------------------------------------
# Identify uniquely resident cargo per compartment
# ------------------------------------------------------------------

def find_unique_resident_cargo(dictionary):
    """
    Given compartment compositions for a graph, identify resident cargo.

    Parameters
    ----------
    dictionary : dict
        Maps compartment_id → binary cargo vector.

    Returns
    -------
    unique_indices : dict
        Maps compartment_id → list of cargo indices that:
            (i) are present in that compartment, and
            (ii) appear in no other compartment.
    """

    unique_indices = {}
    count_map = {}

    # Count how many compartments contain each cargo index
    for value in dictionary.values():
        for i, num in enumerate(value):
            if num == 1:
                count_map[i] = count_map.get(i, 0) + 1

    # For each compartment, keep only cargo indices
    # that appear exactly once across all compartments
    for key, value in dictionary.items():
        res_proteins = []
        for i, num in enumerate(value):
            if num == 1 and count_map[i] == 1:
                res_proteins.append(i)

        unique_indices[key] = res_proteins

    return unique_indices


# ------------------------------------------------------------------
# Containers for resident-protein labels
# ------------------------------------------------------------------

resident_proteins = {}      # processed, symmetry-expanded labels
resident_proteins_og = {}   # original resident cargo per compartment


# ================================================================
# TWO-COMPARTMENT GRAPHS
# ================================================================

# Possible compartment orderings relative to ER
compartment_positions = [[0, 1]]

for g in graph_lists_2:

    list_of_compartment_labels = []

    graph = g[0]
    label = g[1]

    # Load compositions for this graph-label pair
    dictionary = # two-compartment graphs and compositions from final_compositions
    compartment_compositions = dictionary[graph][label][0]

    # Find resident cargo per compartment
    x = find_unique_resident_cargo(compartment_compositions)

    # ER is fixed as compartment label[0]
    ER = label[0]

    # Remove ER from non-ER compartments
    y = x.copy()
    y.pop(ER)

    # Remaining compartment indices
    list2 = [1, 2]
    list2.remove(ER)

    z = list(y.keys())

    # Ensure all compartments are represented
    if len(z) < 4:
        for element in list2:
            if element not in z:
                z.append(element)

    # Build affordance-label dictionaries
    for j in compartment_positions:
        new_label = {}

        # ER affordance
        new_label[0] = x[ER]

        # Non-ER compartments
        for k, v in zip(j[1:], z):
            if v in y:
                new_label[k] = y[v][:]
            else:
                new_label[k] = []

        # Pad unused compartments
        new_label[2] = []
        new_label[3] = []

        list_of_compartment_labels.append(new_label)

    # Remove duplicate affordance assignments
    unique_labels = []
    for i in range(len(list_of_compartment_labels)):
        if list_of_compartment_labels[i] not in list_of_compartment_labels[i + 1:]:
            unique_labels.append(list_of_compartment_labels[i])

    resident_proteins[g] = unique_labels[:]
    resident_proteins_og[g] = x


# ================================================================
# THREE-COMPARTMENT GRAPHS
# ================================================================

# Possible permutations of non-ER compartments
compartment_positions = [[0, 1, 2], [0, 2, 1]]

for g in graph_lists_3_all:

    list_of_compartment_labels = []

    graph = g[0]
    label = g[1]

    dictionary = # three-compartment graphs and compositions from final_compositions
    compartment_compositions = dictionary[graph][label][0]

    # Identify resident cargo
    x = find_unique_resident_cargo(compartment_compositions)

    ER = label[0]

    y = x.copy()
    y.pop(ER)

    list2 = [1, 2, 3]
    list2.remove(ER)

    z = list(y.keys())

    if len(z) < 4:
        for element in list2:
            if element not in z:
                z.append(element)

    # Generate all symmetry-related affordance labels
    for j in compartment_positions:
        new_label = {}

        # ER affordance
        new_label[0] = x[ER]

        # Non-ER compartments
        for k, v in zip(j[1:], z):
            if v in y:
                new_label[k] = y[v][:]
            else:
                new_label[k] = []

        # Pad unused compartment
        new_label[3] = []

        list_of_compartment_labels.append(new_label)

    # Remove duplicates
    unique_labels = []
    for i in range(len(list_of_compartment_labels)):
        if list_of_compartment_labels[i] not in list_of_compartment_labels[i + 1:]:
            unique_labels.append(list_of_compartment_labels[i])

    resident_proteins[g] = unique_labels[:]
    resident_proteins_og[g] = x
    


### The pickled files are called affordance_labels.pkl and affordnace_labels_og.pkl












'''
###AFFORDANCE LABELED FLOWS CAN BE FOUND USING FOLLOWING FUNCTIONS####

def get_labeled_vesicles(graph_number):
    """
    Return the affordance-labeled vesicle flows for a given graph state,
    expressed purely as directed compartment–compartment edges.

    INPUT
    -----
    graph_number : int
        Index of the graph state in `new_list`.

    OUTPUT
    ------
    edges : list of tuples
        Sorted list of (source_compartment, target_compartment) pairs
        corresponding to affordance-labeled vesicle flows in this graph.

    EXPLANATION
    -----------
    Each graph state in `new_list` stores:
        (edges, label, affordance_labeled_compartments, original_affordances)

    This function:
      1. Retrieves the graph state by index.
      2. Computes its affordance-labeled vesicle flows via `get_functions`.
      3. Discards the cargo/affordance information and keeps only
         the source → target compartment structure.
      4. Sorts the resulting edge list for deterministic comparison
         across graph states.
    """

    # Retrieve the full graph state from the master list
    a = new_list[graph_number]

    # Compute affordance-labeled vesicle flows
    # (each element: (src_compartment, dst_compartment, affordance_set))
    b = get_functions(a)

    # Extract only the directed edges, ignoring affordance details
    edges = [(src, dst) for src, dst, _ in b]

    # Sort edges to ensure consistent ordering
    edges.sort()

    return edges


def get_functions(g):
    """
    Compute affordance-labeled edges for a given graph state,
    expressed in a *common compartment-labeling basis*.

    INPUT
    -----
    g : tuple
        g = (graph_2, label_2, res)
        where:
          - graph_2 : list of edges (graph topology)
          - label_2 : labeling (ER identity + coat labels)
          - res     : affordance-labeled compartment dictionary
                      for the *source* graph state

    OUTPUT
    ------
    C2 : list of tuples
        Affordance-labeled edges for this graph, rewritten so that
        compartment identities are expressed in the same key space
        as `res` (the reference labeling).

    Each element of C2 has the form:
        (source_compartment, target_compartment, set_of_affordances)
    """

    # -----------------------------
    # Unpack graph and label
    # -----------------------------
    graph_2 = g[0]
    label_2 = g[1]

    # Canonical graph identifier
    graph2 = (tuple(graph_2), label_2)

    # -----------------------------
    # Extract molecular compositions
    # -----------------------------
    # Vesicle cargo compositions
    graph2_ves_composition = graph_composition_all[tuple(graph_2)][label_2][1]

    # Compartment cargo compositions
    graph2_comp_composition = graph_composition_all[tuple(graph_2)][label_2][0]

    # Original affordance-labeled compartments (ground truth)
    res2 = resident_proteins_og[graph2]

    # -----------------------------
    # Identify cargo on self-edges
    # -----------------------------
    # Self-edges correspond to vesicles that originate and fuse
    # with the same compartment; these cargoes are excluded
    # from affordance labeling
    self_edge_cargo_2 = find_self_edge_cargo(
        graph_2,
        label_2,
        graph2_ves_composition
    )

    # -----------------------------
    # Compute affordance-labeled edges
    # -----------------------------
    # (formerly called predictable_edges)
    pred_op2 = predictable_edges(
        graph_2,
        label_2,
        list(graph2_comp_composition.values()),
        graph2_ves_composition,
        self_edge_cargo_2,
        res2
    )

    # Reference affordance labeling from the source graph
    res = g[2]

    # Keep only edges with at least one affordance
    pred_op2 = [item for item in pred_op2 if len(item[2]) > 0]

    # -----------------------------
    # Align compartment labels
    # -----------------------------
    # Build a mapping from compartments in this graph (res2)
    # to compartments in the reference labeling (res)
    corresponding_keys2 = find_corresponding_keys(res, res2)

    # Rewrite affordance-labeled edges in the reference key space
    C2 = replace_tuples_with_keys(pred_op2, corresponding_keys2)

    return C2


#### DEPENDENCIES FOR THE ABOVE FUNCTION IS BELOW######


##LOAD FILES##

filename = 'final_compositions_after_removing_redundant_comps_15_06.pkl'  ### list of ER,coat-labeled graphs with their compositions
infile = open(os.path.join(path, filename), 'rb')
final_compositions = pickle.load(infile)
infile.close()
graph_composition_all=final_compositions


filename = 'resident_proteins.pkl'                     ####AFFORDANCE LABELS FILE                        
infile = open(os.path.join(path, filename),'rb')
resident_proteins = pickle.load(infile)
infile.close()

filename = 'resident_proteins_og.pkl'                ####AFFORDANCE LABELS FILE  with graph node names
infile = open(os.path.join(path, filename),'rb')
resident_proteins_og = pickle.load(infile)
infile.close()


filename = 'new_list_with_compositions_14_05.pkl' ###list of all graphs with affordance labels on compartments andcompartment identities
infile = open(path+filename,'rb')
new_list= pickle.load(infile)
infile.close() 

#######



def find_self_edge_cargo(graph_1, label_1, graph1_vesicle_composition):
    """
    Identify cargo carried on vesicles that fuse back to their source
    compartment (self-edges).

    These cargoes are excluded later when assessing predictability,
    since self-fusions do not convey directional information.

    Returns
    -------
    self_edges_cargo : dict
        Maps compartment → list of cargo indices present on self-fusing vesicles.
    """
    self_edges_cargo = {}

    for edge, coat in zip(graph_1, label_1[1]):
        # Self-edge: source == target
        if edge[0] == edge[1]:
            vesicle = (coat, edge[0])

            # Identify all cargo indices present on this vesicle
            cargo_indices = [
                index
                for index, value in enumerate(graph1_vesicle_composition[vesicle])
                if value == 1
            ]

            # Merge cargo indices if multiple self-edges exist
            if edge[0] in self_edges_cargo:
                cargo_indices = list(
                    set(self_edges_cargo[edge[0]] + cargo_indices)
                )

            self_edges_cargo[edge[0]] = cargo_indices[:]

    return self_edges_cargo

def find_corresponding_keys(dictionary_A, dictionary_B):
    """
    Find a key-to-key correspondence between two dictionaries
    based on identical values.

    This is used to align compartment identities between two
    graph states when their internal numbering differs but their
    affordance labels (values) match.

    INPUT
    -----
    dictionary_A : dict
        Reference dictionary (e.g. affordance-labeled compartments
        in the source graph).

    dictionary_B : dict
        Target dictionary (e.g. affordance-labeled compartments
        in the destination graph).

    OUTPUT
    ------
    corresponding_keys : dict
        Mapping from keys in dictionary_B → keys in dictionary_A
        whenever dictionary_A[key_A] == dictionary_B[key_B].
    """

    corresponding_keys = {}

    # For each key in the target dictionary
    for key_B, value_B in dictionary_B.items():

        # Search for a matching value in the reference dictionary
        for key_A, value_A in dictionary_A.items():

            # If values match exactly, map B → A
            if value_A == value_B:
                corresponding_keys[key_B] = key_A
                break

    return corresponding_keys


def replace_tuples_with_keys(list_C, corresponding_keys):
    for i, tpl in enumerate(list_C):
        key_A = corresponding_keys.get(tpl[0])
        key_B = corresponding_keys.get(tpl[1])
        list_C[i] = (key_A, key_B, tpl[2])

    return list_C


def update_tuple(original_tuple, remove_set):
    # Convert tuple[2] to a set
    original_set = original_tuple[2]

    # Remove elements from the set that are present in remove_set
    updated_set = original_set - remove_set

    # Create a new tuple with the updated set
    updated_tuple = (original_tuple[0], original_tuple[1], updated_set)

    return updated_tuple

def predictable_edges(
    graph_1,
    label_1,
    binary_lists,
    graph1_vesicle_composition,
    self_edges_cargo,
    res
):
    """
    Identify affordance-labeled vesicle transport edges.

    A cargo is predictable (an affordnace-flow) if:
      - it originates from a compartment and is carried to exactly one distinct target compartment,
      - it is not involved in self-fusion
      - both source and target compartments have affordance_labels / resident proteins.

    Returns
    -------
    filtered_list : list of tuples
        Each tuple = (source_compartment, target_compartment, set(cargo_indices))
    """

    num_lists = len(binary_lists)
    x = []

    for i in range(num_lists):
        to = []

        # Collect cargo movements from compartment i+1
        for edge, coat in zip(graph_1, label_1[1]):
            if edge[0] == i + 1:
                target = edge[1]
                vesicle = (coat, edge[0])

                ves_cargo = graph1_vesicle_composition[vesicle]
                cargo_indices = [
                    index for index, element in enumerate(ves_cargo) if element == 1
                ]

                # Track (cargo_index, target_compartment)
                to.extend([(c, target) for c in cargo_indices])

        to = set(to)

        # Remove cargo that also goes back to the same compartment (self fusion)
        for t in list(to):
            if (t[0], i + 1) in to:
                to = {b for b in to if b[0] != t[0]}

        # Count how many distinct targets each cargo reaches
        count_dict = {}
        for t in to:
            count_dict[t[0]] = count_dict.get(t[0], 0) + 1

        # Cargo that reaches exactly one target → predictable
        predictable_cargo = [t for t in to if count_dict[t[0]] == 1]

        x.append(group_tuples_by_common_value(i + 1, predictable_cargo))

    # Flatten nested structure
    flat_list = [item for sublist in x for item in sublist]

    # Remove cargo involved in self-edges
    flat_list_new = []
    for el in flat_list:
        comp1 = el[0]
        forbidden = set(self_edges_cargo.get(comp1, []))
        flat_list_new.append(update_tuple(el, forbidden))

    # Retain only edges between compartments with resident proteins
    filtered_list = [
        t for t in flat_list_new
        if res.get(t[0]) and res.get(t[1])
    ]

    return filtered_list

def group_tuples_by_common_value(comp1, data_list):
    """
    Group cargo indices by common target compartment.

    Returns
    -------
    list of tuples:
        (source_compartment, target_compartment, set(cargo_indices))
    """
    grouped_dict = {}
    for t in data_list:
        grouped_dict.setdefault(t[1], set()).add(t[0])

    return [(comp1, key, value) for key, value in grouped_dict.items()]

#####################################


example : get_labeled_vesicles(graph_number) ; here graph_number = index of graph in the new_list

'''