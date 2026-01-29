

# =============================================================================
# PURPOSE
# =============================================================================
# This script filters graph-to-graph transitions based on *affordance labels and flows*

# The computation is parallelized using multiprocessing.
# =============================================================================


from itertools import combinations
import os
import pickle
import multiprocessing


# =============================================================================
# Load data
# =============================================================================

path = "C:/Users/Sahana/OneDrive/Desktop/Sahana/PROJECT/PROGRAMS/results_3coats/"

filename = 'final_compositions_after_removing_redundant_comps_15_06.pkl'
infile = open(os.path.join(path, filename),'rb')
dict_f= pickle.load(infile)
infile.close()



all_keys=list(dict_f.keys())



filename = 'resident_proteins.pkl'                                 
infile = open(os.path.join(path, filename),'rb')
resident_proteins = pickle.load(infile)
infile.close()

filename = 'resident_proteins_og.pkl'
infile = open(os.path.join(path, filename),'rb')
resident_proteins_og = pickle.load(infile)
infile.close()




filename = 'graph_transitions_two_comp_26_05_simplified.pkl' 
infile = open(os.path.join(path, filename),'rb')
two_comp_transitions= pickle.load(infile)
infile.close()



filename = 'graph_transitions_three_comp_26_05_simplified.pkl'
infile = open(os.path.join(path, filename),'rb')
three_comp_transitions= pickle.load(infile)
infile.close()

filename = 'graph_transitions_four_comp_26_05_simplified.pkl'
infile = open(os.path.join(path, filename),'rb')
four_comp_transitions= pickle.load(infile)
infile.close()


  
filename = 'bistable_transitions_26_05.pkl'
infile = open(os.path.join(path, filename),'rb')
bistable_transitions= pickle.load(infile)
infile.close()


# =============================================================================
# Helper functions
# =============================================================================

def intersection(lst1, lst2):
    """
    Return the intersection of two lists.
    Used extensively to test cargo overlap and constraint violations.
    """
    return [value for value in lst1 if value in lst2]


def tuples_to_binary(set_of_tuples):
    """
    Convert VAT triplets (v,a,t) into 9-bit binary strings.

    Each element is encoded as:
        (v,a,t) → vvv aaa ttt

    This allows detection of *single-bit SNARE differences*,
    which define valid mutation steps.
    """
    binary_set = []
    for tup in set_of_tuples:
        binary_num = ''
        for i in range(3):
            binary_num += format(tup[i] - 1, '03b')
        binary_set.append(binary_num)
    return binary_set


def set_to_binary(set_):
    """
    Same as tuples_to_binary; retained for consistency.
    """
    binary_set = []
    for tup in set_:
        binary_num = ''
        for i in range(3):
            binary_num += format(tup[i] - 1, '03b')
        binary_set.append(binary_num)
    return binary_set


def check_binary_sets(binary_set1, binary_set2):
    """
    Return 1 if any binary string in binary_set1 differs from any
    string in binary_set2 by exactly one bit.
    """
    for b1 in binary_set1:
        for b2 in binary_set2:
            diff = sum(b1[i] != b2[i] for i in range(9))
            if diff == 1:
                return 1
    return 0


def number_to_binary(num):
    """Convert a 1-based SNARE index to a 3-bit binary string."""
    return format(num - 1, '03b')


def check_binary_for_sets(set1, set2):
    """
    Analogous to check_binary_sets, but for single SNARE indices.
    Used when comparing recruiter overlaps.
    """
    for n1 in set1:
        b1 = number_to_binary(n1)
        for n2 in set2:
            b2 = number_to_binary(n2)
            diff = sum(b1[i] != b2[i] for i in range(3))
            if diff == 1:
                return 1
    return 0


def get_non_empty_list_keys_pairs(dictionary):
    """
    Return all unordered pairs of keys whose values are non-empty lists.
    """
    keys = [k for k, v in dictionary.items() if isinstance(v, list) and len(v) > 0]
    return list(combinations(keys, 2))


# =============================================================================
#Affordance label- cargo flow
# =============================================================================

def predictable_operations(graph_1, label_1, binary_lists,
                            graph1_vesicle_composition, self_edges_cargo):             ##predictability = unique cargo flow, cargo can be predicted to flow between exactly the two compartments - a proxy for function
    """
    Identify cargo types that define unique (predictable) transport operations
    between pairs of compartments.

    For each unordered compartment pair (i, j), this function computes
    the set of cargo types that:
        - are transported between i and j,
        - are not transported to any other compartment from i,
        - are not transported via self-fusion events.

    Parameters
    ----------
    graph_1 : list of tuple
        Edge list of the graph (source, target).
    label_1 : tuple
        Graph label; label_1[1] contains the coat label for each edge.
    binary_lists : list of lists
        Binary cargo presence vectors for each compartment.
    graph1_vesicle_composition : dict
        Maps (coat, source_compartment) → binary cargo vector.
    self_edges_cargo : dict
        Maps compartment → cargo indices involved in self-loops.

    Returns
    -------
    results : list of tuples
        Each element is (compartment_i, compartment_j, set_of_cargo_indices)
        representing cargo affordances specific to that compartment pair.
    """

    # Store results for all compartment pairs
    results = []

    # Number of compartments
    num_lists = len(binary_lists)

    # Iterate over all unordered compartment pairs (i, j)
    for i in range(num_lists):
        for j in range(i + 1, num_lists):

            # Compartment indices are 1-based
            comp1 = i + 1
            comp2 = j + 1

            # OR-accumulated cargo transported between comp1 and comp2
            cargo_bw_two_comps = []

            # Examine all edges and their associated coat labels
            for edge, label in zip(graph_1, label_1[1]):

                # Check whether the edge connects comp1 and comp2
                tuple_set = set(edge)
                if comp1 in tuple_set and comp2 in tuple_set:

                    # Retrieve vesicle cargo composition for this edge
                    ves = graph1_vesicle_composition[(label, edge[0])]

                    # Logical OR across all such vesicles
                    cargo_bw_two_comps = or_addition(ves, cargo_bw_two_comps)

            # Identify cargo indices actually present between comp1 and comp2
            true_indices = {
                index for index, value in enumerate(cargo_bw_two_comps)
                if value == 1
            }

            # Remove cargo that also appears in any other compartment
            for k in range(num_lists):
                if k not in (i, j):
                    other_list = binary_lists[k]
                    true_indices.difference_update(
                        index for index in range(len(other_list))
                        if other_list[index]
                    )

            # Remove cargo involved in self-loop (self-fusion) events
            # Self-fusions do not contribute to inter-compartment affordances
            val = set(
                self_edges_cargo.get(i + 1, []) +
                self_edges_cargo.get(j + 1, [])
            )
            true_indices.difference_update(val)

            # Store compartment pair and its specific cargo affordance
            results.append((comp1, comp2, true_indices))

    return results

def find_self_edge_cargo(graph_1, label_1, graph1_vesicle_composition):
    """
    Identify cargo types involved in self-loop (self-fusion) edges.

    Self-loop edges correspond to vesicles that fuse back to their
    compartment of origin. Cargo carried exclusively on such edges
    should be excluded from inter-compartment transport affordances.

    Parameters
    ----------
    graph_1 : list of tuples
        Edge list of the graph.
    label_1 : tuple
        Graph label; label_1[1] contains coat labels per edge.
    graph1_vesicle_composition : dict
        Maps (coat, source_compartment) → binary cargo vector.

    Returns
    -------
    dict
        Maps compartment → list of cargo indices present on self-loops.
    """
    self_edges_cargo = {}
    
    # Iterate over edges and their corresponding coat labels
    for i, j in zip(graph_1, label_1[1]):
        # Check for self-loop: source == target
        if i[0] == i[1]:
            ves = (j, i[0])

            # Identify cargo indices present on this vesicle
            cargo_indices = [
                index for index, value
                in enumerate(graph1_vesicle_composition[ves])
                if value == 1
            ]

            # Merge cargo indices if multiple self-loops exist for a compartment
            if i[0] in self_edges_cargo:
                a = self_edges_cargo[i[0]]
                cargo_indices = list(set(cargo_indices + a))
                self_edges_cargo[i[0]] = cargo_indices[:]
            else:
                self_edges_cargo[i[0]] = cargo_indices[:]
            
    return self_edges_cargo


def or_addition(list1, list2):
    """
    Perform element-wise logical OR between two binary cargo vectors.

    Used to accumulate cargo carried by multiple vesicles connecting
    the same compartments.

    Parameters
    ----------
    list1, list2 : list of int (0/1)

    Returns
    -------
    list
        Element-wise OR of the two lists.
    """
    if not list2:  # Handle first iteration
        return list1
    return [a | b for a, b in zip(list1, list2)]


def check_for_non_empty_list(tuples_list):
    """
    Check whether any tuple in a list contains a non-empty list
    as its second element.

    Used as a guard condition when testing for the presence
    of predictable cargo sets.
    """
    for tuple_data in tuples_list:
        if isinstance(tuple_data[1], list) and len(tuple_data[1]) > 0:
            return True


def is_subset_or_same(set1, set2):
    """
    Test whether set1 is a subset of set2.

    Used to compare cargo sets when checking whether one
    affordance is redundant with or contained in another.
    """
    return set1.issubset(set2)


def find_matching_tuples(list1, list2):
    """
    Check whether two lists of tuples contain matching entries
    with compatible cargo sets.

    A match occurs when:
        - the compartment identifiers are the same, and
        - one cargo set is a subset of the other.

    Returns
    -------
    bool
        True if a compatible match is found.
    """
    for tuple1 in list1:
        for tuple2 in list2:
            if tuple1[0] == tuple2[0]:
                if is_subset_or_same(tuple2[1], tuple1[1]):
                    return True
    return False

def group_tuples_by_common_value(comp1, data_list):
    """
    Group cargo indices by their destination compartment.

    Parameters
    ----------
    comp1 : int
        Source compartment.
    data_list : list of (cargo_index, destination_compartment)

    Returns
    -------
    list of tuples
        Each tuple is (source_compartment, destination_compartment, cargo_set).
    """
    grouped_dict = {}
    for t in data_list:
        grouped_dict.setdefault(t[1], set()).add(t[0])

    final_list = [(comp1, key, value) for key, value in grouped_dict.items()]
    return final_list

def predictable_edges(graph_1, label_1, binary_lists,
                      graph1_vesicle_composition, self_edges_cargo, res):
    """
    Identify predictable inter-compartment transport edges.

    A cargo is considered predictable if:
        - it originates from a single compartment,
        - it targets exactly one other compartment,
        - it is not involved in self-fusion,
        - and both compartments contain resident proteins.

    Parameters
    ----------
    graph_1 : list of tuples
        Edge list of the graph.
    label_1 : tuple
        Graph label; label_1[1] contains coat labels.
    binary_lists : list of lists
        Binary cargo compositions per compartment.
    graph1_vesicle_composition : dict
        Vesicle cargo compositions.
    self_edges_cargo : dict
        Cargo indices involved in self-loops.
    res : dict
        Resident protein presence per compartment.

    Returns
    -------
    list of tuples
        (source_compartment, destination_compartment, cargo_set)
        representing predictable transport affordances.
    """
    num_lists = len(binary_lists)
    x = []

    # Iterate over all source compartments
    for i in range(num_lists):
        to = []

        # Collect cargo carried by vesicles leaving compartment i+1
        for edge, label in zip(graph_1, label_1[1]):
            if edge[0] == i + 1:
                comp2 = edge[1]
                vesicle = (label, edge[0])
                ves_cargo = graph1_vesicle_composition[vesicle]

                # Record cargo indices and their destination
                vc = [index for index, element in enumerate(ves_cargo) if element == 1]
                vc_ = [(i, comp2) for i in vc]
                to = to + vc_

        to = set(to)

        # Remove cargo that also returns to the same compartment
        for t in to:
            if (t[0], i + 1) in to:
                to = {b for b in to if b[0] != t[0]}

        # Retain cargo that maps to exactly one destination
        count_dict = {}
        for t in to:
            count_dict[t[0]] = count_dict.get(t[0], 0) + 1

        predictable_cargo = [t for t in to if count_dict[t[0]] == 1]

        x.append(group_tuples_by_common_value(i + 1, predictable_cargo))

    # Flatten grouped results
    flat_list = [item for sublist in x for item in sublist]

    # Remove cargo involved in self-fusions
    flat_list_new = []
    for el in flat_list:
        comp1 = el[0]
        val = set(self_edges_cargo.get(comp1, []))
        new_tup = update_tuple(el, val)
        flat_list_new.append(new_tup)

    # Restrict to compartments containing resident proteins
    filtered_list = [
        t for t in flat_list_new
        if res.get(t[0]) and res.get(t[1])
    ]

    return filtered_list

def update_tuple(original_tuple, remove_set):
    """
    Remove disallowed cargo indices from a predictable-edge tuple.

    Parameters
    ----------
    original_tuple : tuple
        (source_compartment, target_compartment, cargo_set)
    remove_set : set
        Cargo indices that must be excluded (e.g. cargo on self-loops).

    Returns
    -------
    tuple
        Updated tuple with cargo_set minus remove_set.

    Purpose
    -------
    Used to remove cargo involved in self-fusion or other excluded
    processes from predicted inter-compartment affordances.
    """
    original_set = original_tuple[2]
    updated_set = original_set - remove_set
    updated_tuple = (original_tuple[0], original_tuple[1], updated_set)

    return updated_tuple



def find_old_labels(dict1, dict2):
    """
    Match new constraint indices to existing binary labels.

    Parameters
    ----------
    dict1 : dict
        Maps labels to lists of cargo indices that must be present.
    dict2 : dict
        Maps labels to binary cargo vectors.

    Returns
    -------
    dict
        Mapping from old labels to matching new labels.

    Logic
    -----
    A label in dict2 matches a constraint if all required cargo indices
    are present (value == 1) in its binary vector.

    Purpose
    -------
    Used when translating between different label representations
    while preserving cargo constraints.
    """
    new_dict = {}

    for key2, indices in dict1.items():
        if len(indices) > 0:
            for key1, value1 in dict2.items():
                if all(value1[i] == 1 for i in indices):
                    new_dict[key1] = key2
                    break  # first compatible label is sufficient

    return new_dict


def find_corresponding_keys(dictionary_A, dictionary_B):
    """
    Find keys in dictionary_A that correspond to values in dictionary_B.

    Parameters
    ----------
    dictionary_A : dict
        key → value mapping
    dictionary_B : dict
        key → value mapping

    Returns
    -------
    dict
        Maps keys in dictionary_B to matching keys in dictionary_A
        based on identical values.

    Purpose
    -------
    Allows translation between two labeling schemes that encode
    the same biological state using different keys.
    """
    corresponding_keys = {}

    for key_B, value_B in dictionary_B.items():
        for key_A, value_A in dictionary_A.items():
            if value_A == value_B:
                corresponding_keys[key_B] = key_A
                break

    return corresponding_keys


def replace_tuples_with_keys(list_C, corresponding_keys):
    """
    Replace tuple elements using a correspondence dictionary.

    Parameters
    ----------
    list_C : list of tuples
        Each tuple is (old_key_A, old_key_B, cargo_set).
    corresponding_keys : dict
        Maps old keys to new keys.

    Returns
    -------
    list
        Updated list with keys replaced where mappings exist.

    Purpose
    -------
    Align predicted affordances between two labeling systems
    before comparison.
    """
    for i, tpl in enumerate(list_C):
        key_A = corresponding_keys.get(tpl[0])
        key_B = corresponding_keys.get(tpl[1])
        list_C[i] = (key_A, key_B, tpl[2])

    return list_C

def replace_elements_with_dictionary(lst, res):
    """
    Replace elements of tuple pairs using a dictionary.

    Parameters
    ----------
    lst : list
        List of ((element1, element2), key) tuples.
    res : dict
        Mapping from old elements to new elements.

    Returns
    -------
    list
        Updated list with elements replaced if found in res.

    Purpose
    -------
    Used to normalize representations before comparing
    predicted operations across graphs.
    """
    updated_list = []

    for pair, dictionary_key in lst:
        updated_pair = tuple(res.get(element, element) for element in pair)
        updated_list.append((updated_pair, dictionary_key))

    return updated_list

def check_tuples(list1, list2):
    """
    Check whether every affordance in list1 has a compatible match in list2.

    Compatibility requires:
        - overlap between source/target compartment sets
        - overlap between cargo sets

    Parameters
    ----------
    list1, list2 : list
        Lists of affordance tuples.

    Returns
    -------
    bool
        True if all affordances in list1 can be matched to list2.

    Purpose
    -------
    Used to test whether labeled flows remain preserved
    in a graph transition.
    """
    T_ = []
    for tuple1 in list1:
        T = []
        for tuple2 in list2:
            tests = []
            for i, j in zip(tuple1[0], tuple2[0]):
                tests.append(bool(set(i).intersection(j)))

            tests.append(bool(set(tuple2[1]).intersection(set(tuple1[1]))))
            T.append(tests)
        T_.append(T)

    return all(any(all(subsublist) for subsublist in sublist) for sublist in T_)

def check_intersection(list1, list2):
    """
    Check whether each affordance in list1 has a matching affordance
    in list2 with overlapping cargo.

    Parameters
    ----------
    list1, list2 : list
        Lists of (source, target, cargo_set) tuples.

    Returns
    -------
    bool
        True if all elements of list1 find a compatible match in list2.

    Purpose
    -------
    Stronger consistency check used when validating predictability 
    across graph transitions.
    """
    for element1 in list1:
        found_matching_element = False
        for element2 in list2:
            if element1[0] == element2[0] and element1[1] == element2[1]:
                if element1[2].intersection(element2[2]):
                    found_matching_element = True
                    break
        if not found_matching_element:
            return False
    return True


def get_trans(g):
    """
    Determine affordance-consistent transitions between two labeled graph states.

    Input
    -----
    g : tuple
        (graph_1, label_1, graph_2, label_2)
      

    Output
    ------
    all_possible_trans : list
        List of molecular transitions that are affordance selected
    """

    all_possible_trans = []

    # Unpack source graph
    for graph_1 in [g[0]]:
        for label_1 in [g[1]]:

            # Extract compartment and vesicle cargo compositions for graph_1
            graph1_comp_composition = dict_f[tuple(graph_1)][label_1][0]
            graph1_ves_composition  = dict_f[tuple(graph_1)][label_1][1]

            # Identify cargo involved in self-loop (self-fusion) edges
            # These cargoes are excluded from inter-compartment affordance analysis
            self_edge_cargo_1 = find_self_edge_cargo(
                graph_1, label_1, graph1_ves_composition
            )

            # Unpack target graph
            for graph_2 in [g[2]]:
                for label_2 in [g[3]]:

                    # Extract compartment and vesicle cargo compositions for graph_2
                    graph2_comp_composition = dict_f[tuple(graph_2)][label_2][0]
                    graph2_ves_composition  = dict_f[tuple(graph_2)][label_2][1]

                    # Canonical identifiers for graph–label pairs
                    graph1 = (tuple(graph_1), label_1)
                    graph2 = (tuple(graph_2), label_2)

                    # Resident protein groupings for each graph
                    # Each entry encodes which proteins must remain resident
                    x_ = resident_proteins[graph1]
                    y_ = resident_proteins[graph2]

                    # Identify compatible resident-protein mappings
                    # between graph_1 and graph_2
                    result = []

                    for j_ in x_:
                        for k_ in y_:

                            c = 0
                            # Check compatibility for every compartment key
                            for key1 in j_.keys():

                                value1 = j_[key1]
                                value2 = k_[key1]

                                # If graph_1 has resident cargo here,
                                # graph_2 must retain at least one of them
                                if len(value1) > 0:
                                    if any(element in value2 for element in value1):
                                        c += 1
                                # Empty residency constraints are trivially satisfied
                                elif len(value1) == 0:
                                    c += 1

                            # All compartment constraints satisfied
                            if c == len(list(j_.keys())):
                                result.append((j_, k_))

                    # Proceed only if at least one resident-protein mapping exists
                    if len(result) > 0:

                        # Original resident protein labels (pre-filtered)
                        res1 = resident_proteins_og[graph1]

                        # Predict inter-compartment transport affordances for graph_1
                        pred_op1 = predictable_edges(
                            graph_1,
                            label_1,
                            list(graph1_comp_composition.values()),
                            graph1_ves_composition,
                            self_edge_cargo_1,
                            res1
                        )

                        # Check whether graph_1 has any non-empty predictable affordance
                        x = any(len(tup[2]) > 0 for tup in pred_op1)

                        predictability = True
                        tests = []
                        p_res = []

                        # If graph_1 has meaningful predicted affordances,
                        # they must be preserved across the transition
                        if x is True:

                            for res in result:

                                # Recompute predicted affordances for graph_1
                                pred_op1 = predictable_edges(
                                    graph_1,
                                    label_1,
                                    list(graph1_comp_composition.values()),
                                    graph1_ves_composition,
                                    self_edge_cargo_1,
                                    res1
                                )

                                # Compute predicted affordances for graph_2
                                res2 = resident_proteins_og[graph2]
                                self_edge_cargo_2 = find_self_edge_cargo(
                                    graph_2, label_2, graph2_ves_composition
                                )

                                pred_op2 = predictable_edges(
                                    graph_2,
                                    label_2,
                                    list(graph2_comp_composition.values()),
                                    graph2_ves_composition,
                                    self_edge_cargo_2,
                                    res2
                                )

                                # Remove empty affordances
                                pred_op1 = [item for item in pred_op1 if len(item[2]) > 0]
                                pred_op2 = [item for item in pred_op2 if len(item[2]) > 0]

                                # Align label namespaces between the two graphs
                                corresponding_keys1 = find_corresponding_keys(res[0], res1)
                                corresponding_keys2 = find_corresponding_keys(res[1], res2)

                                C1 = replace_tuples_with_keys(pred_op1, corresponding_keys1)
                                C2 = replace_tuples_with_keys(pred_op2, corresponding_keys2)

                                # Test whether predicted affordances are preserved
                                pred_test = check_intersection(C1, C2)

                                tests.append(pred_test)
                                p_res.append((res, pred_test))

                            # At least one consistent affordance-preserving mapping
                            if any(tests):
                                predictability = True
                            else:
                                predictability = False

                        # If graph_1 has no predicted affordances,
                        # transition is trivially allowed
                        elif x is False:
                            for res in result:
                                p_res.append((res, True))

                        # Record all predictability-consistent transitions
                        if predictability is True:
                            for p_ in p_res:
                                if p_[1] is True:
                                    all_possible_trans.append(
                                        (
                                            (graph1[0], graph1[1], p_[0][0]),
                                            (graph2[0], graph2[1], p_[0][1])
                                        )
                                    )

    return all_possible_trans



                  
if __name__ == '__main__':
    
    
   
    pool = multiprocessing.Pool(processes=6)

   
    inputs = #molecular_transitions_list that is to be filtered

    results = pool.map(get_trans, inputs)


    filename = "affordance_selected_transitions.pkl"
    outfile = open(path+filename,'wb')
    pickle.dump(results,outfile)
    outfile.close()
    
  