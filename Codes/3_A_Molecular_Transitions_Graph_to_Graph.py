# -*- coding: utf-8 -*-
"""
Created on Tue Jan 27 08:14:58 2026

@author: Sahana
"""

# =============================================================================
# PURPOSE
# =============================================================================
# This script analyzes *pairwise transitions between graph solutions* and classifies
# whether two labeled graph states are related by:
#
#   - no change (ng / bistable),
#   - a single-step mutation (VAT or recruiter),
#   - a single-step deletion,
#   - or a mutation–deletion transition.
#

#

#   mutation–deletion transitions.
#
# The analysis is parallelized using multiprocessing.
# =============================================================================


import os
import pickle
import multiprocessing


# =============================================================================
# Load precomputed graph solutions and covers
# =============================================================================

path = ##enter path

# Final graph compositions after removing all redundancies
filename = 'final_compositions_after_removing_redundant_comps_15_06.pkl'
with open(os.path.join(path, filename), 'rb') as infile:
    dict_f = pickle.load(infile)

# Graph → cover dictionaries (split across files for memory and parallel execution)


with open(os.path.join(path, 'graphs_and_covers_2_new.pkl'), 'rb') as infile:
    graphs_and_covers_2 = pickle.load(infile)

with open(os.path.join(path, 'graphs_and_covers_3_f.pkl'), 'rb') as infile:
    graphs_and_covers_3 = pickle.load(infile)

with open(os.path.join(path, 'graphs_and_covers_4_new.pkl'), 'rb') as infile:
    graphs_and_covers_4 = pickle.load(infile)


# =============================================================================
# Merge all graph → cover dictionaries into a single lookup table
# =============================================================================

graphs_and_covers = {}
graphs_and_covers.update(graphs_and_covers_2)
graphs_and_covers.update(graphs_and_covers_3)
graphs_and_covers.update(graphs_and_covers_4)

# Canonical list of all graph topologies
all_keys = list(dict_f.keys())


# =============================================================================
# Helper functions
# =============================================================================

def intersection(lst1, lst2):
    """
    Compute the intersection of two lists.

    This function is used throughout the transition analysis to test
    whether a given VAT component or recruiter column lies entirely
    within a forbidden or unreachable set.

    Parameters
    ----------
    lst1, lst2 : list
        Lists of elements (typically cargo indices or recruiter indices).

    Returns
    -------
    list
        Elements common to both lists.
    """
    lst3 = [value for value in lst1 if value in lst2]
    return lst3

def tuples_to_binary(set_of_tuples):
    """
    Convert a set of VAT tuples into binary strings.

    Each VAT is a triple (V, A, T), where each entry ranges from 1–8
    for the three-coat system. Each entry is encoded as a 3-bit binary
    number, and the three are concatenated into a 9-bit string.

    This representation places VATs as nodes on a 9-dimensional
    hypercube and allows mutation detection via Hamming distance.

    Example
    -------
    (1, 2, 3) → '000001010'

    Parameters
    ----------
    set_of_tuples : iterable of tuples
        VAT triples.

    Returns
    -------
    list of str
        Binary representations of VATs.
    """
    binary_set = []
    for tup in set_of_tuples:
        binary_num = ''
        for i in range(3):
            # Subtract 1 to map cargo indices {1,…,8} → {0,…,7}
            binary_num += format(tup[i] - 1, '03b')
        binary_set.append(binary_num)
    return binary_set



def set_to_binary(set_):
    """
    Convert a set of tuples into binary strings.

    This function is functionally identical to `tuples_to_binary` and
    is retained for semantic clarity in different parts of the code,
    where the input is explicitly a set rather than a list.

    Parameters
    ----------
    set_ : iterable of tuples
        Tuple elements to be encoded.

    Returns
    -------
    list of str
        Binary encodings of the tuples.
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
    Check whether two sets of VATs differ by a single mutation.

    This function compares all VATs in `binary_set1` against all VATs
    in `binary_set2` and checks whether any pair differs by exactly
    one bit in their 9-bit binary encoding.

    A Hamming distance of 1 corresponds to a single-point mutation
    in VAT space and is interpreted as a single-step VAT mutation.

    Parameters
    ----------
    binary_set1, binary_set2 : list of str
        Lists of 9-bit binary strings.

    Returns
    -------
    int
        1 if a single-bit difference is found, else 0.
    """
    for binary_num1 in binary_set1:
        for binary_num2 in binary_set2:
            num_of_diff_bits = 0
            for i in range(9):
                if binary_num1[i] != binary_num2[i]:
                    num_of_diff_bits += 1
            if num_of_diff_bits == 1:
                return 1
    return 0

def number_to_binary(num):
    """
    Convert a single recruiter or cargo index into binary.

    Used for recruiter mutation detection, where each recruiter
    index (1–8 for three coats) is embedded in a 3-bit hypercube.

    Parameters
    ----------
    num : int
        Recruiter or cargo index (1-based).

    Returns
    -------
    str
        3-bit binary representation.
    """
    binary_str = format(num - 1, '03b')
    return binary_str


def check_binary_for_sets(set1, set2):
    """
    Check whether two sets of recruiter indices differ by a single mutation.

    This function is analogous to `check_binary_sets`, but operates on
    single indices (3-bit space) rather than full VAT triples (9-bit space).

    A single differing bit corresponds to a minimal recruiter mutation.

    Parameters
    ----------
    set1, set2 : iterable of int
        Sets of recruiter indices.

    Returns
    -------
    int
        1 if a single-bit difference is detected, else 0.
    """
    for num1 in set1:
        binary_num1 = number_to_binary(num1)
        for num2 in set2:
            binary_num2 = number_to_binary(num2)
            num_of_diff_bits = 0
            for i in range(3):
                if binary_num1[i] != binary_num2[i]:
                    num_of_diff_bits += 1
            if num_of_diff_bits == 1:
                return 1
    return 0



def get_gofa_ng(g):
    """
    Classify the relationship between two labeled graph solutions.

    Given a pair of graphs and their specific coat labels:
        g = (graph_1, label_1, graph_2, label_2)

    this function determines whether the pair is related by:
        - no change (ng / bistable),
        - a single-step mutation (VAT or recruiter),
        - a single-step deletion,
        - or a mutation/deletion transition.

    The classification is based on comparing:
        - VAT covers,
        - recruiter covers,
        - forbidden regions,
        - unreachable regions,
    using both set containment and single-bit (hypercube) adjacency tests.
    """

    # Graphs-one-flip-away: single-step transitions (mutation or deletion)
    gofa = []

    # No-change / bistable transitions
    ng = []

    # Explicit mutation-only transitions
    just_mutations = []

    # Explicit deletion-only transitions
    just_deletions = []

    # Unpack the input tuple explicitly (loop used for symmetry with outer code)
    for graph_1 in [g[0]]:

        # Retrieve all precomputed information for graph_1
        labels_and_everything_1 = graphs_and_covers[tuple(graph_1)]

        for label_1 in [g[1]]:

            # all_list_1 stores:
            # [0] irreducible VAT covers
            # [1] VAT covers
            # [2] forbidden VATs
            # [3] unreachable VATs
            # [4] recruiter covers
            # [5] forbidden recruiters
            # [6] unreachable recruiters
            all_list_1 = labels_and_everything_1[label_1]

            vat_cover_1 = all_list_1[1]              #Here Cover = set of VAT/ CR modules that satisfy all fusions/budding in the graph
            recruiter_cover_1 = all_list_1[4]

            forbidden_vat_1 = all_list_1[2]
            unreachable_vat_1 = all_list_1[3]

            forbidden_rec_1 = all_list_1[5]

            # Compare against graph_2
            for graph_2 in [g[2]]:

                labels_and_everything_2 = graphs_and_covers[tuple(graph_2)]

                for label_2 in [g[3]]:

                    # Flags tracking mutation vs deletion
                    just_mutation_vat = 0
                    just_mutation_rec = 0
                    just_deletion_vat = 0
                    just_deletion_rec = 0

                    all_list_2 = labels_and_everything_2[label_2]

                    vat_cover_2 = all_list_2[1]
                    recruiter_cover_2 = all_list_2[4]

                    forbidden_vat_2 = all_list_2[2]
                    unreachable_vat_2 = all_list_2[3]

                    forbidden_rec_2 = all_list_2[5]
                    unreachable_rec_2 = all_list_2[6]

                    # ---------------- VAT: graph_2 → graph_1 ---------------- #

                    vat2_1 = 0
                    vat2_1_covers = []

                    for vat2 in vat_cover_2:
                        j_ = []
                        vat_flips2 = 0

                        # Check each connected component of the VAT cover
                        for j in vat2:

                            # Component fully forbidden in graph_1
                            check_1 = intersection(forbidden_vat_1, j)
                            check_2 = intersection(unreachable_vat_1, j)

                            if len(check_1) == len(j):
                                j_.append(tuple(check_1))
                                vat_flips2 += 1

                        # At most one forbidden component → candidate mutation/deletion
                        if vat_flips2 == 1:
                            vat2_1 = 1
                            vat2_1_covers.append((vat2, j_))

                        # No forbidden components → neutral, stop checking
                        if vat_flips2 == 0:
                            break

                    # ---------------- VAT: graph_1 → graph_2 ---------------- #

                    vat1_1 = 0
                    vat1_1_covers = []
                    del_status = 0

                    for vat1 in vat_cover_1:
                        vat_flips1 = 0
                        unreachable_vat1 = 0
                        j_ = []

                        for j in vat1:
                            check_1 = intersection(forbidden_vat_2, j)
                            check_2 = intersection(unreachable_vat_2, j)

                            if len(check_1) == len(j):
                                j_.append(tuple(check_1))
                                vat_flips1 += 1

                            # Entire component unreachable → deletion candidate
                            if len(check_2) == len(j):
                                unreachable_vat1 = 1

                        if vat_flips1 == 1:
                            vat1_1 = 1
                            vat1_1_covers.append((vat1, j_))

                        if vat_flips1 == 1 and unreachable_vat1 == 1:
                            del_status = 1

                        if vat_flips1 == 0:
                            break

                    # ---------------- VAT classification ---------------- #

                    if (vat_flips1, vat_flips2) != (0, 0):

                        # Asymmetric forbidden overlap
                        if vat2_1 == 1 and vat_flips1 == 0:
                            vat_flips2 = 1
                            vat_flips1 = 0

                        elif vat_flips2 == 0 and vat1_1 == 1:
                            vat_flips2 = 0
                            vat_flips1 = 1
                            if del_status == 1:
                                just_deletion_vat = 1

                        else:
                            # Symmetric forbidden overlap → check adjacency in VAT hypercube
                            x = 0
                            for i in vat1_1_covers:
                                for j in vat2_1_covers:
                                    f1 = set(i[1][0])
                                    f2 = set(j[1][0])

                                    binary_set1 = set(tuples_to_binary(f1))
                                    binary_set2 = set(tuples_to_binary(f2))

                                    x = check_binary_sets(binary_set1, binary_set2)
                                    if x == 1:
                                        break
                                if x == 1:
                                    break

                            if x == 1:
                                vat_flips1 = 1
                                vat_flips2 = 1
                                just_mutation_vat = 1
                            else:
                                vat_flips1 = 2
                                vat_flips2 = 2

                    # ---------------- Recruiter analysis (analogous logic) ---------------- #

                    rec2_1 = 0
                    rec2_1_covers = []

                    for rec2 in recruiter_cover_2:
                        rec_flips2 = 0
                        allowed_rec2 = 1
                        j_ = []

                        for c, j in enumerate(rec2):
                            coat = j[0]
                            rec2_coat_j = list(j[1])
                            forb = forbidden_rec_1[coat]

                            check_1 = intersection(rec2_coat_j, forb)
                            if len(check_1) > 0:
                                rec_flips2 += 1
                                j_.append((check_1, coat))
                            if len(check_1) > 1:
                                allowed_rec2 = 0

                        if rec_flips2 == 0:
                            break

                        if rec_flips2 == 1 and allowed_rec2 == 1:
                            rec2_1 = 1
                            rec2_1_covers.append((rec2, j_))

                    rec1_1 = 0
                    rec1_1_covers = []
                    del_status_rec = 0

                    for rec1 in recruiter_cover_1:
                        rec_flips1 = 0
                        allowed_rec1 = 1
                        j_ = []
                        del_sub_status = 0

                        for c, j in enumerate(rec1):
                            coat = j[0]
                            rec2_coat_j = list(j[1])

                            forb = forbidden_rec_2[coat]
                            un2 = unreachable_rec_2[c]

                            check_1 = intersection(rec2_coat_j, forb)
                            check_2 = intersection(rec2_coat_j, un2)

                            if len(check_1) > 0:
                                rec_flips1 += 1
                                j_.append((check_1, coat))
                            if len(check_1) > 1:
                                allowed_rec1 = 0
                            if len(check_2) == len(rec2_coat_j):
                                del_sub_status = 1

                        if rec_flips1 == 0:
                            break

                        if rec_flips1 == 1 and allowed_rec1 == 1:
                            rec1_1 = 1
                            rec1_1_covers.append((rec1, j_))
                            if del_sub_status == 1:
                                del_status_rec = 1

                    if (rec_flips1, rec_flips2) != (0, 0):
                        if rec2_1 == 1 and rec_flips1 == 0:
                            rec_flips2 = 1
                            rec_flips1 = 0
                        elif rec_flips2 == 0 and rec1_1 == 1:
                            rec_flips2 = 0
                            rec_flips1 = 1
                            if del_status_rec == 1:
                                just_deletion_rec = 1
                        else:
                            x = 0
                            for i in rec1_1_covers:
                                for j in rec2_1_covers:
                                    m1 = i[1][0][1]
                                    m2 = j[1][0][1]
                                    f1 = {i[1][0][0][0]}
                                    f2 = {j[1][0][0][0]}
                                    if m1 == m2:
                                        x = check_binary_for_sets(f1, f2)
                                    if x == 1:
                                        break
                                if x == 1:
                                    break

                            if x == 1:
                                rec_flips1 = 1
                                rec_flips2 = 1
                                just_mutation_rec = 1
                            else:
                                rec_flips1 = 2
                                rec_flips2 = 2

                    # ---------------- Final classification ---------------- #

                    n1 = max(vat_flips1, vat_flips2)
                    n2 = max(rec_flips1, rec_flips2)
                    n3 = n1 + n2

                    if n3 == 1:
                        event = "vat" if n1 == 1 else "rec"
                        gofa.append(((graph_1, label_1, graph_2, label_2), event))
                        # NOTE:
                        #   `gofa` contains *all non-bistable transitions*.
                        #   Removing `just_mutations` and `just_deletions` from `gofa` yields list of mutation/deletiontransitions

                        if just_mutation_vat or just_mutation_rec:
                            just_mutations.append(((graph_1, label_1, graph_2, label_2), event))
                        elif just_deletion_vat or just_deletion_rec:
                            just_deletions.append(((graph_1, label_1, graph_2, label_2), event))

                    if (vat_flips1, vat_flips2, rec_flips1, rec_flips2) == (0, 0, 0, 0):
                        ng.append((graph_1, label_1, graph_2, label_2))

    return (ng, gofa, just_mutations, just_deletions)


if __name__ == '__main__':
    
    
   
    pool = multiprocessing.Pool(processes=6)

   
    inputs = #all_keys                            #Enter the graph name - keys corresponding to the graph compartment to be tested , eg two_comp_3_coat_keys / three_comp_3_coat_keys / four_comp_3_coat_keys 

    results = pool.map(get_gofa_ng, inputs)


    filename = 'transitions.pkl'  
    outfile = open(path+filename,'wb')
    pickle.dump(results,outfile)
    outfile.close()
    
   