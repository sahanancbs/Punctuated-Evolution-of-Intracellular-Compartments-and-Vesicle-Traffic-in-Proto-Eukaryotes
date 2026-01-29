
# NOTE:
# The graphs constructed here correspond to an *unregulated fusion model*.
# Starting from the v-SNARE–activator model graphs, we explicitly remove
# activator regulation by enforcing that the activator is always identical
# to the v-SNARE cargo type, or equivalently, that the activator cargo is
# constitutively present on every vesicle.
#
# Operationally, this is implemented by restricting VAT combinations to those
# with activator index == 8, which represents a cargo type that is always
# present on the vesicle. Graphs are retained only if all vesicles admit
# consistent fusion solutions under this constraint.
#
# The resulting set `unregulated_model_graphs` therefore represents graph
# topologies that remain viable when fusion regulation by a distinct
# activator is removed.


import os
import pickle

path=


filename = 'final_compositions_after_removing_redundant_comps_15_06.pkl'

infile = open(path+filename,'rb')
dic_f = pickle.load(infile)
infile.close()
all_graph_keys=list(dic_f.keys())
##########


def check_vat_solutions(vesicle_composition, combined_ints, comps, list_of_compartment_compositions):
    """
    Check whether a given set of V–A–T combinations provides a consistent
    fusion solution for a single vesicle.

    A solution is CONSISTENT if:
    - v-SNARE and activator cargos are present on the vesicle
    - t-SNARE cargo is present on at least one fusion-compatible compartment
    - every compartment that the vesicle fuses to is covered by at least one
      valid V–A–T combination

    Parameters
    ----------
    vesicle_composition : list
        Binary vector encoding cargos present on the vesicle.

    combined_ints : list of tuples
        Candidate (V, A, T) cargo-type combinations.

    comps : list
        Compartments that this vesicle fuses to.

    list_of_compartment_compositions : dict
        Mapping: compartment → binary cargo composition.
    """

    # ------------------------------------------------------------
    # Build a dictionary of cargos present on each fusion compartment
    # ------------------------------------------------------------
    l_o_c_c = {}                                              # {compartment: [cargo indices]}
    keys_list = list(list_of_compartment_compositions.keys()) # all compartments in the graph
    
    for i in keys_list:
        j = list_of_compartment_compositions[i]
        c = 0
        new_value = []
        
        if i in comps:                                        # only consider fusion compartments
            for k in j:
                c = c + 1                                     # cargo index (1-based)
                if k == 1:                                    # cargo present on compartment
                    new_value.append(c)
            l_o_c_c[i] = new_value[:]                         # cargos on this fusion compartment
       
    # ------------------------------------------------------------
    # Extract cargos present on the vesicle
    # ------------------------------------------------------------
    vesicle_comp = []
    c = 0
    for i in vesicle_composition:
        c = c + 1
        if i == 1:
            vesicle_comp.append(c)                            # cargos present on vesicle
  
    comps_covered = []    
    z_ = []                                                   # valid V–A–T combinations
    
    # ------------------------------------------------------------
    # Check each candidate V–A–T combination
    # ------------------------------------------------------------
    for i in combined_ints:
       
        v_snare, v_snare_a = i[0], i[1]
        t_snare = i[2]
        
        # v-SNARE and activator must both be present on the vesicle
        if v_snare in vesicle_comp and v_snare_a in vesicle_comp:
            
            d_ = list(l_o_c_c.values())                        # cargos on fusion compartments
            flag = 0
            
            # t-SNARE must be present on at least one fusion compartment
            for p in d_:
                if t_snare in p:
                    flag = 1
            
            if flag == 1:
                z_.append(i)                                  # valid VAT combination
                
            # Track which compartments are covered by this t-SNARE
            cc = [k for k, v in l_o_c_c.items() if t_snare in v]
            comps_covered = comps_covered + cc
    
    # ------------------------------------------------------------
    # Check whether all fusion compartments are covered
    # ------------------------------------------------------------
    comps.sort()
    comps_covered = list(set(comps_covered))
    comps_covered.sort()
   
    if comps_covered == comps:
        return z_, 'consistent'
    else:
        z_ = []
        return z_, 'inconsistent'
    
    
def get_vesicle_fusions(edge_list, chosen_coat_label):
    """
    Construct a mapping from vesicle identity to the compartments
    it is allowed to fuse with.

    Vesicles are identified by:
        (coat, source_compartment)

    Parameters
    ----------
    edge_list : list of tuples
        Directed edges of the graph (source, target).

    chosen_coat_label : list
        Coat assigned to each edge, aligned with edge_list.

    Returns
    -------
    vesicle_fusions : dict
        {(coat, source): [target compartments]}
    """

    vesicle_fusions = {}
    c = 0

    for i in edge_list:
        source = i[0]
        coat = chosen_coat_label[c]
        target = [i[1]]

        # Aggregate all fusion targets for vesicles of the same (coat, source)
        if (coat, source) in vesicle_fusions.keys():
            target_list = vesicle_fusions[(coat, source)] + target
            vesicle_fusions[(coat, source)] = target_list[:]
        else:
            vesicle_fusions[(coat, source)] = target[:]

        c = c + 1

    return vesicle_fusions


def check_vat_solutions(vesicle_composition, combined_ints, comps, list_of_compartment_compositions):
    """
    Check whether a given set of V–A–T combinations provides a consistent
    fusion solution for a single vesicle.

    A solution is CONSISTENT if:
    - v-SNARE and activator cargos are present on the vesicle
    - t-SNARE cargo is present on at least one fusion-compatible compartment
    - every compartment that the vesicle fuses to is covered by at least one
      valid V–A–T combination

    Parameters
    ----------
    vesicle_composition : list
        Binary vector encoding cargos present on the vesicle.

    combined_ints : list of tuples
        Candidate (V, A, T) cargo-type combinations.

    comps : list
        Compartments that this vesicle fuses to.

    list_of_compartment_compositions : dict
        Mapping: compartment → binary cargo composition.
    """

    # ------------------------------------------------------------
    # Build a dictionary of cargos present on each fusion compartment
    # ------------------------------------------------------------
    l_o_c_c = {}                                              # {compartment: [cargo indices]}
    keys_list = list(list_of_compartment_compositions.keys()) # all compartments in the graph
    
    for i in keys_list:
        j = list_of_compartment_compositions[i]
        c = 0
        new_value = []
        
        if i in comps:                                        # only consider fusion compartments
            for k in j:
                c = c + 1                                     # cargo index (1-based)
                if k == 1:                                    # cargo present on compartment
                    new_value.append(c)
            l_o_c_c[i] = new_value[:]                         # cargos on this fusion compartment
       
    # ------------------------------------------------------------
    # Extract cargos present on the vesicle
    # ------------------------------------------------------------
    vesicle_comp = []
    c = 0
    for i in vesicle_composition:
        c = c + 1
        if i == 1:
            vesicle_comp.append(c)                            # cargos present on vesicle
  
    comps_covered = []    
    z_ = []                                                   # valid V–A–T combinations
    
    # ------------------------------------------------------------
    # Check each candidate V–A–T combination
    # ------------------------------------------------------------
    for i in combined_ints:
       
        v_snare, v_snare_a = i[0], i[1]
        t_snare = i[2]
        
        # v-SNARE and activator must both be present on the vesicle
        if v_snare in vesicle_comp and v_snare_a in vesicle_comp:
            
            d_ = list(l_o_c_c.values())                        # cargos on fusion compartments
            flag = 0
            
            # t-SNARE must be present on at least one fusion compartment
            for p in d_:
                if t_snare in p:
                    flag = 1
            
            if flag == 1:
                z_.append(i)                                  # valid VAT combination
                
            # Track which compartments are covered by this t-SNARE
            cc = [k for k, v in l_o_c_c.items() if t_snare in v]
            comps_covered = comps_covered + cc
    
    # ------------------------------------------------------------
    # Check whether all fusion compartments are covered
    # ------------------------------------------------------------
    comps.sort()
    comps_covered = list(set(comps_covered))
    comps_covered.sort()
   
    if comps_covered == comps:
        return z_, 'consistent'
    else:
        z_ = []
        return z_, 'inconsistent'
    
    
def get_vesicle_fusions(edge_list, chosen_coat_label):
    """
    Construct a mapping from vesicle identity to the compartments
    it is allowed to fuse with.

    Vesicles are identified by:
        (coat, source_compartment)

    Parameters
    ----------
    edge_list : list of tuples
        Directed edges of the graph (source, target).

    chosen_coat_label : list
        Coat assigned to each edge, aligned with edge_list.

    Returns
    -------
    vesicle_fusions : dict
        {(coat, source): [target compartments]}
    """

    vesicle_fusions = {}
    c = 0

    for i in edge_list:
        source = i[0]
        coat = chosen_coat_label[c]
        target = [i[1]]

        # Aggregate all fusion targets for vesicles of the same (coat, source)
        if (coat, source) in vesicle_fusions.keys():
            target_list = vesicle_fusions[(coat, source)] + target
            vesicle_fusions[(coat, source)] = target_list[:]
        else:
            vesicle_fusions[(coat, source)] = target[:]

        c = c + 1

    return vesicle_fusions




####################



# Dictionary to store the filtered / constrained version of the original graph dictionary
graph_dictionary_new_all = {}

# Iterate over all graph topologies
for i in all_graph_keys:
    # Retrieve the original VAT solutions dictionary for this graph
    dictionary = graph_dictionary_all[tuple(i)]
    
    # Retrieve compartment and vesicle compositions for this graph
    compositions = dic_f[tuple(i)]
    
    # This will store valid labels for the current graph
    new_dictionary = {}
    
    # Flag to check whether at least one valid labeling exists for this graph
    test = 0

    # Iterate over all labels (coat assignments + compartment identities)
    for j in list(compositions.keys()):
        
        # Extract VAT solutions associated with this label
        vat = dictionary[j][1]                  # vat: vesicle → list of VAT combinations
        vats = list(vat.keys())                 # list of vesicles
        
        # Build a new VAT dictionary after filtering
        new_vat = {}
        for ves in vats:
            # Retain only those VAT combinations where the activator cargo index equals 8
            # (i.e., imposing an additional molecular constraint)
            new_vats = [tup for tup in vat[ves] if tup[1] == 8]
            new_vat[ves] = new_vats
        
        # Flag counting how many vesicles admit a consistent VAT solution
        flag = 0
        
        # Determine vesicle → fusion compartment mapping from graph topology and coat labels
        vesicle_fusions = get_vesicle_fusions(i, j[1])
        
        # Extract molecular compositions
        list_of_compartment_compositions = compositions[j][0]
        list_of_vesicle_compositions = compositions[j][1]
        
        # Check consistency for each vesicle independently
        for z in list(list_of_vesicle_compositions.keys()):
            ves_composition = list_of_vesicle_compositions[z]  # cargos on vesicle z
            comps = vesicle_fusions[z]                          # compartments vesicle z fuses to
            cargo_combs = new_vat[ves]                           # filtered VAT combinations
            
            # Check whether filtered VATs form a consistent solution
            x, y = check_vat_solutions(
                ves_composition,
                cargo_combs,
                comps,
                list_of_compartment_compositions
            )

            # Count vesicles for which the solution remains consistent
            if y == 'consistent':
                flag = flag + 1
        
        # If *all* vesicles admit a consistent solution under the filtered VATs
        if flag == len(list(list_of_vesicle_compositions.keys())):
            # Store the reduced VAT dictionary for this label
            new_dictionary_value = (dictionary[j][0], new_vat)
            new_dictionary[j] = new_dictionary_value
            test = 1
            
    # If at least one valid labeling exists, retain this graph
    if test == 1:
        graph_dictionary_new_all[tuple(i)] = new_dictionary

# List of graph topologies that remain valid under the unregulated model
unregulated_model_graphs = list(graph_dictionary_new_all.keys())




############