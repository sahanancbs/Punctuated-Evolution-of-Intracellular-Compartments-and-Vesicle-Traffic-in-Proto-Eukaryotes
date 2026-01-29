


'''
Identifying required, forbidden, neutral modules and irreducible solutions for each graph:
    
    
Fusion and non-fusion matrices-

For each graph and labeling:

Rows correspond to vesicle–compartment interaction pairs.

Fusion rows represent vesicle–compartment pairs that are topologically allowed.

Non-fusion rows represent vesicle–compartment pairs that must not fuse.

Columns correspond to all possible V–A–T modules
(
2^3×2^3×2^3

=512 VAT modules).

A matrix entry is 1 if that V–A–T module enables fusion for that specific vesicle–compartment pair, and 0 otherwise.

This yields two matrices:

a fusion matrix (required interactions),

a non-fusion matrix (forbidden interactions).

A module (column) is:

forbidden if it appears with value 1 in any non-fusion row,

required if it appears with value 1 in at least one fusion row and never in non-fusion rows.

Column reduction and equivalence

Many V–A–T modules induce identical fusion behavior across all rows.
The code therefore:

Groups identical columns into equivalence classes (“meta-columns”).

Retains only unique column patterns for downstream analysis.

This reduces the combinatorial search space without losing functional information.

Irreducible covers

Using the reduced fusion matrix, the code performs a brute-force search over column subsets to identify irreducible covers:

A cover is a set of modules whose union satisfies all required fusion rows.

A cover is irreducible if no proper subset also satisfies all fusion constraints.

Each irreducible cover represents a minimal molecular solution capable of supporting all required vesicle fusions while avoiding forbidden ones.

Connectivity and reachability analysis

To further constrain solutions, the code analyzes:

VAT space connectivity (V–A–T hypercube) after removing forbidden modules,

Recruiter space connectivity (per coat) in recruiter hypercubes.

This identifies:

unreachable but forbidden modules,

fragmentation of solution space,

structural constraints on mutational accessibility.

'''

import networkx as nx
import numpy as np
import itertools
import pandas as pd

import pickle



path= #enter path


filename = 'GRAPH_DICTIONARY_2_comp_3_coats_new.pkl'
infile = open(path+filename,'rb')
two_comp_3_coat_dictionary = pickle.load(infile)
infile.close()

filename = 'three_comp_3_coat_dictionary_f.pkl'
infile = open(path+filename,'rb')
three_comp_3_coat_dictionary = pickle.load(infile)
infile.close()

filename = 'GRAPH_DICTIONARY_4_comp_3_coats.pkl'
infile = open(path+filename,'rb')
four_comp_3_coat_dictionary = pickle.load(infile)
infile.close()



final_modules={}


final_modules.update(two_comp_3_coat_dictionary)

final_modules.update(three_comp_3_coat_dictionary)

final_modules.update(four_comp_3_coat_compositions)



filename = 'final_compositions_after_removing_redundant_comps_15_06.pkl'
infile = open(os.path.join(path, filename),'rb')
final_compositions= pickle.load(infile)
infile.close()
all_keys=list(final_compositions.keys())



### All possible V–A–T combinations.
# For 3 coats there are 2^3 = 8 cargo types, encoded as binary strings:
#   000 → cargo type 1
#   001 → cargo type 2
#   ...
#   111 → cargo type 8
#
# A vesicle–target interaction is described by a triple:
#   (V, A, T)
# where:
#   V = v-SNARE cargo type
#   A = v-SNARE activator cargo type
#   T = t-SNARE cargo type
#
# Each entry is indexed from 1 to 2^n (not from 0) for consistency
# with downstream dictionary indexing.

def get_list_of_all_vats(no_of_coats):
    """
    Generate the full space of possible (V, A, T) cargo-type combinations.

    Parameters
    ----------
    no_of_coats : int
        Number of coats in the system (n).
        This defines 2^n possible cargo types.

    Returns
    -------
    all_vats : list of tuples
        All possible (V, A, T) triples, where each entry runs
        from 1 to 2^n.
    """
    cargo_types = 2 ** no_of_coats

    all_vats = []
    for i in range(cargo_types):
        for j in range(cargo_types):
            for k in range(cargo_types):
                all_vats.append((i + 1, j + 1, k + 1))

    return all_vats


def get_vesicle_fusions(edge_list, chosen_coat_label):
    """
    Construct a mapping from vesicles to their allowed fusion targets.

    Each vesicle is uniquely identified by:
        (coat, source compartment)

    Parameters
    ----------
    edge_list : list of tuples
        Directed edges of the graph, where each edge is (source, target).

    chosen_coat_label : list
        Coat assigned to each edge, aligned with edge_list order.

    Returns
    -------
    vesicle_fusions : dict
        Keys   : (coat, source_compartment)
        Values : list of target compartments that vesicles of this type can fuse with
    """
    vesicle_fusions = {}
    c = 0

    for i in edge_list:
        source = i[0]
        coat   = chosen_coat_label[c]
        target = [i[1]]

        # Aggregate all targets reachable by vesicles
        # with the same (coat, source)
        if (coat, source) in vesicle_fusions:
            vesicle_fusions[(coat, source)] += target
        else:
            vesicle_fusions[(coat, source)] = target[:]

        c += 1

    return vesicle_fusions




def v_a_t_cargo_type_numbers(list_of_vesicle_compositions):
    """
    Generate index triples (V, A, T) based on the length
    of vesicle cargo vectors.

    This is a convenience function that infers the number
    of cargo types directly from the vesicle composition arrays.

    Parameters
    ----------
    list_of_vesicle_compositions : dict
        Maps vesicles → binary cargo vectors.

    Returns
    -------
    nums : list of tuples
        All possible (V, A, T) index triples.
    """
    vesicle = list(list_of_vesicle_compositions.keys())[0]
    v_len = len(list_of_vesicle_compositions[vesicle])

    v_snare      = range(v_len)
    v_snare_act  = range(v_len)
    t_snare      = range(v_len)

    nums = []
    for i in v_snare:
        for j in v_snare_act:
            for k in t_snare:
                nums.append((i + 1, j + 1, k + 1))

    return nums

def get_fusion_and_non_fusion_matrix(
    list_of_compartment_compositions,
    list_of_vesicle_compositions,
    vesicle_fusions,
    nums
):
    """
    Construct fusion and non-fusion matrices over all V–A–T combinations.

    Rows correspond to vesicle–compartment pairs.
    Columns correspond to V–A–T cargo triples.

    A matrix entry is 1 iff:
        V = 1, A = 1, T = 1
    for the given vesicle–compartment pair.

    Returns
    -------
    comp_fuse : np.ndarray
        Fusion-allowed matrix.

    comp_fuse_changed : np.ndarray
        Fusion matrix with columns removed if they also
        allow non-fusion events.

    list_of_zeros : list
        Column indices corresponding to cargo types
        that enable non-fusion interactions.
    """

    comp_list = list(list_of_compartment_compositions.keys())

    comp_fuse = []
    comp_no_fuse = []

    # Iterate over vesicles
    for z in list(list_of_vesicle_compositions.keys()):
        comp = vesicle_fusions[z]

        # Fusion events
        for j in comp:
            v_snare      = list_of_vesicle_compositions[z]
            v_snare_act  = list_of_vesicle_compositions[z]
            t_snare_comp = list_of_compartment_compositions[j]

            v_a_t = []
            for a in v_snare:
                for b in v_snare_act:
                    for c in t_snare_comp:
                        v_a_t.append(1 if (a, b, c) == (1, 1, 1) else 0)

            comp_fuse.append(v_a_t)

        # Non-fusion events (including self-fusion exclusion)
        other_comps = diff(comp_list, comp)
        for j in other_comps:
            v_snare      = list_of_vesicle_compositions[z]
            v_snare_act  = list_of_vesicle_compositions[z]
            t_snare_comp = list_of_compartment_compositions[j]

            v_a_t = []
            for a in v_snare:
                for b in v_snare_act:
                    for c in t_snare_comp:
                        v_a_t.append(1 if (a, b, c) == (1, 1, 1) else 0)

            comp_no_fuse.append(v_a_t)

    comp_fuse    = np.array(comp_fuse)
    comp_no_fuse = np.array(comp_no_fuse)

    # Identify cargo columns that appear in non-fusion cases
    list_of_zeros = []
    if comp_no_fuse.shape[0] > 0:
        for i in range(comp_no_fuse.shape[1]):
            if np.count_nonzero(comp_no_fuse[:, i]) > 0:
                list_of_zeros.append(i)

    # Remove columns that allow both fusion and non-fusion
    comp_fuse_changed = comp_fuse.copy()
    for i in range(comp_fuse.shape[1]):
        if np.count_nonzero(comp_fuse[:, i]) > 0:
            if comp_no_fuse.shape[0] > 0:
                if np.count_nonzero(comp_no_fuse[:, i]) > 0:
                    comp_fuse_changed[:, i] = 0

    return comp_fuse, comp_fuse_changed, list_of_zeros




def duplicate_columns(data, minoccur=2):
    """
    Identify groups of identical columns in a 2D array.

    Parameters
    ----------
    data : np.ndarray
        Fusion matrix with rows = fusion events
        and columns = V–A–T cargo combinations.

    minoccur : int
        Minimum number of identical columns required
        to be considered a duplicate group.

    Returns
    -------
    result : list of lists
        Each sublist contains indices of columns
        that are exactly identical.
    """
    ind = np.lexsort(data)  # lexicographically sort columns
    diff = np.any(data.T[ind[1:]] != data.T[ind[:-1]], axis=1)
    edges = np.where(diff)[0] + 1
    result = np.split(ind, edges)

    # Retain only true duplicates
    result = [group for group in result if len(group) >= minoccur]
    return result



def array_indices_df_indices(fusion_mat_duplicates, df_indices):
    """
    Convert array-based column indices into DataFrame column labels.

    Parameters
    ----------
    fusion_mat_duplicates : list of lists
        Column indices grouped by identity.

    df_indices : list
        Original DataFrame column labels.

    Returns
    -------
    new_fusion_mat_duplicates : list of lists
        Duplicate column groups expressed in original labels.
    """
    new_fusion_mat_duplicates = []
    for i in fusion_mat_duplicates:
        new = []
        for j in i:
            new.append(df_indices[j])
        new_fusion_mat_duplicates.append(new)

    return new_fusion_mat_duplicates



def subtract_lists(lista, listb):
    """
    Return elements in listb that are not in lista.
    """
    diff = []
    for i in listb:
        if i not in lista:
            diff.append(i)
    return diff


def intersection(lst1, lst2):
    """
    Return intersection of two lists.
    """
    lst3 = [value for value in lst1 if value in lst2]
    return lst3


def column_indices_to_vats(I, dup_columns):
    """
    Convert column indices into corresponding (V, A, T) cargo triples.

    Parameters
    ----------
    I : list
        List of all V–A–T combinations.

    dup_columns : list of lists
        Column index groups.

    Returns
    -------
    new_dup_columns : list of lists
        Same groups expressed as V–A–T triples.
    """
    new_dup_columns = []
    for i in dup_columns:
        new = []
        for j in i:
            new.append(I[j])
        new_dup_columns.append(new)

    return new_dup_columns



def find_irreducible_covers(non_identical_columns):
    """
    Find minimal column subsets that collectively cover all rows.

    A cover is irreducible if:
    - It spans all fusion rows
    - No proper subset of it does

    Parameters
    ----------
    non_identical_columns : pd.DataFrame
        Fusion matrix with duplicate columns removed.

    Returns
    -------
    irreducible_covers : list of tuples
        Column index sets representing minimal covers.
    """
    cols = list(non_identical_columns.columns)
    row_len = non_identical_columns.shape[0]

    permute_len = min(len(cols), row_len)

    # Enumerate all column combinations
    possible_covers = []
    for i in range(1, permute_len + 1):
        possible_covers += list(itertools.combinations(cols, i))

    irreducible_covers = []
    for i in possible_covers:
        allowed = 1

        # Enforce irreducibility
        for l in irreducible_covers:
            if set(l).issubset(i):
                allowed = 0
                break

        if allowed:
            column_list = [list(non_identical_columns[j]) for j in i]

            # Check if all rows are covered
            addition_of_rows = []
            for k in range(len(column_list[0])):
                if sum(z[k] for z in column_list) > 0:
                    addition_of_rows.append(1)
                else:
                    addition_of_rows.append(0)

            if addition_of_rows.count(0) < 1:
                irreducible_covers.append(i)

    return irreducible_covers

def non_identical_meta_columns(column_no, meta_columns):
    """
    Return the meta-column group containing a given column.
    """
    for i in meta_columns:
        if column_no in i:
            return i


def get_all_irreducible_covers(I, vat_all_covers):
    """
    Compute all irreducible fusion covers and map them
    back to original V–A–T cargo combinations.

    Parameters
    ----------
    I : list
        All V–A–T combinations.

    vat_all_covers : np.ndarray
        Fusion matrix.

    Returns
    -------
    irreducible_covers : list
        Minimal covers in column index space.

    irreducible_cover_column_names : list
        Same covers expressed as V–A–T triples.
    """
    DF = pd.DataFrame(vat_all_covers)

    # Remove columns with no fusion
    df = DF.loc[:, (DF != 0).any(axis=0)]

    fusion_mat = df.to_numpy()
    fusion_mat_columns = list(range(fusion_mat.shape[1]))
    df_indices = list(df.columns)

    # Identify duplicate columns
    B = duplicate_columns(fusion_mat)

    fusion_mat_duplicates = [z.tolist() for z in B]

    # Ensure singleton columns are retained
    flat_list = [item for sublist in fusion_mat_duplicates for item in sublist]
    diff_list = subtract_lists(flat_list, fusion_mat_columns)
    for l in diff_list:
        fusion_mat_duplicates.append([l])

    # Build meta-columns
    meta_columns = array_indices_df_indices(fusion_mat_duplicates, df_indices)
    duplicated_vats = column_indices_to_vats(I, meta_columns)

    # Remove exact duplicates
    non_identical_columns = df.T.drop_duplicates().T

    irreducible_covers = find_irreducible_covers(non_identical_columns)

    # Map covers back to V–A–T labels
    irreducible_cover_column_names = []
    for ic in irreducible_covers:
        cover_name = []
        for ci in ic:
            mc = non_identical_meta_columns(ci, meta_columns)
            cn = tuple(I[m] for m in mc)
            cover_name.append(cn)
        irreducible_cover_column_names.append(cover_name)

    return irreducible_covers, irreducible_cover_column_names


def connected_components_coats(coat_rec_dic):

    # Binary encoding of recruiter cargo types for 3 coats (2^3 = 8 types)
    # Index 1 ↔ 000, ..., index 8 ↔ 111
    binary_numbers = [
        (0,0,0),(0,0,1),(0,1,0),(0,1,1),
        (1,0,0),(1,0,1),(1,1,0),(1,1,1)
    ]   # FOR THREE COATS ONLY

    # List of all recruiter cargo indices
    lor = [i for i in range(1, 9)]

    # Coat identities
    loc = ['a1', 'a2', 'a3']

    # Outputs collected across coats
    no_of_connected_components_of_coats = []
    connected_components_of_coats = []
    unreachable_forbidden_recruiters_of_coats = []
    forbidden_recs_of_coats = {}

    # Analyze recruiter space independently for each coat
    for coat in loc:
        
        # Recruiters allowed for this coat
        allowed_recs = coat_rec_dic[coat]

        # Recruiters forbidden for this coat
        forbidden_recs = subtract_lists(allowed_recs, lor)
        forbidden_recs_of_coats[coat] = forbidden_recs[:]

        # Build a 3D Boolean hypercube (nodes differ by one bit)
        n = 3
        G = nx.hypercube_graph(n)

        # Remove forbidden recruiter nodes from the hypercube
        list_of_forbidden_nodes = []
        for i in forbidden_recs:
            node = tuple(binary_numbers[i-1])
            list_of_forbidden_nodes.append(node)
            G.remove_node(node)

        # Identify connected components in the remaining (allowed) graph
        K = []
        for c in nx.connected_components(G):
            K.append(list(c))

        # Record number of connected components
        no_of_connected_components_of_coats.append(len(K))

        # Convert binary nodes back to recruiter indices (1–8)
        K_ = []
        for k in K:
            k_ = []
            for j in k:
                k_.append(binary_numbers.index(j) + 1)
            K_.append(k_)

        connected_components_of_coats.append(K_)

        # Identify forbidden recruiters that are adjacent to allowed ones
        G_ = nx.hypercube_graph(n)
        visited_forbidden = []

        # Only neighbors of the first (main) connected component are checked
        for i in K[0]:
            for j in G_.neighbors(i):
                if j in list_of_forbidden_nodes:
                    z = binary_numbers.index(j) + 1
                    visited_forbidden.append(z)

        # Forbidden recruiters that are not even adjacent to allowed space
        unreachable_recs = subtract_lists(visited_forbidden, forbidden_recs)
        unreachable_forbidden_recruiters_of_coats.append(unreachable_recs)

    return (
        no_of_connected_components_of_coats,
        connected_components_of_coats,
        unreachable_forbidden_recruiters_of_coats,
        forbidden_recs_of_coats
    )

def connected_components_vat(I, fb_zeros_a):
    
    # VAT space lives in a 9D Boolean hypercube (3 bits each for V, A, T)
    n = 9

    # Binary encoding for single cargo values (0–7)
    binary_numbers = [
        (0,0,0),(0,0,1),(0,1,0),(0,1,1),
        (1,0,0),(1,0,1),(1,1,0),(1,1,1)
    ]

    # Full 9D hypercube
    G = nx.hypercube_graph(n)
    ndn = list(G.nodes())

    # Remove forbidden VAT nodes
    list_of_forbidden_nodes = []
    for i in fb_zeros_a:
        x, y, z = i[0]-1, i[1]-1, i[2]-1

        # Convert (V,A,T) into a 9-bit node
        node = (
            *binary_numbers[x],
            *binary_numbers[y],
            *binary_numbers[z]
        )

        list_of_forbidden_nodes.append(node)
        G.remove_node(node)

    # Identify connected components in remaining VAT space
    K = []
    for c in nx.connected_components(G):
        K.append(list(c))

    # Convert binary nodes back to VAT triples
    K_ = []
    for k in K:
        k_ = []
        for i in k:
            indx = ndn.index(i)
            k_.append(I[indx])
        K_.append(k_)

    # Identify forbidden VATs adjacent to allowed space
    G_ = nx.hypercube_graph(n)
    visited_forbidden = []

    for i in K[0]:
        for j in G_.neighbors(i):
            if j in list_of_forbidden_nodes:
                v = ndn.index(j)
                visited_forbidden.append(I[v])

    # Forbidden VATs not reachable by single-bit changes
    unreachable_fb = subtract_lists(visited_forbidden, fb_zeros_a)

    return K_, len(K), unreachable_fb

def irreducible_covers_for_all_coats(
    coat_list,
    list_of_vesicle_compositions,
    list_of_compartment_compositions
):
    """
    For each coat, compute all irreducible recruiter covers and return
    all possible combinations across coats.

    Each element of the output corresponds to one joint coat–recruiter solution.
    """

    all_covers = []

    # Loop independently over each coat
    for coat in coat_list:

        # Recruiter cargo types allowed for this coat under the current label
        list_of_recs = label_dictionary_a[chosen_label][0][coat]

        # Find irreducible recruiter covers for this coat
        coat_covers = find_irreducible_covers_of_a_given_coat(
            coat,
            list_of_recs,
            list_of_vesicle_compositions,
            list_of_compartment_compositions
        )

        all_covers.append(coat_covers)

    # Cartesian product across coats:
    # every element is a full recruitment solution spanning all coats
    all_combs = list(itertools.product(*all_covers))

    return all_combs


def find_irreducible_covers_of_a_given_coat(
    coat,
    list_of_recs,
    list_of_vesicle_compositions,
    list_of_compartment_compositions
):
    """
    Identify irreducible recruiter covers for a single coat.

    A cover is irreducible if:
      (i) it spans all compartments accessible to that coat, and
      (ii) no strict subset also satisfies (i).
    """

    # All vesicles in the graph
    vesicle_coat_list = list(list_of_vesicle_compositions.keys())

    # All compartments in the graph
    comp_list = list(list_of_compartment_compositions.keys())

    # Collect compartment compositions reachable by this coat
    comp_ves_ = []
    ves_comps = []

    for i in vesicle_coat_list:
        # Vesicle labels are (coat, source_compartment)
        if coat in i:
            comp_ves_.append(list_of_compartment_compositions[i[1]])
            ves_comps.append(i[1])

    # Maximum possible size of a cover is bounded by
    # number of recruiters or number of compartments reached
    row_len = len(list_of_recs)
    if len(ves_comps) < row_len:
        permute_len = len(ves_comps)
    else:
        permute_len = row_len

    # Generate all possible recruiter subsets up to this size
    possible_covers = []
    for i in range(1, permute_len + 1):
        possible_covers += list(itertools.combinations(list_of_recs, i))

    irreducible_covers = []

    for i in possible_covers:

        # Enforce irreducibility: reject supersets of known solutions
        allowed = 1
        for l in irreducible_covers:
            if set(l).issubset(i):
                allowed = 0
                break

        if allowed == 1:

            # Matrix of compartment × recruiter activation
            comp_ves = np.array(comp_ves_)
            comp_new_ves = []

            # Extract columns corresponding to chosen recruiters
            for r in i:
                column_no = r - 1
                column_ves = comp_ves[:, column_no].tolist()
                comp_new_ves.append(column_ves)

            comp_new_ves = np.array(comp_new_ves).T

            # Check if every compartment is covered
            x = check_if_solution_spans_all(comp_new_ves)

            if x == 'consistent':
                irreducible_covers.append((coat, i))

    return irreducible_covers



def check_if_solution_spans_all(col_list_array):
    """
    Check whether a recruiter set spans all compartments.

    Each row corresponds to a compartment.
    A solution is consistent if every row has at least one active recruiter.
    """

    for i in range(col_list_array.shape[0]):
        if np.count_nonzero(col_list_array[i, :] == 1) < 1:
            return "inconsistent"

    return "consistent"



def fusion_and_non_fusion_matrix_vesicles(
    list_of_compartment_compositions,
    list_of_vesicle_compositions,
    vesicle_fusions,
    nums
):
    """
    Construct binary fusion and non-fusion matrices at the vesicle level.

    Each row corresponds to a vesicle–compartment interaction.
    Each column corresponds to a specific V–A–T (v-SNARE, activator, t-SNARE)
    cargo-type combination.

    A column entry is 1 if that V–A–T combination permits fusion for the
    given vesicle–compartment pair, and 0 otherwise.
    """

    # List of all compartments in the graph
    comp_list = list(list_of_compartment_compositions.keys())

    # Containers for fusion-allowed and fusion-forbidden rows
    comp_fuse = []      # rows: vesicle → allowed target compartment
    comp_no_fuse = []   # rows: vesicle → disallowed target compartment

    # Bookkeeping of vesicle–compartment pairs (not used downstream here,
    # but useful for debugging / interpretation)
    index_list_fusion = []
    index_list_non_fusion = []

    # Loop over all vesicles in the graph
    for z in list(list_of_vesicle_compositions.keys()):  # z = (coat, source compartment)

        # Compartments this vesicle is topologically allowed to fuse with
        comp = vesicle_fusions[z]

        # -------------------------
        # FUSION-ALLOWED INTERACTIONS
        # -------------------------
        for j in comp:
            index_list_fusion.append((z, j))

            # Binary v-SNARE / activator composition of the vesicle
            v_snare = list_of_vesicle_compositions[z]
            v_snare_act = list_of_vesicle_compositions[z]

            # Binary t-SNARE composition of the target compartment
            t_snare_comp = list_of_compartment_compositions[j]

            # This row will encode all possible V–A–T combinations
            v_a_t = []

            # Enumerate all V–A–T triples explicitly
            for a in v_snare:
                for b in v_snare_act:
                    for c in t_snare_comp:
                        # Fusion occurs if and only if
                        # v-SNARE, activator, and t-SNARE are all present
                        if (a, b, c) == (1, 1, 1):
                            v_a_t.append(1)
                        else:
                            v_a_t.append(0)

            # Store fusion-permitting row
            comp_fuse.append(v_a_t)

        # --------------------------------
        # FUSION-FORBIDDEN INTERACTIONS
        # --------------------------------
        # Compartments this vesicle must NOT fuse with
        other_comps = diff(comp_list, comp)  # includes self-fusions if present

        for j in other_comps:
            index_list_non_fusion.append((z, j))

            v_snare = list_of_vesicle_compositions[z]
            v_snare_act = list_of_vesicle_compositions[z]
            t_snare_comp = list_of_compartment_compositions[j]

            v_a_t = []

            # Same V–A–T enumeration, but these rows encode forbidden fusion
            for a in v_snare:
                for b in v_snare_act:
                    for c in t_snare_comp:
                        if (a, b, c) == (1, 1, 1):
                            v_a_t.append(1)
                        else:
                            v_a_t.append(0)

            comp_no_fuse.append(v_a_t)

    # Convert lists into NumPy matrices
    comp_fuse = np.array(comp_fuse)
    comp_no_fuse = np.array(comp_no_fuse)

    # Identify columns (V–A–T combinations) that ever cause forbidden fusion
    # These correspond to intrinsically invalid cargo combinations
    list_of_zeros = []
    if comp_no_fuse.shape[0] > 0:
        for i in range(comp_no_fuse.shape[1]):
            fuse_non_col = np.count_nonzero(comp_no_fuse[:, i] == 1)
            if fuse_non_col > 0:
                list_of_zeros.append(i)

    # Copy of fusion matrix used elsewhere to zero out ambiguous columns
    comp_fuse_changed = comp_fuse.copy()

    # Identify V–A–T columns that are:
    #   (i) used in fusion
    #   (ii) never used in non-fusion
    col_list_numbers = []
    for i in range(comp_fuse.shape[1]):
        fuse_col = np.count_nonzero(comp_fuse[:, i] == 1)

        if fuse_col > 0:
            if comp_no_fuse.shape[0] > 0:
                fuse_non_col = np.count_nonzero(comp_no_fuse[:, i] == 1)
                if fuse_non_col == 0:
                    col_list_numbers.append(i)
                else:
                    # Ambiguous column: enables both fusion and non-fusion
                    comp_fuse_changed[:, i] = 0
            else:
                col_list_numbers.append(i)

    # Return raw fusion and non-fusion matrices
    return comp_fuse, comp_no_fuse



def get_ves_fus_non_fus_matrix(graph, label,
                              graph_covers_dictionary,
                              graph_compositions_dictionary):
    """
    For a given graph and labeling, construct:
      (i) the vesicle–compartment fusion matrix,
      (ii) the vesicle–compartment non-fusion matrix,
      (iii) the vesicle → target-compartment mapping implied by the graph.

    This function is a thin wrapper that extracts the relevant data structures
    and delegates the actual fusion logic to
    fusion_and_non_fusion_matrix_vesicles().
    """

    # Coat assignment on each edge (one coat per vesicle)
    coat_label = label[1]

    # Determine, from the graph topology and coat labels,
    # which vesicles are allowed to fuse with which compartments
    vesicle_fusions = get_vesicle_fusions(graph, coat_label)

    # Retrieve recruiter-cover dictionary for this graph
    label_dictionary_a = graph_covers_dictionary[tuple(graph)]

    # Retrieve compartment and vesicle compositions for this graph
    comp_dictionary_a = graph_compositions_dictionary[tuple(graph)]
    list_of_compartment_compositions = comp_dictionary_a[label][0]
    list_of_vesicle_compositions = comp_dictionary_a[label][1]

    # Enumerate all possible V–A–T cargo-type combinations
    nums = v_a_t_cargo_type_numbers(list_of_vesicle_compositions)

    # Build fusion and non-fusion matrices at vesicle resolution
    comp_fuse, comp_no_fuse = fusion_and_non_fusion_matrix_vesicles(
        list_of_compartment_compositions,
        list_of_vesicle_compositions,
        vesicle_fusions,
        nums
    )

    return comp_fuse, comp_no_fuse, vesicle_fusions


# ------------------------------------------------------------------
# Global construction of graph → label → molecular constraints
# ------------------------------------------------------------------

graphs_and_covers = {}

# Number of coat types (fixed to 3 in this analysis)
no_of_coats = 3
coat_list = ['a1', 'a2', 'a3']

# Enumerate all possible V–A–T combinations: 8 × 8 × 8 = 512
I = get_list_of_all_vats(no_of_coats)

# Column indices corresponding to all VAT combinations
all_columns = [i for i in range(512)]


# Iterate over all distinct graph topologies
for graph in all_keys:

    # All admissible labels (coat assignments + compositions) for this graph
    all_labels_a = list(final_compositions[tuple(graph)].keys())

    labels_and_everything = {}

    # Process each labeling independently
    for label in all_labels_a:

        chosen_label = label
        chosen_coat_label = chosen_label[1]

        # Vesicle → compartment fusion map for this specific labeling
        vesicle_fusions = get_vesicle_fusions(graph, chosen_coat_label)

        # Recruiter-cover constraints for this graph
        label_dictionary_a = final_modules[tuple(graph)]

        # Molecular compositions (compartments + vesicles)
        comp_dictionary_a = final_compositions[tuple(graph)]
        list_of_compartment_compositions = comp_dictionary_a[chosen_label][0]
        list_of_vesicle_compositions = comp_dictionary_a[chosen_label][1]

        # Enumerate V–A–T cargo-type indices
        nums = v_a_t_cargo_type_numbers(list_of_vesicle_compositions)

        # Construct fusion matrix, filtered fusion matrix,
        # and list of VAT indices that ever cause forbidden fusion
        comp_fuse, vat_all_covers, list_of_zeros = get_fusion_and_non_fusion_matrix(
            list_of_compartment_compositions,
            list_of_vesicle_compositions,
            vesicle_fusions,
            nums
        )

        # Identify irreducible VAT covers that span all required fusion events
        irreducible_cover, irreducible_covers_column_names = \
            get_all_irreducible_covers(I, vat_all_covers)

        # Convert forbidden VAT column indices into actual VAT tuples
        fb_zeros_a = []
        for i in list_of_zeros:
            fb_zeros_a.append(I[i])

        # Analyze connectivity of VAT space after removing forbidden VATs
        cc_vat, no_of_cc, unreachable_f_vats = \
            connected_components_vat(I, fb_zeros_a)

        # Recruiter constraints per coat
        coat_rec_dic = label_dictionary_a[chosen_label][0]

        # Analyze recruiter hypercube connectivity for each coat independently
        (
            no_of_connected_components_of_coats,
            connected_components_of_coats,
            unreachable_forbidden_recruiters_of_coats,
            forbidden_recs_of_coats
        ) = connected_components_coats(coat_rec_dic)

        # Compute irreducible recruiter covers for each coat
        all_coat_cover_combs = irreducible_covers_for_all_coats(
            coat_list,
            list_of_vesicle_compositions,
            list_of_compartment_compositions
        )

        # Bundle all molecular and graph-theoretic constraints for this label
        all_list = []
        all_list.append(irreducible_cover)
        all_list.append(irreducible_covers_column_names)
        all_list.append(fb_zeros_a)
        all_list.append(unreachable_f_vats)
        all_list.append(all_coat_cover_combs)
        all_list.append(forbidden_recs_of_coats)
        all_list.append(unreachable_forbidden_recruiters_of_coats)

        labels_and_everything[label] = all_list[:]

    # Store all label-level constraints for this graph
    graphs_and_covers[tuple(graph)] = labels_and_everything


# ------------------------------------------------------------------
# Final output:
# graphs_and_covers[graph][label] contains the complete set of
# VAT constraints, recruiter constraints, forbidden regions,
# and irreducible covers for that labeled graph.
# ------------------------------------------------------------------
