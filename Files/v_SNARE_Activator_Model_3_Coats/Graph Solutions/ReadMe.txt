graphs and covers : A dictionary where each key is graph_edge_list : values = a sub dictionary corresponding to each coat-label,ER label permutation of the graph_edge_list- this sub_dictionary for each(edge_list,coat-ER label) stores:

            # [0] VAT covers but as meta-column names under which identical columns are grouped ; each column is a number from 0 to 512 representing 512 VAT triplets. 
            # [1] VAT covers
            # [2] forbidden VATs
            # [3] unreachable VATs
            # [4] recruiter covers
            # [5] forbidden recruiters
            # [6] unreachable recruiters