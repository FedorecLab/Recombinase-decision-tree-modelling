#Rules changed to allow lox sites to be reused. 

import itertools
import pandas as pd



MIN_SITES = 2                      # smallest number of lox sites to model
MAX_SITES = 6                      # largest number of lox sites to model
OUTPUT_FILE = "cre_lox_results_v3.csv"



def make_start_state(directions):
    """
    Build a starting state from a list of lox directions.

    With n lox sites there are n-1 genes: one gene sits between each
    pair of neighbouring lox sites. No genes sit outside the outer sites.
    All genes start in the normal orientation and no inversions have happened.
    """
    pieces = []
    for i, direction in enumerate(directions):
        pieces.append(("lox", direction, i + 1))      # CHANGED: site_id instead of "used"
        if i < len(directions) - 1:                   # not the last site?
            pieces.append(("gene", i + 1, +1))        # add a gene after it
    return (tuple(pieces), frozenset())               # CHANGED: returns a state, not just a unit


def unit_to_text(unit):
    """
    Turn a unit into readable text, e.g. '>G1<G2>' or ">G1'<G2>".
    A trailing ' means the gene is inverted. Site IDs and the inversion
    history are not shown, because the uniqueness rule only cares about
    the direction and sequence of genes and sites. This text is also used to decide if two units are identical.
    """
    text = ""
    for piece in unit:
        if piece[0] == "lox":
            text += ">" if piece[1] == +1 else "<"
        else:
            text += "G" + str(piece[1]) + ("" if piece[2] == +1 else "'")
    return text


def flip_piece(piece):
    """Reverse the direction of one piece (used when a region is inverted).
    Works for both lox sites and genes. A lox site keeps its site_id.
"""
    if piece[0] == "lox":
        return ("lox", -piece[1], piece[2])
    return ("gene", piece[1], -piece[2])


def get_next_states(state):
    """
    Look at one state and return a list of every new state that can be made
    by one recombination event. Each item in the list is one branch of
    the decision tree.
    """
    unit, inverted_pairs = state          # CHANGED: unpack the two parts of the state
    results = []

    # Find the position of every lox site in the unit.
    lox_positions = [i for i, piece in enumerate(unit) if piece[0] == "lox"]

    # Try every pair of sites: left site at position a, right site at b.
    # itertools.combinations gives each pair once, always with a before b.
    for a, b in itertools.combinations(lox_positions, 2):
        left = unit[a]
        right = unit[b]

        left_dir = left[1]
        right_dir = right[1]

        if left_dir == right_dir:
            # EXCISION (same direction: > ... >  or  < ... <) 
            # CHANGED: the site left behind is NOT marked as used any more - it is just an ordinary site that can take part in any later excision or inversion.
            new_unit = unit[:a] + (left,) + unit[b + 1:]

        
            ids_left = {p[2] for p in new_unit if p[0] == "lox"}
            new_pairs = frozenset(pair for pair in inverted_pairs
                                  if pair[0] in ids_left and pair[1] in ids_left)
            results.append((new_unit, new_pairs))

        elif left_dir == +1 and right_dir == -1:
            # INVERSION (facing each other: > ... <)
            # CHANGED: instead of checking "used", check whether THIS PAIR of sites has already done an inversion. 
            pair = tuple(sorted((left[2], right[2])))
            if pair in inverted_pairs:
                continue                     # same inversion again: not allowed, skip

            # The region between the sites is flipped. Two things happen:
            #   1. the ORDER of the pieces is reversed, and
            #   2. every piece's direction is flipped (genes AND any lox
            #      sites inside the region).
            # The two sites doing the recombining stay exactly as they are.
            middle = unit[a + 1:b]
            flipped_middle = tuple(flip_piece(p) for p in reversed(middle))
            new_unit = unit[:a + 1] + flipped_middle + unit[b:]   # CHANGED: sites are not modified now

            # CHANGED: remember that this pair has now done its inversion.
            new_pairs = inverted_pairs | frozenset([pair])
            results.append((new_unit, new_pairs))

        else:
            # FACING AWAY (< ... >) 
            # Nothing happens, so no new branch is created.
            pass

    return results


memory = {}


def count_tree(state):
    """
    Explore the whole tree below `state` and return a tuple:
        (number_of_nodes, longest_chain)
    This function calls itself for every child.
    """
    # If  already worked out, just hand back the saved answer.
    if state in memory:
        return memory[state]

    node_count = 1          # this state is one node
    longest_chain = 0       # no events have happened below it yet

    
    for child in get_next_states(state):
        child_nodes, child_chain = count_tree(child)

        node_count += child_nodes                             
        longest_chain = max(longest_chain, child_chain + 1)   

    # Save and return the answer.
    memory[state] = (node_count, longest_chain)
    return memory[state]


def run_model(min_sites, max_sites):
    """Run the model for every n and return the results as a pandas table."""
    rows = []   # each starting unit will add one row here

    for n in range(min_sites, max_sites + 1):

        # itertools.product makes every combination of directions.
        # With n sites this gives 2^n combinations.
        all_directions = itertools.product([+1, -1], repeat=n)

        for start_id, directions in enumerate(all_directions, start=1):
            start_state = make_start_state(directions)       # CHANGED: a state, not a unit

            # CHANGED: empty the saved answers before EACH starting unit (not just each n). 
            memory.clear()

            nodes, chain = count_tree(start_state)

            # CHANGED: the unique units are read straight from the saved states. 
            texts = {unit_to_text(state[0]) for state in memory}

            rows.append({
                "n_sites": n,
                "start_id": start_id,
                "start_unit": unit_to_text(start_state[0]),  # CHANGED: [0] picks the unit out of the state
                "unique_units": len(texts),
                "total_nodes": nodes,
                "max_depth": chain,
            })

        print("Finished n =", n, "(" + str(2 ** n) + " starting units)")

    # Turn the list of dictionaries into a pandas table
    return pd.DataFrame(rows)



if __name__ == "__main__":
    results = run_model(MIN_SITES, MAX_SITES)

    
    results.to_csv(OUTPUT_FILE, index=False)
    print("Saved", len(results), "rows to", OUTPUT_FILE)

   
    print(results.groupby("n_sites")[["unique_units", "total_nodes", "max_depth"]].max())