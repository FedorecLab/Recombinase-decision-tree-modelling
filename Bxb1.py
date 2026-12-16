#Bxb1 model

import itertools
import pandas as pd


MIN_SITES = 2                      # smallest number of att sites to model
MAX_SITES = 8                  # largest number of att sites to model
OUTPUT_FILE = "bxb1_results.csv"



# A site now has a "type, which is one of "B" = attB,  "P" = attP,  "L" = attL,  "R" = attR
# attB and attP can react. attL and attR cannot
# direction is +1 for > (pointing right) and -1 for < (pointing left).
# For genes, +1 means normal and -1 means inverted (A').

# The four possible kinds of starting site: (kind, direction)
START_SITE_TYPES = [("B", +1), ("B", -1), ("P", +1), ("P", -1)]


def make_start_unit(sites):
    """
    Build a starting transcription unit from a list of (kind, direction)
    pairs, one for each att site.

    With n att sites there are n-1 genes: one gene sits between each
    pair of neighbouring sites. No genes sit outside the outer sites.
    All genes start in the normal orientation.
    """
    pieces = []
    for i, (kind, direction) in enumerate(sites):
        pieces.append(("att", kind, direction))       # add an att site
        if i < len(sites) - 1:                        # not the last site?
            pieces.append(("gene", i + 1, +1))        # add a gene after it
    return tuple(pieces)


def unit_to_text(unit):
    """
    Turn a unit into readable text, e.g. "B>G1P<" or "L>G1'R<".
    A site is its kind followed by its direction arrow.
    A trailing ' on a gene means the gene is inverted.
    This text is also what used to decide if two units are identical,
    so B, P, L and R all count as different (as you asked).
    """
    text = ""
    for piece in unit:
        if piece[0] == "att":
            text += piece[1] + (">" if piece[2] == +1 else "<")   # CHANGED: shows the kind
        else:
            text += "G" + str(piece[1]) + ("" if piece[2] == +1 else "'")
    return text



def new_kind_for_left_site(left):
    """
    After a reaction the LEFT site of the pair
    becomes attL or attR. 
        attB pointing >  ->  attL        attP pointing >  ->  attR
        attP pointing <  ->  attL        attB pointing <  ->  attR
    """
    kind = left[1]
    direction = left[2]
    if (kind == "B" and direction == +1) or (kind == "P" and direction == -1):
        return "L"
    return "R"


def flip_piece(piece):
    """Reverse the direction of one piece (used when a region is inverted).
    Works for both att sites and genes. A site keeps its kind."""
    if piece[0] == "att":
        return ("att", piece[1], -piece[2])
    return ("gene", piece[1], -piece[2])


def get_next_units(unit):
    """
    Look at one unit and return a list of every new unit that can be made
    by one recombination event. Each item in the list is one branch of
    the decision tree.
    """
    results = []

    att_positions = [i for i, piece in enumerate(unit)
                     if piece[0] == "att" and piece[1] in ("B", "P")]


    for a, b in itertools.combinations(att_positions, 2):
        left = unit[a]
        right = unit[b]

        if left[1] == right[1]:
            continue

        left_dir = left[2]
        right_dir = right[2]

        # What will the left site become? (attL or attR)
        left_new_kind = new_kind_for_left_site(left)

        if left_dir == right_dir:
            # EXCISION (same direction: >...>  or  <...<) 
            # Everything between the two sites is removed, and ONE site is left behind. CHANGED: its new kind (attL or attR) comes from the table, and it keeps the direction it had. Because it is now attL or attR it can never be used again.
            new_site = ("att", left_new_kind, left_dir)
            new_unit = unit[:a] + (new_site,) + unit[b + 1:]
            results.append(new_unit)

        elif left_dir == +1 and right_dir == -1:
            # INVERSION (facing each other: >...<)
            # The region between the sites is flipped. Two things happen:
            #   1. the ORDER of the pieces is reversed, and
            #   2. every piece's direction is flipped (genes AND any att
            #      sites inside the region; their kinds stay the same).
            middle = unit[a + 1:b]
            flipped_middle = tuple(flip_piece(p) for p in reversed(middle))

            # two sites doing the recombining keep their directions but become attL and attR. The right site gets whichever of L / R the left site did not get.
            right_new_kind = "R" if left_new_kind == "L" else "L"
            new_left = ("att", left_new_kind, left_dir)
            new_right = ("att", right_new_kind, right_dir)

            new_unit = (unit[:a] + (new_left,) + flipped_middle
                        + (new_right,) + unit[b + 1:])
            results.append(new_unit)

        else:
            # FACING AWAY (<...>) 
            # Nothing happens, so no new branch is created.
            
            pass

    return results


memory = {}


def count_tree(unit):
    """
    Explore the whole tree below `unit` and return a tuple:
        (number_of_nodes, longest_chain)
    """
   
    if unit in memory:
        return memory[unit]

    node_count = 1          # this unit is one node
    longest_chain = 0       # no events have happened below it yet

    # Go through every child (every possible next event) and explore it.
    for child in get_next_units(unit):
        child_nodes, child_chain = count_tree(child)

        node_count += child_nodes                             # add the child's whole tree
        longest_chain = max(longest_chain, child_chain + 1)   # one more event

    # Save and return the answer.
    memory[unit] = (node_count, longest_chain)
    return memory[unit]



def run_model(min_sites, max_sites):
    """Run the model for every n and return the results as a pandas table."""
    rows = []   # each starting unit will add one row here

    for n in range(min_sites, max_sites + 1):

        
        all_starts = itertools.product(START_SITE_TYPES, repeat=n)

        for start_id, sites in enumerate(all_starts, start=1):
            start_unit = make_start_unit(sites)

            memory.clear()

            nodes, chain = count_tree(start_unit)

            
            texts = {unit_to_text(unit) for unit in memory}

            rows.append({
                "n_sites": n,
                "start_id": start_id,
                "start_unit": unit_to_text(start_unit),
                "unique_units": len(texts),
                "total_nodes": nodes,
                "max_depth": chain,
            })

        print("Finished n =", n, "(" + str(4 ** n) + " starting units)")

    # Turn the list of dictionaries into a pandas table.
    return pd.DataFrame(rows)



if __name__ == "__main__":
    results = run_model(MIN_SITES, MAX_SITES)

    
    results.to_csv(OUTPUT_FILE, index=False)
    print("Saved", len(results), "rows to", OUTPUT_FILE)

   
    print(results.groupby("n_sites")[["unique_units", "total_nodes", "max_depth"]].max())