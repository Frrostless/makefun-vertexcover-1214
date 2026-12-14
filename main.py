"""Exact minimum vertex cover sizes for batches of up to 64 graphs.

A minimum vertex cover is the complement of a maximum independent set,
so each graph is solved as a maximum independent set problem and the
answer is ``n - alpha``.  Adjacency is stored as Python integer bitmasks
(one mask per vertex, at most 40 vertices), which makes neighbourhood
intersections single machine-level big-int operations.

Three exact routes are combined, cheapest first:

* Connected components of the graph are independent subproblems whose
  independent-set sizes add up; components of the complement graph are
  a join, so the optimum lies inside one of them and sizes take a max.
* A bipartite component is settled by Koenig's theorem: the cover size
  equals a maximum matching size, found with a greedy matching followed
  by augmenting-path search for the vertices it left unmatched.
* Everything else goes to a bit-parallel branch and bound for maximum
  clique on the complement graph (Tomita-style): candidate sets are
  bitmasks, a greedy colouring of the complement supplies the bound for
  every branch, and branches are tried in reverse colour order so the
  bound prunes as early as possible.

Input is the single file in /input, output the matching file in /output,
one cover size per line.  With no /input batch present the program falls
back to stdin/stdout so the public sample can be checked by hand.
"""

import os

BIT = [1 << i for i in range(40)]


def cover_size(n, adj):
    """Minimum vertex cover size of the graph given by adjacency masks."""
    full = (1 << n) - 1
    # Complement adjacency: neighbours in the complement graph.
    cadj = [full ^ BIT[i] ^ adj[i] for i in range(n)]

    def components(mask, graph):
        """Connected components of the induced subgraph on ``mask``."""
        comps = []
        rest = mask
        while rest:
            seed = rest & -rest
            comp = seed
            frontier = seed
            rest ^= seed
            while frontier:
                neighbours = 0
                f = frontier
                while f:
                    b = f & -f
                    f ^= b
                    neighbours |= graph[b.bit_length() - 1]
                neighbours &= rest
                comp |= neighbours
                rest &= ~neighbours
                frontier = neighbours
            comps.append(comp)
        return comps

    def bipartite_sides(mask):
        """Two-colouring of the induced subgraph, or None if not bipartite."""
        black = 0
        white = 0
        unseen = mask
        while unseen:
            seed = unseen & -unseen
            black |= seed
            unseen ^= seed
            frontier = seed
            side = 0
            while frontier:
                neighbours = 0
                f = frontier
                while f:
                    b = f & -f
                    f ^= b
                    neighbours |= adj[b.bit_length() - 1]
                neighbours &= mask
                if side == 0:
                    if neighbours & black:
                        return None
                    frontier = neighbours & unseen
                    white |= frontier
                else:
                    if neighbours & white:
                        return None
                    frontier = neighbours & unseen
                    black |= frontier
                unseen &= ~frontier
                side ^= 1
        return black, white

    def matching_size(black, white):
        """Maximum bipartite matching size between the two sides."""
        # partner[w] = black vertex matched to white vertex w, or -1.
        partner = [-1] * n
        blacks = []
        m = black
        while m:
            b = m & -m
            m ^= b
            blacks.append(b.bit_length() - 1)
        # Low-degree vertices first: they are the hardest to match.
        blacks.sort(key=lambda v: (adj[v] & white).bit_count())
        matched_black = [False] * n
        size = 0
        # Greedy pass: take any free neighbour.
        for u in blacks:
            free = adj[u] & white
            while free:
                b = free & -free
                free ^= b
                w = b.bit_length() - 1
                if partner[w] < 0:
                    partner[w] = u
                    matched_black[u] = True
                    size += 1
                    break
        # Augmenting paths for whoever the greedy pass left out.
        seen = [0] * n
        stamp = [0]

        def augment(u):
            neighbours = adj[u] & white
            while neighbours:
                b = neighbours & -neighbours
                neighbours ^= b
                w = b.bit_length() - 1
                if seen[w] == stamp[0]:
                    continue
                seen[w] = stamp[0]
                if partner[w] < 0 or augment(partner[w]):
                    partner[w] = u
                    return True
            return False

        for u in blacks:
            if not matched_black[u]:
                stamp[0] += 1
                if augment(u):
                    size += 1
        return size

    def clique_branch_and_bound(mask):
        """Maximum clique size in the complement graph, restricted to mask.

        That is exactly the maximum independent set size of the original
        graph on the same vertices.
        """
        # Cheap greedy clique first, so the bound has something to beat.
        rest = mask
        best = 0
        while rest:
            v = (rest & -rest).bit_length() - 1
            best += 1
            rest &= cadj[v]
        best_box = [best]

        def expand(candidates, depth):
            # Greedy colouring of the complement graph: each colour class
            # is an independent set there (a clique in the original), so a
            # vertex coloured c can extend the clique by at most c.
            order = []
            colours = []
            remaining = candidates
            colour = 0
            while remaining:
                colour += 1
                available = remaining
                while available:
                    b = available & -available
                    v = b.bit_length() - 1
                    order.append(v)
                    colours.append(colour)
                    remaining ^= b
                    available &= ~(cadj[v] | b)
            # Branch from the largest colour down; once the bound cannot
            # beat the incumbent, no earlier vertex can either.
            pool = candidates
            for i in range(len(order) - 1, -1, -1):
                if depth + colours[i] <= best_box[0]:
                    return
                v = order[i]
                narrowed = pool & cadj[v]
                if narrowed:
                    expand(narrowed, depth + 1)
                elif depth + 1 > best_box[0]:
                    best_box[0] = depth + 1
                pool ^= BIT[v]

        expand(mask, 0)
        return best_box[0]

    def independent_size(mask):
        """Maximum independent set size of the induced subgraph on mask."""
        if not mask:
            return 0
        count = mask.bit_count()
        if count == 1:
            return 1
        degree_sum = 0
        m = mask
        while m:
            b = m & -m
            m ^= b
            degree_sum += (adj[b.bit_length() - 1] & mask).bit_count()
        if degree_sum == 0:
            return count
        if degree_sum == count * (count - 1):
            return 1
        parts = components(mask, adj)
        if len(parts) > 1:
            return sum(independent_size(part) for part in parts)
        # Dense bipartite graphs are already trivial for the branch and
        # bound; matching only pays off on the sparse side.
        if degree_sum <= 12 * count:
            sides = bipartite_sides(mask)
            if sides is not None:
                return count - matching_size(sides[0], sides[1])
        # A disconnected complement means the graph is a join of its
        # complement components; that only happens on the dense side.
        if degree_sum * 2 > count * (count - 1):
            parts = components(mask, cadj)
            if len(parts) > 1:
                return max(independent_size(part) for part in parts)
        return clique_branch_and_bound(mask)

    return n - independent_size(full)


def solve_batch(raw):
    """Parse one batch (T graphs) and return the answer lines as bytes."""
    numbers = list(map(int, raw.split()))
    if not numbers:
        return b""
    answers = []
    index = 1
    bit = BIT
    for _ in range(numbers[0]):
        n = numbers[index]
        m = numbers[index + 1]
        index += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[index]
            v = numbers[index + 1]
            index += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(str(cover_size(n, adj)))
    return ("\n".join(answers) + "\n").encode()


def main():
    # The grader mounts /input and /output; local process grading passes
    # the same directories through the environment instead.
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(input_dir, name), "rb") as handle:
            raw = handle.read()
        result = solve_batch(raw)
        os.makedirs(output_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(output_dir, out_name), "wb") as handle:
            handle.write(result)
    else:
        import sys

        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
