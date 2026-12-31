"""Complete, length-bounded queries on the active springs of a GNM."""

from .archive import atom_axis
from .arguments import integer, invalid


def search_nodes(search, size):
    """Check the same search domain on a live GNM and a saved graph."""
    if not isinstance(search, dict) or set(search) != {
        "source_node",
        "target_node",
        "max_path_nodes",
        "max_paths",
        "nodes",
    }:
        invalid("path", "the original path search settings")
    source = integer(search["source_node"], "source_node")
    target = integer(search["target_node"], "target_node")
    integer(search["max_path_nodes"], "max_path_nodes", 2)
    integer(search["max_paths"], "max_paths", 1)
    nodes = set(atom_axis(search["nodes"], size).tolist())
    if source not in nodes:
        invalid("source_node", "a model position in the search selection")
    if target not in nodes or source == target:
        invalid("target_node", "a distinct model position in the search selection")
    return nodes


def check_search(search, size, paths):
    """Check provenance and the reported paths without repeating the search."""
    allowed = search_nodes(search, size)
    if len(paths) > search["max_paths"]:
        invalid("path", "at most the recorded path budget")
    for row in paths:
        if (
            row[0] != search["source_node"]
            or row[-1] != search["target_node"]
            or len(row) > search["max_path_nodes"]
            or not allowed.issuperset(row)
        ):
            invalid(
                "path", "routes within the recorded endpoints, length and selection"
            )


def _extensions(adjacency, prefix, target, remaining):
    """Return only next nodes from which a simple completion still exists."""
    # A reverse breadth-first search excluding the prefix also prunes cyclic
    # dead ends. A static distance to the target could reuse a visited node.
    reached = frontier = {target}
    for _ in range(remaining - 1):
        frontier = {
            j
            for i in frontier
            for j in adjacency[i]
            if j not in reached and j not in prefix
        }
        if not frontier:
            break
        reached.update(frontier)
    return reached


def bounded_paths(search, size, edges):
    """Enumerate every eligible simple path or raise before scoring any."""
    allowed = search_nodes(search, size)
    neighbors = {i: set() for i in allowed}
    for i, j in edges.tolist():
        if i in allowed and j in allowed:
            neighbors[i].add(j)
            neighbors[j].add(i)

    target = search["target_node"]
    limit = min(len(allowed), search["max_path_nodes"])
    route = [search["source_node"]]
    visited = set(route)

    def options():
        reached = _extensions(neighbors, visited, target, limit - len(route))
        return iter(sorted(neighbors[route[-1]] & reached))

    # An explicit stack also accepts chains longer than Python's recursion limit.
    stack = [options()]
    paths = []
    while stack:
        node = next(stack[-1], None)
        if node is None:
            stack.pop()
            visited.remove(route.pop())
        elif node == target:
            if len(paths) == search["max_paths"]:
                invalid(
                    "max_paths",
                    "room for all eligible paths. Increase max_paths, reduce "
                    "max_path_nodes or narrow nodes",
                )
            paths.append([*route, target])
        else:
            route.append(node)
            visited.add(node)
            stack.append(options())
    paths.sort(key=lambda row: (len(row), row))
    return paths
