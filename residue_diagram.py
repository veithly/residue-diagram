"""Sparse Boolean sets of integers on a fixed divisibility chain."""

from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

__all__ = ["DiagramSize", "PartitionCheck", "ResidueCertificate", "ResidueDomain", "ResidueSet"]

_AND, _OR, _XOR, _DIFF = 0b1000, 0b1110, 0b0110, 0b0100


def _integer(value: int, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{label} must be an integer")
    return value


def _first_missing(sorted_digits: Iterable[int]) -> int:
    expected = 0
    for actual in sorted_digits:
        if expected != actual:
            break
        expected += 1
    return expected


@dataclass(frozen=True, slots=True)
class _Node:
    level: int
    default: int
    branches: tuple[tuple[int, int], ...]


@dataclass(frozen=True, slots=True)
class DiagramSize:
    nodes: int
    exception_edges: int


@dataclass(frozen=True, slots=True)
class PartitionCheck:
    """The exact regions with membership multiplicity zero and at least two."""

    missing: "ResidueSet"
    overlapping: "ResidueSet"

    @property
    def is_partition(self) -> bool:
        return not self.missing and not self.overlapping


@dataclass(frozen=True, slots=True)
class ResidueCertificate:
    """Canonical sparse diagram, with bottom-up rows and numbered references."""

    moduli: tuple[int, ...]
    root: int
    nodes: tuple[tuple[int, int, tuple[tuple[int, int], ...]], ...]

    def restore(self) -> "ResidueSet":
        """Check the certificate and rebuild its set in a fresh domain."""
        domain = ResidueDomain(self.moduli)
        refs = [0, 1]
        depth = len(domain.moduli) - 1
        for level, default, branches in self.nodes:
            level = _integer(level, "level")
            if not 0 <= level < depth:
                raise ValueError("certificate level out of range")
            d = self._ref(refs, default)
            normalized = {}
            for digit, ref in branches:
                digit = _integer(digit, "digit")
                if not 0 <= digit < domain._radices[level] or digit in normalized:
                    raise ValueError("certificate digit invalid or repeated")
                normalized[digit] = self._ref(refs, ref)
            for child in (d, *normalized.values()):
                if child >= 2 and domain._node(child).level <= level:
                    raise ValueError("certificate child levels must increase")
            refs.append(domain._make(level, d, normalized))
        result = ResidueSet(domain, self._ref(refs, self.root))
        if result.certificate() != self:
            raise ValueError("certificate is not canonical")
        return result

    @staticmethod
    def _ref(refs: list[int], ref: int) -> int:
        ref = _integer(ref, "node reference")
        if not 0 <= ref < len(refs):
            raise ValueError("certificate references an unavailable node")
        return refs[ref]


class ResidueDomain:
    """A shared domain for sets, with moduli (1, m1, ..., period)."""

    __slots__ = ("_moduli", "_radices", "_levels", "_nodes", "_intern", "_full_counts")

    def __init__(self, moduli: Iterable[int]) -> None:
        chain = tuple(_integer(m, "modulus") for m in moduli)
        if not chain or chain[0] != 1:
            raise ValueError("moduli must start at 1")
        if any(b <= a or b % a for a, b in zip(chain, chain[1:])):
            raise ValueError("each modulus must be a strictly larger multiple of the previous one")
        self._moduli = chain
        self._radices = tuple(b // a for a, b in zip(chain, chain[1:]))
        self._levels = {m: k for k, m in enumerate(chain)}
        # Node identifiers 0 and 1 are the false and true terminals.
        self._nodes: list[_Node | None] = [None, None]
        self._intern: dict[_Node, int] = {}
        self._full_counts = {0: 0, 1: chain[-1]}

    @property
    def moduli(self) -> tuple[int, ...]:
        return self._moduli

    @property
    def period(self) -> int:
        return self._moduli[-1]

    @property
    def empty(self) -> "ResidueSet":
        return ResidueSet(self, 0)

    @property
    def full(self) -> "ResidueSet":
        return ResidueSet(self, 1)

    def residue(self, residue: int, modulus: int) -> "ResidueSet":
        """Construct the class residue modulo one of the domain's moduli."""
        residue = _integer(residue, "residue")
        modulus = _integer(modulus, "modulus")
        if modulus not in self._levels:
            raise ValueError("modulus is not in this domain's divisibility chain")
        depth = self._levels[modulus]
        residue %= modulus
        root = 1
        for level in reversed(range(depth)):
            digit = (residue // self._moduli[level]) % self._radices[level]
            root = self._make(level, 0, {digit: root})
        return ResidueSet(self, root)

    def from_classes(self, classes: Iterable[tuple[int, int]]) -> "ResidueSet":
        """Construct a union of (residue, modulus) pairs."""
        roots = [self.residue(r, m) for r, m in classes]
        while len(roots) > 1:
            roots = [roots[i] | roots[i + 1] if i + 1 < len(roots) else roots[i]
                     for i in range(0, len(roots), 2)]
        return roots[0] if roots else self.empty

    def validate_partition(self, parts: Iterable["ResidueSet"]) -> PartitionCheck:
        """Identify the uncovered and multiply covered regions of the domain."""
        seen, overlapping = self.empty, self.empty
        for part in parts:
            seen._require(part)
            overlapping |= seen & part
            seen |= part
        return PartitionCheck(~seen, overlapping)

    def _node(self, root: int) -> _Node:
        node = self._nodes[root]
        assert node is not None
        return node

    def _make(self, level: int, default: int, branches: dict[int, int]) -> int:
        sparse = {d: n for d, n in branches.items() if n != default}
        if not sparse:
            return default
        radix = self._radices[level]
        digits = sorted(sparse)
        implicit = radix - len(sparse)
        frequency = Counter(sparse.values())
        first: dict[int, int] = {}
        for digit in digits:
            first.setdefault(sparse[digit], digit)
        if implicit:
            frequency[default] = implicit
            first[default] = _first_missing(digits)
        preferred = max(frequency, key=lambda child: (frequency[child], -first[child]))
        if preferred != default:
            # The old default occurs no more often than an explicit child.
            # Materializing its missing placements therefore costs O(k), not O(radix).
            replacement = {d: n for d, n in sparse.items() if n != preferred}
            low = 0
            for high in digits:
                for digit in range(low, high):
                    replacement[digit] = default
                low = high + 1
            for digit in range(low, radix):
                replacement[digit] = default
            sparse, default = replacement, preferred
        if not sparse:
            return default
        node = _Node(level, default, tuple(sorted(sparse.items())))
        found = self._intern.get(node)
        if found is None:
            found = len(self._nodes)
            self._nodes.append(node)
            self._intern[node] = found
        return found

    def _apply(self, table: int, left: int, right: int) -> int:
        memo: dict[tuple[int, int], int] = {}
        stack = [((left, right), None)]
        while stack:
            pair, frame = stack.pop()
            if pair in memo:
                continue
            a, b = pair
            if frame is not None:
                level, default, branches = frame
                memo[pair] = self._make(level, memo[default], {d: memo[k] for d, k in branches.items()})
                continue
            if a == b:
                memo[pair] = a if table in (_AND, _OR) else 0
                continue
            if a < 2:
                row = (table >> (a * 2)) & 3
                if row in (0, 3, 2):
                    memo[pair] = (0, 0, b, 1)[row]
                    continue
            if b < 2:
                col = ((table >> b) & 1) | (((table >> (2 + b)) & 1) << 1)
                if col in (0, 3, 2):
                    memo[pair] = (0, 0, a, 1)[col]
                    continue
            # An unhandled singleton row/column is Boolean negation.
            if a < 2 and b < 2:
                memo[pair] = (table >> (a * 2 + b)) & 1
                continue
            A = self._node(a) if a >= 2 else None
            B = self._node(b) if b >= 2 else None
            level = min(n.level for n in (A, B) if n is not None)
            if A is not None and A.level == level:
                d_a, e_a = A.default, dict(A.branches)
            else:
                d_a, e_a = a, {}
            if B is not None and B.level == level:
                d_b, e_b = B.default, dict(B.branches)
            else:
                d_b, e_b = b, {}
            default = (d_a, d_b)
            branches = {d: (e_a.get(d, d_a), e_b.get(d, d_b)) for d in e_a.keys() | e_b.keys()}
            stack.append((pair, (level, default, branches)))
            for dependency in {default, *branches.values()}:
                if dependency not in memo:
                    stack.append((dependency, None))
        return memo[(left, right)]

    def _prefix(self, root: int, stop: int) -> int:
        """Count in [0, stop) without visiting the whole period."""
        memo: dict[tuple[int, int, int], int] = {}
        query = (root, 0, stop)
        stack = [(query, None)]
        while stack:
            key, terms = stack.pop()
            if key in memo:
                continue
            node_id, level, n = key
            if not n or node_id < 2:
                memo[key] = n if node_id == 1 else 0
                continue
            if terms is not None:
                memo[key] = sum(memo[k] * coef for k, coef in terms.items())
                continue
            node = self._node(node_id)
            if node.level > level:
                skip = self._moduli[node.level] // self._moduli[level]
                q, r = divmod(n, skip)
                terms = {(node_id, node.level, q): skip - r,
                         (node_id, node.level, q + 1): r}
            else:
                radix = self._radices[level]
                q, r = divmod(n, radix)
                terms = {(node.default, level + 1, q): radix - r,
                         (node.default, level + 1, q + 1): r}
                for digit, child in node.branches:
                    length = q + (digit < r)
                    default_key = (node.default, level + 1, length)
                    terms[default_key] -= 1
                    child_key = (child, level + 1, length)
                    terms[child_key] = terms.get(child_key, 0) + 1
            terms = {key: co for key, co in terms.items() if co}
            stack.append((key, terms))
            stack.extend((k, None) for k in terms if k not in memo)
        return memo[query]

    def _period_count(self, root: int) -> int:
        if root not in self._full_counts:
            self._full_counts[root] = self._prefix(root, self.period)
        return self._full_counts[root]

    def _boundary(self, root: int, n: int) -> int:
        periods, rest = divmod(n, self.period)
        base = periods * self._period_count(root) if periods else 0
        return base + self._prefix(root, rest)


@dataclass(frozen=True, slots=True)
class ResidueSet:
    """A periodic integer set; use ResidueDomain methods to create one."""

    domain: ResidueDomain
    _root: int

    def _require(self, other: "ResidueSet") -> None:
        if not isinstance(other, ResidueSet):
            raise TypeError("operand must be a ResidueSet")
        if self.domain is not other.domain:
            raise ValueError("operands must share a ResidueDomain instance")

    def _binary(self, table: int, other: "ResidueSet") -> "ResidueSet":
        self._require(other)
        return ResidueSet(self.domain, self.domain._apply(table, self._root, other._root))

    def __or__(self, other: "ResidueSet") -> "ResidueSet":
        return self._binary(_OR, other)

    def __and__(self, other: "ResidueSet") -> "ResidueSet":
        return self._binary(_AND, other)

    def __xor__(self, other: "ResidueSet") -> "ResidueSet":
        return self._binary(_XOR, other)

    def __sub__(self, other: "ResidueSet") -> "ResidueSet":
        return self._binary(_DIFF, other)

    def __invert__(self) -> "ResidueSet":
        return ResidueSet(self.domain, self.domain._apply(_XOR, self._root, 1))

    def __bool__(self) -> bool:
        return self._root != 0

    def __contains__(self, integer: int) -> bool:
        value = _integer(integer, "member")
        ident = self._root
        while ident >= 2:
            node = self.domain._node(ident)
            digit = (value // self.domain.moduli[node.level]) % self.domain._radices[node.level]
            i = bisect_left(node.branches, (digit, -1))
            ident = (node.branches[i][1] if i < len(node.branches)
                     and node.branches[i][0] == digit else node.default)
        return ident == 1

    @property
    def period_count(self) -> int:
        """Number of members in one complete domain period."""
        return self.domain._period_count(self._root)

    @property
    def density(self) -> Fraction:
        return Fraction(self.period_count, self.domain.period)

    def count(self, start: int, stop: int) -> int:
        """Count exactly in the half-open integer interval [start, stop)."""
        start = _integer(start, "start")
        stop = _integer(stop, "stop")
        if stop < start:
            raise ValueError("stop must not precede start")
        if start == stop:
            return 0
        return self.domain._boundary(self._root, stop) - self.domain._boundary(self._root, start)

    def witness(self) -> int | None:
        """Return any member in [0, period), or None if the set is empty."""
        if not self:
            return None
        value, ident = 0, self._root
        while ident >= 2:
            node = self.domain._node(ident)
            if node.default:
                digit = _first_missing(d for d, _ in node.branches)
                ident = node.default
            else:
                digit, ident = next((d, child) for d, child in node.branches if child)
            value += digit * self.domain.moduli[node.level]
        return value

    def certificate(self) -> ResidueCertificate:
        """Export a stable canonical diagram, independent of build order."""
        levels: dict[int, list[int]] = defaultdict(list)
        seen: set[int] = set()
        stack = [self._root]
        while stack:
            ident = stack.pop()
            if ident < 2 or ident in seen:
                continue
            seen.add(ident)
            node = self.domain._node(ident)
            levels[node.level].append(ident)
            stack.append(node.default)
            stack.extend(child for _, child in node.branches)

        mapping = {0: 0, 1: 1}
        rows = []
        for level in sorted(levels, reverse=True):
            translated = []
            for ident in levels[level]:
                node = self.domain._node(ident)
                row = (level, mapping[node.default],
                       tuple((d, mapping[n]) for d, n in node.branches))
                translated.append((row, ident))
            for row, ident in sorted(translated):
                mapping[ident] = len(rows) + 2
                rows.append(row)
        return ResidueCertificate(self.domain.moduli, mapping[self._root], tuple(rows))

    @property
    def diagram_size(self) -> DiagramSize:
        """Size of the reachable diagram, excluding Boolean terminals."""
        seen: set[int] = set()
        stack = [self._root]
        edges = 0
        while stack:
            ident = stack.pop()
            if ident < 2 or ident in seen:
                continue
            seen.add(ident)
            node = self.domain._node(ident)
            edges += len(node.branches)
            stack.append(node.default)
            stack.extend(child for _, child in node.branches)
        return DiagramSize(len(seen), edges)
