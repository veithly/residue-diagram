# Residue Diagram

Build exact Boolean sets of integers from residue classes on one
divisibility chain. Compute unions, intersections, differences, and
complements, count members in **any** signed half-open interval, or
validate a proposed partition with concrete witnesses. The algorithm does
not expand every residue in the full period.

Python 3.10 or later. No runtime dependencies.

## Example

    from fractions import Fraction
    from residue_diagram import ResidueDomain

    domain = ResidueDomain((1, 2, 6, 30))
    a = domain.from_classes([(0, 2), (1, 6)])  # (residue, modulus)
    b = domain.residue(7, 30)
    answer = a - b

    assert answer.period_count == 19
    assert answer.density == Fraction(19, 30)
    assert answer.count(-30, 30) == 38
    assert 7 not in answer and -29 in answer

    check = domain.validate_partition([answer, ~a])
    assert not check.is_partition
    assert check.missing.witness() == 7
    assert not check.overlapping

    cert = answer.certificate()
    assert cert.restore().count(-30, 30) == 38

The chain starts at 1 and each successive modulus must be a strictly
larger multiple of the previous one. The last modulus is the domain
period; it need not be a particular set's least period. The one-element
chain (1,) is valid. This library does not factor integers or infer a
chain. Only moduli on the supplied chain are accepted.

Use the same ResidueDomain object for Boolean operations and direct set
comparison, even if another object has an identical chain. Within one
domain, set equality is semantic and does not depend on construction
order. Use canonical certificates to compare across separately constructed
domains. A certificate stores the chain, a root reference, and a bottom-up
table of sparse nodes; references 0 and 1 are Boolean leaves. Its restore
method rejects invalid references, levels, and digits, as well as
noncanonical or unreachable rows. Restoration uses a fresh domain.

count(start, stop) accepts negative endpoints and spans of multiple
periods. period_count counts in [0, period). density is a Fraction.
witness() returns some member in that period, not necessarily the
smallest one, or None for an empty set. Partition validation returns the
exact missing and overlapping Boolean regions, where overlapping means
membership in two or more supplied parts; repeated parts are counted
separately. This is validation of a stated partition, not optimization of
placements.

## How it works

* In the mixed-radix representation of a residue, a class at a chain
  modulus fixes a prefix of the **least-significant** digits. Each node
  splits on one digit. Its most frequent result is stored as the default,
  with ties broken by the first digit belonging to a candidate. Only
  exceptional branches are explicit. Uniform splits are dropped, and
  structurally identical nodes are shared. This makes the reduction
  canonical and allows a single residue's complement to stay sparse even
  when a radix has thousands of bits.
* Boolean operations combine the default branches and merge explicit
  exceptions. Work depends on the visited diagram states and branches;
  some sets have large diagrams. There is no promise of polynomial
  complexity in a succinct description of every possible set.
* For a prefix of length N and a digit of radix b, write N = q*b + r.
  Digits below r have q+1 available quotients and the other digits have q.
  Multiply the result for the default branch by each multiplicity and
  adjust for explicit exceptions. Skipped levels use the product of their
  radices. Whole periods are counted algebraically. Operations and
  counting use iterative work lists rather than the Python call stack.

## Development

    python -m unittest discover -s tests -v

The tests compare against literal integer enumeration, exhaust all Boolean
operations on a six-residue period, and check canonical restoration,
signed intervals, large radices, and a 1,450-level chain.
