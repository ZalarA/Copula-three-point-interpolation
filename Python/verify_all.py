#!/usr/bin/env python3
"""Run the complete exact verification; standard library only."""
# Convenience entry point for the two checks used in the higher-dimensional proof:
# (1) reconstruct the dimension-two and dimension-six facet certificates;
# (2) verify the universal coordinate-merging projection certificate.
# Run: python3 verify_all.py from this folder, using Python 3.10+ without -O.
#
# This wrapper does not run every other script in the supplement. For the full
# reproduction sequence, also run verify_three_point.py,
# verify_appendix_tables.py --recompute 4 5, and check_expanded_examples.py.
# Inputs are the two JSON certificates used by the imported modules. The program
# prints progress and a final PASS; an assertion failure stops the sequence.
import verify_base
import verify_split

if __name__=='__main__':
    # All verifiers use assertions, so refuse Python's assertion-disabling -O mode.
    if not __debug__:raise SystemExit('Run without -O.')
    # Enumerate the finite bases first; the dimension-six run can take several minutes.
    verify_base.verify()
    # Then reconstruct the projections and verify their nonnegative rational identities.
    verify_split.verify()
    # This message is reached only when both preceding verifications finish successfully.
    print('PASS: finite certificates supporting the all-dimensional theorem.')
