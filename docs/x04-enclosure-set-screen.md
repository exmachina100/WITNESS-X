# X0.4 enclosure set screen, forty acceptance cases

This slice adds a deterministic, bounded broad phase across at most 128 native
positive-weight surfaces. It does not establish an intersection, embedded
enclosure, solid or Boolean result. A finite nonnegative tolerance is in mm.
The aggregate knot-cell pair budget is at most 65,536; untested overlapping
global hulls are reported as budget exhausted, never separated.

Acceptance index, fixed before implementation:

1. Empty set. 2. Singleton. 3. Two separated surfaces. 4. Two touching
surfaces. 5. Two overlapping hulls. 6. Lexicographic pair order. 7. Original
surface indices. 8. Symmetric geometric classification. 9. Three-surface
mixed set. 10. Distant interleaved set. 11. Zero tolerance. 12. Positive
tolerance. 13. Exact tolerance boundary. 14. Negative tolerance rejection.
15. NaN tolerance rejection. 16. Infinite tolerance rejection. 17. Zero
budget rejection. 18. Excess budget rejection. 19. 128-face admission.
20. 129-face rejection. 21. Aggregate budget accounting. 22. Global
separation consumes zero local checks. 23. First unresolved pair consumes
local checks. 24. Later pair exhausted. 25. Exhausted result has no fabricated
candidate. 26. Earlier result remains valid on exhaustion. 27. Later global
separation remains provable on exhaustion. 28. No skipped pair. 29. Total
possible local pairs retained. 30. Checked local pairs retained. 31. Original
UV cell bounds retained. 32. Reverse input order maps pair indices. 33.
Repeated calls deterministic. 34. Signed coordinates. 35. Weighted patch.
36. Repeated knots. 37. Multi-span support. 38. Tight budget cannot claim
separation. 39. Sufficient budget resolves local disjoint hulls. 40. Input
surfaces remain unchanged.

The existing `screen_surface_pair` supplies local support admission and
conservative relation logic. The set API adds one shared work budget and
reports every unordered pair. Only a completed all-separated screen can be
used to rule out cross-surface interference. Separate narrow-phase and
embedded enclosure proofs remain required by X0.4.
