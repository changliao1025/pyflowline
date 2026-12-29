# Plan: Improve `remove_returning_flowline`

Target file: `pyflowline/algorithms/simplification/remove_returning_flowline.py`
Primary caller: `pyflowline/classes/basin.py` (`remove_returning_flowline(iMesh_type, aCell_intersect_basin, pVertex_outlet_initial)`)

---

## 1. Objectives

1. Reduce algorithmic complexity from $O(F^2)$ to near $O(F)$ for large river networks.
2. Fix correctness bugs (potential infinite loops, order-dependent tributary discovery, recursion depth limits, and missing empty-input guards).
3. Clean up dead code, unused imports/variables, and typos while preserving scientific/geometric behavior.
4. Add focused unit tests to verify behavior and prevent regressions.

---

## 2. Performance Improvements

### 2.1 Pre-index cells by `lCellID` ($O(1)$ coordinate lookup)
- Build `lCellID_to_cell = {cell.lCellID: cell for cell in aCell_intersect_in}` once at the start.
- Replace the nested `for j in range(nCell)` scan when assembling `aCoordinates` with a direct dictionary lookup.

### 2.2 Pre-index `(pCell, pFlowline)` by `pVertex_end`
- Currently, every step upstream scans all `nCell` cells and all flowlines in each cell ($O(F)$ per step, $O(F^2)$ total).
- Verify `pyvertex.__eq__` and `pyvertex.__hash__` in `pyearthriver`:
  - If `pyvertex` is hashable and exact-equality consistent with `__hash__`, index directly in a `dict[pyvertex, list[tuple[pCell, pFlowline]]]`.
  - If `pyvertex.__eq__` uses a floating-point tolerance (or is unhashable), bucket by quantized `(lon, lat)` grid keys and check the 3×3 neighboring buckets with `pFlowline.pVertex_end == pVertex_end_current` to preserve exact equality semantics while keeping lookups $O(1)$ amortized.

### 2.3 Replace recursive `simplify_list` with an $O(K)$ iterative pass
- Remove `copy.deepcopy`, `.count()`, and recursion in `simplify_list`.
- Compute `last_index = {cell_id: idx for idx, cell_id in enumerate(aCell_flowline_in)}` and jump from each cell ID directly to `last_index[cell_id] + 1`:
  ```python
  def simplify_list(aCell_flowline_in):
      last_index = {cell_id: idx for idx, cell_id in enumerate(aCell_flowline_in)}
      result = []
      i = 0
      n = len(aCell_flowline_in)
      while i < n:
          cell_id = aCell_flowline_in[i]
          result.append(cell_id)
          i = last_index[cell_id] + 1
      return result
  ```
- Produces the exact same output as the original implementation in $O(K)$ time and $O(K)$ space.

### 2.4 Remove unused geometric calls
- Delete the two unused `pCell.which_edge_cross_this_vertex(...)` calls in the `iStream_segment != iSegment_in` branch (currently lines 98–99).

---

## 3. Correctness & Edge-Case Fixes

### 3.1 Fix infinite-loop risk at `pVertex_end == pVertex_end_in`
- Currently, if a non-matching segment shares `pVertex_end_in` and appears before `iSegment_in`, `iFlag_found = 1` is set without advancing `pVertex_end_current`, causing the `while` loop to repeat forever.
- When examining all candidates ending at `pVertex_end_current`:
  - Separate candidates into the continuing piece(s) matching `iSegment_in` vs. upstream tributaries (`iStream_segment != iSegment_in`).
  - Only skip queueing a tributary if `pVertex_end == pVertex_end_in` (so we don't re-queue sibling branches at the current segment's outlet), without setting `iFlag_found = 1` or breaking early.

### 3.2 Fix order-dependent tributary discovery at confluences
- By evaluating all `(pCell, pFlowline)` entries ending at `pVertex_end_current` before advancing to `pVertex_start`, tributaries joining at that vertex are always discovered regardless of cell/flowline ordering in `aCell_intersect_in`.

### 3.3 Guard against cycles / zero-length segments
- Track visited flowline piece identities (e.g., `(cell_idx, flowline_idx)`) so degenerate zero-length or cyclic flowline segments cannot trigger an infinite loop.

### 3.4 Make upstream segment traversal iterative
- Replace recursive `retrieve_flowline_intersect_index(...)` calls with an explicit stack (pushing upstream segments in reverse sorted order of `iStream_order` so low-order segments are still processed in the same DFS order).
- Eliminates `RecursionError` on large river networks (>1000 segments deep).

### 3.5 Add empty-input / empty-output guards
- If `aCell_intersect_in` has no flowlines (`lCellIndex_outlet is None`), raise a clear `ValueError` (or return `([], None, pVertex_outlet_in)` — confirm expected behavior with `basin.py`).
- If `aFlowline_out` is empty after simplification, avoid `IndexError` on `aFlowline_out[0]`.

### 3.6 Confirm `iFlag_previous_overlap` reset behavior
- Check whether `iFlag_previous_overlap` should be reset to `0` in the `else` branch of `dLength < 0.1 * pCell.dLength` (currently lines 83–86) to match the non-edge branch (lines 88–92).

---

## 4. Code Cleanup

- Remove unused imports: `copy` and `numpy` (replace `np.argsort(aStream_order)` with Python's built-in `sorted()`).
- Remove unused local variable `iFlag_skip` and all redundant `pass` statements.
- Fix typo `dDiatance` → `dDistance`.
- Replace `int(len(...) == len(set(...)))` (eliminated by the new `simplify_list`).
- Add a clear docstring describing parameters, return values, and algorithm steps.
- **Keep `iMesh_type_in` in the signature**: Retain `iMesh_type_in` for future support of diagonal-pass options on structured meshes.

---

## 5. Verification & Testing Plan

Create unit tests in `tests/test_remove_returning_flowline.py` covering:
1. **Straight flowline**: Single segment crossing multiple cells with no returning loops.
2. **Returning loops**: Single loop and nested loops in `simplify_list`, verifying identical output to the legacy implementation.
3. **Edge overlap & shortcut logic**: Same-edge overlap and short-cut (`dLength < 0.1 * pCell.dLength`) cases with `iFlag_previous_overlap`.
4. **Confluences & ordering invariance**: Shuffling `aCell_intersect_in` produces the same set of upstream segments and flowlines.
5. **Shared outlet vertex**: Another segment ending at `pVertex_end_in` does not cause an infinite loop.
6. **Deep river network**: Chain of >1200 segments completes without `RecursionError`.
7. **Empty / degenerate inputs**: Empty cell list or single-cell simplified flowline handled cleanly.
8. **Regression suite**: Run existing `pytest` tests to confirm no regressions in `pyflowline`.
