"""Unit tests for remove_returning_flowline simplification algorithm."""

import math
import random
import unittest

from pyflowline.algorithms.simplification.remove_returning_flowline import (
    _simplify_cell_list,
    remove_returning_flowline,
)


class _DummyVertex:
    def __init__(self, lon, lat):
        self.dLongitude_degree = float(lon)
        self.dLatitude_degree = float(lat)

    def __eq__(self, other):
        if not isinstance(other, _DummyVertex):
            return False
        return (
            abs(self.dLongitude_degree - other.dLongitude_degree) < 1e-6
            and abs(self.dLatitude_degree - other.dLatitude_degree) < 1e-6
        )

    def calculate_distance(self, other):
        return math.hypot(
            self.dLongitude_degree - other.dLongitude_degree,
            self.dLatitude_degree - other.dLatitude_degree,
        )


class _DummyEdge:
    def __init__(self, edge_id):
        self.edge_id = edge_id

    def is_overlap(self, other):
        return 1 if self.edge_id == other.edge_id else 0


class _DummyFlowlinePiece:
    def __init__(
        self,
        pVertex_start,
        pVertex_end,
        iStream_segment,
        iStream_order=1,
        dLength=100.0,
    ):
        self.pVertex_start = pVertex_start
        self.pVertex_end = pVertex_end
        self.iStream_segment = iStream_segment
        self.iStream_order = iStream_order
        self.dLength = dLength


class _DummyCell:
    def __init__(
        self,
        lCellID,
        lon,
        lat,
        aFlowline=None,
        dLength=100.0,
        edge_pairs=None,
    ):
        self.lCellID = lCellID
        self.dLongitude_center_degree = float(lon)
        self.dLatitude_center_degree = float(lat)
        self.aFlowline = list(aFlowline) if aFlowline is not None else []
        self.dLength = dLength
        self._edge_pairs = list(edge_pairs) if edge_pairs else []

    def which_edge_cross_this_vertex(self, pVertex):
        for v, edge in self._edge_pairs:
            if v == pVertex:
                return 1, edge
        return 0, None


class TestSimplifyCellList(unittest.TestCase):
    """Tests for the O(K) iterative returning-loop simplifier."""

    def test_no_duplicates(self):
        self.assertEqual(_simplify_cell_list([1, 2, 3, 4]), [1, 2, 3, 4])

    def test_single_returning_loop(self):
        self.assertEqual(_simplify_cell_list([1, 2, 3, 2, 4]), [1, 2, 4])

    def test_nested_returning_loops(self):
        self.assertEqual(_simplify_cell_list([1, 2, 3, 2, 4, 1, 5]), [1, 5])

    def test_multiple_disjoint_loops(self):
        self.assertEqual(
            _simplify_cell_list([1, 2, 1, 3, 4, 5, 4, 6]),
            [1, 3, 4, 6],
        )

    def test_empty_and_single(self):
        self.assertEqual(_simplify_cell_list([]), [])
        self.assertEqual(_simplify_cell_list([7]), [7])


class TestRemoveReturningFlowline(unittest.TestCase):
    """Tests for remove_returning_flowline traversal, simplification, and edge cases."""

    def test_empty_cells(self):
        outlet = _DummyVertex(0.0, 0.0)
        flowlines, cell_id, v_out = remove_returning_flowline(1, [], outlet)
        self.assertEqual(flowlines, [])
        self.assertIsNone(cell_id)
        self.assertIs(v_out, outlet)

    def test_cells_without_flowlines(self):
        outlet = _DummyVertex(0.0, 0.0)
        cells = [_DummyCell(1, 0.0, 0.0, aFlowline=[])]
        flowlines, cell_id, v_out = remove_returning_flowline(1, cells, outlet)
        self.assertEqual(flowlines, [])
        self.assertIsNone(cell_id)
        self.assertIs(v_out, outlet)

    def test_straight_segment(self):
        v0 = _DummyVertex(0.0, 0.0)
        v1 = _DummyVertex(1.0, 0.0)
        v2 = _DummyVertex(2.0, 0.0)
        v3 = _DummyVertex(3.0, 0.0)

        c1 = _DummyCell(
            1, 0.5, 0.0, [_DummyFlowlinePiece(v0, v1, iStream_segment=1, iStream_order=2)]
        )
        c2 = _DummyCell(
            2, 1.5, 0.0, [_DummyFlowlinePiece(v1, v2, iStream_segment=1, iStream_order=2)]
        )
        c3 = _DummyCell(
            3, 2.5, 0.0, [_DummyFlowlinePiece(v2, v3, iStream_segment=1, iStream_order=2)]
        )

        flowlines, lCellID_outlet, pVertex_outlet = remove_returning_flowline(1, [c1, c2, c3], v3)
        self.assertEqual(lCellID_outlet, 3)
        self.assertEqual(len(flowlines), 1)
        self.assertEqual(flowlines[0].iStream_segment, 1)
        self.assertEqual(flowlines[0].iStream_order, 2)
        self.assertAlmostEqual(pVertex_outlet.dLongitude_degree, 2.5)
        self.assertAlmostEqual(pVertex_outlet.dLatitude_degree, 0.0)

    def test_returning_loop_removed(self):
        # Flowline visits cells 1 -> 2 -> 3 -> 2 -> 4; should simplify to 1 -> 2 -> 4.
        verts = [_DummyVertex(float(i), 0.0) for i in range(6)]
        c1 = _DummyCell(1, 0.5, 0.0, [_DummyFlowlinePiece(verts[0], verts[1], 1, 1)])
        c2 = _DummyCell(
            2,
            1.5,
            0.0,
            [
                _DummyFlowlinePiece(verts[1], verts[2], 1, 1),
                _DummyFlowlinePiece(verts[3], verts[4], 1, 1),
            ],
        )
        c3 = _DummyCell(3, 1.5, 1.0, [_DummyFlowlinePiece(verts[2], verts[3], 1, 1)])
        c4 = _DummyCell(4, 2.5, 0.0, [_DummyFlowlinePiece(verts[4], verts[5], 1, 1)])

        flowlines, lCellID_outlet, _ = remove_returning_flowline(1, [c1, c2, c3, c4], verts[5])
        self.assertEqual(lCellID_outlet, 4)
        self.assertEqual(len(flowlines), 1)
        coords = [(v.dLongitude_degree, v.dLatitude_degree) for v in flowlines[0].aVertex]
        self.assertEqual(coords, [(0.5, 0.0), (1.5, 0.0), (2.5, 0.0)])

    def test_confluence_order_invariance(self):
        # Segment 1 (order 2): v2 -> v3 -> v4 (cells 3, 4)
        # Tributary A (seg 2, order 1): v0a -> v1a -> v2 (cells 1, 2)
        # Tributary B (seg 3, order 1): v0b -> v1b -> v2 (cells 5, 6)
        v2 = _DummyVertex(2.0, 0.0)
        v3 = _DummyVertex(3.0, 0.0)
        v4 = _DummyVertex(4.0, 0.0)
        v0a, v1a = _DummyVertex(0.0, 1.0), _DummyVertex(1.0, 1.0)
        v0b, v1b = _DummyVertex(0.0, -1.0), _DummyVertex(1.0, -1.0)

        cells = [
            _DummyCell(1, 0.5, 1.0, [_DummyFlowlinePiece(v0a, v1a, 2, 1)]),
            _DummyCell(2, 1.5, 0.5, [_DummyFlowlinePiece(v1a, v2, 2, 1)]),
            _DummyCell(3, 2.5, 0.0, [_DummyFlowlinePiece(v2, v3, 1, 2)]),
            _DummyCell(4, 3.5, 0.0, [_DummyFlowlinePiece(v3, v4, 1, 2)]),
            _DummyCell(5, 0.5, -1.0, [_DummyFlowlinePiece(v0b, v1b, 3, 1)]),
            _DummyCell(6, 1.5, -0.5, [_DummyFlowlinePiece(v1b, v2, 3, 1)]),
        ]

        rng = random.Random(42)
        for _ in range(5):
            shuffled = list(cells)
            rng.shuffle(shuffled)
            flowlines, lCellID_outlet, _ = remove_returning_flowline(1, shuffled, v4)
            self.assertEqual(lCellID_outlet, 4)
            self.assertEqual({fl.iStream_segment for fl in flowlines}, {1, 2, 3})

    def test_shared_outlet_vertex_no_infinite_loop(self):
        # Another segment ends at the same outlet vertex and appears BEFORE the
        # selected segment in aCell_intersect_in.
        v0 = _DummyVertex(0.0, 0.0)
        v1 = _DummyVertex(1.0, 0.0)
        v2 = _DummyVertex(2.0, 0.0)
        v_other = _DummyVertex(1.0, 1.0)

        c_other = _DummyCell(99, 1.5, 0.5, [_DummyFlowlinePiece(v_other, v2, 99, 1)])
        c1 = _DummyCell(1, 0.5, 0.0, [_DummyFlowlinePiece(v0, v1, 1, 2)])
        c2 = _DummyCell(2, 1.5, 0.0, [_DummyFlowlinePiece(v1, v2, 1, 2)])

        # Pass outlet slightly closer to v2; c_other is first so it is matched as
        # outlet (seg 99) or if we put c2 first, seg 1 is matched and c_other shares v2.
        flowlines, _, _ = remove_returning_flowline(1, [c2, c_other, c1], v2)
        self.assertEqual(len(flowlines), 1)
        self.assertEqual(flowlines[0].iStream_segment, 1)

    def test_shortcut_and_edge_overlap(self):
        # Cell 2 has a short cut (< 0.1 * dLength) between two different edges,
        # so it should be skipped unless preceded by an overlap.
        v0 = _DummyVertex(0.0, 0.0)
        v1 = _DummyVertex(1.0, 0.0)
        v2 = _DummyVertex(1.05, 0.0)
        v3 = _DummyVertex(2.0, 0.0)

        e1 = _DummyEdge(1)
        e2 = _DummyEdge(2)

        c1 = _DummyCell(1, 0.5, 0.0, [_DummyFlowlinePiece(v0, v1, 1, 1, dLength=100.0)])
        c2 = _DummyCell(
            2,
            1.02,
            0.0,
            [_DummyFlowlinePiece(v1, v2, 1, 1, dLength=5.0)],
            dLength=100.0,
            edge_pairs=[(v1, e1), (v2, e2)],
        )
        c3 = _DummyCell(3, 1.5, 0.0, [_DummyFlowlinePiece(v2, v3, 1, 1, dLength=100.0)])

        flowlines, _, _ = remove_returning_flowline(1, [c1, c2, c3], v3)
        self.assertEqual(len(flowlines), 1)
        coords = [(v.dLongitude_degree, v.dLatitude_degree) for v in flowlines[0].aVertex]
        self.assertEqual(coords, [(0.5, 0.0), (1.5, 0.0)])

    def test_deep_network_no_recursion_error(self):
        # Chain of 1200 upstream segments (exceeds Python default recursion limit 1000).
        n_segments = 1200
        cells = []
        cell_id = 1
        step = 0.01
        for seg in range(1, n_segments + 1):
            base_x = -120.0 + (seg - 1) * (2.0 * step)
            va = _DummyVertex(base_x, 40.0)
            vb = _DummyVertex(base_x + step, 40.0)
            vc = _DummyVertex(base_x + 2.0 * step, 40.0)
            cells.append(
                _DummyCell(
                    cell_id, base_x + 0.5 * step, 40.0, [_DummyFlowlinePiece(va, vb, seg, 1)]
                )
            )
            cell_id += 1
            cells.append(
                _DummyCell(
                    cell_id, base_x + 1.5 * step, 40.0, [_DummyFlowlinePiece(vb, vc, seg, 1)]
                )
            )
            cell_id += 1

        outlet = _DummyVertex(-120.0 + n_segments * (2.0 * step), 40.0)
        flowlines, _, _ = remove_returning_flowline(1, cells, outlet)
        self.assertEqual(len(flowlines), n_segments)

    def test_mid_segment_tributary_discovered_regardless_of_order(self):
        # Segment 1 continues through v1 (v0 -> v1 -> v2) while segment 2 ends at v1.
        v0 = _DummyVertex(0.0, 0.0)
        v1 = _DummyVertex(1.0, 0.0)
        v2 = _DummyVertex(2.0, 0.0)
        vt0 = _DummyVertex(0.0, 1.0)
        vt1 = _DummyVertex(0.5, 0.5)

        c_main_1 = _DummyCell(1, 0.5, 0.0, [_DummyFlowlinePiece(v0, v1, 1, 2)])
        c_main_2 = _DummyCell(2, 1.5, 0.0, [_DummyFlowlinePiece(v1, v2, 1, 2)])
        c_trib_1 = _DummyCell(3, 0.25, 0.75, [_DummyFlowlinePiece(vt0, vt1, 2, 1)])
        c_trib_2 = _DummyCell(4, 0.75, 0.25, [_DummyFlowlinePiece(vt1, v1, 2, 1)])

        # Put c_main_1 before c_trib_2 so continuing segment is visited first.
        flowlines, _, _ = remove_returning_flowline(1, [c_main_1, c_main_2, c_trib_1, c_trib_2], v2)
        self.assertEqual({fl.iStream_segment for fl in flowlines}, {1, 2})


if __name__ == "__main__":
    unittest.main()
