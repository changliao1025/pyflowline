import math
from collections import defaultdict

from pyearthriver.formats.convert_coordinates import convert_gcs_coordinates_to_flowline

# Spatial bucket resolution in degrees (1e-4 deg ≈ 11 m at the equator).
# Checking the 3x3 neighboring buckets preserves tolerance-based pyvertex.__eq__
# while keeping endpoint lookups O(1) amortized.
_VERTEX_BUCKET_SCALE = 1.0e4


def _vertex_bucket_key(pVertex):
    return (
        math.floor(pVertex.dLongitude_degree * _VERTEX_BUCKET_SCALE),
        math.floor(pVertex.dLatitude_degree * _VERTEX_BUCKET_SCALE),
    )


def _simplify_cell_list(aCell_flowline_in):
    """Remove returning loops from a sequence of cell IDs in O(K) time.

    Whenever a cell ID reappears later in the sequence, all intermediate cells
    between its first and last occurrence are skipped.
    """
    last_index = {cell_id: idx for idx, cell_id in enumerate(aCell_flowline_in)}
    result = []
    i = 0
    n = len(aCell_flowline_in)
    while i < n:
        cell_id = aCell_flowline_in[i]
        result.append(cell_id)
        i = last_index[cell_id] + 1
    return result


def remove_returning_flowline(iMesh_type_in, aCell_intersect_in, pVertex_outlet_in):
    """Simplify intersected flowlines by removing returning cell loops.

    Traces each stream segment upstream from the outlet, strips returning cell
    sequences, and constructs conceptual cell-center flowlines.

    Parameters
    ----------
    iMesh_type_in : int
        Mesh type identifier (retained for future structured-mesh diagonal pass support).
    aCell_intersect_in : list
        Mesh cells intersected by the flowline network, each containing ``aFlowline``.
    pVertex_outlet_in : pyvertex
        Initial outlet vertex location used to locate the starting flowline piece.

    Returns
    -------
    tuple[list, int | None, pyvertex]
        ``(aFlowline_out, lCellID_outlet, pVertex_outlet)``.
    """
    aFlowline_out = []
    if not aCell_intersect_in:
        return aFlowline_out, None, pVertex_outlet_in

    lCellID_to_cell = {}
    endpoint_buckets = defaultdict(list)

    dDistance_min = float("inf")
    lCellID_outlet = None
    pFlowline_outlet = None

    for cell_idx, pCell in enumerate(aCell_intersect_in):
        lCellID_to_cell[pCell.lCellID] = pCell
        for fl_idx, pFlowline in enumerate(pCell.aFlowline):
            pVertex_end = pFlowline.pVertex_end
            endpoint_buckets[_vertex_bucket_key(pVertex_end)].append(
                (cell_idx, fl_idx, pCell, pFlowline)
            )
            dDistance = pVertex_end.calculate_distance(pVertex_outlet_in)
            if dDistance < dDistance_min:
                dDistance_min = dDistance
                lCellID_outlet = pCell.lCellID
                pFlowline_outlet = pFlowline

    if pFlowline_outlet is None:
        return aFlowline_out, None, pVertex_outlet_in

    def _iter_ending_at(pVertex_target):
        bx, by = _vertex_bucket_key(pVertex_target)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                bucket = endpoint_buckets.get((bx + dx, by + dy))
                if not bucket:
                    continue
                for entry in bucket:
                    if entry[3].pVertex_end == pVertex_target:
                        yield entry

    pVertex_outlet = pFlowline_outlet.pVertex_end
    visited_segments = {pFlowline_outlet.iStream_segment}
    stack = [
        (
            pFlowline_outlet.iStream_segment,
            pFlowline_outlet.iStream_order,
            pVertex_outlet,
        )
    ]

    while stack:
        iSegment_in, iStream_order_in, pVertex_end_in = stack.pop()
        pVertex_end_current = pVertex_end_in
        aCell_flowline = []
        aUpstream = []
        iFlag_previous_overlap = 0
        visited_pieces = set()

        while True:
            matching_entry = None
            for cell_idx, fl_idx, pCell, pFlowline in _iter_ending_at(pVertex_end_current):
                piece_key = (cell_idx, fl_idx)
                if pFlowline.iStream_segment == iSegment_in:
                    if matching_entry is None and piece_key not in visited_pieces:
                        matching_entry = (piece_key, pCell, pFlowline)
                elif pFlowline.pVertex_end != pVertex_end_in:
                    seg_id = pFlowline.iStream_segment
                    if seg_id not in visited_segments:
                        visited_segments.add(seg_id)
                        aUpstream.append((pFlowline.iStream_order, seg_id, pFlowline.pVertex_end))

            if matching_entry is None:
                break

            piece_key, pCell, pFlowline = matching_entry
            visited_pieces.add(piece_key)

            lCellID = pCell.lCellID
            pVertex_start = pFlowline.pVertex_start
            pVertex_end = pFlowline.pVertex_end
            dLength = pFlowline.dLength

            iFlag_found2, dummy2 = pCell.which_edge_cross_this_vertex(pVertex_start)
            iFlag_found3, dummy3 = pCell.which_edge_cross_this_vertex(pVertex_end)

            if iFlag_found2 == 1 and iFlag_found3 == 1:  # on the edge
                if dummy2.is_overlap(dummy3) == 1:
                    aCell_flowline.append(lCellID)
                    iFlag_previous_overlap = 1
                elif dLength < (0.1 * pCell.dLength):  # short cut
                    if iFlag_previous_overlap == 1:
                        aCell_flowline.append(lCellID)
                        iFlag_previous_overlap = 0
                    else:
                        iFlag_previous_overlap = 1
                else:
                    aCell_flowline.append(lCellID)
                    iFlag_previous_overlap = 0
            else:
                aCell_flowline.append(lCellID)
                iFlag_previous_overlap = 0

            pVertex_end_current = pVertex_start

        aCell_flowline.reverse()
        aCell_simple = _simplify_cell_list(aCell_flowline)

        if len(aCell_simple) > 1:
            aCoordinates = [
                [
                    lCellID_to_cell[cell_id].dLongitude_center_degree,
                    lCellID_to_cell[cell_id].dLatitude_center_degree,
                ]
                for cell_id in aCell_simple
            ]
            pFlowline_simple = convert_gcs_coordinates_to_flowline(aCoordinates)
            pFlowline_simple.iStream_segment = iSegment_in
            pFlowline_simple.iStream_order = iStream_order_in
            aFlowline_out.append(pFlowline_simple)

        if aUpstream:
            # Sort ascending by stream order and push in reverse so the stack
            # processes lower stream orders first (matching original DFS order).
            aUpstream.sort(key=lambda item: item[0])
            for iStream_order_up, iSegment_up, pVertex_end_up in reversed(aUpstream):
                stack.append((iSegment_up, iStream_order_up, pVertex_end_up))

    # Update outlet location since the conceptual flowline uses cell centers
    if aFlowline_out:
        pVertex_outlet = aFlowline_out[0].pVertex_end

    return aFlowline_out, lCellID_outlet, pVertex_outlet
