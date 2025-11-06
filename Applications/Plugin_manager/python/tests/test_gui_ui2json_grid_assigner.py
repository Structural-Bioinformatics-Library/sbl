import pytest
from copy import deepcopy
import sys
import os

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_ui2json_grid_assigner import _GridAssigner


def test_empty_list():
    widgets = []
    _GridAssigner.assign_columns_and_rows(widgets)
    assert widgets == []


def test_single_widget_basic():
    widgets = [{"x": 0, "y": 0, "width": 10, "height": 10}]
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=False)
    w = widgets[0]

    # 10px → 2 grid cells
    assert (w["col_start"], w["col_end"]) == (1, 2)
    assert (w["row_start"], w["row_end"]) == (1, 2)


def test_non_overlapping_two_widgets():
    widgets = [
        {"x": 0, "y": 0, "width": 5, "height": 5},    # cell (1,1)
        {"x": 10, "y": 0, "width": 5, "height": 5},   # ~10 px offset → col=3
    ]
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=False)
    w0, w1 = widgets

    assert (w0["col_start"], w0["col_end"]) == (1, 1)
    assert (w0["row_start"], w0["row_end"]) == (1, 1)

    # (10//5)+1 = 3
    assert (w1["col_start"], w1["col_end"]) == (3, 3)
    assert (w1["row_start"], w1["row_end"]) == (1, 1)


def test_exact_grid_boundary_minus_one_logic():
    widgets = [
        {"x": 0, "y": 0, "width": 5, "height": 5},
        {"x": 5, "y": 0, "width": 5, "height": 5},
    ]
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=False)
    w0, w1 = widgets

    assert (w0["col_start"], w0["col_end"]) == (1, 1)
    assert (w1["col_start"], w1["col_end"]) == (2, 2)


def test_overlap_no_resolve_keeps_same_cell():
    widgets = [
        {"x": 0, "y": 0, "width": 10, "height": 10},
        {"x": 0, "y": 0, "width": 10, "height": 10},
    ]
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=False)
    w0, w1 = widgets

    assert (w0["col_start"], w0["row_start"]) == (1, 1)
    assert (w1["col_start"], w1["row_start"]) == (1, 1)


def test_overlap_resolved_moves_second_widget():
    widgets = [
        {"x": 0, "y": 0, "width": 10, "height": 10},   # stays at top-left
        {"x": 0, "y": 0, "width": 10, "height": 10},   # must move somewhere else
    ]
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=True)
    w0, w1 = widgets

    assert (w0["col_start"], w0["row_start"]) == (1, 1)
    assert w1["row_start"] > w0["row_end"]  # second must move down


def test_row_extension_when_no_space():
    # Fill initial row
    widgets = [
        {"x": 0, "y": 0, "width": 5, "height": 5},
        {"x": 5, "y": 0, "width": 5, "height": 5},
        # This widget overlaps both cells: must move -> trigger grid expansion
        {"x": 0, "y": 0, "width": 10, "height": 10},
    ]
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=True)
    w2 = widgets[2]

    # It must be moved to a lower row (grid expanded)
    assert w2["row_start"] > 1


def test_deterministic_order_in_overlaps():
    widgets = [
        {"x": 0, "y": 0, "width": 10, "height": 10},  # stays
        {"x": 0, "y": 0, "width": 5, "height": 5},    # next placement
        {"x": 0, "y": 0, "width": 5, "height": 5},    # last placement
    ]
    original = deepcopy(widgets)
    _GridAssigner.assign_columns_and_rows(widgets, resolve_overlaps=True)

    w0, w1, w2 = widgets

    assert (w0["row_start"], w0["col_start"]) == (1, 1)
    assert w1["row_start"] >= 1
    assert w2["row_start"] >= w1["row_start"]  # third is not placed before second
