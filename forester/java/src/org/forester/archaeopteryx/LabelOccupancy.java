// forester -- software libraries and applications
// for evolutionary biology and genomics.
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.
//
// Contact: czmasek at jcvi dot org

package org.forester.archaeopteryx;


/**
 * "What has already been drawn here" for ONE paint pass -- the mechanism behind auto-hiding crowded branch data.
 * A mark {@link #claim(float, float, float, float)}s the rectangle it is about to occupy; it is drawn only if
 * nothing already drawn overlaps it.
 * <p>
 * <b>Why not a branch-length threshold.</b> The obvious rule -- drop a support value when its branch is drawn too
 * short to carry the text -- was built and measured first, and it is a poor proxy for what actually makes a number
 * unreadable. A number becomes unreadable when it overlaps ANOTHER number, and that depends on how close the two
 * are in <i>y</i> as much as in <i>x</i>; branch length sees only <i>x</i>. On a real 825-tip tree at a comfortable
 * zoom, a "branch under 1/3 of the text" rule hid 285 numbers of which only 51 actually collided -- 234 that read
 * perfectly well -- while still leaving 22 pile-ups on screen. No threshold value did better: every setting both
 * over-hid and under-fixed. Asking the question directly costs about the same and is exact: nothing is hidden
 * unless something really is in the way, so a lone zero-length branch keeps its number ("zero is a value, not an
 * absence") with no special case for it.
 * <p>
 * <b>Cost.</b> A uniform grid, cell-sized to the marks themselves, so a claim touches a handful of cells and the
 * whole pass is linear in the number of marks rather than quadratic.
 * <p>
 * <b>Determinism.</b> First claim wins, and the paint walks the tree in preorder, so the mark nearer the root
 * keeps its place and the same tree at the same size always drops the same marks -- on screen and in every export.
 */
final class LabelOccupancy {

    /** Grid cell size floor: a cell far smaller than the marks would put every mark in many cells for nothing. */
    private final static float MIN_CELL = 4.0f;

    /** Which boxes lie in which cell -- the index this class shares with {@link BranchObstacles} and
     *  {@link OrientedOccupancy} (see {@link CellGrid} for why it is primitive arrays). */
    private final CellGrid _grid = new CellGrid();
    private float[] _bx;
    private float[] _by;
    private float[] _bw;
    private float[] _bh;
    private int     _box_count;
    private float   _cell = 16.0f;

    /** A slot table larger than this after a pass is an abnormal pass's; {@link #reset} gives it back (a mark's
     *  cells are those of its own box, so only a pass with a vast number of marks, or vast marks, gets here). */
    final static int SHRINK_ABOVE = CellGrid.SHRINK_ABOVE;

    LabelOccupancy() {
        allocateBoxes();
    }

    private void allocateBoxes() {
        _bx = new float[256];
        _by = new float[256];
        _bw = new float[256];
        _bh = new float[256];
    }

    /** Starts a new pass. {@code cell_size} should be about the size of the marks being placed. */
    void reset(final float cell_size) {
        if (_grid.reset()) {
            allocateBoxes(); // an abnormal pass grew the tables; do not keep that memory for the panel's life
        }
        _box_count = 0;
        _cell = Math.max(MIN_CELL, cell_size);
    }

    /**
     * Claims the rectangle for a mark about to be drawn.
     *
     * @return true when nothing already claimed overlaps it (and it is now recorded), false when the space is
     *         taken -- in which case nothing is recorded, so a rejected mark never blocks a later one
     */
    boolean claim(final float x, final float y, final float w, final float h) {
        return claim(x, y, w, h, -1);
    }

    /** As {@link #claim(float, float, float, float)}, but the box numbered {@code ignore} (the value
     *  {@link #boxCount()} had just before it was claimed) is not in the way: a mark that grows keeps the place
     *  it has. A negative number ignores nothing. */
    boolean claim(final float x, final float y, final float w, final float h, final int ignore) {
        if ((w <= 0) || (h <= 0)) {
            // Not a behavioural guard: under the strict comparisons below a zero-size box can never overlap
            // anything, so it would be granted anyway. What this avoids is RECORDING marks that reserve no
            // space -- grid entries that can only ever cost memory and comparisons. (Measured by
            // LabelOccupancyTest, which asserts the map stays empty.)
            return true;
        }
        if (!BranchObstacles.onCanvas(x) || !BranchObstacles.onCanvas(y) || !BranchObstacles.onCanvas(w)
                || !BranchObstacles.onCanvas(h)) {
            // off every canvas (a NaN, an infinity, or past BranchObstacles.MAX_EXTENT): granted, since nothing
            // visible is drawn, and not recorded -- threading it would run a column per cell to the int range
            return true;
        }
        final int col0 = (int) Math.floor(x / _cell);
        final int col1 = (int) Math.floor((x + w) / _cell);
        final int row0 = (int) Math.floor(y / _cell);
        final int row1 = (int) Math.floor((y + h) / _cell);
        if (taken(x, y, w, h, col0, col1, row0, row1, ignore)) {
            return false;
        }
        final int box = addBox(x, y, w, h);
        for (int c = col0; c <= col1; ++c) {
            for (int r = row0; r <= row1; ++r) {
                _grid.link(CellGrid.key(c, r), box);
            }
        }
        return true;
    }

    private boolean taken(final float x, final float y, final float w, final float h, final int col0, final int col1,
                          final int row0, final int row1, final int ignore) {
        for (int c = col0; c <= col1; ++c) {
            for (int r = row0; r <= row1; ++r) {
                for (int n = _grid.head(CellGrid.key(c, r)); n >= 0; n = _grid.next(n)) {
                    final int i = _grid.item(n);
                    if ((i != ignore) && (x < (_bx[i] + _bw[i])) && ((x + w) > _bx[i]) && (y < (_by[i] + _bh[i]))
                            && ((y + h) > _by[i])) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /**
     * Whether {@link #claim} would grant the rectangle, WITHOUT recording it: for a mark that may still be drawn
     * another way (a branch's numbers with or without its events).
     */
    boolean isFree(final float x, final float y, final float w, final float h) {
        return isFree(x, y, w, h, -1);
    }

    /** As {@link #isFree(float, float, float, float)}, the box numbered {@code ignore} not counted. */
    boolean isFree(final float x, final float y, final float w, final float h, final int ignore) {
        if ((w <= 0) || (h <= 0) || !BranchObstacles.onCanvas(x) || !BranchObstacles.onCanvas(y)
                || !BranchObstacles.onCanvas(w) || !BranchObstacles.onCanvas(h)) {
            return true;
        }
        return !taken(x, y, w, h, (int) Math.floor(x / _cell), (int) Math.floor((x + w) / _cell),
                (int) Math.floor(y / _cell), (int) Math.floor((y + h) / _cell), ignore);
    }

    private int addBox(final float x, final float y, final float w, final float h) {
        if (_box_count == _bx.length) {
            final int n = _box_count * 2;
            _bx = java.util.Arrays.copyOf(_bx, n);
            _by = java.util.Arrays.copyOf(_by, n);
            _bw = java.util.Arrays.copyOf(_bw, n);
            _bh = java.util.Arrays.copyOf(_bh, n);
        }
        _bx[_box_count] = x;
        _by[_box_count] = y;
        _bw[_box_count] = w;
        _bh[_box_count] = h;
        return _box_count++;
    }

    /** For tests: how many marks have been placed this pass (a box spanning several cells still counts once). */
    /** How many boxes are recorded: the number the next recorded box gets. */
    int boxCount() {
        return _box_count;
    }

    int claimedCountForTest() {
        return _box_count;
    }

    /** For tests: the slot table's size -- what a pass grew it to, or what a reset gave back. */
    int slotTableSizeForTest() {
        return _grid.slotTableSize();
    }

    /** For the error log's out-of-memory entry: the sizes of what this grid holds. */
    String describeForLog() {
        return "boxes " + _box_count + ", " + _grid.describe();
    }
}
