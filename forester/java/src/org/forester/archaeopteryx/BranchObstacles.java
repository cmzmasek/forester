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
 * The BRANCH LINES drawn in one radial (circular / unrooted) paint pass, kept so that a branch NUMBER can ask
 * whether its ink would cross a branch other than the one it labels.
 * <p>
 * <b>Why.</b> {@link LabelOccupancy} keeps numbers off each other; nothing kept them off the tree. In the unrooted
 * layout sibling branches leave one node a few degrees apart, and a 24 px number centred on a 16 px branch reaches
 * past both ends of it into that fan, so it lay across its sibling's branch or back over the parent's -- measured
 * on real trees at 3 of 16 drawn numbers (bat phylogeny), 4 of 25 (animal tree of life), 8 of 38 and 12 of 53 in
 * the circular layout, where a number on a short leg reaches the arc or the children's legs instead. A number
 * across a foreign branch is worse than a missing one: it reads as that branch's value. So a branch is an obstacle
 * exactly as another number is, under the same "Auto-hide Crowded Data" switch, and nothing is hidden unless a line
 * really runs through the ink -- the test is the number's ROTATED ink box against every segment, not a bound.
 * <p>
 * <b>What is registered.</b> Every leg the two radial painters draw and, in the circular layout, every arc (as a
 * polyline whose chords sag under half a pixel). A zero-length branch is drawn as nothing and registered as
 * nothing, so its number is never blocked by a line that is not there ("zero is a value, not an absence").
 * <p>
 * <b>Cost.</b> The same shape as {@link LabelOccupancy}: a uniform cell grid in primitive arrays, no allocation in
 * the steady state, one intrusive list node per (segment, cell). A query touches the cells under the number's
 * bounds and tests only the segments threaded there. A segment threaded through several of those cells is tested
 * once per cell: a per-query stamp to test it once instead was built and measured at nothing at all (a 2,339-clade
 * unrooted paint, 18.7 ms best with it and without), because the legs and chords registered here are short and a
 * number's bounds cover a cell or two, so it was removed rather than kept on the strength of a story.
 * <p>
 * <b>A line is threaded through the cells it PASSES</b>, column by column -- linear in its length. Until
 * 0.11.181 it was threaded through every cell of its bounding box, which is quadratic: the 10,000 px diagonal leg
 * a radial layout draws at its maximum zoom took 390,625 cell entries at 16 px cells where its path holds about
 * 1,250, and a slot table that doubles whenever it is half full grew to hundreds of megabytes for one paint. The
 * tables never shrank either; a pass that needed more than {@link #SHRINK_ABOVE} slots is abnormal (the 268-tip
 * circular tree measured on 2026-10-16 uses 56,154 cells at its maximum zoom), so what it took is given back at
 * the next {@link #reset} instead of being kept for the life of the panel.
 */
final class BranchObstacles {

    /** Floor on the cell size: cells far smaller than a number put every segment in many cells for nothing. */
    private final static float MIN_CELL  = 8.0f;
    /** Largest sagitta a chord of a registered arc may leave, in px. */
    private final static double ARC_SAG  = 0.5;
    /** A slot table larger than this after a pass is an abnormal pass's; {@link #reset} gives it back. */
    final static int           SHRINK_ABOVE = CellGrid.SHRINK_ABOVE;
    /** A coordinate beyond this many pixels from the origin, either way, is off every canvas: the radial canvas is
     *  at most 20,000 px across (TreePanel.MAX_RADIAL_DIAMETER), and a float places no pixel past 2^24 anyway. A
     *  line or arc reaching past it registers nothing, instead of threading a column per cell of a run to nowhere
     *  (an internal node laid out at infinity, 2026-10-16: its fork arc was registered two billion chords at a
     *  time, each at infinity). The label grids apply the same bound. */
    static final float         MAX_EXTENT   = 1 << 24;
    /** Passes of fewer lines than this, or with fewer to a cell, keep the cell size they were given. */
    private final static int   CROWDED_LINES          = 10_000;
    private final static int   CROWDED_LINES_PER_CELL = 64;
    /** Pixels a line may lie beside the cell it is threaded through, by rounding, and more. */
    private final static double CELL_SLACK = 0.01;
    private static final double TWO_PI      = 2.0 * Math.PI;
    /** The owner of a line that is nobody's own -- an arc. A number sits flush against its own LEG, which is why a
     *  leg is excluded for its owner; the fork arc at that leg's inner end is a line the number may reach past the
     *  node into, and a number lying across it is struck through whoever drew it. */
    final static long NO_OWNER = Long.MIN_VALUE;

    private final CellGrid _grid = new CellGrid(); // which segments lie in which cell
    private float[] _x0;
    private float[] _y0;
    private float[] _x1;
    private float[] _y1;
    private long[]  _owner;     // the node whose branch the segment is part of
    private int     _seg_count;
    private long    _lines_asked; // of this pass, over all its numbers
    private int     _threaded;  // how many of them are in the grid: all, once a number was asked about
    private float   _cell = 32.0f;

    BranchObstacles() {
        allocateSegments();
    }

    private void allocateSegments() {
        _x0 = new float[256];
        _y0 = new float[256];
        _x1 = new float[256];
        _y1 = new float[256];
        _owner = new long[256];
    }

    /** Starts a new pass. {@code cell_size} should be about the size of the numbers that will be tested. */
    void reset(final float cell_size) {
        // an abnormal pass grew the tables; do not keep that memory for the panel's life. (Asked of the lines too: where
        // no number is shown they never reach the grid.)
        if (_grid.reset() || (_x0.length > SHRINK_ABOVE)) {
            allocateSegments();
        }
        _seg_count = 0;
        _threaded = 0;
        _lines_asked = 0;
        _cell = Math.max(MIN_CELL, cell_size);
    }

    /**
     * Registers one drawn line of {@code owner}'s branch. A zero-length line is skipped: the painter draws nothing
     * for it, so there is nothing a number could cross -- and so is a line with an end that is NaN, infinite or
     * past {@link #MAX_EXTENT}, which no canvas shows (and whose cell range would run to the int range).
     */
    void add(final long owner, final float x0, final float y0, final float x1, final float y1) {
        if ((x0 == x1) && (y0 == y1)) {
            return;
        }
        if (!onCanvas(x0) || !onCanvas(y0) || !onCanvas(x1) || !onCanvas(y1)) {
            return;
        }
        if (_seg_count == _x0.length) {
            final int n = _seg_count * 2;
            _x0 = java.util.Arrays.copyOf(_x0, n);
            _y0 = java.util.Arrays.copyOf(_y0, n);
            _x1 = java.util.Arrays.copyOf(_x1, n);
            _y1 = java.util.Arrays.copyOf(_y1, n);
            _owner = java.util.Arrays.copyOf(_owner, n);
        }
        final int seg = _seg_count++;
        _x0[seg] = x0;
        _y0[seg] = y0;
        _x1[seg] = x1;
        _y1[seg] = y1;
        _owner[seg] = owner;
    }

    /** Where a whole large tree lies on one window, hundreds of lines share a cell the size of a number, and a number
     *  in its sparse corner asked them all: the cells of such a pass are a quarter as wide. Only where the lines are
     *  SHORT: a long one is threaded through every cell it passes, so ten thousand long legs of one node, close together
     *  at its end alone, would fill four times the cells for nothing (323 MB a paint). */
    private void refineCells() {
        float x0 = Float.MAX_VALUE, y0 = Float.MAX_VALUE, x1 = -Float.MAX_VALUE, y1 = -Float.MAX_VALUE;
        double length = 0;
        for (int i = 0; i < _seg_count; ++i) {
            length += Math.abs(_x1[i] - _x0[i]) + Math.abs(_y1[i] - _y0[i]);
            x0 = Math.min(x0, _x0[i]);
            y0 = Math.min(y0, _y0[i]);
            x1 = Math.max(x1, _x0[i]);
            y1 = Math.max(y1, _y0[i]);
        }
        final double cells = (((double) (x1 - x0) / _cell) + 1) * (((double) (y1 - y0) / _cell) + 1);
        if (((_seg_count / cells) > CROWDED_LINES_PER_CELL) && ((length / _seg_count) < _cell)) {
            _cell /= 4;
        }
    }

    /** Threads the lines registered since the last query. Not done as they are registered: most paints of a large tree
     *  ask about no number at all. */
    private void threadNewLines() {
        if ((_threaded == 0) && (_seg_count > CROWDED_LINES)) {
            refineCells();
        }
        for (; _threaded < _seg_count; ++_threaded) {
            linkAlong(_threaded, _x0[_threaded], _y0[_threaded], _x1[_threaded], _y1[_threaded]);
        }
    }

    /**
     * Threads {@code seg} through every cell the line from {@code (x0, y0)} to {@code (x1, y1)} passes, and no
     * other: column by column, the rows between the line's lowest and highest point inside that column (plus
     * Every point of the line lies in some column, and within it between those two ys, so the cell of every
     * point is threaded -- which is all {@link #crosses} needs, since it looks in the cells under the box and a
     * line that meets the box has a point in one of them. No slack against rounding: a y is interpolated
     * inexactly only at an interior column edge, and the one point of the line that could then be filed a row
     * off is that edge point itself, which is the only point of the line in that cell -- a box meets it there or
     * not by the same rounding (a slack mutant survived every check and was removed, 2026-10-16).
     */
    private void linkAlong(final int seg, final double x0, final double y0, final double x1, final double y1) {
        final double xmin = Math.min(x0, x1), xmax = Math.max(x0, x1);
        final int col0 = (int) Math.floor(xmin / _cell);
        final int col1 = (int) Math.floor(xmax / _cell);
        final double dx = x1 - x0, dy = y1 - y0;
        for (int c = col0; c <= col1; ++c) {
            // the piece of the line inside this column: from the column's left edge (or the line's own start) to
            // its right edge (or the line's end), the ys there by the line's equation; a vertical line is all of it
            final double xa = Math.max(xmin, c * (double) _cell);
            final double xb = Math.min(xmax, (c + 1) * (double) _cell);
            final double ya, yb;
            if (dx == 0) {
                ya = y0;
                yb = y1;
            } else {
                ya = y0 + (((xa - x0) / dx) * dy);
                yb = y0 + (((xb - x0) / dx) * dy);
            }
            final int row0 = (int) Math.floor(Math.min(ya, yb) / _cell);
            final int row1 = (int) Math.floor(Math.max(ya, yb) / _cell);
            for (int r = row0; r <= row1; ++r) {
                _grid.link(CellGrid.key(c, r), seg);
            }
        }
    }

    /**
     * Registers a fork arc -- centre {@code (cx, cy)}, radius {@code r}, from angle {@code a0} to {@code a1} in
     * radians in the painter's own convention (a point at angle {@code a} sits at {@code (cx + r cos a, cy + r sin
     * a)}) -- as chords that never sag more than half a pixel from it. Under {@link #NO_OWNER}: no number is excused
     * from an arc, the branch that drew it included.
     */
    void addArc(final double cx, final double cy, final double r, final double a0, final double a1) {
        // what the CHORD COUNT is derived from must be sane here: a NaN, non-positive or off-canvas radius (an arc
        // piece of 0, a count of two billion), an angle that is not a number. A centre off the canvas needs no
        // check: it puts every chord off it, and add refuses each (measured: a mutant without this check survived)
        if (!(r > 0) || !onCanvas(r) || !Double.isFinite(a0) || !Double.isFinite(a1)) {
            return;
        }
        // a sweep past a full turn is the same circle and must not multiply the chords
        final double sweep = Math.max(-TWO_PI, Math.min(TWO_PI, a1 - a0));
        // sagitta of a chord over angle t is r (1 - cos(t/2)); keep it under ARC_SAG
        final double max_piece = (r > ARC_SAG) ? (2.0 * Math.acos(1.0 - (ARC_SAG / r))) : Math.PI;
        final int pieces = Math.max(1, (int) Math.ceil(Math.abs(sweep) / max_piece));
        float px = (float) (cx + (r * Math.cos(a0)));
        float py = (float) (cy + (r * Math.sin(a0)));
        for (int i = 1; i <= pieces; ++i) {
            final double a = a0 + ((sweep * i) / pieces);
            final float nx = (float) (cx + (r * Math.cos(a)));
            final float ny = (float) (cy + (r * Math.sin(a)));
            add(NO_OWNER, px, py, nx, ny);
            px = nx;
            py = ny;
        }
    }

    /** Whether a coordinate is finite and within {@link #MAX_EXTENT} of the origin (false for NaN). */
    static boolean onCanvas(final double v) {
        return (v >= -MAX_EXTENT) && (v <= MAX_EXTENT);
    }

    /**
     * Whether any registered line of a branch OTHER than {@code owner}'s runs through the box that is {@code half_w}
     * either side of {@code (mid_x, mid_y)} along the direction {@code m} and from {@code top} to {@code bottom}
     * across it (local y, positive to the right of the direction of travel on a y-down canvas), grown by
     * {@code margin} on every side. A line touching the grown box counts: {@code margin} is what turns "the ink
     * touches the line" into a crossing, so callers pass half the line's width plus its antialiasing.
     */
    boolean crosses(final long owner, final double mid_x, final double mid_y, final double m, final double half_w,
                    final double top, final double bottom, final double margin) {
        threadNewLines();
        final double hw = half_w + margin;
        final double t = top - margin;
        final double b = bottom + margin;
        final double cos = Math.cos(m), sin = Math.sin(m);
        // the box's device bounds, to know which cells to look in
        final double rot_w = (Math.abs(2 * hw * cos) + Math.abs((b - t) * sin)) / 2.0;
        final double rot_h = (Math.abs(2 * hw * sin) + Math.abs((b - t) * cos)) / 2.0;
        final double cy = (t + b) / 2.0; // the box's centre in the local frame is off the line
        final double cx_dev = mid_x - (cy * sin);
        final double cy_dev = mid_y + (cy * cos);
        final int col0 = (int) Math.floor((cx_dev - rot_w) / _cell);
        final int col1 = (int) Math.floor((cx_dev + rot_w) / _cell);
        final int row0 = (int) Math.floor((cy_dev - rot_h) / _cell);
        final int row1 = (int) Math.floor((cy_dev + rot_h) / _cell);
        // the cell under the box's centre first: a line there nearly always meets the box, while the corners of its
        // bounds can hold thousands that only pass by
        final int mid_col = (int) Math.floor(cx_dev / _cell), mid_row = (int) Math.floor(cy_dev / _cell);
        if (crossesInCell(CellGrid.key(mid_col, mid_row), owner, mid_x, mid_y, cos, sin, hw, t, b)) {
            return true;
        }
        // a cell of the bounds' corners that the turned box does not reach is passed over: no line meets the box there
        final double reach = ((_cell / 2.0) * (Math.abs(cos) + Math.abs(sin))) + CELL_SLACK;
        for (int c = col0; c <= col1; ++c) {
            for (int r = row0; r <= row1; ++r) {
                final double dx = ((c + 0.5) * _cell) - mid_x, dy = ((r + 0.5) * _cell) - mid_y;
                final double u = (dx * cos) + (dy * sin), v = (dy * cos) - (dx * sin);
                if ((Math.abs(u) <= (hw + reach)) && (v >= (t - reach)) && (v <= (b + reach))
                        && ((c != mid_col) || (r != mid_row))
                        && crossesInCell(CellGrid.key(c, r), owner, mid_x, mid_y, cos, sin, hw, t, b)) {
                    return true;
                }
            }
        }
        return false;
    }

    /** {@link #crosses}, of the lines threaded through one cell: the box is {@code hw} either side of {@code (mid_x,
     *  mid_y)} along (cos, sin), from {@code t} to {@code b} across it. */
    private boolean crossesInCell(final long key, final long owner, final double mid_x, final double mid_y,
                                  final double cos, final double sin, final double hw, final double t, final double b) {
        for (int n = _grid.head(key); n >= 0; n = _grid.next(n)) {
            final int seg = _grid.item(n);
            if (_owner[seg] == owner) {
                continue;
            }
            ++_lines_asked;
            // the segment in the box's own frame, then a clip against the axis-aligned box there
            final double dx0 = _x0[seg] - mid_x, dy0 = _y0[seg] - mid_y;
            final double dx1 = _x1[seg] - mid_x, dy1 = _y1[seg] - mid_y;
            final double u0 = (dx0 * cos) + (dy0 * sin), v0 = (dy0 * cos) - (dx0 * sin);
            final double u1 = (dx1 * cos) + (dy1 * sin), v1 = (dy1 * cos) - (dx1 * sin);
            if (segmentMeetsBox(u0, v0, u1, v1, -hw, t, hw, b)) {
                return true;
            }
        }
        return false;
    }

    /** Liang-Barsky: does the segment (a, b) meet the box [x0, x1] x [y0, y1], touching included? */
    static boolean segmentMeetsBox(final double ax, final double ay, final double bx, final double by,
                                   final double x0, final double y0, final double x1, final double y1) {
        final double dx = bx - ax, dy = by - ay;
        double t_in = 0, t_out = 1;
        for (int side = 0; side < 4; ++side) {
            final double p, q;
            switch (side) {
                case 0:  p = -dx; q = ax - x0; break;
                case 1:  p = dx;  q = x1 - ax; break;
                case 2:  p = -dy; q = ay - y0; break;
                default: p = dy;  q = y1 - ay; break;
            }
            if (p == 0) {
                if (q < 0) {
                    return false; // parallel to this side and wholly outside it
                }
            } else {
                final double r = q / p;
                if (p < 0) {
                    t_in = Math.max(t_in, r);
                } else {
                    t_out = Math.min(t_out, r);
                }
            }
        }
        return t_in <= t_out;
    }

    /** For tests: the (line, cell) entries made so far, without threading what no number has asked about. */
    int cellsThreadedSoFarForTest() {
        return _grid.nodeCount();
    }

    /** For tests: how many lines there is room for -- what a pass grew the arrays to, or what a reset gave back. */
    int lineCapacityForTest() {
        return _x0.length;
    }

    /** For tests: how many lines this pass's numbers were tested against -- the cost of asking. */
    long linesAskedForTest() {
        return _lines_asked;
    }

    /** For tests: how many line pieces are registered this pass (an arc counts once per chord). */
    int segmentCountForTest() {
        return _seg_count;
    }

    /** For tests: how many (line, cell) entries this pass holds -- the cost of threading. */
    int cellEntryCountForTest() {
        threadNewLines();
        return _grid.nodeCount();
    }

    /** For tests: the slot table's size -- what a pass grew it to, or what a reset gave back. */
    int slotTableSizeForTest() {
        threadNewLines();
        return _grid.slotTableSize();
    }

    /** For the error log's out-of-memory entry: the sizes of what this grid holds. */
    String describeForLog() {
        return "lines " + _seg_count + ", " + _grid.describe();
    }
}
