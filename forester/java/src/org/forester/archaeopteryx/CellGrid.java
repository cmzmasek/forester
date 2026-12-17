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
 * Which items lie in which cell of a uniform grid, for ONE paint pass: the index that {@link LabelOccupancy},
 * {@link BranchObstacles} and {@link OrientedOccupancy} share. Each of them keeps its own items -- boxes, branch lines,
 * turned boxes -- and its own geometry, and threads each item through every cell the item touches here; a query walks
 * a cell's list ({@link #head}, {@link #next}, {@link #item}).
 * <p>
 * It runs in the paint's hot path, so it is held in primitive arrays and allocates nothing in the steady state: a cell
 * is an open-addressed slot (its key, the head of its list), and the lists are threaded through two int arrays, ONE
 * NODE PER (item, cell) PAIR -- not per item. An item wider than a cell belongs to several cells at once, and a
 * per-item "next" overwrote one cell's link with the next cell's, silently truncating the first cell's list (caught by
 * running {@link LabelOccupancy} and the {@code Map<Long, List<float[]>>} it replaced over the same 20k claims: 12000
 * placed against 12070). The map form boxed a {@code Long} per cell twice per mark, tens of thousands of short-lived
 * objects per frame on an 825-tip tree.
 */
final class CellGrid {

    /** A key no real cell can produce, so an untouched slot is recognisable without a separate occupancy array. */
    private final static long EMPTY_KEY = Long.MIN_VALUE;
    /** A slot table larger than this after a pass is an abnormal pass's; {@link #reset} gives it back (an item's
     *  cells are those of its own extent, so only a pass with a vast number of items, or vast items, gets here). */
    final static int SHRINK_ABOVE = 1 << 18;
    private final static int INITIAL_SLOTS = 1 << 10;
    private final static int INITIAL_NODES = 1024;

    private long[] _slot_key;   // cell key per open-addressing slot (EMPTY_KEY when free)
    private int[]  _slot_head;  // index of the first list node in that cell, or -1
    private int[]  _node_item;  // one node per (item, cell) pair
    private int[]  _node_next;
    private int    _node_count;
    private int    _slot_used;

    CellGrid() {
        allocate();
    }

    private void allocate() {
        _slot_key = new long[INITIAL_SLOTS];
        _slot_head = new int[INITIAL_SLOTS];
        java.util.Arrays.fill(_slot_key, EMPTY_KEY);
        _node_item = new int[INITIAL_NODES];
        _node_next = new int[INITIAL_NODES];
    }

    /**
     * Starts a new pass: every cell empty.
     *
     * @return true when an abnormal pass had grown the tables and they were given back -- the owner then gives back
     *         its own item arrays too, rather than keep that memory for the panel's life
     */
    boolean reset() {
        final boolean shrink = _slot_key.length > SHRINK_ABOVE;
        if (shrink) {
            allocate();
        }
        else {
            java.util.Arrays.fill(_slot_key, EMPTY_KEY);
        }
        _node_count = 0;
        _slot_used = 0;
        return shrink;
    }

    /** The key of the cell at column {@code col}, row {@code row}. */
    static long key(final int col, final int row) {
        return (((long) col) << 32) ^ (row & 0xffffffffL);
    }

    /** The first node of {@code cell_key}'s list, or -1 when nothing lies in that cell. */
    int head(final long cell_key) {
        final int slot = findSlot(cell_key);
        return (_slot_key[slot] == EMPTY_KEY) ? -1 : _slot_head[slot];
    }

    /** The node after {@code node} in its cell's list, or -1. */
    int next(final int node) {
        return _node_next[node];
    }

    /** The item {@code node} stands for. */
    int item(final int node) {
        return _node_item[node];
    }

    /** Threads a new node for {@code item} onto {@code cell_key}'s list, creating the cell if it is new. */
    void link(final long cell_key, final int item) {
        int slot = findSlot(cell_key);
        if (_slot_key[slot] == EMPTY_KEY) {
            if (((_slot_used + 1) * 2) >= _slot_key.length) {
                growSlots();
                slot = findSlot(cell_key);
            }
            _slot_key[slot] = cell_key;
            _slot_head[slot] = -1;
            ++_slot_used;
        }
        if (_node_count == _node_item.length) {
            _node_item = java.util.Arrays.copyOf(_node_item, _node_count * 2);
            _node_next = java.util.Arrays.copyOf(_node_next, _node_count * 2);
        }
        _node_item[_node_count] = item;
        _node_next[_node_count] = _slot_head[slot];
        _slot_head[slot] = _node_count++;
    }

    /** Where a key is looked for first: the HIGH bits of the product -- its low bits are those of (column xor row)
     *  alone, which every cell of a diagonal shares, and a tree zoomed in a circle (a million cells) spent most of its
     *  paint probing past them. */
    private static int firstSlot(final long cell_key, final int mask) {
        return (int) ((cell_key * 0x9E3779B97F4A7C15L) >>> 40) & mask;
    }

    /** Linear probing; the table is kept under half full, so a free slot always exists. */
    private int findSlot(final long cell_key) {
        final int mask = _slot_key.length - 1;
        int i = firstSlot(cell_key, mask);
        while ((_slot_key[i] != EMPTY_KEY) && (_slot_key[i] != cell_key)) {
            i = (i + 1) & mask;
        }
        return i;
    }

    private void growSlots() {
        final long[] old_keys = _slot_key;
        final int[] old_heads = _slot_head;
        _slot_key = new long[old_keys.length * 2];
        _slot_head = new int[old_keys.length * 2];
        java.util.Arrays.fill(_slot_key, EMPTY_KEY);
        for (int i = 0; i < old_keys.length; ++i) {
            if (old_keys[i] != EMPTY_KEY) {
                final int slot = findSlot(old_keys[i]);
                _slot_key[slot] = old_keys[i];
                _slot_head[slot] = old_heads[i];
            }
        }
    }

    /** For tests: the most slots any cell of this pass is looked for in before it is found. */
    int longestProbeForTest() {
        final int mask = _slot_key.length - 1;
        int longest = 0;
        for (int i = 0; i < _slot_key.length; ++i) {
            if (_slot_key[i] != EMPTY_KEY) {
                longest = Math.max(longest, ((i - firstSlot(_slot_key[i], mask)) & mask) + 1);
            }
        }
        return longest;
    }

    /** How many (item, cell) entries this pass holds -- the cost of threading. */
    int nodeCount() {
        return _node_count;
    }

    /** The slot table's size -- what a pass grew it to, or what a reset gave back. */
    int slotTableSize() {
        return _slot_key.length;
    }

    /** For the error log's out-of-memory entry: the sizes of what this grid holds. */
    String describe() {
        return "cell entries " + _node_count + " of " + _node_item.length + ", cells " + _slot_used + " in a table of "
                + _slot_key.length;
    }
}
