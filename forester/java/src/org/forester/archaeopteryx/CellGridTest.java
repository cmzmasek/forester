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

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * {@link CellGrid}, the cell index the three occupancy grids share: an item linked into several cells is listed in
 * EVERY one of them (a per-item "next" had truncated the lists), the lists survive the slot table growing, cells at
 * negative coordinates are told apart, a reset empties every cell, and only a pass past
 * {@link CellGrid#SHRINK_ABOVE} gives its memory back. Headless.
 */
public final class CellGridTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "CellGrid: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        boolean ok = spread();
        final CellGrid g = new CellGrid();
        // three items, item 1 spanning cells (0,0) (1,0) (0,1); item 0 in (0,0); item 2 in (1,0)
        g.link( CellGrid.key( 0, 0 ), 0 );
        g.link( CellGrid.key( 0, 0 ), 1 );
        g.link( CellGrid.key( 1, 0 ), 1 );
        g.link( CellGrid.key( 0, 1 ), 1 );
        g.link( CellGrid.key( 1, 0 ), 2 );
        ok &= check( items( g, 0, 0 ).equals( List.of( 0, 1 ) ), "cell (0,0) lists items 0 and 1, got " + items( g, 0, 0 ) );
        ok &= check( items( g, 1, 0 ).equals( List.of( 1, 2 ) ), "cell (1,0) lists items 1 and 2 -- an item in several "
                + "cells is in EVERY cell's list -- got " + items( g, 1, 0 ) );
        ok &= check( items( g, 0, 1 ).equals( List.of( 1 ) ), "cell (0,1) lists item 1, got " + items( g, 0, 1 ) );
        ok &= check( items( g, 5, 5 ).isEmpty(), "an untouched cell lists nothing, got " + items( g, 5, 5 ) );
        ok &= check( g.nodeCount() == 5, "one entry per (item, cell) pair: 5, got " + g.nodeCount() );
        // negative and mirrored coordinates are distinct cells
        g.link( CellGrid.key( -1, 0 ), 7 );
        g.link( CellGrid.key( 0, -1 ), 8 );
        g.link( CellGrid.key( -1, -1 ), 9 );
        ok &= check( items( g, -1, 0 ).equals( List.of( 7 ) ) && items( g, 0, -1 ).equals( List.of( 8 ) )
                && items( g, -1, -1 ).equals( List.of( 9 ) ) && items( g, 0, 0 ).equals( List.of( 0, 1 ) ),
                     "cells at negative coordinates are told apart" );
        // the table grows (kept under half full) and every list survives it
        final int table = g.slotTableSize();
        for( int c = 0; c < 2000; ++c ) {
            g.link( CellGrid.key( c, 1000 ), 100 + c );
        }
        ok &= check( g.slotTableSize() > table, "precondition: 2000 new cells grew the slot table (" + table + " -> "
                + g.slotTableSize() + ")" );
        boolean survived = items( g, 0, 0 ).equals( List.of( 0, 1 ) ) && items( g, 1, 0 ).equals( List.of( 1, 2 ) );
        for( int c = 0; c < 2000; ++c ) {
            survived &= items( g, c, 1000 ).equals( List.of( 100 + c ) );
        }
        ok &= check( survived, "every cell's list survives the slot table growing" );
        // a reset empties every cell; a table under the shrink threshold is kept
        final int grown = g.slotTableSize();
        ok &= check( !g.reset(), "a reset under the shrink threshold gives nothing back" );
        ok &= check( items( g, 0, 0 ).isEmpty() && items( g, 1, 0 ).isEmpty() && items( g, 7, 1000 ).isEmpty()
                && ( g.nodeCount() == 0 ), "a reset empties every cell" );
        ok &= check( g.slotTableSize() == grown, "...and keeps a table under the threshold: " + grown + " -> "
                + g.slotTableSize() );
        // a pass past the threshold gives its memory back on the next reset
        for( int c = 0; ( c < ( CellGrid.SHRINK_ABOVE / 2 ) + 1 ); ++c ) {
            g.link( CellGrid.key( c, 0 ), c );
        }
        ok &= check( g.slotTableSize() > CellGrid.SHRINK_ABOVE, "precondition: a vast pass grew the table past the "
                + "threshold, " + g.slotTableSize() );
        ok &= check( g.reset() && ( g.slotTableSize() <= 1024 ) && items( g, 0, 0 ).isEmpty(),
                     "a reset after a pass past the threshold gives the memory back: " + g.slotTableSize() );
        return ok;
    }

    /** The cells of a large zoomed canvas -- a block, its diagonals, long rows -- spread over the table. */
    private static boolean spread() {
        final CellGrid g = new CellGrid();
        for( int c = 0; c < 600; ++c ) {
            for( int r = 0; r < 600; ++r ) {
                g.link( CellGrid.key( c, r ), 1 );
            }
        }
        for( int c = 0; c < 20000; ++c ) {
            g.link( CellGrid.key( c, c ^ 4096 ), 2 );
            g.link( CellGrid.key( -c, 700 ), 3 );
        }
        return check( g.longestProbeForTest() < 100, "no cell is far from where it is looked for first: "
                + g.longestProbeForTest() + " slots" );
    }

    /** The items listed in cell (col, row), in ascending order. */
    private static List<Integer> items( final CellGrid g, final int col, final int row ) {
        final List<Integer> out = new ArrayList<>();
        for( int n = g.head( CellGrid.key( col, row ) ); n >= 0; n = g.next( n ) ) {
            out.add( g.item( n ) );
        }
        Collections.sort( out );
        return out;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [CellGridTest] " + message );
        }
        return condition;
    }

    private CellGridTest() {
    }
}
