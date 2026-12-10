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

import java.awt.Dimension;
import java.awt.Window;

import javax.swing.SwingUtilities;

/**
 * Test support, not part of the program: puts a test's window at the size the test was written for, and returns only
 * once the window is really there.
 * <p>
 * {@code MainFrameApplication.createInstance} shows the window at the program's own 900 x 900, and a test then
 * resizes it at once. On macOS the window system answers the resize with TWO reports from its own thread: first the
 * 900 x 900 the window was created at, then, a few milliseconds later, the new size. A test whose next event-thread
 * step ran in between was laid out for the stale 900 x 900 and measured there to the end: the window said 1300 x 900,
 * the tree panel was 720 px wide. On the clustergram demo that is the width where the legend column is given up and
 * the Color-by legend covers the dendrogram and the column headers, so MatrixDendrogramRenderTest ("11 of 17 columns
 * have no dendrogram leaf") and LegendColumnTest ("header x went from 687 to 687") failed twice in the suite
 * (2026-12-09), and in 16 and 21 of 100 rounds run in a loop; waiting here, 0 and 0 of 100, with the stale report
 * arriving as often (2026-12-10, a thread logging every window's size).
 * <p>
 * Call OFF the event thread, after the step that created the window.
 */
final class TestWindows {

    /** How long the window must have reported the wanted size before it counts as there: the stale report arrives
     *  within ~10 ms of the resize (measured), so this is a wide margin. */
    private final static long HOLD_MS   = 300;
    /** Where the screen will not hold the wanted size (windows-latest is 1024 x 768 and clamps), the size it settles
     *  at counts once it has not changed for this long. */
    private final static long STABLE_MS = 1000;
    private final static long GIVE_UP_MS = 5000;

    private TestWindows() {
    }

    /**
     * Sizes {@code w} to {@code width} x {@code height}, waits until it has reported that size unchanged for
     * {@link #HOLD_MS} (or any one size for {@link #STABLE_MS}, where the screen clamps it), then lays the window out
     * again at the size it settled at and lets the layout's own events run. Returns the size it settled at: a test
     * that needs the full size checks it and says NOT CHECKED when the screen did not give it.
     */
    static Dimension settle( final Window w, final int width, final int height ) throws Exception {
        if ( SwingUtilities.isEventDispatchThread() ) {
            throw new IllegalStateException( "TestWindows.settle waits for the event thread: call it off it" );
        }
        final Dimension want = new Dimension( width, height );
        SwingUtilities.invokeAndWait( () -> w.setSize( want ) );
        final Dimension[] now = { null };
        Dimension last = null;
        long unchanged_since = System.currentTimeMillis();
        final long give_up = unchanged_since + GIVE_UP_MS;
        while ( true ) {
            SwingUtilities.invokeAndWait( () -> now[ 0 ] = w.getSize() );
            if ( !now[ 0 ].equals( last ) ) {
                last = now[ 0 ];
                unchanged_since = System.currentTimeMillis();
            }
            final long held = System.currentTimeMillis() - unchanged_since;
            if ( ( now[ 0 ].equals( want ) && ( held >= HOLD_MS ) ) || ( held >= STABLE_MS )
                    || ( System.currentTimeMillis() > give_up ) ) {
                break;
            }
            Thread.sleep( 20 );
        }
        // A window can be laid out at a size it no longer has (the stale report above): its fields change from the
        // window system's thread without invalidating anything. Lay it out at the size it has now.
        SwingUtilities.invokeAndWait( () -> {
            w.invalidate();
            w.validate();
        } );
        SwingUtilities.invokeAndWait( () -> {
            // nothing: runs after the resize events that layout posted (the viewer re-fits its tree on them)
        } );
        return now[ 0 ];
    }
}
